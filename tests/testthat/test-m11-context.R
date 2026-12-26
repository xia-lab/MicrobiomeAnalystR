context("Context-aware functional analysis (m11_context.R)")

env <- new.env(parent = globalenv())
lib.dir <- normalizePath(testthat::test_path("../../../../libs"), mustWork = FALSE)   # resolved here: the tests run elsewhere
suppressMessages(sys.source(testthat::test_path("../../R", "sr_taxa_table.R"), envir = env))
suppressMessages(sys.source(testthat::test_path("../../R", "m11_context.R"), envir = env))
env$.get.mb.lib.path <- function(f) file.path(lib.dir, f)

new.dir <- function(){ d <- tempfile(); dir.create(d, recursive = TRUE); d }

has.lib <- function(site = "hs_10_4_gut") file.exists(file.path(lib.dir, "ctx", site, "summary.json"))

# An abundance table written to a temporary folder, as the upload would leave it.
write.table.file <- function(dir, taxa, samples = 6, meta = TRUE){
  set.seed(11)
  m <- matrix(round(abs(stats::rnorm(length(taxa) * samples, 50, 20)), 2), nrow = length(taxa),
              dimnames = list(taxa, paste0("S", seq_len(samples))))
  ab <- file.path(dir, "ab.txt")
  utils::write.table(cbind("#NAME" = rownames(m), m), ab, sep = "\t", quote = FALSE, row.names = FALSE)
  md <- ""
  if(meta){
    md <- file.path(dir, "meta.txt")
    utils::write.table(data.frame("#NAME" = colnames(m), Group = rep(c("A", "B"), length.out = samples),
                                  check.names = FALSE),
                       md, sep = "\t", quote = FALSE, row.names = FALSE)
  }
  list(ab = ab, meta = md)
}

gut.taxa <- c("Bacteroides uniformis", "Faecalibacterium prausnitzii", "Escherichia coli",
              "Bacteroides vulgatus", "Roseburia intestinalis", "Alistipes putredinis")

# ---------------------------------------------------------------- the small pieces, no library needed

test_that("names are read at the rank asked for, whatever the lineage style", {
  pipe <- c("k__Bacteria|p__Firmicutes|g__Blautia|s__Blautia_wexlerae",
            "k__Bacteria|p__Firmicutes|g__Blautia")
  expect_equal(env$.m11_names_at(pipe, "Species"), c("Blautia wexlerae", NA))
  expect_equal(env$.m11_names_at(pipe, "Genus"), c(NA, "Blautia"))
  semi <- "d__Bacteria;p__Bacteroidota;g__Bacteroides;s__ovatus"
  expect_equal(env$.m11_names_at(semi, "Species"), "Bacteroides ovatus")
  plain <- c("Bacteroides ovatus", "Blautia_wexlerae")
  expect_equal(env$.m11_names_at(plain, "Genus"), c("Bacteroides", "Blautia"))
  expect_equal(env$.m11_names_at(plain, "Species"), c("Bacteroides ovatus", "Blautia wexlerae"))
})

test_that("the rank is chosen from the names when none is given", {
  expect_equal(env$.m11_default_level(c("Bacteroides ovatus", "Blautia wexlerae", "Escherichia coli")), "Species")
  expect_equal(env$.m11_default_level(c("Bacteroides", "Blautia", "Escherichia")), "Genus")
})

test_that("names are flattened so spelling differences still match", {
  expect_equal(env$.m11_flat("Bacteroides  ovatus"), env$.m11_flat("bacteroides_ovatus"))
  expect_equal(env$.m11_flat("GH13_8"), "gh138")
})

test_that("a taxon's share is the share of its genomes that carry the feature", {
  carrier <- matrix(c(1, 1, 0, 0, 1, 0, 1, 1), nrow = 4, dimnames = list(paste0("msp_", 1:4), c("M1", "M2")))
  share <- env$.m11_taxon_share(carrier, list(A = c("msp_1", "msp_2"), B = "msp_3", C = "msp_absent"))
  expect_equal(unname(share["A", "M1"]), 1)      # both genomes carry M1
  expect_equal(unname(share["A", "M2"]), 0.5)    # one of the two carries M2
  expect_equal(unname(share["B", "M1"]), 0)
  expect_equal(unname(share["C", ]), c(0, 0))   # a taxon with no genome in the table scores zero
})

test_that("a sample's score weights its matched taxa and ignores the rest", {
  share <- matrix(c(1, 0, 0.5, 0.5), nrow = 2, dimnames = list(c("A", "B"), c("M1", "M2")))
  rel <- matrix(c(0.3, 0.1, 0.5, 0.1, 0.2, 0.3), nrow = 3,
                dimnames = list(c("A", "B", "Unmatched"), c("S1", "S2")))
  sc <- env$.m11_sample_score(share, rel)
  expect_equal(dim(sc), c(2L, 2L))
  expect_equal(unname(sc["M1", "S1"]), 0.3 / 0.4)         # only A carries it, among the 0.4 matched
  expect_equal(unname(sc["M2", "S1"]), 0.5)               # both carry half of it
  expect_equal(unname(sc["M1", "S2"]), 0.1 / 0.3)      # A alone carries it, among the 0.3 matched
})

test_that("a sample holding none of the matched taxa is named, not divided by zero", {
  share <- matrix(1, 1, 1, dimnames = list("A", "M1"))
  rel <- matrix(c(0.5, 0), nrow = 1, dimnames = list("A", c("S1", "S2")))
  expect_error(env$.m11_sample_score(share, rel), "S2")
})

test_that("two groups get a rank-sum test and more than two a Kruskal-Wallis, both FDR corrected", {
  set.seed(3)
  x <- rbind(hit = c(rep(1, 5), rep(0, 5)), flat = rep(0.5, 10))
  colnames(x) <- paste0("S", 1:10)
  two <- env$.m11_test(x, rep(c("A", "B"), each = 5))
  expect_equal(two$Method[1], "Wilcoxon rank-sum test")
  expect_true(two$P_value[two$Feature == "hit"] < 0.05)
  expect_true(is.na(two$P_value[two$Feature == "flat"]))   # nothing varies: no test, not a p of 1
  expect_true(all(two$FDR >= two$P_value, na.rm = TRUE))
  three <- env$.m11_test(x, rep(c("A", "B", "C"), length.out = 10))
  expect_equal(three$Method[1], "Kruskal-Wallis test")
})

test_that("an unknown catalogue, gene set, cutoff or prevalence is refused by name", {
  expect_error(env$.m11_site_dir("hs_99_9_moon"), "hs_99_9_moon")
  expect_error(env$.m11_site_dir(""), "not available")
})

test_that("the display name falls back to the folder when the catalogue is new", {
  expect_equal(env$.m11_site_name("hs_10_4_gut"), "Human gut")
  expect_equal(env$.m11_site_name("hs_3_1_vaginal"), "Vaginal")
})

test_that("a table that is not a table is refused with the cell that broke it", {
  dir <- new.dir()
  ab <- file.path(dir, "bad.txt")
  writeLines(c("#NAME\tS1\tS2", "Bacteroides ovatus\t1\tnot-a-number"), ab)
  expect_error(env$M11ReadAbundance(ab, "bad.txt"), "not-a-number")
  writeLines(c("#NAME\tS1\tS2", "Bacteroides ovatus\t1\t-2", "Blautia wexlerae\t1\t1"), ab)
  expect_error(env$M11ReadAbundance(ab, "bad.txt"), "negative")
})

test_that("the sample names of the table and the metadata must meet", {
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa)
  md <- file.path(dir, "other.txt")
  utils::write.table(data.frame("#NAME" = c("X1", "X2"), Group = c("A", "B"), check.names = FALSE),
                     md, sep = "\t", quote = FALSE, row.names = FALSE)
  expect_error(env$M11ReadAbundance(f$ab, "ab.txt", md, "other.txt"), "do not match")
})

test_that("metadata columns are offered only when they hold usable groups", {
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa, samples = 6)
  md <- file.path(dir, "meta2.txt")
  utils::write.table(data.frame("#NAME" = paste0("S", 1:6), Good = rep(c("A", "B"), 3),
                                AllSame = rep("x", 6), Unique = paste0("u", 1:6), check.names = FALSE),
                     md, sep = "\t", quote = FALSE, row.names = FALSE)
  env$M11ReadAbundance(f$ab, "ab.txt", md, "meta2.txt")
  expect_equal(env$M11GetGroupColumns(), "Good")
})

test_that("nothing can be asked of the module before its step has run", {
  if(exists(".m11.set", envir = .GlobalEnv)) rm(".m11.set", envir = .GlobalEnv)
  expect_error(env$M11MatchCatalogue("hs_10_4_gut"), "Upload")
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa, meta = FALSE)
  env$M11ReadAbundance(f$ab, "ab.txt")
  expect_error(env$M11SetContext(), "Match the taxa")
  expect_error(env$M11GetModuleTable(), "Submit the context settings first")
})

# ---------------------------------------------------------------- against the catalogues that ship with the app

test_that("the installed catalogues are listed with their sizes", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  x <- env$M11ListCatalogues()
  expect_true(all(c("key", "name", "species", "modules") %in% names(x)))
  expect_true("hs_10_4_gut" %in% x$key)
  expect_equal(x$name[x$key == "hs_10_4_gut"], "Human gut")
  expect_true(all(as.integer(x$modules) > 0))
})

test_that("a species the catalogue holds matches it, and one it does not falls back to the genus", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  owd <- setwd(new.dir()); on.exit(setwd(owd))
  dir <- new.dir()
  f <- write.table.file(dir, c(gut.taxa, "Nonexistentia fabricata"))
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  n <- env$M11MatchCatalogue("hs_10_4_gut", "Species")
  expect_equal(unname(n["level"]), "Species")
  expect_equal(unname(n["name"]), "Human gut")
  tab <- env$M11GetMatchTable()
  expect_equal(tab$how[tab$taxon == "Nonexistentia fabricata"], "Not in the catalogue")
  expect_true(any(tab$how == "Species"))
  expect_true(as.integer(n["matched"]) >= 5)
  expect_true(file.exists("ctx_matches.csv"))
})

test_that("matching at genus level reaches more genomes than at species level", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  owd <- setwd(new.dir()); on.exit(setwd(owd))
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa)
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  sp <- env$M11MatchCatalogue("hs_10_4_gut", "Species")
  gn <- env$M11MatchCatalogue("hs_10_4_gut", "Genus")
  expect_true(as.integer(gn["genomes"]) >= as.integer(sp["genomes"]))
})

test_that("the scores run over every module and CAZy family, and the files land", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  owd <- setwd(new.dir()); on.exit(setwd(owd))
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa)
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  env$M11MatchCatalogue("hs_10_4_gut", "Species")
  n <- env$M11SetContext("all", 0.9, 0)
  expect_equal(as.integer(n["samples"]), 6L)
  expect_true(as.integer(n["modules"]) > 100)
  expect_true(as.integer(n["cazy"]) > 100)
  expect_true(file.exists("ctx_module_potential.csv") && file.exists("ctx_cazy_potential.csv"))
  res <- env$.m11_get("res")
  expect_true(all(res$modules >= 0 & res$modules <= 1))       # every score is a share
  expect_true(all(res$covered > 0 & res$covered <= 1 + 1e-9))
})

test_that("core genes are a subset: no module is more complete than with all genes", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  owd <- setwd(new.dir()); on.exit(setwd(owd))
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa)
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  env$M11MatchCatalogue("hs_10_4_gut", "Species")
  env$M11SetContext("all", 0.9, 0)
  all.mod <- env$.m11_get("res")$modules
  env$M11SetContext("core", 0.9, 0)
  core.mod <- env$.m11_get("res")$modules
  both <- intersect(rownames(all.mod), rownames(core.mod))
  expect_true(length(both) > 50)
  expect_true(all(core.mod[both, ] <= all.mod[both, ] + 1e-9))
})

test_that("a higher cutoff can only lose carriers", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  owd <- setwd(new.dir()); on.exit(setwd(owd))
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa)
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  env$M11MatchCatalogue("hs_10_4_gut", "Species")
  env$M11SetContext("all", 0.5, 0)
  low <- env$.m11_get("res")$modules
  env$M11SetContext("all", 1, 0)
  high <- env$.m11_get("res")$modules
  both <- intersect(rownames(low), rownames(high))
  expect_true(all(high[both, ] <= low[both, ] + 1e-9))
})

test_that("the prevalence filter drops the modules nobody carries", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  owd <- setwd(new.dir()); on.exit(setwd(owd))
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa)
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  env$M11MatchCatalogue("hs_10_4_gut", "Species")
  none <- as.integer(env$M11SetContext("all", 0.9, 0)["modules"])
  most <- as.integer(env$M11SetContext("all", 0.9, 0.99)["modules"])
  expect_true(most <= none)
})

test_that("bad settings are refused before anything is read", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  owd <- setwd(new.dir()); on.exit(setwd(owd))
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa)
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  env$M11MatchCatalogue("hs_10_4_gut", "Species")
  expect_error(env$M11SetContext("some", 0.9, 0.1), "core genes")
  expect_error(env$M11SetContext("all", 1.5, 0.1), "cutoff")
  expect_error(env$M11SetContext("all", 0.9, 2), "prevalence")
})

test_that("the module comparison names a method, writes its table and sorts by the p value", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  owd <- setwd(new.dir()); on.exit(setwd(owd))
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa)
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  env$M11MatchCatalogue("hs_10_4_gut", "Species")
  env$M11SetContext("all", 0.9, 0.1)
  n <- env$M11CompareModules("Group")
  expect_equal(unname(n["method"]), "Wilcoxon rank-sum test")
  expect_true(file.exists("ctx_module_tests.csv"))
  tab <- env$M11GetModuleTable()
  expect_true(all(c("id", "name", "type", "p", "fdr") %in% names(tab)))
  expect_equal(env$M11GetValueHeaders("modules"), c("A", "B"))
  expect_error(env$M11CompareModules("NoSuchColumn"), "metadata factor")
})

test_that("with no factor the modules are ranked instead, and the headers say so", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  owd <- setwd(new.dir()); on.exit(setwd(owd))
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa)
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  env$M11MatchCatalogue("hs_10_4_gut", "Species")
  env$M11SetContext("all", 0.9, 0.1)
  n <- env$M11CompareModules("")
  expect_equal(unname(n["method"]), "")
  expect_equal(env$M11GetValueHeaders("modules"), c("Mean", "Prevalence"))
  expect_equal(env$M11GetModuleTable()$p[1], "")
})

test_that("the resistance reader keys a determinant by its database, and names the gap when there is no class", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  rz <- env$.m11_resistance(file.path(lib.dir, "ctx", "hs_10_4_gut"), "all")
  expect_true(nrow(rz$carrier) > 100)
  expect_true(all(rz$carrier %in% c(0, 1)))
  expect_equal(sort(unique(unname(rz$db))), c("MUSTARD", "ResFinder", "ResFinderFG"))
  expect_true(all(nzchar(rz$class)))                                   # never a blank class cell
  expect_true(any(rz$class %in% env$.m11_class_gaps))                  # the gaps are named
  expect_equal(length(rz$class), ncol(rz$carrier))
  # a determinant of one database is not merged into another that spells it the same way
  expect_equal(length(unique(names(rz$name))), ncol(rz$carrier))
  expect_true(any(duplicated(unname(rz$name))))
})

test_that("core genes can only lose resistance determinants", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  all.rz <- env$.m11_resistance(file.path(lib.dir, "ctx", "hs_10_4_gut"), "all")
  core.rz <- env$.m11_resistance(file.path(lib.dir, "ctx", "hs_10_4_gut"), "core")
  both <- intersect(colnames(all.rz$carrier), colnames(core.rz$carrier))
  g <- intersect(rownames(all.rz$carrier), rownames(core.rz$carrier))
  expect_true(length(both) > 5)
  expect_true(all(core.rz$carrier[g, both] <= all.rz$carrier[g, both]))
})

test_that("the CAZy comparison answers in the same shape", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  owd <- setwd(new.dir()); on.exit(setwd(owd))
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa)
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  env$M11MatchCatalogue("hs_10_4_gut", "Species")
  env$M11SetContext("all", 0.9, 0.1)
  n <- env$M11CompareCazy("Group")
  expect_true(as.integer(n["features"]) > 50)
  expect_true(file.exists("ctx_cazy_tests.csv"))
  expect_true(nrow(env$M11GetCazyTable()) > 50)
})

test_that("the resistance comparison scores determinants of all three databases together", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  owd <- setwd(new.dir()); on.exit(setwd(owd))
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa)
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  env$M11MatchCatalogue("hs_10_4_gut", "Species")
  n <- env$M11SetContext("all", 0.9, 0.1)
  expect_true(as.integer(n["resistance"]) > 0)
  expect_true(file.exists("ctx_resistance_potential.csv"))
  res <- env$.m11_get("res")
  expect_true(all(res$resistance >= 0 & res$resistance <= 1))          # every score is a share
  k <- env$M11CompareResistance("Group")
  expect_equal(as.integer(k["features"]), nrow(res$resistance))
  expect_true(file.exists("ctx_resistance_tests.csv"))
  tab <- env$M11GetResistanceTable()
  expect_equal(nrow(tab), nrow(res$resistance))
  expect_true(all(c("determinant", "database", "class") %in% names(tab)))
  expect_true(all(nzchar(tab$class)))
  expect_true(all(tab$database %in% c("MUSTARD", "ResFinder", "ResFinderFG")))
  expect_equal(env$M11PlotResistance("fig_rz", "png", 72, 6), "OK")
  expect_true(file.exists("fig_rz.png"))
})

test_that("the resistance table is refused until the context is set", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  owd <- setwd(new.dir()); on.exit(setwd(owd))
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa)
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  env$M11MatchCatalogue("hs_10_4_gut", "Species")
  expect_error(env$M11CompareResistance("Group"), "context settings")
  env$M11SetContext("all", 0.9, 0.1)
  expect_error(env$M11GetResistanceTable(), "Run this analysis first")
})

test_that("the carriers of a module are its own, and an unscored module is refused", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  owd <- setwd(new.dir()); on.exit(setwd(owd))
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa)
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  env$M11MatchCatalogue("hs_10_4_gut", "Species")
  env$M11SetContext("all", 0.9, 0.1)
  ch <- env$M11GetModuleChoices()
  expect_true(nrow(ch) > 50 && all(grepl("^M", ch$id)))
  n <- env$M11SetCarriers("M00001")                       # glycolysis: everyone has it
  expect_equal(unname(n["module"]), "M00001")
  expect_true(as.integer(n["carriers"]) >= 1)
  expect_true(file.exists("ctx_module_carriers.csv"))
  expect_equal(nrow(env$M11GetCarrierTable()), length(env$.m11_get("msps")))
  expect_error(env$M11SetCarriers("M99999"), "one of the modules")
})

test_that("the coverage audit reports the worst sample and the taxa left out", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  owd <- setwd(new.dir()); on.exit(setwd(owd))
  dir <- new.dir()
  f <- write.table.file(dir, c(gut.taxa, "Nonexistentia fabricata"))
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  env$M11MatchCatalogue("hs_10_4_gut", "Species")
  env$M11SetContext("all", 0.9, 0.1)
  n <- env$M11GetCoverage()
  expect_true(as.numeric(n["mean"]) > 50 && as.numeric(n["mean"]) <= 100)
  expect_equal(as.integer(n["unmatched"]), 1L)
  expect_true(file.exists("ctx_coverage.csv"))
  expect_equal(env$M11GetUnmatchedTable()$taxon, "Nonexistentia fabricata")
  cov <- env$M11GetCoverageTable("Group")
  expect_equal(nrow(cov), 6L)
  expect_true(all(cov$group %in% c("A", "B")))
  expect_equal(env$M11GetCoverageTable("")$group, rep("", 6))
})

test_that("every figure is drawn to the file it was given", {
  skip_if_not(has.lib(), "the ctx reference library is not installed")
  owd <- setwd(new.dir()); on.exit(setwd(owd))
  dir <- new.dir()
  f <- write.table.file(dir, gut.taxa)
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  env$M11MatchCatalogue("hs_10_4_gut", "Species")
  env$M11SetContext("all", 0.9, 0.1)
  env$M11CompareModules("Group")
  env$M11CompareCazy("Group")
  env$M11SetCarriers("M00001")
  expect_equal(env$M11PlotModules("fig_mod", "png", 72, 6), "OK")
  expect_equal(env$M11PlotCazy("fig_cazy", "png", 72, 6), "OK")
  expect_equal(env$M11PlotCarriers("fig_car", "png", 72, 10), "OK")
  expect_equal(env$M11PlotCoverage("fig_cov", "png", 72), "OK")
  expect_true(all(file.exists(c("fig_mod.png", "fig_cazy.png", "fig_car.png", "fig_cov.png"))))
  expect_error(env$M11PlotModules("fig_x", "bmp", 72, 6), "format")
})

test_that("unclassified reads are not given the functions of the catalogue's unclassified genomes", {
  skip_if_not(has.lib())
  d <- new.dir(); f <- write.table.file(d, c(gut.taxa, "UNCLASSIFIED", "unclassified Lachnospiraceae"))
  owd <- setwd(d); on.exit(setwd(owd))
  env$M11ReadAbundance(f$ab, "ab.txt", f$meta, "meta.txt")
  r <- env$M11MatchCatalogue("hs_10_4_gut", "Species")
  expect_equal(unname(r["matched"]), as.character(length(gut.taxa)))
})
