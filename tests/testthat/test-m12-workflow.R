context("Microbial Systems Network module (m12_workflow.R)")

env <- new.env(parent = globalenv())
suppressMessages({
  sys.source(testthat::test_path("../../R", "m12_gem.R"), envir = env)
  sys.source(testthat::test_path("../../R", "sr_taxa_table.R"), envir = env)
  sys.source(testthat::test_path("../../R", "m12_workflow.R"), envir = env)
})
env$fast.write <- function(x, file, row.names = TRUE) utils::write.csv(x, file, row.names = row.names)
syn.file <- normalizePath(testthat::test_path("../../../../libs"), mustWork = FALSE)
# resolved here, while the working directory is still the package: the tests below run in a temp directory
gem.map.file <- normalizePath(testthat::test_path("../../../../data/gem/gem_map.json"), mustWork = FALSE)
env$.get.mb.lib.path <- function(f) file.path(syn.file, f)

test_that("names are read at the chosen rank", {
  mp <- c("k__Bacteria|g__Bacteroides", "k__Bacteria|g__Bacteroides|s__Bacteroides_ovatus", "k__Bacteria|g__Bacteroides|s__Bacteroides_ovatus|t__SGB1")
  expect_equal(env$.sr_names_at(mp, "Species"), c(NA, "Bacteroides_ovatus", NA))
  expect_equal(env$.sr_names_at(mp, "Genus"), c("Bacteroides", NA, NA))
  expect_equal(env$.sr_names_at("k__Bacteria;g__Roseburia;s__hominis", "Species"), "Roseburia hominis")
  expect_equal(env$.sr_names_at(c("Roseburia hominis", "s__Roseburia_hominis", "Roseburia"), "Genus"), rep("Roseburia", 3))
  expect_equal(env$.m12_default_level(c("Bacteroides", "Roseburia")), "Genus")
  expect_equal(env$.m12_default_level(c("Bacteroides ovatus", "Roseburia")), "Species")
})

test_that("unusable tables are refused with the reason", {
  owd <- setwd(tempdir()); on.exit(setwd(owd))
  writeLines(c("#NAME\tA\tB", "Roseburia\t1\tx"), "bad.txt")
  expect_error(env$M12ReadAbundance("bad.txt", "bad.txt"), "not a number")
  writeLines(c("#NAME\tA\tB", "Roseburia\t1\t-2", "Blautia\t1\t1"), "bad.txt")
  expect_error(env$M12ReadAbundance("bad.txt", "bad.txt"), "negative")
  writeLines(c("#NAME\tA\tB", "Roseburia\t1\t", "Blautia\t1\t1"), "bad.txt")
  expect_error(env$M12ReadAbundance("bad.txt", "bad.txt"), "empty cells")
  writeLines("Roseburia", "l.txt")
  expect_error(env$M12ReadTaxaList("l.txt"), "at least two")
})

test_that("a list runs through and the metabolites agree with the complementarity index", {
  skip_if_not(requireNamespace("duckdb", quietly = TRUE)); skip_if_not(nzchar(env$.m12_dirs()$db))
  owd <- setwd(tempdir()); on.exit(setwd(owd))
  writeLines(c("Bacteroides thetaiotaomicron", "Escherichia coli", "Faecalibacterium prausnitzii", "Akkermansia muciniphila ATCC BAA-835", "Not a taxon"), "l.txt")
  expect_equal(unname(env$M12ReadTaxaList("l.txt")["taxa"]), "5")
  m <- env$M12MatchGems()
  expect_equal(unname(m[c("level", "matched")]), c("Species", "4"))
  expect_true("Species of the strain" %in% env$M12GetMatchTable()$how)
  n <- env$M12SetInteractions(30, "all")
  expect_equal(unname(n["pairs"]), 6)
  x <- env$.m12_get("exchange"); used <- env$.m12_get("res")$used
  seeds <- env$.m12_query("seeds.duckdb", "SELECT count(DISTINCT seed) n FROM seed_all_gaint WHERE id = 's262'")$n
  got <- sum(x$Donor == "Escherichia coli" & x$Recipient == "Bacteroides thetaiotaomicron") / seeds
  expect_equal(got, env$.m12_get("res")$compl["s262", "s1191"], tolerance = 0.05)
  expect_error(env$M12ComputeScores(""), "abundance table")
  expect_true(all(as.numeric(env$M12GetMetabolites()$makers) >= 1))
})

test_that("a pair is read from its two GEMs, and agrees with the pair indices and the exchange table", {
  skip_if_not(requireNamespace("duckdb", quietly = TRUE)); skip_if_not(nzchar(env$.m12_dirs()$db))
  owd <- setwd(tempdir()); on.exit(setwd(owd))
  writeLines(c("Bacteroides thetaiotaomicron", "Escherichia coli", "Faecalibacterium prausnitzii"), "pl.txt")
  env$M12ReadTaxaList("pl.txt"); env$M12MatchGems(); env$M12SetInteractions(30, "all")
  tx <- env$M12GetTaxa()
  p <- env$M12SetPair(tx[1], tx[2])
  expect_equal(unname(p[c("a", "b")]), c(tx[1], tx[2]))
  expect_true(all(nzchar(p[c("comp.a", "comp.b", "sup.a", "sup.b", "bg.comp", "bg.compl")])))

  # the pair page and the whole-community exchange table must tell the same story
  ex <- env$M12GetPairExchange("both"); whole <- env$.m12_get("exchange")
  one <- function(d, r) sort(unique(whole$Metabolite_ID[whole$Donor == d & whole$Recipient == r]))
  expect_equal(sort(unique(ex$Metabolite_ID[ex$Direction == paste(tx[2], "\u2192", tx[1])])), one(tx[2], tx[1]))
  expect_equal(sort(unique(ex$Metabolite_ID[ex$Direction == paste(tx[1], "\u2192", tx[2])])), one(tx[1], tx[2]))
  expect_equal(as.integer(p["gives.a"]), length(one(tx[2], tx[1])))

  # what both need is in both seed sets, and a metabolite handed over is not already made by the recipient
  sh <- env$M12GetPairShared()
  st <- env$.m12_get()$pair$sets
  expect_true(all(sh$Metabolite_ID %in% st$seed$met[st$seed$id == env$.m12_get()$pair$ga]))
  expect_true(all(sh$Metabolite_ID %in% st$seed$met[st$seed$id == env$.m12_get()$pair$gb]))
  expect_true(all(sh$Made_By %in% c("both", "neither", tx[1], tx[2])))

  # the pair is symmetric: swapping the two swaps every directional number
  q <- env$M12SetPair(tx[2], tx[1])
  expect_equal(unname(q["comp.a"]), unname(p["comp.b"]))
  expect_equal(unname(q["sup.a"]), unname(p["sup.b"]))
  expect_equal(unname(q["gives.a"]), unname(p["gives.b"]))
  expect_equal(unname(q["shared"]), unname(p["shared"]))

  expect_error(env$M12SetPair(tx[1], tx[1]), "two different")
  expect_error(env$M12SetPair("No such taxon", tx[1]), "Unknown taxon")
  expect_true(all(file.exists("m12_pair_metabolites.csv", "m12_pair_shared_nutrients.csv")))
})

test_that("one GEM is read onto the reference map, and the map file agrees with it", {
  skip_if_not(requireNamespace("duckdb", quietly = TRUE)); skip_if_not(nzchar(env$.m12_dirs()$db))
  owd <- setwd(tempdir()); on.exit(setwd(owd))
  writeLines(c("Bacteroides thetaiotaomicron", "Escherichia coli", "Faecalibacterium prausnitzii"), "ml.txt")
  env$M12ReadTaxaList("ml.txt"); env$M12MatchGems(); env$M12SetInteractions(30, "all")
  tx <- env$M12GetTaxa()
  m <- env$M12SetModel(tx[1])
  expect_equal(unname(m["file"]), "gem_model.json")
  expect_gt(as.integer(m["reactions"]), 100)
  expect_gt(as.integer(m["subsystems"]), 10)

  j <- jsonlite::fromJSON("gem_model.json")
  expect_setequal(names(j), c("taxon", "gem", "rxn", "cov"))
  expect_false(any(duplicated(j$rxn)))
  expect_equal(length(j$rxn), as.integer(m["reactions"]))
  expect_true(all(unlist(j$cov) >= 0 & unlist(j$cov) <= 1))

  # the browser draws the reactions this GEM shares with the shipped map, so the two must overlap
  skip_if_not(file.exists(gem.map.file))
  map <- jsonlite::fromJSON(gem.map.file)
  expect_true(sum(map$rxns$i %in% j$rxn) > 300)
  expect_true(all(nzchar(map$groups$name)))
  # every placed reaction names a subsystem of the palette, or the view has nothing to colour it with
  expect_true(all(map$rxns$g >= 0 & map$rxns$g < nrow(map$groups)))

  tab <- env$M12GetModelTable()
  expect_setequal(names(tab), c("subsystem", "coverage"))
  expect_true(all(grepl("%$", tab$coverage)))
  expect_true(file.exists("gem_model_reactions.csv"))

  # a different taxon gives a different model
  n <- env$M12SetModel(tx[2])
  expect_false(identical(unname(n["gem"]), unname(m["gem"])))
  expect_error(env$M12SetModel("No such taxon"), "Unknown taxon")
})
