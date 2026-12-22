context("Microbial Systems Network module (m12_workflow.R)")

env <- new.env(parent = globalenv())
suppressMessages({
  sys.source(testthat::test_path("../../R", "m12_gem.R"), envir = env)
  sys.source(testthat::test_path("../../R", "m12_workflow.R"), envir = env)
})
env$fast.write <- function(x, file, row.names = TRUE) utils::write.csv(x, file, row.names = row.names)
syn.file <- normalizePath(testthat::test_path("../../../../libs"), mustWork = FALSE)
env$.get.mb.lib.path <- function(f) file.path(syn.file, f)

test_that("names are read at the chosen rank", {
  mp <- c("k__Bacteria|g__Bacteroides", "k__Bacteria|g__Bacteroides|s__Bacteroides_ovatus", "k__Bacteria|g__Bacteroides|s__Bacteroides_ovatus|t__SGB1")
  expect_equal(env$.m12_names_at(mp, "Species"), c(NA, "Bacteroides_ovatus", NA))
  expect_equal(env$.m12_names_at(mp, "Genus"), c("Bacteroides", NA, NA))
  expect_equal(env$.m12_names_at("k__Bacteria;g__Roseburia;s__hominis", "Species"), "Roseburia hominis")
  expect_equal(env$.m12_names_at(c("Roseburia hominis", "s__Roseburia_hominis", "Roseburia"), "Genus"), rep("Roseburia", 3))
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
