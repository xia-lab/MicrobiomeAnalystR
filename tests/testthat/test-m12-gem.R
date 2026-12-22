context("Module 12: GEM name matching and pair lookups (m12_gem.R)")

env <- new.env(parent = globalenv())
suppressMessages(sys.source(testthat::test_path("../../R", "m12_gem.R"), envir = env))

test_that("taxon names are compared in one form", {
  expect_equal(env$.m12_norm(c("s__Bacteroides_vulgatus", "[Clostridium] scindens", " Faecalibacterium  prausnitzii ")),
               c("bacteroides vulgatus", "clostridium scindens", "faecalibacterium prausnitzii"))
  expect_equal(env$.m12_plural("Genus"), "genera")
  expect_error(env$.m12_level_code("Family"), "Species or Genus")
})

test_that("only MicrobiomeNet taxon IDs reach a query", {
  expect_equal(env$.m12_sql_in(c("s1", "s22", "s1")), "'s1','s22'")
  expect_error(env$.m12_sql_in("s1'); DROP TABLE x; --"), "Invalid")
})

test_that("the former-name table maps each old binomial to one current GEM species", {
  f <- testthat::test_path("../../../../libs/microbiomenet/gem_species_synonyms.txt")
  skip_if_not(file.exists(f))
  syn <- utils::read.delim(f, quote = "", stringsAsFactors = FALSE)
  expect_false(anyDuplicated(syn$Synonym) > 0)
  expect_equal(syn$GEM_Name[syn$Synonym == "Bacteroides vulgatus"], "Phocaeicola vulgatus")
})

test_that("pair values match MicrobiomeNet's precomputed tables", {
  skip_if_not(requireNamespace("duckdb", quietly = TRUE))
  skip_if_not(nzchar(env$.m12_dirs()$db))
  x <- env$.m12_query("indexes_all_giant.duckdb",
    "SELECT competition FROM competition_all_gaint WHERE taxon1 = 'Haemophilus parainfluenzae' AND taxon2 = 'Staphylococcus epidermidis'")
  expect_equal(round(x$competition, 3), 0.664)
})
