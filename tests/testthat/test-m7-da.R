context("Module 7 differential abundance: LinDA, ANCOM-BC2 and MaAsLin2 (.m7_da_*)")

env <- new.env(parent = globalenv())
for (f in c("general_misc.R", "utils_arrow.R", "general_anal.R", "utils_maaslin.R", "m7_function.R")) {
  suppressMessages(sys.source(testthat::test_path("../../R", f), envir = env))
}

# 12 samples, two groups, two covariates; module M00001 is 4-fold higher in "case" (log2 fold change 2)
make_da_input <- function() {
  set.seed(1)
  samples <- paste0("S", 1:12)
  meta <- data.frame(group = rep(c("ctrl", "case"), each = 6), age = round(runif(12, 20, 60)),
                     sex = rep(c("F", "M"), 6), row.names = samples)
  counts <- matrix(rpois(20 * 12, 50), 20, 12, dimnames = list(sprintf("M%05d", 1:20), samples))
  counts[1, meta$group == "case"] <- counts[1, meta$group == "case"] * 4
  list(meta = meta, counts = counts, relative = sweep(counts, 2, colSums(counts), "/") * 100)
}

run_da <- function(x, meta, method) {
  env$.m7_da_run(x, meta, "group", c("ctrl", "case"), method, covariates = c("age", "sex"))
}

test_that("LinDA runs on counts and on relative abundances and finds the planted module", {
  d <- make_da_input()
  for (x in list(d$counts, d$relative)) {
    res <- run_da(x, d$meta, "linda")
    expect_equal(nrow(res), 20)
    expect_equal(res$feature_id[1], "M00001")
    expect_equal(res$estimate[1], 2, tolerance = 0.3)
    expect_lt(res$FDR[1], 0.001)
  }
  expect_equal(attr(run_da(d$counts, d$meta, "linda"), "input"), "counts")
  expect_equal(attr(run_da(d$relative, d$meta, "linda"), "input"), "relative abundance")
})

test_that("ANCOM-BC2 refuses abundances that are not whole numbers instead of rounding them", {
  d <- make_da_input()
  expect_error(run_da(d$relative, d$meta, "ancombc2"), "not whole numbers")
})

test_that("ANCOM-BC2 fits counts", {
  testthat::skip_if_not(nzchar(system.file(package = "ANCOMBC")), "ANCOMBC is not installed")
  d <- make_da_input()
  res <- run_da(d$counts, d$meta, "ancombc2")
  expect_equal(res$feature_id[1], "M00001")
  expect_equal(res$estimate[1], 2, tolerance = 0.3)
})

test_that("MaAsLin2 fits the group contrast and leaves the session as it found it", {
  testthat::skip_if_not(nzchar(system.file(package = "Maaslin2")), "Maaslin2 is not installed")
  d <- make_da_input()
  wd <- getwd()
  had.para <- exists("maaslin.para", envir = .GlobalEnv, inherits = FALSE)
  res <- run_da(d$counts, d$meta, "maaslin2")
  expect_equal(res$feature_id[1], "M00001")
  expect_lt(res$FDR[1], 0.001)
  expect_true(all(res$group_b == "case"))
  expect_identical(getwd(), wd)
  expect_identical(exists("maaslin.para", envir = .GlobalEnv, inherits = FALSE), had.para)
})

test_that("the model checks stop with a message", {
  d <- make_da_input()
  expect_error(env$.m7_da_run(d$counts, d$meta, "group", c("ctrl", "case"), "linda"), "at least one covariate")
  expect_error(env$.m7_da_run(d$counts, d$meta, "group", c("ctrl", "x"), "linda", covariates = "age"), "two valid levels")
  expect_error(env$.m7_da_run(d$counts, d$meta, "group", c("ctrl", "case"), "deseq2", covariates = "age"), "Unsupported")
})
