context("Module 7: Meteor2 bundle and species-resolved module contributions")

env <- new.env()
suppressMessages(sys.source(testthat::test_path("../../R/m7_function.R"), envir = env))

write_ctx_fixture <- function(light = FALSE, full.definitions = FALSE) {
  path <- tempfile("ctx_fixture_")
  dir.create(path)
  prefix <- "small_human_gut"
  write.table <- function(x, suffix) {
    utils::write.table(
      x,
      file.path(path, paste0(prefix, "_", suffix, ".tsv")),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
  }
  write.table(data.frame(
    msp_name = c("msp_1", "msp_2", "msp_3"),
    S1 = c(2, 3, 5),
    S2 = c(1, 4, 2),
    check.names = FALSE
  ), "msp")
  write.table(data.frame(
    msp_name = c("msp_1", "msp_2", "msp_3"),
    superkingdom = "Bacteria",
    species = c("Species one", "Species two", "Species three")
  ), "msp_taxonomy")
  write.table(data.frame(
    sample = c("S1", "S2"),
    sample_name = c("S1", "S2"),
    profiling_meteor_version = "2.0.21",
    profiling_reference_name = "hs_10_4_gut",
    normalization = "coverage",
    module_completeness = 0.9,
    check.names = FALSE
  ), "report")

  if (!light) {
    write.table(data.frame(
      mod_id = c("M1", "M2"),
      S1 = c(5, 0),
      S2 = c(4, 2),
      check.names = FALSE
    ), "modules")
    write.table(data.frame(
      id = c("M1", "M2"),
      type = c("Pathway Module", "GMM"),
      name = c("First module", "Second module")
    ), "modules_definition")
    if (full.definitions) {
      write.table(data.frame(
        id = c("M1", "M2", "M3"),
        type = c("Pathway Module", "GMM", "GBM"),
        name = c("First module", "Second module", "Third module"),
        definition = c("K00001", "K00002", "K00003")
      ), "modules_definition_full")
    }
    write.table(data.frame(
      msp_name = c("msp_1", "msp_2", "msp_3", "msp_1"),
      mod_id = c("M1", "M1", "M2", "M3"),
      S1 = c(1, 0.9, 0.5, 0.8),
      S2 = c(0.8, 1, 1, NA),
      check.names = FALSE
    ), "modules_completeness")
    write.table(data.frame(
      annotation = c("K00001", "K00002"),
      S1 = c(2, 1),
      S2 = c(3, 4),
      check.names = FALSE
    ), "kegg_as_msp_sum")
  }
  path
}

test_that("a Meteor2 folder is read with an automatically detected prefix", {
  path <- write_ctx_fixture()
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  metadata <- data.frame(sample = c("S2", "S1"), group = c("B", "A"))
  ctx <- env$M7ReadMeteor2Bundle(path, metadata)

  expect_s3_class(ctx, "ctx_data")
  expect_equal(ctx$prefix, "small_human_gut")
  expect_true(ctx$module7.available)
  expect_equal(colnames(ctx$species), c("S1", "S2"))
  expect_equal(rownames(ctx$metadata), c("S1", "S2"))
  expect_equal(ctx$versions$meteor, "2.0.21")
  expect_true("kegg_as_msp_sum" %in% names(ctx$functions))
  expect_true("M3" %in% rownames(ctx$modules))
  expect_true(is.na(ctx$module.info["M3", "name"]))
  expect_match(ctx$validation, "partial-completeness modules")
})

test_that("species contributions reproduce the Meteor2 module table", {
  path <- write_ctx_fixture()
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  ctx <- env$M7ReadMeteor2Bundle(path)
  result <- env$M7ComputeContribution(ctx, 0.9)

  expect_equal(result$module.abundance, ctx$modules, tolerance = 1e-12)
  expect_equal(result$meteor.max.abs.difference, 0)
  expect_equal(result$module.abundance["M1", ], c(S1 = 5, S2 = 4))
  expect_equal(result$module.abundance["M2", ], c(S1 = 0, S2 = 2))
})

test_that("complete definitions name partial modules omitted from Meteor2's filtered output", {
  path <- write_ctx_fixture(full.definitions = TRUE)
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  ctx <- env$M7ReadMeteor2Bundle(path)

  expect_equal(ctx$module.info["M3", "name"], "Third module")
  expect_equal(ctx$module.info["M3", "type"], "GBM")
  expect_equal(ctx$module.info["M3", "definition"], "K00003")
  expect_false(any(grepl("absent from the supplied module definitions", ctx$validation)))
})

test_that("the completeness threshold recalculates module abundance", {
  path <- write_ctx_fixture()
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  ctx <- env$M7ReadMeteor2Bundle(path)
  result <- env$M7ComputeContribution(ctx, 0.8)

  expect_equal(result$module.abundance["M1", ], c(S1 = 5, S2 = 5))
  expect_equal(result$module.abundance["M2", ], c(S1 = 0, S2 = 2))
  expect_equal(result$module.abundance["M3", ], c(S1 = 2, S2 = 0))
  expect_true(is.na(result$meteor.max.abs.difference))
})

test_that("contribution shift and redundancy use zero contributions correctly", {
  path <- write_ctx_fixture()
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  metadata <- data.frame(sample = c("S1", "S2"), group = c("A", "B"))
  ctx <- env$M7ReadMeteor2Bundle(path, metadata)

  shift <- env$M7ComputeContributionShift(ctx, "M1", "group")
  expect_equal(shift$shift[shift$msp_name == "msp_1"], -2)
  expect_equal(shift$shift[shift$msp_name == "msp_2"], 1)

  redundancy <- env$M7ComputeRedundancy(ctx)
  m1.s1 <- redundancy[redundancy$mod_id == "M1" & redundancy$sample == "S1", ]
  m2.s1 <- redundancy[redundancy$mod_id == "M2" & redundancy$sample == "S1", ]
  expect_equal(m1.s1$carrier_count, 2)
  expect_equal(m1.s1$shannon, -sum(c(2 / 5, 3 / 5) * log(c(2 / 5, 3 / 5))))
  expect_equal(m2.s1$carrier_count, 0)
  expect_equal(m2.s1$shannon, 0)
})

test_that("a light Meteor2 catalogue is identified and cannot run Module 7", {
  path <- write_ctx_fixture(light = TRUE)
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  ctx <- env$M7ReadMeteor2Bundle(path)

  expect_false(ctx$module7.available)
  expect_null(ctx$modules)
  expect_error(env$M7ComputeContribution(ctx), "full Meteor2 catalogue")
})
