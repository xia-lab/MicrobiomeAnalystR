context("Module 7 R backend: processing, statistics, exports and figures")

env <- new.env()
suppressMessages(sys.source(testthat::test_path("../../R/m7_function.R"), envir = env))

make_replicated_ctx <- function() {
  samples <- c(paste0("A", 1:4), paste0("B", 1:4))
  species <- rbind(
    msp_1 = c(10, 11, 9, 10, 30, 31, 29, 32),
    msp_2 = c(5, 6, 5, 6, 6, 5, 6, 5),
    msp_3 = c(20, 19, 21, 20, 18, 19, 17, 18),
    msp_4 = c(0, 0, 0, 0, 0, 0, 0, 1)
  )
  colnames(species) <- samples
  modules <- rbind(
    M1 = species["msp_1", ] + species["msp_2", ],
    M2 = species["msp_3", ] + species["msp_4", ],
    M3 = rep(0, length(samples))
  )
  colnames(modules) <- samples

  pairs <- data.frame(
    msp_name = c("msp_1", "msp_2", "msp_3", "msp_4", "msp_1"),
    mod_id = c("M1", "M1", "M2", "M2", "M3"),
    completeness = c(1, 1, 1, 1, 0.6),
    stringsAsFactors = FALSE
  )
  completeness <- do.call(rbind, lapply(samples, function(sample) {
    data.frame(
      msp_name = pairs$msp_name,
      mod_id = pairs$mod_id,
      sample = sample,
      completeness = pairs$completeness,
      stringsAsFactors = FALSE
    )
  }))
  rownames(completeness) <- NULL

  taxonomy <- data.frame(
    msp_name = rownames(species),
    superkingdom = "Bacteria",
    genus = c("Genus_A", "Genus_B", "Genus_C", "Genus_D"),
    species = c("Species one", "Species two", "Species three", "Species four"),
    stringsAsFactors = FALSE
  )
  rownames(taxonomy) <- taxonomy$msp_name
  module.info <- data.frame(
    id = c("M1", "M2", "M3"),
    type = c("GMM", "GBM", "Pathway Module"),
    name = c("Group-associated module", "Stable module", "Partial module"),
    definition = c("K00001", "K00002", "K00003"),
    stringsAsFactors = FALSE
  )
  rownames(module.info) <- module.info$id
  metadata <- data.frame(sample = samples, group = rep(c("A", "B"), each = 4), stringsAsFactors = FALSE)
  rownames(metadata) <- metadata$sample
  report <- data.frame(
    sample = samples,
    sample_name = samples,
    overall_alignment_rate = seq(85, 92),
    final_mapping_rate = seq(80, 87),
    profiling_meteor_version = "2.0.21",
    profiling_reference_name = "hs_10_4_gut",
    normalization = "coverage",
    module_completeness = 0.9,
    msp_count = colSums(species > 0),
    stringsAsFactors = FALSE
  )

  result <- list(
    species = species,
    taxonomy = taxonomy,
    modules = modules,
    module.info = module.info,
    completeness = completeness,
    functions = NULL,
    function.info = NULL,
    carriers = NULL,
    report = report,
    metadata = metadata,
    source = "meteor2",
    versions = list(meteor = "2.0.21", catalogue = "hs_10_4_gut", normalization = "coverage"),
    prefix = "replicated",
    samples = samples,
    module7.available = TRUE,
    validation = character(0)
  )
  class(result) <- c("ctx_data", "list")
  result
}

test_that("the data-check summary reports the input and per-sample mapping information", {
  ctx <- make_replicated_ctx()
  checked <- env$M7ValidateMeteor2Data(ctx)

  expect_s3_class(checked, "ctx_check")
  expect_true(checked$can.run.module7)
  expect_equal(nrow(checked$sample.summary), 8)
  expect_true(all(c("overall_alignment_rate", "final_mapping_rate") %in% colnames(checked$sample.summary)))
  expect_equal(checked$summary$value[checked$summary$item == "Candidate modules"], "3")
})

test_that("species filtering removes displayed carriers without changing full module totals", {
  ctx <- make_replicated_ctx()
  processed <- env$M7ProcessMeteor2Data(
    ctx,
    completeness = 0.9,
    species.prevalence = 0.25,
    module.prevalence = 0.25,
    normalization = "relative"
  )

  expect_s3_class(processed, "ctx_processed")
  expect_false("msp_4" %in% rownames(processed$species))
  expect_false("M3" %in% rownames(processed$module.abundance))
  expect_equal(unname(colSums(processed$module.abundance)), rep(100, 8), tolerance = 1e-12)

  summed <- stats::aggregate(contribution ~ mod_id + sample,
                             processed$contribution$contributions, sum)
  rebuilt <- matrix(0, nrow = nrow(processed$module.abundance),
                    ncol = ncol(processed$module.abundance),
                    dimnames = dimnames(processed$module.abundance))
  rebuilt[cbind(match(summed$mod_id, rownames(rebuilt)), match(summed$sample, colnames(rebuilt)))] <- summed$contribution
  # Module totals use the full input, independently of the species filter.
  # The rare carrier msp_4 contributes one unit to M2 in B4 only.
  full <- env$M7ProcessMeteor2Data(ctx, completeness = 0.9, normalization = "relative")
  expect_equal(processed$module.abundance, full$module.abundance, tolerance = 1e-12)
  expect_false("msp_4" %in% processed$contribution$contributions$msp_name)
  expected.removed <- processed$module.abundance * 0
  expected.removed["M2", "B4"] <- 100 / sum(ctx$species[, "B4"])
  expect_equal(processed$module.abundance - rebuilt, expected.removed, tolerance = 1e-12)
})

test_that("lowering completeness makes a partial module available", {
  ctx <- make_replicated_ctx()
  processed <- env$M7ProcessMeteor2Data(ctx, completeness = 0.5, module.prevalence = 0.5)

  expect_true("M3" %in% rownames(processed$module.abundance))
  expect_equal(processed$module.abundance["M3", ], ctx$species["msp_1", ])
})

test_that("replicated groups produce effect, p-value and FDR results", {
  ctx <- make_replicated_ctx()
  processed <- env$M7ProcessMeteor2Data(ctx, module.prevalence = 0.25)
  result <- env$M7PerformModuleDA(processed, "group", method = "wilcox")

  expect_s3_class(result, "ctx_da")
  m1 <- result[result$mod_id == "M1", ]
  expect_equal(m1$n_a, 4)
  expect_equal(m1$n_b, 4)
  expect_gt(m1$difference, 15)
  expect_lt(m1$p.value, 0.05)
  expect_true(is.finite(m1$FDR))
})

test_that("group analysis refuses one-sample groups", {
  ctx <- make_replicated_ctx()
  keep <- c("A1", "B1")
  ctx$species <- ctx$species[, keep, drop = FALSE]
  ctx$modules <- ctx$modules[, keep, drop = FALSE]
  ctx$completeness <- ctx$completeness[ctx$completeness$sample %in% keep, , drop = FALSE]
  ctx$metadata <- ctx$metadata[keep, , drop = FALSE]
  ctx$report <- ctx$report[match(keep, ctx$report$sample_name), , drop = FALSE]
  ctx$samples <- keep

  expect_error(env$M7PerformModuleDA(ctx, "group"), "at least 2 samples")
})

test_that("processed contributions support shift and redundancy calculations", {
  ctx <- make_replicated_ctx()
  processed <- env$M7ProcessMeteor2Data(ctx, module.prevalence = 0.25)
  shift <- env$M7ComputeContributionShift(processed, "M1", "group")
  redundancy <- env$M7ComputeRedundancy(processed, modules = "M1")

  expect_gt(shift$shift[shift$msp_name == "msp_1"], 15)
  expect_equal(nrow(redundancy), 8)
  expect_true(all(redundancy$carrier_count == 2))
})

test_that("all Module 7 result tables are exported as CSV", {
  ctx <- make_replicated_ctx()
  processed <- env$M7ProcessMeteor2Data(ctx, module.prevalence = 0.25)
  differential <- env$M7PerformModuleDA(processed, "group")
  shift <- env$M7ComputeContributionShift(processed, "M1", "group")
  out.dir <- tempfile("ctx_export_")
  on.exit(unlink(out.dir, recursive = TRUE), add = TRUE)
  paths <- env$M7ExportResults(processed, out.dir, differential, shift)

  expect_true(all(file.exists(paths)))
  expect_true(all(c("module_abundance", "contributions", "carriers", "functional_redundancy",
                    "completeness", "differential", "contribution_shifts") %in% names(paths)))
})

test_that("the four Module 7 plot functions return ggplot objects", {
  skip_if_not_installed("ggplot2")
  ctx <- make_replicated_ctx()
  processed <- env$M7ProcessMeteor2Data(ctx, module.prevalence = 0.25)
  shift <- env$M7ComputeContributionShift(processed, "M1", "group")

  contribution.plot <- env$M7PlotContribution(processed, "M1", "group")
  shift.plot <- env$M7PlotContributionShift(shift)
  redundancy.plot <- env$M7PlotRedundancy(processed, "M1", "group")
  heatmap.plot <- env$M7PlotCompletenessHeatmap(processed, modules = c("M1", "M2"), top.species = 3)

  expect_s3_class(contribution.plot, "ggplot")
  expect_s3_class(shift.plot, "ggplot")
  expect_s3_class(redundancy.plot, "ggplot")
  expect_s3_class(heatmap.plot, "ggplot")
})
