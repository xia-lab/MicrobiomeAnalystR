context("Meteor2 upload bundle")

env <- new.env()
suppressMessages(sys.source(testthat::test_path("../../R/shotgun_proc.R"), envir = env))

write_merged_fixture <- function(full = TRUE) {
  path <- tempfile("meteor_merged_")
  dir.create(path)
  prefix <- "study"
  write.table <- function(x, suffix) {
    utils::write.table(
      x,
      file.path(path, paste0(prefix, "_", suffix, ".tsv")),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
  }
  write.table(data.frame(msp_name = "msp_1", S1 = 1, check.names = FALSE), "msp")
  write.table(data.frame(msp_name = "msp_1", species = "Species one"), "msp_taxonomy")
  write.table(data.frame(sample = "S1", sample_name = "S1"), "report")
  if (full) {
    write.table(data.frame(mod_id = "M1", S1 = 1, check.names = FALSE), "modules")
    write.table(data.frame(id = "M1", type = "GMM", name = "First module"), "modules_definition")
    write.table(data.frame(msp_name = c("msp_1", "msp_1"), mod_id = c("M1", "M2"),
                           S1 = c(1, 0.5), check.names = FALSE), "modules_completeness")
  }
  path
}

test_that("a full bundle adds the complete module definition table without changing merged output", {
  merged <- write_merged_fixture(full = TRUE)
  on.exit(unlink(merged, recursive = TRUE), add = TRUE)
  original <- sort(list.files(merged))
  zip.file <- tempfile(fileext = ".zip")
  on.exit(unlink(zip.file), add = TRUE)

  assign(".export.meteor.module.definitions", function(output.file, meteor.bin = NULL) {
    utils::write.table(
      data.frame(
        id = c("M1", "M2", "M3"),
        type = c("GMM", "GBM", "Pathway Module"),
        name = c("First module", "Second module", "Third module"),
        definition = c("K00001", "K00002", "K00003")
      ),
      output.file,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
    invisible(output.file)
  }, envir = env)

  env$PackMeteorResults(merged, zip.file, prefix = "study")
  members <- utils::unzip(zip.file, list = TRUE)$Name
  expect_true("study_modules_definition_full.tsv" %in% members)
  expect_equal(sort(list.files(merged)), original)

  extracted <- tempfile("meteor_zip_")
  dir.create(extracted)
  on.exit(unlink(extracted, recursive = TRUE), add = TRUE)
  utils::unzip(zip.file, files = "study_modules_definition_full.tsv", exdir = extracted)
  definitions <- utils::read.delim(file.path(extracted, "study_modules_definition_full.tsv"))
  expect_equal(definitions$id, c("M1", "M2", "M3"))
})

test_that("a light bundle is packed without looking for module definitions", {
  merged <- write_merged_fixture(full = FALSE)
  on.exit(unlink(merged, recursive = TRUE), add = TRUE)
  zip.file <- tempfile(fileext = ".zip")
  on.exit(unlink(zip.file), add = TRUE)
  assign(".export.meteor.module.definitions", function(...) stop("should not be called"), envir = env)

  env$PackMeteorResults(merged, zip.file, prefix = "study")
  members <- utils::unzip(zip.file, list = TRUE)$Name
  expect_equal(length(members), 3)
  expect_false(any(grepl("modules_definition_full", members)))
})
