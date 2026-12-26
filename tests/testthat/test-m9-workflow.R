context("Strain Tracking workflow (m9_workflow.R)")

env <- new.env(parent = globalenv())
suppressMessages({
  sys.source(testthat::test_path("../../R", "m9_strain.R"), envir = env)
  sys.source(testthat::test_path("../../R", "m9_workflow.R"), envir = env)
})

# A small strain bundle in the upload format: 4 subjects sampled at V1, V2 and V3 (12 samples), plus one
# donor sample; two species with comparison tables, one with a raw-distance table and a tree.
.m9_test_bundle <- function(dir, roles = FALSE, drop.meta = NULL, extra.sample = FALSE) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  subj <- paste0("S", 1:4); visits <- c("V1", "V2", "V3")
  md <- data.frame(sample_id = as.vector(outer(subj, visits, paste, sep = "_")),
                   subject_id = rep(subj, 3), timepoint = rep(visits, each = 4), stringsAsFactors = FALSE)
  md <- rbind(md, data.frame(sample_id = "D1", subject_id = "D", timepoint = "donor"))
  md$arm <- ifelse(md$subject_id %in% c("S1", "S2"), "A", "B")
  if (roles) {
    md$role <- ifelse(md$sample_id == "D1", "donor", "recipient")
    md$pair_id <- ifelse(md$sample_id == "D1" | md$subject_id %in% c("S1", "S2"), "G1", "")
  }
  ids <- md$sample_id
  pairs <- t(utils::combn(ids, 2))
  same <- function(a, b) sub("_.*", "", a) == sub("_.*", "", b)
  files <- character(); kinds <- character(); msps <- character()
  for (m in c("msp_0001", "msp_0002")) {
    d <- ifelse(same(pairs[, 1], pairs[, 2]), 0.00002, 0.02)
    if (m == "msp_0002") d[pairs[, 1] == "S1_V1" & pairs[, 2] == "S1_V2"] <- 0.01  # a strain change
    d[pairs[, 1] == "D1" | pairs[, 2] == "D1"] <- 0.03
    d[(pairs[, 1] == "S1_V2" & pairs[, 2] == "D1") | (pairs[, 1] == "D1" & pairs[, 2] == "S1_V2")] <- 0
    ov <- rep(90, nrow(pairs)); ov[pairs[, 1] == "S4_V1"] <- 20     # not assessed
    x <- data.frame(sample1 = pairs[, 1], sample2 = pairs[, 2], total_length = 1e5,
                    overlap_noN_info_count = 95000, overlap_noIUPAC_info_count = ov * 1000,
                    overlap_noN_info_pc = 95, overlap_noIUPAC_info_pc = ov, distance = d,
                    distance_category = "x")
    f <- paste0(m, "_comparison.tsv")
    utils::write.table(x, file.path(dir, f), sep = "\t", quote = FALSE, row.names = FALSE)
    files <- c(files, f); kinds <- c(kinds, "comparison"); msps <- c(msps, m)
  }
  mat <- matrix(0.02, length(ids), length(ids), dimnames = list(ids, ids))
  for (i in ids) for (j in ids) if (same(i, j)) mat[i, j] <- 0.00002
  mat[grepl("_V3$", ids), !grepl("_V3$", ids)] <- 0.05; mat[!grepl("_V3$", ids), grepl("_V3$", ids)] <- 0.05
  diag(mat) <- 0
  utils::write.table(data.frame(sample = ids, mat, check.names = FALSE), file.path(dir, "msp_0001_raw_distances.tsv"),
                     sep = "\t", quote = FALSE, row.names = FALSE, col.names = c("", ids))
  writeLines(paste0("(", paste0(ids, ":0.01", collapse = ","), ");"), file.path(dir, "msp_0001.tree"))
  det <- data.frame(sample_id = rep(ids, 2), msp_name = rep(c("msp_0001", "msp_0002"), each = length(ids)),
                    profile_status = "profiled")
  utils::write.table(det, file.path(dir, "sample_detection.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
  files <- c(files, "msp_0001_raw_distances.tsv", "msp_0001.tree", "sample_detection.txt")
  kinds <- c(kinds, "distance", "tree", "detection"); msps <- c(msps, "msp_0001", "msp_0001", "sample_detection")
  man <- data.frame(file = files, msp_name = msps, kind = kinds, bytes = file.info(file.path(dir, files))$size)
  utils::write.csv(man, file.path(dir, "manifest.csv"), row.names = FALSE, quote = FALSE)
  if (extra.sample) md <- md[md$sample_id != "S3_V3", ]
  if (!is.null(drop.meta)) md[[drop.meta]] <- NULL
  utils::write.table(md, file.path(dir, "metadata"), sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(data.frame(msp_name = c("msp_0001", "msp_0002"), species = c("Escherichia coli", "")),
                     file.path(dir, "taxonomy"), sep = "\t", quote = FALSE, row.names = FALSE)
  invisible(dir)
}

.m9_in_tmp <- function(code) {
  d <- tempfile("m9wf_"); dir.create(d)
  old <- setwd(d)
  on.exit({ setwd(old); if (exists(".m9.set", envir = .GlobalEnv)) rm(".m9.set", envir = .GlobalEnv) }, add = TRUE)
  force(code)
}

test_that("upload, integrity check and settings classify the comparisons", {
  .m9_in_tmp({
    .m9_test_bundle("module9")
    expect_equal(env$M9ReadUpload("module9", "metadata.txt", "taxonomy.txt"), "OK")
    i <- env$M9GetIntegrity()
    expect_equal(unname(i[c("samples", "subjects", "visits", "species", "named", "distance", "tree", "detection")]),
                 c("13", "5", "4", "2", "1", "1", "1", "yes"))
    v <- env$M9GetVisitTable()
    expect_equal(v$visit, c("V1", "V2", "V3", "donor")); expect_equal(v$samples, c("4", "4", "4", "1"))
    expect_equal(env$M9GetSpeciesTable()$tree, c("yes", "no"))
    expect_true(any(grepl("no name in the MSP taxonomy", env$M9GetIntegrityNotes())))
    expect_equal(env$M9GetPreview("metadata")[1], "sample_id\tsubject_id\ttimepoint\tarm")
    expect_equal(unname(env$M9GetDefaultVisits()), c("V1", "V2", "V1"))
    expect_equal(env$M9HasRoles(), "no")
    expect_error(env$M9ComputeSharing(), "strain settings first")
    r <- env$M9SetStrainSettings(1e-4, 50, c("donor", "V1", "V2", "V3"), "V1", "V2", "V1")
    expect_equal(unname(r[c("comparisons", "within", "between")]), c(156, 4, 6))
    expect_equal(unname(r["assessed"] + r["not_assessed"]), 156)
    expect_true(file.exists("strain_pair_classifications.csv"))
    expect_equal(env$M9GetStrainSettings()[["order"]], "donor > V1 > V2 > V3")
  })
})

test_that("settings refuse inconsistent visits and cutoffs", {
  .m9_in_tmp({
    .m9_test_bundle("module9")
    env$M9ReadUpload("module9", "metadata.txt", "taxonomy.txt")
    o <- c("V1", "V2", "V3", "donor")
    expect_error(env$M9SetStrainSettings(1e-4, 50, c("V1", "V2"), "V1", "V2", "V1"), "each visit")
    expect_error(env$M9SetStrainSettings(1e-4, 50, o, "V2", "V1", "V1"), "come before")
    expect_error(env$M9SetStrainSettings(1e-4, 50, o, "V1", "V1", "V1"), "two different visits")
    expect_error(env$M9SetStrainSettings(1e-4, 50, o, "V1", "V9", "V1"), "Unknown visit")
    expect_error(env$M9SetStrainSettings(1e-4, 50, o, "V1", "donor", "V1"), "No subject has samples")
    expect_error(env$M9SetStrainSettings(1e-4, 50, o, "V1", "V2", "donor"), "fewer than two samples")
    expect_error(env$M9SetStrainSettings(-1, 50, o, "V1", "V2", "V1"), "distance cutoff")
    expect_error(env$M9SetStrainSettings(1e-4, 101, o, "V1", "V2", "V1"), "minimum overlap")
  })
})

test_that("missing columns and unknown samples are reported by name", {
  .m9_in_tmp({
    .m9_test_bundle("module9", drop.meta = "subject_id")
    expect_error(env$M9ReadUpload("module9", "metadata.txt", "taxonomy.txt"), "missing: subject_id")
  })
  .m9_in_tmp({
    .m9_test_bundle("module9", extra.sample = TRUE)
    expect_error(env$M9ReadUpload("module9", "metadata.txt", "taxonomy.txt"), "not in the sample metadata: S3_V3")
  })
  expect_error(env$M9GetIntegrity(), "Upload the strain tables first")
})

test_that("sharing, persistence, structure and per-species views run and write their results", {
  .m9_in_tmp({
    .m9_test_bundle("module9")
    env$M9ReadUpload("module9", "metadata.txt", "taxonomy.txt")
    env$M9SetStrainSettings(1e-4, 50, c("V1", "V2", "V3", "donor"), "V1", "V2", "V1")
    s <- env$M9ComputeSharing()
    expect_equal(unname(s["species"]), 2)
    tab <- env$M9GetSharingTable()
    # S4_V1 pairs are not assessed: 3 within-subject pairs per species; msp_0002 has one strain change (S1)
    expect_equal(tab$within[tab$msp_name == "msp_0001"], "3 / 3")
    expect_equal(tab$within[tab$msp_name == "msp_0002"], "2 / 3")
    expect_equal(tab$between[tab$msp_name == "msp_0001"], "0 / 6")
    expect_equal(env$M9PlotSharing("m9_sharing_0"), "OK"); expect_true(file.exists("m9_sharing_0.png"))

    p <- env$M9ComputePersistence()
    expect_equal(unname(p["transitions"]), 2)   # V1 to V2, V2 to V3 (no subject at V3 and donor)
    pt <- env$M9GetPersistenceTable()
    expect_equal(pt$kept[pt$msp_name == "msp_0002" & pt$transition == "V1 to V2"], "2 / 3")
    expect_equal(env$M9PlotPersistence("m9_persist_0"), "OK")

    expect_error(env$M9ComputeTransmission(), "pair_id and role")
    st <- env$M9ComputeStructure(99)
    expect_equal(unname(st["species"]), 1)
    expect_equal(env$M9GetStructureTable()$design, "paired")

    ch <- env$M9GetSpeciesChoices("comparison")
    expect_equal(ch$label[ch$msp_name == "msp_0001"], "Escherichia coli (msp_0001)")
    expect_equal(env$M9GetSpeciesChoices("tree")$msp_name, "msp_0001")
    expect_equal(env$M9PlotNetwork("msp_0001", "subject_id", "m9_net_0"), "OK")
    expect_equal(nrow(env$M9GetNetworkEdges("msp_0001")[env$M9GetNetworkEdges("msp_0001")$status == "Same strain", ]), 11)  # 10 within subjects + S1_V2 with the donor
    expect_equal(env$M9PlotTree("msp_0001", "arm", "m9_tree_0", "pdf"), "OK"); expect_true(file.exists("m9_tree_0.pdf"))
    expect_equal(env$M9PlotStrainPCoA("msp_0001", "timepoint", "m9_pcoa_0"), "OK")
    expect_error(env$M9PlotTree("msp_0002", "arm", "x"), "Choose a species")
    expect_error(env$M9PlotNetwork("msp_0001", "nope", "x"), "colour by")
    for (f in c("strain_sharing_summary.csv", "strain_persistence.csv", "strain_permanova.csv")) expect_true(file.exists(f))
    expect_equal(unname(env$M9GetAvailability()[c("persistence", "tree")]), c("", ""))
  })
})

test_that("donor and recipient pairs come from pair_id and role", {
  .m9_in_tmp({
    .m9_test_bundle("module9", roles = TRUE)
    env$M9ReadUpload("module9", "metadata.txt", "taxonomy.txt")
    expect_equal(env$M9HasRoles(), "yes")
    env$M9SetStrainSettings(1e-4, 50, c("donor", "V1", "V2", "V3"), "V1", "V2", "V1")
    r <- env$M9ComputeTransmission()
    expect_equal(unname(r["pairs"]), 2)          # donor D1 with S1 and S2 after transplantation (V2)
    expect_equal(unname(r["baseline_pairs"]), 2) # and before it (V1), counted apart
    t <- env$M9GetTransmissionTable()
    expect_equal(t$recipient[t$status == "Same strain"], c("S1_V2", "S1_V2"))
    expect_equal(env$M9PlotTransmission("m9_trans_0"), "OK")
  })
})
