context("Strain Tracking workflow (m9_workflow.R)")

env <- new.env(parent = globalenv())
suppressMessages({
  sys.source(testthat::test_path("../../R", "m9_strain.R"), envir = env)
  sys.source(testthat::test_path("../../R", "m9_workflow.R"), envir = env)
})

# A small strain bundle in the upload format: 4 subjects sampled at V1, V2 and V3 (12 samples), plus one
# donor sample; two species with comparison tables, one with a raw-distance table and a tree.
.m9_test_bundle <- function(dir, roles = FALSE, drop.meta = NULL, extra.sample = FALSE, turnover = FALSE) {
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
  if (turnover) {
    # msp_0003 is profiled only from V2 on, so every subject acquires it between V1 and V2
    late <- ids[!grepl("_V1$", ids)]
    lp <- t(utils::combn(late, 2))
    x <- data.frame(sample1 = lp[, 1], sample2 = lp[, 2], total_length = 1e5,
                    overlap_noN_info_count = 95000, overlap_noIUPAC_info_count = 90000,
                    overlap_noN_info_pc = 95, overlap_noIUPAC_info_pc = 90,
                    distance = ifelse(same(lp[, 1], lp[, 2]), 0.00002, 0.02), distance_category = "x")
    utils::write.table(x, file.path(dir, "msp_0003_comparison.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    files <- c(files, "msp_0003_comparison.tsv"); kinds <- c(kinds, "comparison"); msps <- c(msps, "msp_0003")
    det <- rbind(det, data.frame(sample_id = late, msp_name = "msp_0003", profile_status = "profiled"))
    # msp_0004 is profiled in two V2 samples only: Meteor2 writes no comparison table for it, and the detection
    # table is the only place it appears
    det <- rbind(det, data.frame(sample_id = c("S1_V2", "S2_V2"), msp_name = "msp_0004", profile_status = "profiled"))
  }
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

test_that("the tables and figures cope with no assessed pair", {
  .m9_in_tmp({
    .m9_test_bundle("module9", roles = TRUE)
    env$M9ReadUpload("module9", "metadata.txt", "taxonomy.txt")
    env$M9SetStrainSettings(1e-4, 100, c("V1", "V2", "V3", "donor"), "V1", "V2", "V1")
    env$M9ComputeSharing()
    env$M9PlotSharing("m9_none"); expect_true(file.exists("m9_none.png"))
    expect_equal(env$M9WriteSharingView(30)[["species"]], "0")
    expect_equal(nrow(env$M9GetSharingTable()), 0L)
    env$M9ComputePersistence(); expect_equal(nrow(env$M9GetPersistenceTable()), 0L)
    expect_equal(env$M9PlotPersistence("m9_none_p"), "OK")
    env$M9ComputeTransmission(); expect_equal(env$M9PlotTransmission("m9_none_t"), "OK")
  })
})

test_that("complete linkage keeps a strain group within the cutoff", {
  # a and b are the same strain, b and c are too, but a and c are not: single linkage would join all three
  pairs <- data.frame(sample1 = c("a", "b", "a"), sample2 = c("b", "c", "c"),
                      distance = c(0, 0, 0.02), status = c("same_strain", "same_strain", "different_strain"),
                      stringsAsFactors = FALSE)
  g <- env$.m9_wf_strain_groups(c("a", "b", "c"), pairs, 1e-4)
  expect_false(g[["a"]] == g[["c"]])
  expect_equal(length(unique(g)), 2L)
  # a comparison that was not assessed never joins two samples, whatever distance the row carries
  pairs$status[1] <- "not_assessed"
  g2 <- env$.m9_wf_strain_groups(c("a", "b", "c"), pairs, 1e-4)
  expect_false(g2[["a"]] == g2[["b"]])
  expect_true(g2[["b"]] == g2[["c"]])
})

test_that("strain turnover keeps detection and comparability apart", {
  .m9_in_tmp({
    .m9_test_bundle("module9", turnover = TRUE)
    env$M9ReadUpload("module9", "metadata.txt", "taxonomy.txt")
    env$M9SetStrainSettings(1e-4, 50, c("V1", "V2", "V3", "donor"), "V1", "V2", "V1")
    r <- env$M9ComputeLossGain("V1", "V2")
    expect_equal(unname(r[c("subjects", "before", "after")]), c("4", "V1", "V2"))
    # msp_0003 is profiled only from V2 on: all four subjects acquire it. msp_0004 has no comparison table at all,
    # and must still be counted for the two subjects that acquire it
    expect_equal(unname(r[c("gained", "lost")]), c("6", "0"))
    g <- env$M9GetLossGainTable("gained")
    expect_equal(sort(g$subject[g$msp_name == "msp_0004"]), c("S1", "S2"))
    # neither of them can be compared with the other, because no comparison row exists
    expect_equal(unique(g$same[g$msp_name == "msp_0004"]), "no comparison")
    expect_equal(unique(g$subjects[g$msp_name == "msp_0004"]), "2")
    # and a species with a newly detected strain in all four is reported as four subjects, not as the comparable ones only
    expect_equal(unique(g$subjects[g$msp_name == "msp_0003"]), "4")
    # S4's comparisons are below the minimum overlap: not assessable for both species, never counted as lost
    expect_equal(unname(r["unassessable"]), "2")
    # msp_0001 keeps its strain in S1-S3, msp_0002 keeps it in S2 and S3 and is replaced in S1
    expect_equal(unname(r[c("retained", "replaced", "retention")]), c("5", "1", "0.833"))
    expect_true(all(g$before == "not detected"))
    expect_equal(nrow(env$M9GetLossGainTable("lost")), 0L)
    expect_equal(env$M9PlotLossGain("m9_lg_0"), "OK"); expect_true(file.exists("m9_lg_0.png"))
    for (f in c("strains_no_longer_detected.csv", "strains_newly_detected.csv",
                "strain_subject_outcomes.csv")) expect_true(file.exists(f))
    x <- utils::read.csv("strain_subject_outcomes.csv", check.names = FALSE)
    expect_equal(sum(x$strain_retained), 5)
  })
})

test_that("strain turnover needs the sample detection table and valid visits", {
  .m9_in_tmp({
    .m9_test_bundle("module9", turnover = TRUE)
    env$M9ReadUpload("module9", "metadata.txt", "taxonomy.txt")
    env$M9SetStrainSettings(1e-4, 50, c("V1", "V2", "V3", "donor"), "V1", "V2", "V1")
    expect_error(env$M9ComputeLossGain("V2", "V1"), "must come before")
    expect_error(env$M9ComputeLossGain("V1", "V1"), "two different visits")
    expect_error(env$M9ComputeLossGain("V1", "V9"), "Unknown visit")
    expect_error(env$M9GetLossGainTable("lost"), "settings first")
    set <- env$.m9_wf_get(); set$bundle$detection <- NULL; env$.m9_wf_put(set)
    expect_error(env$M9ComputeLossGain("V1", "V2"), "sample_detection.txt")
  })
})

test_that("strain turnover statistics adjust for the total reads and test both directions separately", {
  # 8 subjects, 20 species: how many each subject has at both visits, only before and only after is known.
  # Even subjects cannot be compared between visits (overlap 10 %): their strains still count as detected at both
  .m9_in_tmp({
    subj <- paste0("P", 1:8); kept <- c(6, 5, 8, 4, 7, 6, 5, 9); lost <- c(5, 2, 7, 3, 6, 1, 4, 5); gained <- c(1, 4, 2, 6, 3, 5, 2, 1)
    md <- data.frame(sample_id = c(paste0(subj, "_a"), paste0(subj, "_b")), subject_id = rep(subj, 2), timepoint = rep(c("V1", "V2"), each = 8),
                     total_reads = c(90, 40, 80, 35, 70, 30, 60, 75, 50, 55, 45, 60, 40, 65, 42, 44) * 1e5, stringsAsFactors = FALSE)
    md$text <- "x"; md$gap <- md$total_reads; md$gap[c(3, 12)] <- NA; md$same <- rep(c("a", "b"), 8)
    ids <- sprintf("msp_%04d", 1:20)
    one <- function(i) {
      k <<- c(rbind(ifelse(i <= kept + lost, paste0(subj, "_a"), NA), ifelse(i <= kept | (i > kept + lost & i <= kept + lost + gained), paste0(subj, "_b"), NA)))
      p <- t(utils::combn(md$sample_id, 2)); on <- p[, 1] %in% k & p[, 2] %in% k
      data.frame(msp_name = ids[i], sample1 = p[, 1], sample2 = p[, 2], distance = ifelse(sub("_.", "", p[, 1]) == sub("_.", "", p[, 2]), 0, 0.01),
                 overlap_noIUPAC_info_pc = ifelse(on & !grepl("P[2468]", p[, 1]), 90, 10), noIUPAC_info_pc_sample1 = ifelse(p[, 1] %in% k, 90, 10),
                 noIUPAC_info_pc_sample2 = ifelse(p[, 2] %in% k, 90, 10))
    }
    k <- NULL; pairs <- list(); det <- list()
    for (i in 1:20) { pairs[[i]] <- one(i); on <- k[!is.na(k)]; det[[i]] <- data.frame(sample_id = on, msp_name = rep(ids[i], length(on)), profile_status = rep("profiled", length(on))) }
    det <- do.call(rbind, det)
    env$.m9_wf_put(list(bundle = list(pairs = do.call(rbind, pairs), metadata = md, matrices = list(), trees = list(), detection = det),
                        ids = ids, labels = stats::setNames(ids, ids), visits = c("V1", "V2")))
    env$M9SetStrainSettings(1e-4, 50, c("V1", "V2"), "V1", "V2", "V1")
    expect_error(env$M9ComputeLossGainStats("LM", "subject_id", "total_reads"), "strain turnover settings first")
    r <- env$M9ComputeLossGain("V1", "V2")
    expect_equal(as.integer(r[c("lost", "gained")]), c(sum(lost), sum(gained)))
    expect_equal(env$M9GetMetadataColumns(), names(md)); expect_equal(env$M9GetLossGainReadsColumn(), "total_reads")
    expect_error(env$M9ComputeLossGainStats("LM", "subject_id", "text"), "every compared sample needs a number above 0")
    expect_error(env$M9ComputeLossGainStats("LM", "subject_id", "gap"), "P3_a, P4_b")
    expect_error(env$M9ComputeLossGainStats("LM", "subject_id", "NA"), "Select the metadata column with the total reads")
    expect_error(env$M9ComputeLossGainStats("LM", "same", "total_reads"), "cannot be the SubjectID")

    skip_if_not_installed("lmerTest")
    s <- env$M9ComputeLossGainStats("LM", "subject_id", "total_reads")
    expect_equal(s[["subjects"]], "8"); expect_equal(s[["failed"]], "")
    y <- utils::read.csv("strain_turnover_reads_and_strains.csv")
    expect_equal(y$strains_detected_at_V1, kept + lost); expect_equal(y$strains_detected_at_both, kept); expect_equal(y$strains_detected_at_V2, kept + gained)
    x <- utils::read.csv("strain_turnover_statistics.csv")
    # without the reads the linear model is the paired t-test
    a <- stats::t.test(lost); b <- stats::t.test(gained); no <- x[x$adjustment == "without adjustment", ]
    expect_equal(no$estimate, c(mean(lost), mean(gained)), tolerance = 1e-4); expect_equal(no$p_value, c(a$p.value, b$p.value), tolerance = 1e-3)
    d <- data.frame(n = c(kept + lost, kept), v = rep(0:1, each = 8), w = rep(subj, 2), r = log2(md$total_reads))
    m <- summary(suppressMessages(lmerTest::lmer(n ~ v + r + (1 | w), d)))$coefficients["v", ]
    yes <- x[x$adjustment == "adjusted for total reads", ]
    expect_equal(yes$estimate[1], -m[["Estimate"]], tolerance = 1e-4); expect_equal(yes$p_value[1], m[["Pr(>|t|)"]], tolerance = 1e-3)
    tab <- env$M9GetLossGainStatsTable()
    expect_equal(tab$strains, rep(c("No longer detected", "Newly detected"), each = 2)); expect_equal(tab$adjusted, rep(c("Yes", "No"), 2))
    expect_equal(env$M9PlotLossGainAverage("m9_avg_0"), "OK"); expect_true(file.exists("m9_avg_0.png"))
    env$M9ComputeLossGain("V1", "V2")   # new counts: the old test is gone
    expect_null(env$.m9_wf_get()$loss_gain$stats)
  })
})

test_that("the paired model gives no result with too few subjects or without convergence", {
  f <- env$.m9_wf_paired_model
  expect_null(f(1:4, 2:5, rep(1e6, 4), rep(2e6, 4), 1:4))
  skip_if_not_installed("lmerTest")
  r <- f(c(9, 5, 8, 4, 7), c(5, 4, 3, 3, 2), rep(1e6, 5), rep(2e6, 5), 1:5)   # reads and visit cannot be told apart
  expect_equal(r$status, "not_converged"); expect_true(is.na(r$p))
})
