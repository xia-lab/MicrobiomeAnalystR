# Module 9: Strain Tracking
# Inputs and strain distances are produced by Meteor2; these functions validate,
# classify and summarize the existing outputs. They do not run Meteor2.

.m9_strain_check_columns <- function(x, fields, label) {
  if (!is.data.frame(x) || anyDuplicated(names(x)) ||
      !all(fields %in% names(x))) {
    stop(label, " must contain: ", paste(fields, collapse = ", "), ".",
         call. = FALSE)
  }
}

.m9_strain_read <- function(x) {
  utils::read.delim(x, check.names = FALSE, quote = "", comment.char = "",
                    stringsAsFactors = FALSE, na.strings = c("", "NA", "NaN"))
}

.m9_strain_ids <- function(x, label) {
  x <- as.character(x)
  if (anyNA(x) || any(!nzchar(x)) || any(grepl("[\t\r\n]", x))) {
    stop(label, " contains an invalid or missing ID.", call. = FALSE)
  }
  x
}

.m9_strain_num <- function(x, label, lower = 0, upper = Inf) {
  if (is.factor(x)) x <- as.character(x)
  y <- suppressWarnings(as.numeric(x))
  if (any(!is.na(x) & !is.finite(y)) ||
      any(y < lower | y > upper, na.rm = TRUE)) {
    stop("Invalid numeric data in ", label, ".", call. = FALSE)
  }
  y
}

.m9_strain_key <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = "\t")

.m9_strain_metadata <- function(x) {
  if (is.character(x) && length(x) == 1L) x <- .m9_strain_read(x)
  .m9_strain_check_columns(x, c("sample_id", "subject_id", "timepoint"), "Metadata")
  for (nm in c("sample_id", "subject_id", "timepoint")) {
    x[[nm]] <- .m9_strain_ids(x[[nm]], nm)
  }
  if (anyDuplicated(x$sample_id)) stop("Duplicate metadata sample IDs.", call. = FALSE)
  x
}

.m9_strain_named_file <- function(path, kind) {
  switch(kind, comparison = grepl("^msp_[A-Za-z0-9_]+_comparison\\.tsv$", path),
         distance = grepl("^msp_[A-Za-z0-9_]+_raw_distances\\.tsv$", path),
         tree = grepl("^msp_[A-Za-z0-9_]+\\.tree$", path))
}

.m9_strain_manifest <- function(input.dir) {
  manifest <- utils::read.csv(file.path(input.dir, "manifest.csv"),
                              colClasses = "character", check.names = FALSE)
  .m9_strain_check_columns(manifest, c("file", "msp_name", "kind", "bytes"), "Manifest")
  if (!nrow(manifest) || anyNA(manifest[c("file", "msp_name", "kind", "bytes")]) ||
      anyDuplicated(manifest$file) ||
      any(!manifest$kind %in% c("comparison", "distance", "tree", "detection"))) {
    stop("Invalid strain manifest.", call. = FALSE)
  }
  for (kind in unique(manifest$kind)) {
    rows <- manifest[manifest$kind == kind, , drop = FALSE]
    if (kind == "detection") {
      if (nrow(rows) != 1L || rows$file != "sample_detection.txt" || rows$msp_name != "sample_detection")
        stop("Unexpected sample detection filename in the strain manifest.", call. = FALSE)
      next
    }
    suffix <- switch(kind, comparison = "_comparison.tsv",
                     distance = "_raw_distances.tsv", tree = ".tree")
    if (!all(.m9_strain_named_file(rows$file, kind)) ||
        !all(rows$file == paste0(rows$msp_name, suffix))) {
      stop("Unexpected filename in the strain manifest.", call. = FALSE)
    }
  }
  if (!any(manifest$kind == "comparison")) {
    stop("No comparison tables in the strain manifest.", call. = FALSE)
  }
  paths <- file.path(input.dir, manifest$file)
  info <- file.info(paths)
  if (anyNA(info$size) || any(info$isdir) ||
      !all(info$size == .m9_strain_num(manifest$bytes, "manifest file size"))) {
    stop("A listed input is missing or has an unexpected size.", call. = FALSE)
  }
  manifest
}

.m9_strain_profile_detection <- function(path, meta, pairs) {
  tab <- .m9_strain_read(path)
  .m9_strain_check_columns(tab, c("sample_id", "msp_name", "profile_status"), "Sample detection")
  tab$sample_id <- .m9_strain_ids(tab$sample_id, "Detection sample")
  if (!setequal(tab$sample_id, meta$sample_id) ||
      any(!tab$profile_status %in% c("profiled", "no_profile")) ||
      anyDuplicated(tab[c("sample_id", "msp_name")])) {
    stop("Sample detection does not match metadata or contains duplicate or invalid rows.", call. = FALSE)
  }
  profiled <- tab$profile_status == "profiled"
  if (any(profiled != !is.na(tab$msp_name)) ||
      any(!grepl("^msp_[A-Za-z0-9_]+$", tab$msp_name[profiled])) ||
      any(tab$sample_id[!profiled] %in% tab$sample_id[profiled])) {
    stop("Invalid MSP or no-profile marker in sample detection.", call. = FALSE)
  }
  keys <- paste(tab$sample_id[profiled], tab$msp_name[profiled], sep = "\t")
  for (nm in c("sample1", "sample2")) {
    if (!all(paste(pairs[[nm]], pairs$msp_name, sep = "\t") %in% keys))
      stop("Sample detections and comparisons are not from the same run.", call. = FALSE)
  }
  tab
}

#' Read a Module 9 strain bundle
#' @description Read complete Meteor2 comparison tables, optional pre-tree
#' distances, saved trees and optional sample_detection.txt. No comparisons are filtered at this step.
#' @param input Path to a local input folder or one Module 9 ZIP with manifest.csv.
#' @param metadata Data frame or TSV path with sample_id, subject_id and timepoint.
#' @param taxonomy Data frame with msp_name and species, or a matching Feather file.
#' @return A list with pairs, metadata, taxonomy, matrices, trees, detection and manifest.
#' @export
M9ReadStrainTables <- function(input, metadata, taxonomy = NULL) {
  zip.names <- NULL
  if (!dir.exists(input)) {
    listing <- utils::unzip(input, list = TRUE)
    valid <- listing$Name %in% "manifest.csv" |
      .m9_strain_named_file(listing$Name, "comparison") |
      .m9_strain_named_file(listing$Name, "distance") |
      .m9_strain_named_file(listing$Name, "tree") | listing$Name == "sample_detection.txt"
    if (!"manifest.csv" %in% listing$Name || !all(valid) ||
        anyDuplicated(listing$Name) || sum(listing$Length) > 500e6) {
      stop("ZIP must contain a flat strain manifest and native tables/trees (500 MB limit).",
           call. = FALSE)
    }
    temp <- tempfile("strain_bundle_")
    dir.create(temp, mode = "0700")
    on.exit(unlink(temp, recursive = TRUE), add = TRUE)
    utils::unzip(input, exdir = temp)
    links <- Sys.readlink(file.path(temp, listing$Name))
    if (any(!is.na(links) & nzchar(links))) {
      stop("Links are not allowed in a strain ZIP.", call. = FALSE)
    }
    zip.names <- listing$Name
    input <- temp
  }
  manifest <- .m9_strain_manifest(input)
  if (!is.null(zip.names) && !setequal(zip.names, c("manifest.csv", manifest$file))) {
    stop("Archive contents do not match the manifest.", call. = FALSE)
  }
  meta <- .m9_strain_metadata(metadata)
  if (is.character(taxonomy) && length(taxonomy) == 1L) {
    if (grepl("\\.feather$", taxonomy, ignore.case = TRUE)) {
      if (!requireNamespace("arrow", quietly = TRUE)) {
        stop("Reading Feather requires arrow; alternatively pass a taxonomy data frame.",
             call. = FALSE)
      }
      taxonomy <- as.data.frame(arrow::read_feather(taxonomy,
                                                    col_select = c("msp_name", "species")))
    } else {
      taxonomy <- .m9_strain_read(taxonomy)
    }
  }
  if (!is.null(taxonomy)) {
    .m9_strain_check_columns(taxonomy, c("msp_name", "species"), "Taxonomy")
    taxonomy$msp_name <- .m9_strain_ids(taxonomy$msp_name, "Taxonomy MSP")
    if (anyDuplicated(taxonomy$msp_name)) stop("Duplicate taxonomy MSP IDs.", call. = FALSE)
  }
  pick <- function(kind) manifest[manifest$kind == kind, , drop = FALSE]
  comparison <- pick("comparison")
  pairs <- do.call(rbind, lapply(seq_len(nrow(comparison)), function(i) {
    x <- .m9_strain_read(file.path(input, comparison$file[i]))
    fields <- c("sample1", "sample2", "total_length", "overlap_noN_info_count",
                "overlap_noIUPAC_info_count", "overlap_noN_info_pc",
                "overlap_noIUPAC_info_pc", "distance", "distance_category")
    .m9_strain_check_columns(x, fields, comparison$file[i])
    for (nm in c("sample1", "sample2")) x[[nm]] <- .m9_strain_ids(x[[nm]], nm)
    if (!all(c(x$sample1, x$sample2) %in% meta$sample_id) ||
        any(x$sample1 == x$sample2) ||
        anyDuplicated(.m9_strain_key(x$sample1, x$sample2))) {
      stop("Unknown sample, self-pair or duplicate pair in ", comparison$file[i],
           call. = FALSE)
    }
    for (nm in setdiff(fields, c("sample1", "sample2", "distance_category"))) {
      x[[nm]] <- .m9_strain_num(x[[nm]], nm, upper = if (endsWith(nm, "_pc")) 100 else Inf)
    }
    if (any(x$overlap_noIUPAC_info_pc > x$overlap_noN_info_pc + 1e-8, na.rm = TRUE) ||
        any(x$overlap_noIUPAC_info_count > x$overlap_noN_info_count, na.rm = TRUE) ||
        any(x$overlap_noN_info_count > x$total_length, na.rm = TRUE)) {
      stop("Inconsistent overlap in ", comparison$file[i], call. = FALSE)
    }
    x$msp_name <- rep(comparison$msp_name[i], nrow(x))
    x
  }))
  pairs$species <- if (is.null(taxonomy)) rep(NA_character_, nrow(pairs)) else
    as.character(taxonomy$species[match(pairs$msp_name, taxonomy$msp_name)])
  distance <- pick("distance")
  matrices <- stats::setNames(lapply(distance$file, function(nm) {
    x <- utils::read.delim(file.path(input, nm), row.names = 1, check.names = FALSE,
                           quote = "", comment.char = "", na.strings = c("", "NA", "NaN"))
    if (!identical(rownames(x), names(x)) || anyDuplicated(names(x)) ||
        !all(names(x) %in% meta$sample_id)) {
      stop("Invalid raw-distance sample labels in ", nm, call. = FALSE)
    }
    mat <- matrix(.m9_strain_num(unlist(x, use.names = FALSE), nm),
                  nrow(x), ncol(x), dimnames = list(rownames(x), names(x)))
    if (!isSymmetric(mat, tol = 1e-10) || anyNA(diag(mat)) ||
        any(abs(diag(mat)) > 1e-10)) {
      stop("Invalid raw-distance matrix in ", nm, call. = FALSE)
    }
    mat
  }), distance$msp_name)
  tree <- pick("tree")
  trees <- stats::setNames(lapply(tree$file, function(nm) {
    paste(readLines(file.path(input, nm), warn = FALSE), collapse = "\n")
  }), tree$msp_name)
  detection <- pick("detection")
  detections <- if (nrow(detection)) .m9_strain_profile_detection(file.path(input, detection$file), meta, pairs) else NULL
  list(pairs = pairs, metadata = meta, taxonomy = taxonomy,
       matrices = matrices, trees = trees, detection = detections, manifest = manifest)
}

#' Pack one Module 9 ZIP from verified local inputs
#' @param input.dir Folder with the original files and manifest.csv.
#' @param zip.file Destination ZIP; existing files are not overwritten.
#' @return Destination path, invisibly.
#' @export
M9PackStrainTables <- function(input.dir, zip.file) {
  if (!requireNamespace("zip", quietly = TRUE)) stop("Packing requires zip.", call. = FALSE)
  man <- .m9_strain_manifest(input.dir)
  if (file.exists(zip.file)) stop("ZIP already exists.", call. = FALSE)
  zip::zipr(zip.file, files = c("manifest.csv", man$file), root = input.dir)
  invisible(zip.file)
}

#' Classify strain comparisons by numeric distance and strict overlap
#' @param pairs Comparison data frame from M9ReadStrainTables.
#' @param distance.cutoff Largest distance counted as the same strain.
#' @param min.overlap Minimum strict overlap, in percent of the alignment.
#' @return The original pair data with an assessed flag and a status column.
#' @export
M9ClassifyStrainPairs <- function(pairs, distance.cutoff = 0.0001, min.overlap = 50) {
  .m9_strain_check_columns(pairs, c("distance", "overlap_noIUPAC_info_pc"), "Pairs")
  if (!is.numeric(distance.cutoff) || length(distance.cutoff) != 1L ||
      !is.finite(distance.cutoff) || distance.cutoff < 0 ||
      !is.numeric(min.overlap) || length(min.overlap) != 1L ||
      !is.finite(min.overlap) || min.overlap < 0 || min.overlap > 100) {
    stop("Provide one nonnegative distance and one overlap cutoff in [0, 100].",
         call. = FALSE)
  }
  d <- .m9_strain_num(pairs$distance, "distance")
  o <- .m9_strain_num(pairs$overlap_noIUPAC_info_pc, "strict overlap", upper = 100)
  pairs$assessed <- is.finite(d) & is.finite(o) & o >= min.overlap
  pairs$status <- ifelse(!pairs$assessed, "not_assessed",
                         ifelse(d <= distance.cutoff, "same_strain", "different_strain"))
  pairs
}

.m9_strain_select_pairs <- function(metadata, from, to, between.visit) {
  meta <- .m9_strain_metadata(metadata)
  if (length(from) != 1L || length(to) != 1L || length(between.visit) != 1L ||
      anyNA(c(from, to, between.visit)) || from == to ||
      !all(c(from, to, between.visit) %in% meta$timepoint)) {
    stop("Select two different within-subject visits and one existing between-subject visit.",
         call. = FALSE)
  }
  first <- meta[meta$timepoint == from, c("sample_id", "subject_id")]
  last <- meta[meta$timepoint == to, c("sample_id", "subject_id")]
  bt <- meta[meta$timepoint == between.visit, c("sample_id", "subject_id")]
  if (any(vapply(list(first, last, bt), function(x) anyDuplicated(x$subject_id) > 0L,
                 logical(1)))) {
    stop("Choose one sample per subject at each selected visit.", call. = FALSE)
  }
  within <- merge(first, last, by = "subject_id", suffixes = c("1", "2"))
  between <- if (nrow(bt) >= 2L)
    t(utils::combn(bt$sample_id, 2L)) else matrix(character(), ncol = 2L)
  rbind(data.frame(sample1 = within$sample_id1, sample2 = within$sample_id2,
                   group = rep("related", nrow(within))),
        data.frame(sample1 = between[, 1L], sample2 = between[, 2L],
                   group = rep("unrelated", nrow(between))))
}

.m9_strain_join_pairs <- function(pairs, design, msp.ids = NULL) {
  .m9_strain_check_columns(pairs, c("msp_name", "sample1", "sample2", "status"), "Pairs")
  if (is.null(msp.ids)) msp.ids <- unique(as.character(pairs$msp_name))
  source <- paste(pairs$msp_name, .m9_strain_key(pairs$sample1, pairs$sample2), sep = "\t")
  if (anyDuplicated(source)) stop("Duplicate comparison keys.", call. = FALSE)
  x <- design[rep(seq_len(nrow(design)), times = length(msp.ids)), , drop = FALSE]
  x$msp_name <- rep(msp.ids, each = nrow(design))
  take <- match(paste(x$msp_name, .m9_strain_key(x$sample1, x$sample2), sep = "\t"), source)
  x$row_present <- !is.na(take)
  x$status <- pairs$status[take]
  x$status[is.na(x$status)] <- "not_assessed"
  for (nm in intersect(c("distance", "overlap_noIUPAC_info_pc", "overlap_noN_info_pc",
                          "total_length"), names(pairs))) x[[nm]] <- pairs[[nm]][take]
  taxonomy <- if ("species" %in% names(pairs))
    stats::setNames(pairs$species[match(msp.ids, pairs$msp_name)], msp.ids) else NULL
  x$species <- if (is.null(taxonomy)) rep(NA_character_, nrow(x)) else
    unname(taxonomy[x$msp_name])
  rownames(x) <- NULL
  x
}

#' Compare related and unrelated strain-sharing pairs by MSP
#' @param pairs Classified comparisons.
#' @param metadata Sample metadata.
#' @param from First visit of the within-subject contrast.
#' @param to Second visit of the within-subject contrast.
#' @param between.visit Visit used as the separate between-subject comparator.
#' @param pair.design Optional explicit data frame: sample1, sample2, group
#' (related or unrelated). Used instead of visit-based grouping when supplied.
#' @param fisher If TRUE, test only when the supplied design has no reused
#' subjects across assessed comparisons. The caller must justify independence.
#' @param msp.ids Optional vector of MSPs, including tables with no rows.
#' @return A list with per-MSP summary and the exact pair details.
#' @export
M9ComputeStrainSharing <- function(pairs, metadata, from = NULL, to = NULL,
                                 between.visit = NULL, pair.design = NULL,
                                 fisher = FALSE, msp.ids = NULL) {
  meta <- .m9_strain_metadata(metadata)
  design <- if (is.null(pair.design)) .m9_strain_select_pairs(meta, from, to, between.visit) else pair.design
  .m9_strain_check_columns(design, c("sample1", "sample2", "group"), "Pair design")
  design$sample1 <- .m9_strain_ids(design$sample1, "Pair sample1")
  design$sample2 <- .m9_strain_ids(design$sample2, "Pair sample2")
  if (!all(design$group %in% c("related", "unrelated")) ||
      !all(c(design$sample1, design$sample2) %in% meta$sample_id) ||
      anyDuplicated(.m9_strain_key(design$sample1, design$sample2)) ||
      any(design$sample1 == design$sample2)) stop("Invalid pair design.", call. = FALSE)
  if (is.null(msp.ids)) msp.ids <- unique(as.character(pairs$msp_name))
  msp.ids <- unique(.m9_strain_ids(msp.ids, "MSP"))
  details <- .m9_strain_join_pairs(pairs, design, msp.ids)
  subjects <- stats::setNames(meta$subject_id, meta$sample_id)
  result <- lapply(msp.ids, function(m) {
    y <- details[details$msp_name == m, , drop = FALSE]
    count <- function(group, status) sum(y$group == group & y$status == status)
    a <- count("related", "same_strain"); b <- count("related", "different_strain")
    c <- count("unrelated", "same_strain"); d <- count("unrelated", "different_strain")
    eligible <- y[y$status != "not_assessed", , drop = FALSE]
    pair.subjects <- Map(function(i, j) unique(c(subjects[i], subjects[j])),
                         eligible$sample1, eligible$sample2)
    p <- NA_real_
    reason <- if (a + b == 0L || c + d == 0L) "no_assessed_pairs_in_one_or_both_groups" else
      if (anyDuplicated(unlist(pair.subjects, use.names = FALSE))) "subjects_reused_across_pairs" else
      if (!isTRUE(fisher)) "fisher_not_requested" else "tested"
    if (reason == "tested") p <- stats::fisher.test(matrix(c(a, b, c, d), 2L, byrow = TRUE))$p.value
    data.frame(msp_name = m, species = if (nrow(y)) y$species[1L] else NA_character_,
      related_matched = a, related_assessed = a + b,
      related_unassessed = count("related", "not_assessed"),
      unrelated_matched = c, unrelated_assessed = c + d,
      unrelated_unassessed = count("unrelated", "not_assessed"),
      related_fraction = if (a + b) a / (a + b) else NA_real_,
      unrelated_fraction = if (c + d) c / (c + d) else NA_real_,
      p_value = p, test_status = reason)
  })
  if (!length(result)) stop("No MSPs to summarize.", call. = FALSE)
  summary <- do.call(rbind, result)
  summary$fdr <- stats::p.adjust(summary$p_value, method = "BH",
                                 n = sum(!is.na(summary$p_value)))
  list(summary = summary, pairs = details)
}

# Same-strain rate of a set of comparisons: same strain / assessed. NA when nothing was assessed.
.m9_strain_rate <- function(status) {
  n <- sum(status != "not_assessed")
  if (n) sum(status == "same_strain") / n else NA_real_
}

# Paired Wilcoxon signed-rank test (Wilcoxon 1945) of two matched rate vectors.
# Units with a missing rate on either side are dropped; fewer than two complete units are not tested.
.m9_strain_signed_rank <- function(a, b) {
  keep <- is.finite(a) & is.finite(b)
  a <- a[keep]; b <- b[keep]
  if (length(a) < 2L) {
    return(list(status = "too_few_units", n = length(a),
                median_first = if (length(a)) stats::median(a) else NA_real_,
                median_second = if (length(b)) stats::median(b) else NA_real_,
                p_value = NA_real_, keep = keep))
  }
  p <- if (all(a == b)) NA_real_ else
    suppressWarnings(stats::wilcox.test(a, b, paired = TRUE)$p.value)
  list(status = if (is.na(p)) "no_difference_to_rank" else "ok", n = length(a),
       median_first = stats::median(a), median_second = stats::median(b),
       p_value = p, keep = keep)
}

#' Overall related versus unrelated strain sharing, with the subject as the unit
#'
#' Per-species Fisher tests need independent pairs, which a design that reuses subjects does not
#' provide. This test takes one pair of rates per subject instead: the same-strain rate of its
#' related pairs (same strain / assessed, pooled over species) and the mean same-strain rate of the
#' unrelated pairs that involve one of its samples. The two rates are compared with the paired
#' Wilcoxon signed-rank test (Wilcoxon 1945).
#' @param details Pair details from M9ComputeStrainSharing (msp_name, sample1, sample2, group, status).
#' @param metadata Sample metadata.
#' @return List: status, n_subjects, median_related, median_unrelated, p_value and the per-subject rates.
#' @export
M9TestStrainSharingRates <- function(details, metadata) {
  .m9_strain_check_columns(details, c("msp_name", "sample1", "sample2", "group", "status"),
                           "Sharing pair details")
  meta <- .m9_strain_metadata(metadata)
  empty <- data.frame(subject_id = character(), related_pairs = integer(), unrelated_pairs = integer(),
                      related_rate = numeric(), unrelated_rate = numeric(), stringsAsFactors = FALSE)
  out <- function(status, test = NULL, subjects = empty) {
    list(status = status, n_subjects = if (is.null(test)) 0L else test$n,
         median_related = if (is.null(test)) NA_real_ else test$median_first,
         median_unrelated = if (is.null(test)) NA_real_ else test$median_second,
         p_value = if (is.null(test)) NA_real_ else test$p_value,
         method = "Paired Wilcoxon signed-rank test (Wilcoxon 1945); one pair of rates per subject",
         subjects = subjects)
  }
  if (!nrow(details)) return(out("no_assessed_pairs"))
  key <- .m9_strain_key(details$sample1, details$sample2)
  rate <- tapply(details$status, key, .m9_strain_rate)
  info <- details[!duplicated(key), c("sample1", "sample2", "group"), drop = FALSE]
  info$rate <- unname(rate[.m9_strain_key(info$sample1, info$sample2)])
  subject <- stats::setNames(meta$subject_id, meta$sample_id)
  info$subject1 <- unname(subject[info$sample1])
  info$subject2 <- unname(subject[info$sample2])
  info <- info[is.finite(info$rate), , drop = FALSE]
  rel <- info[info$group == "related", , drop = FALSE]
  unrel <- info[info$group == "unrelated", , drop = FALSE]
  if (!nrow(rel)) return(out("no_assessed_related_pairs"))
  ids <- unique(c(rel$subject1, rel$subject2))
  subjects <- do.call(rbind, lapply(ids, function(s) {
    r <- rel$rate[rel$subject1 == s | rel$subject2 == s]
    u <- unrel$rate[unrel$subject1 == s | unrel$subject2 == s]
    data.frame(subject_id = s, related_pairs = length(r), unrelated_pairs = length(u),
               related_rate = if (length(r)) mean(r) else NA_real_,
               unrelated_rate = if (length(u)) mean(u) else NA_real_, stringsAsFactors = FALSE)
  }))
  test <- .m9_strain_signed_rank(subjects$related_rate, subjects$unrelated_rate)
  subjects$tested <- test$keep
  out(test$status, test, subjects)
}

#' Donor-recipient strain sharing against unrelated donors
#'
#' For each recipient sample, the same-strain rate with its own donor (same strain / assessed,
#' pooled over species and over that donor's samples) and the mean of the same rates with the other
#' donors of the study. The two rates are compared with the paired Wilcoxon signed-rank test
#' (Wilcoxon 1945); with few recipients the test has little power.
#' @param pairs Classified comparisons.
#' @param metadata Sample metadata.
#' @param donors Data frame: sample_id, donor_id.
#' @param recipients Data frame: sample_id, subject_id, donor_id (the donor the subject received).
#' @param msp.ids Optional vector of MSPs.
#' @return List: status, n_recipients, median_own, median_other, p_value, per-recipient rates and
#' the donor-recipient rate of every donor.
#' @export
M9CompareDonorStrainSharing <- function(pairs, metadata, donors, recipients, msp.ids = NULL) {
  meta <- .m9_strain_metadata(metadata)
  .m9_strain_check_columns(donors, c("sample_id", "donor_id"), "Donor samples")
  .m9_strain_check_columns(recipients, c("sample_id", "subject_id", "donor_id"), "Recipient samples")
  if (!length(donors$sample_id) || !all(donors$sample_id %in% meta$sample_id) ||
      !all(recipients$sample_id %in% meta$sample_id)) {
    stop("Unknown donor or recipient sample.", call. = FALSE)
  }
  if (anyDuplicated(donors$sample_id) || anyDuplicated(recipients$sample_id) ||
      any(recipients$sample_id %in% donors$sample_id)) {
    stop("Each donor and recipient sample must be listed once.", call. = FALSE)
  }
  empty <- data.frame(subject_id = character(), sample_id = character(), own_donor = character(),
                      own_rate = numeric(), other_donors = integer(), other_rate = numeric(),
                      stringsAsFactors = FALSE)
  out <- function(status, test = NULL, rows = empty, rates = NULL) {
    list(status = status, n_recipients = if (is.null(test)) 0L else test$n,
         median_own = if (is.null(test)) NA_real_ else test$median_first,
         median_other = if (is.null(test)) NA_real_ else test$median_second,
         p_value = if (is.null(test)) NA_real_ else test$p_value,
         method = "Paired Wilcoxon signed-rank test (Wilcoxon 1945); one pair of rates per recipient",
         recipients = rows, rates = rates)
  }
  if (length(unique(donors$donor_id)) < 2L) return(out("needs_two_donor_groups"))
  if (!nrow(recipients)) return(out("no_recipient_samples"))
  design <- expand.grid(donor_sample = donors$sample_id, sample_id = recipients$sample_id,
                        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  design$donor_id <- donors$donor_id[match(design$donor_sample, donors$sample_id)]
  design$subject_id <- recipients$subject_id[match(design$sample_id, recipients$sample_id)]
  design$own_donor <- recipients$donor_id[match(design$sample_id, recipients$sample_id)]
  design$group <- ifelse(design$donor_id == design$own_donor, "related", "unrelated")
  d <- data.frame(sample1 = design$donor_sample, sample2 = design$sample_id,
                  group = design$group, donor_id = design$donor_id,
                  subject_id = design$subject_id, own_donor = design$own_donor,
                  stringsAsFactors = FALSE)
  details <- .m9_strain_join_pairs(pairs, d, msp.ids)
  key <- paste(details$sample2, details$donor_id, sep = "\t")
  rate <- tapply(details$status, key, .m9_strain_rate)
  rates <- details[!duplicated(key), c("sample2", "subject_id", "donor_id", "own_donor", "group"), drop = FALSE]
  names(rates)[1L] <- "sample_id"
  rates$rate <- unname(rate[paste(rates$sample_id, rates$donor_id, sep = "\t")])
  rownames(rates) <- NULL
  rows <- do.call(rbind, lapply(seq_len(nrow(recipients)), function(i) {
    y <- rates[rates$sample_id == recipients$sample_id[i], , drop = FALSE]
    own <- y$rate[y$group == "related" & is.finite(y$rate)]
    other <- y$rate[y$group == "unrelated" & is.finite(y$rate)]
    data.frame(subject_id = recipients$subject_id[i], sample_id = recipients$sample_id[i],
               own_donor = recipients$donor_id[i],
               own_rate = if (length(own)) mean(own) else NA_real_,
               other_donors = length(other),
               other_rate = if (length(other)) mean(other) else NA_real_, stringsAsFactors = FALSE)
  }))
  test <- .m9_strain_signed_rank(rows$own_rate, rows$other_rate)
  rows$tested <- test$keep
  out(test$status, test, rows, rates)
}

#' Report strain persistence across consecutive scheduled visits
#' @param pairs Classified comparisons.
#' @param metadata Sample metadata.
#' @param visit.order Explicit order of the scheduled visits.
#' @param matches.only If TRUE, return only confirmed persistent matches.
#' @param msp.ids Optional vector of MSPs to include.
#' @return A data frame with subject, visits, sample IDs and persistence status.
#' @export
M9ComputeStrainPersistence <- function(pairs, metadata, visit.order,
                                     matches.only = TRUE, msp.ids = NULL) {
  meta <- .m9_strain_metadata(metadata)
  visits <- .m9_strain_ids(visit.order, "Visit order")
  if (length(visits) < 2L || anyDuplicated(visits) || !all(meta$timepoint %in% visits) ||
      anyDuplicated(meta[c("subject_id", "timepoint")])) {
    stop("Give an explicit visit order and one sample per subject and visit.", call. = FALSE)
  }
  design <- do.call(rbind, lapply(seq_len(length(visits) - 1L), function(i) {
    a <- meta[meta$timepoint == visits[i], c("subject_id", "sample_id")]
    b <- meta[meta$timepoint == visits[i + 1L], c("subject_id", "sample_id")]
    y <- merge(a, b, by = "subject_id", suffixes = c("1", "2"))
    data.frame(subject_id = y$subject_id, sample1 = y$sample_id1, sample2 = y$sample_id2,
               from = rep(visits[i], nrow(y)), to = rep(visits[i + 1L], nrow(y)))
  }))
  x <- .m9_strain_join_pairs(pairs, design, msp.ids)
  if (isTRUE(matches.only)) x <- x[x$status == "same_strain", , drop = FALSE]
  x
}

#' Report sharing between designated pair roles
#' @param pairs Classified comparisons.
#' @param metadata Sample metadata.
#' @param roles Optional data frame with pair_id, sample_id, and role.
#' @param from.role First role label.
#' @param to.role Second role label.
#' @return A status and pair table. A match does not establish transmission.
#' @export
M9ComputeStrainTransmission <- function(pairs, metadata, roles = NULL,
                                      from.role = "donor", to.role = "recipient") {
  if (is.null(roles)) return(list(status = "not_applicable_no_pair_roles", pairs = NULL))
  meta <- .m9_strain_metadata(metadata)
  .m9_strain_check_columns(roles, c("pair_id", "sample_id", "role"), "Pair roles")
  r <- roles[roles$role %in% c(from.role, to.role), , drop = FALSE]
  if (!nrow(r) || identical(from.role, to.role) ||
      !all(r$sample_id %in% meta$sample_id) ||
      anyDuplicated(r[c("pair_id", "role")])) stop("Invalid or duplicate pair roles.", call. = FALSE)
  a <- r[r$role == from.role, c("pair_id", "sample_id")]
  b <- r[r$role == to.role, c("pair_id", "sample_id")]
  if (!setequal(a$pair_id, b$pair_id)) stop("Each pair needs both roles.", call. = FALSE)
  d <- merge(a, b, by = "pair_id", suffixes = c("1", "2"))
  if (any(d$sample_id1 == d$sample_id2)) stop("A role pair must contain two samples.", call. = FALSE)
  design <- data.frame(pair_id = d$pair_id, sample1 = d$sample_id1, sample2 = d$sample_id2,
                       from_role = from.role, to_role = to.role)
  list(status = "ok", pairs = .m9_strain_join_pairs(pairs, design))
}

#' PERMANOVA on a saved pre-tree strain distance matrix
#' @param matrix Pre-tree genetic distances, with named and aligned rows/columns.
#' @param metadata Sample metadata.
#' @param group Metadata column containing the two groups.
#' @param paired Restrict permutations within subjects; retain complete pairs only.
#' @param permutations Number of requested permutations.
#' @param min.assignments Minimum distinct assignments (including observed).
#' @return Status and effective sample set; a vegan result when estimable.
#' @export
M9PerformStrainPermanova <- function(matrix, metadata, group, paired = FALSE,
                                    permutations = 999L, min.assignments = 20L) {
  meta <- .m9_strain_metadata(metadata)
  if (!is.matrix(matrix) || !is.numeric(matrix) || !isSymmetric(matrix, tol = 1e-10) ||
      is.null(rownames(matrix)) || !identical(rownames(matrix), colnames(matrix)) ||
      anyDuplicated(rownames(matrix)) || anyNA(diag(matrix)) ||
      any(abs(diag(matrix)) > 1e-10) || any(matrix < 0, na.rm = TRUE) ||
      length(group) != 1L || !group %in% names(meta)) {
    stop("Supply a named symmetric raw-distance matrix and a metadata group.", call. = FALSE)
  }
  if (!is.numeric(permutations) || length(permutations) != 1L || !is.finite(permutations) ||
      permutations < 1L || permutations != floor(permutations) ||
      !is.numeric(min.assignments) || length(min.assignments) != 1L ||
      !is.finite(min.assignments) || min.assignments < 2L) {
    stop("Invalid permutation settings.", call. = FALSE)
  }
  ids <- rownames(matrix)
  if (!all(ids %in% meta$sample_id)) stop("Unknown sample ID in matrix.", call. = FALSE)
  x <- meta[match(ids, meta$sample_id), , drop = FALSE]
  x$group <- factor(x[[group]])
  x <- x[!is.na(x$group) & nzchar(as.character(x$group)), , drop = FALSE]
  x$group <- droplevels(x$group)
  out <- function(status, assignments = NA_real_, results = NULL) {
    list(status = status, n_samples = nrow(x), n_subjects = length(unique(x$subject_id)),
         group_sizes = table(x$group), sample_ids = x$sample_id,
         n_assignments = assignments, results = results)
  }
  if (nlevels(x$group) != 2L) return(out("requires_two_groups"))
  if (isTRUE(paired)) {
    subject.groups <- table(x$subject_id, x$group)
    if (any(subject.groups > 1L)) return(out("multiple_samples_per_subject_group"))
    complete <- rownames(subject.groups)[rowSums(subject.groups == 1L) == 2L]
    x <- x[x$subject_id %in% complete, , drop = FALSE]
    assignments <- 2^length(complete)
  } else {
    if (anyDuplicated(x$subject_id)) return(out("repeated_subjects_require_paired_design"))
    assignments <- choose(nrow(x), as.integer(table(x$group)[1L]))
  }
  if (any(table(x$group) < 2L) || assignments < min.assignments) {
    return(out("too_few_exchangeable_assignments", assignments))
  }
  mat <- matrix[x$sample_id, x$sample_id, drop = FALSE]
  if (any(!is.finite(mat))) return(out("incomplete_distances", assignments))
  if (!any(mat > 0)) return(out("no_distance_variation", assignments))
  if (!requireNamespace("vegan", quietly = TRUE) || !requireNamespace("permute", quietly = TRUE)) {
    stop("PERMANOVA requires vegan and permute.", call. = FALSE)
  }
  distances <- stats::as.dist(mat)
  if (!length(distances)) return(out("incomplete_distances", assignments))
  control <- permute::how(nperm = as.integer(permutations))
  if (isTRUE(paired)) {
    x$subject <- factor(x$subject_id)
    control <- permute::how(nperm = as.integer(permutations), blocks = x$subject)
    fit <- vegan::adonis2(distances ~ subject + group, data = x,
                          permutations = control, by = "margin")
    fit <- fit[rownames(fit) %in% c("group", "Residual", "Total"), , drop = FALSE]
  } else {
    fit <- vegan::adonis2(distances ~ group, data = x, permutations = control)
  }
  if (!nrow(fit) || !is.finite(fit[["Pr(>F)"]][1L])) {
    return(out("permanova_not_estimable", assignments))
  }
  result <- data.frame(term = rownames(fit), as.data.frame(fit), row.names = NULL,
                       check.names = FALSE)
  out("ok", assignments, result)
}

#' Prepare or draw the sharing network
#' @param pairs Classified comparisons.
#' @param metadata Sample metadata; all samples are retained as nodes.
#' @param msp Selected MSP ID.
#' @param color.by Metadata column used to color nodes.
#' @param draw If TRUE, draw the network with igraph.
#' @return A list with nodes, edges and an igraph object.
#' @export
M9PlotStrainNetwork <- function(pairs, metadata, msp, color.by = "subject_id", draw = FALSE) {
  meta <- .m9_strain_metadata(metadata)
  if (!color.by %in% names(meta)) stop("Unknown node color column.", call. = FALSE)
  if (!requireNamespace("igraph", quietly = TRUE)) stop("Network requires igraph.", call. = FALSE)
  nodes <- data.frame(name = meta$sample_id, color_group = as.character(meta[[color.by]]))
  y <- pairs[pairs$msp_name == msp & pairs$status == "same_strain", , drop = FALSE]
  edges <- data.frame(from = y$sample1, to = y$sample2, distance = y$distance)
  graph <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = nodes)
  groups <- sort(unique(nodes$color_group[!is.na(nodes$color_group)]))
  cols <- stats::setNames(grDevices::hcl.colors(length(groups), "Dark 3"), groups)
  colors <- unname(cols[nodes$color_group])
  colors[is.na(colors)] <- "grey65"
  graph <- igraph::set_vertex_attr(graph, "color", value = colors)
  if (isTRUE(draw)) graphics::plot(graph, vertex.color = colors, vertex.label.cex = 0.8)
  list(nodes = nodes, edges = edges, graph = graph)
}

#' Prepare or draw a saved Meteor2 species tree
#' @param trees Named list of saved Newick strings from M9ReadStrainTables.
#' @param metadata Sample metadata.
#' @param msp Selected MSP ID.
#' @param color.by Metadata column used to color tips.
#' @param draw If TRUE, draw the saved tree using ape.
#' @return Parsed tree and tip metadata aligned in the saved order.
#' @export
M9PlotStrainTree <- function(trees, metadata, msp, color.by = "subject_id", draw = FALSE) {
  meta <- .m9_strain_metadata(metadata)
  if (!color.by %in% names(meta) || !msp %in% names(trees)) {
    stop("Unknown tree or tip color column.", call. = FALSE)
  }
  if (!requireNamespace("ape", quietly = TRUE)) stop("Tree plotting requires ape.", call. = FALSE)
  tree <- ape::read.tree(text = trees[[msp]])
  if (!inherits(tree, "phylo") || anyDuplicated(tree$tip.label) ||
      !all(tree$tip.label %in% meta$sample_id)) {
    stop("Invalid tree or unmatched tree tips.", call. = FALSE)
  }
  tips <- meta[match(tree$tip.label, meta$sample_id), , drop = FALSE]
  values <- as.character(tips[[color.by]])
  groups <- sort(unique(values[!is.na(values)]))
  palette <- stats::setNames(grDevices::hcl.colors(length(groups), "Dark 3"), groups)
  colors <- unname(palette[values]); colors[is.na(colors)] <- "grey65"
  if (isTRUE(draw)) ape::plot.phylo(tree, tip.color = colors)
  list(tree = tree, tips = tips, tip_colors = colors)
}


#' Export Module 9 result tables
#' @param classified Full classified comparisons from M9ClassifyStrainPairs.
#' @param sharing Output of M9ComputeStrainSharing.
#' @param output.dir Existing writable directory. Existing files are not overwritten.
#' @param permanova Optional output of M9PerformStrainPermanova with status "ok".
#' @return Named output paths, invisibly. No PERMANOVA CSV is written when
#' inference is unavailable.
#' @export
M9WriteStrainResults <- function(classified, sharing, output.dir, permanova = NULL) {
  .m9_strain_check_columns(classified, c("msp_name", "sample1", "sample2", "distance",
    "overlap_noIUPAC_info_pc", "status"), "Classified comparisons")
  .m9_strain_check_columns(sharing$summary, c("msp_name", "related_matched",
    "related_assessed", "unrelated_matched", "unrelated_assessed"), "Sharing summary")
  if (!dir.exists(output.dir)) stop("Output directory must already exist.", call. = FALSE)
  products <- list(strain_pair_classifications = classified,
                   strain_sharing_summary = sharing$summary)
  if (!is.null(permanova) && identical(permanova$status, "ok")) {
    products$strain_permanova <- permanova$results
  }
  paths <- stats::setNames(file.path(output.dir, paste0(names(products), ".csv")),
                          names(products))
  if (any(file.exists(paths))) stop("Result CSV already exists.", call. = FALSE)
  for (id in names(products)) utils::write.csv(products[[id]], paths[[id]], row.names = FALSE)
  invisible(paths)
}

