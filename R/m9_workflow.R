#'Strain Tracking: the step-by-step workflow (upload, integrity check, strain settings, analyses)
#'@description Functions called from the Strain Tracking pages (Secure/strain/*.xhtml, ctx/StrainBean.java).
#'They keep the session's state in `.m9.set` and call the strain statistics of m9_strain.R. Each M9* function
#'either returns a simple value (a status string, a named vector or a data frame of character columns) or stops
#'with a message for the page. The uploaded tables are analysed as uploaded; numbers are rounded only in the
#'tables built here for display. Images are written to the working directory as <imgName>.<format>, and
#'result tables as strain_*.csv, so the Downloads page lists them.

.m9_wf_limits <- list(species = 500L, samples = 60L, comparisons = 5e5)

.m9_wf_get <- function() {
  if (!exists(".m9.set", envir = .GlobalEnv)) stop("Upload the strain tables first.", call. = FALSE)
  get(".m9.set", envir = .GlobalEnv)
}

.m9_wf_put <- function(x) assign(".m9.set", x, envir = .GlobalEnv)

.m9_wf_or <- function(a, b) ifelse(is.na(a), b, a)

.m9_wf_need <- function(x, what) {
  if (is.null(x[[what]])) {
    stop(switch(what,
                settings = "Submit the strain settings first.",
                classified = "Submit the strain settings first.",
                sharing = "Compute strain sharing first.",
                persistence = "Compute strain persistence first.",
                transmission = "Compute strain transmission first.",
                permanova = "Compute the population structure first.",
                paste("Missing", what)), call. = FALSE)
  }
  x[[what]]
}

# A plain-text table as uploaded: every column kept as text.
.m9_wf_table <- function(path, name) {
  sep <- if (grepl("\\.csv$", name, ignore.case = TRUE)) "," else "\t"
  utils::read.table(path, header = TRUE, sep = sep, quote = '"', comment.char = "",
                    check.names = FALSE, colClasses = "character",
                    na.strings = c("", "NA", "NaN"), fileEncoding = "UTF-8-BOM")
}

.m9_wf_some <- function(x, n = 5L) {
  x <- unique(as.character(x))
  paste0(paste(utils::head(x, n), collapse = ", "), if (length(x) > n) paste0(" and ", length(x) - n, " more") else "")
}

# Display only: 3 significant digits.
.m9_wf_fmt <- function(x, digits = 3L) {
  ifelse(is.na(x), "", formatC(signif(x, digits), digits = digits, format = "g"))
}

.m9_wf_p <- function(x) ifelse(is.na(x), "", ifelse(x < 1e-4, formatC(x, digits = 2L, format = "e"),
                                                    formatC(x, digits = 4L, format = "f")))

.m9_wf_label <- function(set, msp) {
  sp <- unname(set$labels[msp])
  ifelse(is.na(sp), msp, paste0(sp, " (", msp, ")"))
}

.m9_wf_write <- function(x, file) {
  utils::write.csv(x, file, row.names = FALSE, na = "")
  file
}

.m9_wf_device <- function(imgName, format, dpi, width, height) {
  if (!format %in% c("png", "pdf", "svg", "tiff")) stop("Unsupported image format.", call. = FALSE)
  file <- paste0(imgName, ".", format)
  if (identical(format, "svg")) {
    grDevices::svg(file, width = width, height = height)
  } else if (requireNamespace("Cairo", quietly = TRUE)) {
    Cairo::Cairo(file = file, unit = "in", dpi = dpi, width = width, height = height, type = format, bg = "white")
  } else if (identical(format, "pdf")) {
    grDevices::pdf(file, width = width, height = height)
  } else {
    grDevices::png(file, width = width, height = height, units = "in", res = dpi)
  }
  file
}

.m9_wf_palette <- function(values) {
  groups <- sort(unique(values[!is.na(values)]))
  if (!length(groups)) return(character())
  stats::setNames(grDevices::hcl.colors(max(2L, length(groups)), "Dark 3")[seq_along(groups)], groups)
}

# "3 / 5" per row; nothing for a table without rows, where paste0() would still give one value.
.m9_wf_of <- function(same, assessed) sprintf("%s / %s", as.character(same), as.character(assessed))

.m9_wf_empty_plot <- function(text) {
  graphics::plot.new(); graphics::text(0.5, 0.5, text)
  "OK"
}

# Sample IDs named in the comparison tables, without validating anything else (for a clear error message).
.m9_wf_comparison_samples <- function(dir, files) {
  unique(unlist(lapply(files, function(f) {
    x <- utils::read.delim(file.path(dir, f), colClasses = "character", quote = "", comment.char = "",
                           check.names = FALSE)
    c(x$sample1, x$sample2)
  }), use.names = FALSE))
}

#' Read the uploaded strain tables into the session (Data Upload)
#' @param dir Folder (relative to the working directory) holding manifest.csv, the strain tables, and the
#' uploaded metadata and taxonomy saved as `metadata` and `taxonomy`.
#' @param metadata.name,taxonomy.name The file names as uploaded (their extension gives the separator).
#' @return "OK"; stops with the reason when the inputs are inconsistent.
M9ReadUpload <- function(dir, metadata.name, taxonomy.name) {
  if (exists(".m9.set", envir = .GlobalEnv)) rm(".m9.set", envir = .GlobalEnv)
  meta <- .m9_wf_table(file.path(dir, "metadata"), metadata.name)
  tax <- .m9_wf_table(file.path(dir, "taxonomy"), taxonomy.name)
  names(meta) <- trimws(names(meta)); names(tax) <- trimws(names(tax))
  miss <- setdiff(c("sample_id", "subject_id", "timepoint"), names(meta))
  if (length(miss)) {
    stop("The sample metadata needs the columns sample_id, subject_id and timepoint; missing: ",
         paste(miss, collapse = ", "), ".", call. = FALSE)
  }
  miss <- setdiff(c("msp_name", "species"), names(tax))
  if (length(miss)) {
    stop("The MSP taxonomy needs the columns msp_name and species; missing: ", paste(miss, collapse = ", "), ".",
         call. = FALSE)
  }
  for (nm in c("sample_id", "subject_id", "timepoint")) {
    bad <- is.na(meta[[nm]]) | !nzchar(trimws(meta[[nm]]))
    if (any(bad)) stop("The sample metadata has an empty ", nm, " in data row(s) ", .m9_wf_some(which(bad)), ".",
                       call. = FALSE)
  }
  if (anyDuplicated(meta$sample_id)) {
    stop("The sample metadata lists these sample IDs more than once: ",
         .m9_wf_some(meta$sample_id[duplicated(meta$sample_id)]), ".", call. = FALSE)
  }
  if (!file.exists(file.path(dir, "manifest.csv"))) stop("The strain ZIP has no manifest.csv.", call. = FALSE)
  man <- utils::read.csv(file.path(dir, "manifest.csv"), colClasses = "character", check.names = FALSE)
  if (all(c("file", "kind") %in% names(man))) {
    files <- man$file[man$kind == "comparison" & file.exists(file.path(dir, man$file))]
    unknown <- setdiff(.m9_wf_comparison_samples(dir, files), meta$sample_id)
    if (length(unknown)) {
      stop("The comparison tables name samples that are not in the sample metadata: ", .m9_wf_some(unknown),
           ".", call. = FALSE)
    }
  }
  b <- M9ReadStrainTables(dir, meta, tax)
  ids <- b$manifest$msp_name[b$manifest$kind == "comparison"]
  n <- nrow(b$metadata)
  if (length(ids) > .m9_wf_limits$species || n > .m9_wf_limits$samples ||
      length(ids) * n^2 > .m9_wf_limits$comparisons) {
    stop("Strain Tracking supports up to 500 species tables, 60 samples and 500,000 potential comparisons.",
         call. = FALSE)
  }
  labels <- stats::setNames(as.character(b$taxonomy$species[match(ids, b$taxonomy$msp_name)]), ids)
  labels[!is.na(labels) & !nzchar(trimws(labels))] <- NA
  .m9_wf_put(list(bundle = b, ids = ids, labels = labels, dir = dir,
                  names = c(metadata = metadata.name, taxonomy = taxonomy.name),
                  raw = list(metadata = meta, taxonomy = tax),
                  visits = unique(b$metadata$timepoint)))
  "OK"
}

#' Counts of the Data Integrity Check
#' @return Named character vector: samples, subjects, visits, species, named, comparisons, distance, tree,
#' detection ("yes"/"no"), detection_profiled, detection_none (samples with no profile).
M9GetIntegrity <- function() {
  set <- .m9_wf_get(); b <- set$bundle; md <- b$metadata
  det <- b$detection
  x <- c(samples = nrow(md), subjects = length(unique(md$subject_id)), visits = length(unique(md$timepoint)),
         species = length(set$ids), named = sum(!is.na(set$labels)), comparisons = nrow(b$pairs),
         distance = length(b$matrices), tree = length(b$trees),
         detection_profiled = if (is.null(det)) 0L else length(unique(det$sample_id[det$profile_status == "profiled"])),
         detection_none = if (is.null(det)) 0L else length(unique(det$sample_id[det$profile_status == "no_profile"])))
  c(vapply(x, as.character, ""), detection = if (is.null(det)) "no" else "yes")
}

#' Samples and subjects at each visit, in the order of the sample metadata
#' @return Data frame (character columns): visit, samples, subjects, repeated (extra samples of a subject at
#' the visit).
M9GetVisitTable <- function() {
  md <- .m9_wf_get()$bundle$metadata
  v <- unique(md$timepoint)
  data.frame(visit = v,
             samples = as.character(vapply(v, function(x) sum(md$timepoint == x), 1L)),
             subjects = as.character(vapply(v, function(x) length(unique(md$subject_id[md$timepoint == x])), 1L)),
             repeated = as.character(vapply(v, function(x) sum(duplicated(md$subject_id[md$timepoint == x])), 1L)),
             stringsAsFactors = FALSE)
}

#' Per-species input summary
#' @return Data frame (character columns): msp_name, species, comparisons, distance, tree, profiled.
M9GetSpeciesTable <- function() {
  set <- .m9_wf_get(); b <- set$bundle
  n <- table(factor(b$pairs$msp_name, levels = set$ids))
  det <- b$detection
  prof <- if (is.null(det)) rep(NA_integer_, length(set$ids)) else
    as.integer(table(factor(det$msp_name[det$profile_status == "profiled"], levels = set$ids)))
  data.frame(msp_name = set$ids, species = ifelse(is.na(set$labels), "", unname(set$labels)),
             comparisons = as.character(as.integer(n)),
             distance = ifelse(set$ids %in% names(b$matrices), "yes", "no"),
             tree = ifelse(set$ids %in% names(b$trees), "yes", "no"),
             profiled = ifelse(is.na(prof), "", as.character(prof)), stringsAsFactors = FALSE)
}

#' Notes about the upload that do not stop the analysis
#' @return Character vector (possibly empty).
M9GetIntegrityNotes <- function() {
  set <- .m9_wf_get(); b <- set$bundle; md <- b$metadata
  notes <- character()
  if (any(is.na(set$labels))) {
    notes <- c(notes, paste0(sum(is.na(set$labels)), " species table(s) have no name in the MSP taxonomy: ",
                             .m9_wf_some(set$ids[is.na(set$labels)]), "."))
  }
  empty <- setdiff(set$ids, b$pairs$msp_name)
  if (length(empty)) notes <- c(notes, paste0(length(empty), " species table(s) have no comparisons."))
  if (!length(b$matrices)) notes <- c(notes, "No raw-distance tables: the population structure analysis is not available.")
  if (!length(b$trees)) notes <- c(notes, "No strain trees: the strain tree view is not available.")
  if (is.null(b$detection)) notes <- c(notes, "No sample_detection.txt in the strain ZIP.")
  if (anyDuplicated(md[c("subject_id", "timepoint")])) {
    notes <- c(notes, "Some subjects have more than one sample at a visit: strain persistence needs one sample per subject and visit.")
  }
  if (!any(table(md$subject_id) > 1L)) {
    notes <- c(notes, "No subject has more than one sample: within-subject comparisons are not possible.")
  }
  if (any(c("pair_id", "role") %in% names(md)) && M9HasRoles() == "no") {
    notes <- c(notes, "Strain transmission needs a pair_id and a role column (donor / recipient) with at least one donor and one recipient in a pair.")
  }
  notes
}

#' A short preview of an uploaded table
#' @param what One of metadata, taxonomy, comparison, detection, manifest.
#' @return Character vector: tab-separated lines (header first), at most 6 rows and 6 columns.
M9GetPreview <- function(what) {
  set <- .m9_wf_get(); b <- set$bundle
  x <- switch(what,
              metadata = set$raw$metadata, taxonomy = set$raw$taxonomy, manifest = b$manifest,
              detection = b$detection,
              comparison = {
                f <- b$manifest$file[b$manifest$kind == "comparison"]
                f <- f[f %in% paste0(unique(b$pairs$msp_name), "_comparison.tsv")][1L]
                if (is.na(f)) NULL else .m9_strain_read(file.path(set$dir, f))
              },
              stop("Unknown preview.", call. = FALSE))
  if (is.null(x)) return(character())
  top <- utils::head(x[, seq_len(min(ncol(x), 6L)), drop = FALSE], 6L)
  cell <- function(v) {
    v <- ifelse(is.na(v), "NA", as.character(v))
    ifelse(nchar(v) > 24L, paste0(substr(v, 1L, 23L), "~"), v)
  }
  c(paste(cell(names(top)), collapse = "\t"),
    vapply(seq_len(nrow(top)), function(i) paste(cell(unlist(top[i, ], use.names = FALSE)), collapse = "\t"), ""))
}

#' Visits in their default order (order of first appearance in the sample metadata)
M9GetVisits <- function() .m9_wf_get()$visits

#' Default visits of the strain settings
#' @param visit.order Visits in order (default: order of appearance).
#' @return Character vector c(from, to, between): the first two visits in order that share the most subjects
#' (one sample per subject at each), and the first of them as the between-subject visit.
M9GetDefaultVisits <- function(visit.order = NULL) {
  md <- .m9_wf_get()$bundle$metadata
  v <- if (is.null(visit.order)) unique(md$timepoint) else as.character(visit.order)
  best <- c(v[1L], v[min(2L, length(v))]); n <- -1L
  for (i in seq_along(v)) for (j in seq_along(v)) {
    if (j <= i) next
    a <- md$subject_id[md$timepoint == v[i]]; b <- md$subject_id[md$timepoint == v[j]]
    if (anyDuplicated(a) || anyDuplicated(b)) next
    k <- length(intersect(a, b))
    if (k > n) { n <- k; best <- c(v[i], v[j]) }
  }
  c(from = best[1L], to = best[2L], between = best[1L])
}

#' Metadata columns that can colour samples (everything except sample_id)
M9GetColorColumns <- function() setdiff(names(.m9_wf_get()$bundle$metadata), "sample_id")

# The donor / recipient pairs of the metadata: a pair_id names a group; every donor sample of the group is
# compared with every recipient sample of the group. Returns the roles table M9ComputeStrainTransmission
# takes (one pair_id per donor-recipient sample pair) plus the group, or NULL when there is no pair.
.m9_wf_roles <- function(md, from.role = "donor", to.role = "recipient") {
  if (!all(c("pair_id", "role") %in% names(md))) return(NULL)
  g <- trimws(as.character(md$pair_id)); role <- tolower(trimws(as.character(md$role)))
  keep <- !is.na(g) & nzchar(g) & role %in% c(from.role, to.role)
  rows <- list()
  for (grp in unique(g[keep])) {
    a <- md$sample_id[keep & g == grp & role == from.role]
    b <- md$sample_id[keep & g == grp & role == to.role]
    for (i in a) for (j in b) {
      id <- paste0(grp, ": ", i, " / ", j)
      rows[[length(rows) + 1L]] <- data.frame(pair_id = c(id, id), sample_id = c(i, j), role = c(from.role, to.role),
                                              group = grp, stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) return(NULL)
  do.call(rbind, rows)
}

#' Whether the sample metadata describes donor / recipient pairs
#' @return "yes" when the metadata has pair_id and role with at least one donor and one recipient sharing a
#' pair_id; otherwise "no".
M9HasRoles <- function() {
  if (is.null(.m9_wf_roles(.m9_wf_get()$bundle$metadata))) "no" else "yes"
}

#' Strain settings: classify every comparison and fix the visits of the analyses (the Submit of step 3)
#' @param distance.cutoff Largest distance counted as the same strain.
#' @param min.overlap Minimum strict overlap (percent).
#' @param visit.order All visits of the metadata, in order.
#' @param from,to Within-subject visits (from before to).
#' @param between.visit Visit at which unrelated subjects are compared.
#' @return Named numeric vector: comparisons, assessed, same, different, not_assessed, within (subjects with
#' samples at both visits), between (pairs of samples of different subjects at the between-subject visit).
M9SetStrainSettings <- function(distance.cutoff = 1e-4, min.overlap = 50, visit.order, from, to, between.visit) {
  set <- .m9_wf_get(); md <- set$bundle$metadata
  if (!is.numeric(distance.cutoff) || length(distance.cutoff) != 1L || !is.finite(distance.cutoff) ||
      distance.cutoff < 0) stop("The distance cutoff must be a number of 0 or more.", call. = FALSE)
  if (!is.numeric(min.overlap) || length(min.overlap) != 1L || !is.finite(min.overlap) ||
      min.overlap < 0 || min.overlap > 100) stop("The minimum overlap must be between 0 and 100 (%).", call. = FALSE)
  visit.order <- as.character(visit.order)
  if (anyDuplicated(visit.order) || !setequal(visit.order, unique(md$timepoint))) {
    stop("The visit order must list each visit of the sample metadata once: ",
         .m9_wf_some(unique(md$timepoint), 20L), ".", call. = FALSE)
  }
  for (v in list(from, to, between.visit)) {
    if (length(v) != 1L || is.na(v) || !v %in% visit.order) stop("Unknown visit: ", paste(v, collapse = ", "), ".", call. = FALSE)
  }
  if (identical(from, to)) stop("Choose two different visits for the within-subject comparison.", call. = FALSE)
  if (match(from, visit.order) > match(to, visit.order)) {
    stop("The first within-subject visit must come before the second in the visit order.", call. = FALSE)
  }
  for (v in unique(c(from, to, between.visit))) {
    s <- md$subject_id[md$timepoint == v]
    if (anyDuplicated(s)) {
      stop("Visit ", v, " has more than one sample for subject(s) ", .m9_wf_some(s[duplicated(s)]),
           "; choose visits with one sample per subject.", call. = FALSE)
    }
  }
  within <- length(intersect(md$subject_id[md$timepoint == from], md$subject_id[md$timepoint == to]))
  if (!within) stop("No subject has samples at both ", from, " and ", to, ".", call. = FALSE)
  nb <- sum(md$timepoint == between.visit)
  if (nb < 2L) stop("Visit ", between.visit, " has fewer than two samples to compare between subjects.", call. = FALSE)
  p <- M9ClassifyStrainPairs(set$bundle$pairs, distance.cutoff, min.overlap)
  p$species <- unname(set$labels[p$msp_name])
  set$classified <- p
  set$settings <- list(cutoff = distance.cutoff, overlap = min.overlap, order = visit.order, from = from, to = to,
                       between = between.visit)
  set$sharing <- set$persistence <- set$transmission <- set$transmission_test <- set$permanova <- NULL
  .m9_wf_put(set)
  first <- c("msp_name", "species", "sample1", "sample2")
  .m9_wf_write(p[, c(first, setdiff(names(p), first))], "strain_pair_classifications.csv")
  c(comparisons = nrow(p), assessed = sum(p$assessed), same = sum(p$status == "same_strain"),
    different = sum(p$status == "different_strain"), not_assessed = sum(p$status == "not_assessed"),
    within = within, between = nb * (nb - 1) / 2)
}

#' The current settings, for the pages
#' @return Named character vector: cutoff, overlap, from, to, between, order (visits joined by " > ").
M9GetStrainSettings <- function() {
  s <- .m9_wf_need(.m9_wf_get(), "settings")
  c(cutoff = format(s$cutoff), overlap = format(s$overlap), from = s$from, to = s$to, between = s$between,
    order = paste(s$order, collapse = " > "))
}

#' Which analyses can run on this upload
#' @return Named character vector (sharing, persistence, transmission, structure, network, tree): an empty
#' string when the analysis is available, else the reason.
M9GetAvailability <- function() {
  set <- .m9_wf_get(); md <- set$bundle$metadata
  c(sharing = "",
    persistence = if (anyDuplicated(md[c("subject_id", "timepoint")]))
      "Needs one sample per subject and visit." else if (length(set$visits) < 2L) "Needs two or more visits." else "",
    transmission = if (M9HasRoles() == "yes") "" else "Needs pair_id and role (donor / recipient) columns in the sample metadata.",
    structure = if (length(set$bundle$matrices)) "" else "Needs raw-distance tables (msp_*_raw_distances.tsv).",
    network = "",
    tree = if (length(set$bundle$trees)) "" else "Needs strain trees (msp_*.tree).")
}

.m9_wf_test_text <- c(tested = "Fisher's exact test",
                      no_assessed_pairs_in_one_or_both_groups = "Not tested: no assessed pairs in a group",
                      subjects_reused_across_pairs = "Not tested: a subject recurs across pairs (not independent)",
                      fisher_not_requested = "Not tested")

#' Strain sharing within versus between subjects
#' @return Named numeric vector: species (all), with_within (species with assessed within-subject pairs),
#' with_both (species with assessed pairs in both groups), tested (species with a Fisher p-value),
#' subjects (subjects in the overall paired test).
M9ComputeSharing <- function() {
  set <- .m9_wf_get(); p <- .m9_wf_need(set, "classified"); s <- set$settings
  res <- M9ComputeStrainSharing(p, set$bundle$metadata, s$from, s$to, s$between, fisher = TRUE, msp.ids = set$ids)
  res$summary$species <- unname(set$labels[res$summary$msp_name])
  res$pairs$species <- unname(set$labels[res$pairs$msp_name])
  res$overall <- M9TestStrainSharingRates(res$pairs, set$bundle$metadata)
  set$sharing <- res
  .m9_wf_put(set)
  .m9_wf_write(res$summary, "strain_sharing_summary.csv")
  .m9_wf_write(res$pairs, "strain_sharing_pairs.csv")
  .m9_wf_write(res$overall$subjects, "strain_sharing_subject_rates.csv")
  x <- res$summary
  c(species = nrow(x), with_within = sum(x$related_assessed > 0),
    with_both = sum(x$related_assessed > 0 & x$unrelated_assessed > 0), tested = sum(!is.na(x$p_value)),
    subjects = res$overall$n_subjects)
}

.m9_wf_rate_text <- c(ok = "", too_few_units = "Not tested: fewer than two subjects have both rates.",
  no_difference_to_rank = "Not tested: the two rates are identical in every subject.",
  no_assessed_pairs = "Not tested: no assessed comparison.",
  no_assessed_related_pairs = "Not tested: no assessed within-subject pair.",
  needs_two_donor_groups = "Not tested: the metadata has only one donor, so there is no unrelated donor.",
  no_recipient_samples = "Not tested: no recipient sample at this visit.")

# One row of the overall paired comparison, as text for the page.
.m9_wf_rate_row <- function(x, first, second) {
  c(status = x$status, note = unname(.m9_wf_or(.m9_wf_rate_text[x$status], x$status)),
    n = as.character(x$n), first = trimws(.m9_wf_fmt(x$median_first)),
    second = trimws(.m9_wf_fmt(x$median_second)), p_value = trimws(.m9_wf_p(x$p_value)),
    method = x$method, first_label = first, second_label = second)
}

#' The overall related-vs-unrelated sharing test, with the subject as the unit
#' @return Named character vector: status, note, n (subjects), first (median within-subject rate),
#' second (median between-subject rate), p_value, method, first_label, second_label.
M9GetSharingTest <- function() {
  set <- .m9_wf_get(); s <- set$settings
  x <- .m9_wf_need(set, "sharing")$overall
  .m9_wf_rate_row(list(status = x$status, n = x$n_subjects, median_first = x$median_related,
                       median_second = x$median_unrelated, p_value = x$p_value, method = x$method),
                  paste0("within subject (", s$from, " vs ", s$to, ")"),
                  paste0("between subjects (", s$between, ")"))
}

.m9_wf_sharing_rows <- function(x) {
  x <- x[x$related_assessed + x$unrelated_assessed > 0, , drop = FALSE]
  x[order(-x$related_assessed, -x$related_matched, x$msp_name), , drop = FALSE]
}

#' Sharing table for the page: species with at least one assessed pair, most assessed within-subject pairs first
#' @return Data frame of character columns.
M9GetSharingTable <- function() {
  x <- .m9_wf_sharing_rows(.m9_wf_need(.m9_wf_get(), "sharing")$summary)
  data.frame(msp_name = x$msp_name, species = ifelse(is.na(x$species), "", x$species),
             within = .m9_wf_of(x$related_matched, x$related_assessed),
             within_fraction = .m9_wf_fmt(x$related_fraction),
             between = .m9_wf_of(x$unrelated_matched, x$unrelated_assessed),
             between_fraction = .m9_wf_fmt(x$unrelated_fraction),
             p_value = .m9_wf_p(x$p_value), fdr = .m9_wf_p(x$fdr),
             test = unname(.m9_wf_test_text[x$test_status]), stringsAsFactors = FALSE)
}

#' Plot: fraction of assessed pairs with the same strain, within versus between subjects, per species
#' @param top Most species shown (those with the most assessed within-subject pairs).
M9PlotSharing <- function(imgName, format = "png", dpi = 72, top = 30L) {
  set <- .m9_wf_get(); x <- .m9_wf_need(set, "sharing")$summary; s <- set$settings
  x <- utils::head(.m9_wf_sharing_rows(x), top)
  if (!nrow(x)) {
    .m9_wf_device(imgName, format, dpi, 9, 4)
    on.exit(grDevices::dev.off(), add = TRUE)
    return(.m9_wf_empty_plot("No assessed pairs."))
  }
  lab <- .m9_wf_label(set, x$msp_name)
  within <- paste0("Within subject (", s$from, " vs ", s$to, ")")
  between <- paste0("Between subjects (", s$between, ")")
  d <- rbind(data.frame(species = lab, group = within, fraction = x$related_fraction, n = x$related_assessed),
             data.frame(species = lab, group = between, fraction = x$unrelated_fraction, n = x$unrelated_assessed))
  d <- d[!is.na(d$fraction), , drop = FALSE]
  d$species <- factor(d$species, levels = rev(lab))
  d$group <- factor(d$group, levels = c(within, between))
  .m9_wf_device(imgName, format, dpi, 9, max(4, 1.8 + 0.28 * length(lab)))
  on.exit(grDevices::dev.off(), add = TRUE)
  if (!nrow(d)) return(.m9_wf_empty_plot("No assessed pairs."))
  plt <- ggplot2::ggplot(d, ggplot2::aes(x = fraction, y = species, colour = group)) +
    ggplot2::geom_line(ggplot2::aes(group = species), colour = "grey75") +
    ggplot2::geom_point(ggplot2::aes(size = n), alpha = 0.85) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::scale_colour_manual(values = stats::setNames(c("#00BFC4", "#F8766D"), c(within, between)), drop = FALSE) +
    ggplot2::scale_size_area(max_size = 6) +
    ggplot2::labs(x = "Fraction of assessed pairs with the same strain", y = NULL, colour = NULL, size = "Assessed pairs") +
    ggplot2::theme_bw(base_size = 12) + ggplot2::theme(legend.position = "bottom", legend.box = "vertical")
  print(plt)
  "OK"
}

# The strain of each subject at the two within-subject visits, per species: what the upload can tell.
# strain: the profile of that sample covers at least the minimum overlap of the alignment; low: a profile that
# covers less; none: no profile; "" : no sample at that visit. Without the coverage columns
# (noIUPAC_info_pc_sample1/2) a profile counts as strain when one of its comparisons is assessed.
.m9_wf_strain_states <- function(set, msps) {
  p <- set$classified; md <- set$bundle$metadata; s <- set$settings; det <- set$bundle$detection
  p <- p[p$msp_name %in% msps, , drop = FALSE]
  key <- function(msp, sample) paste(msp, sample, sep = "\t")
  k <- c(key(p$msp_name, p$sample1), key(p$msp_name, p$sample2))
  cov <- c("noIUPAC_info_pc_sample1", "noIUPAC_info_pc_sample2")
  ok <- if (all(cov %in% names(p))) {
    v <- suppressWarnings(as.numeric(c(p[[cov[1L]]], p[[cov[2L]]]))); !is.na(v) & v >= s$overlap
  } else rep(p$assessed, 2L)
  strain <- unique(k[ok])
  profiled <- unique(c(k, if (!is.null(det)) key(det$msp_name, det$sample_id)[det$profile_status == "profiled"]))
  subjects <- sort(unique(md$subject_id[md$timepoint %in% c(s$from, s$to)]))
  sample <- function(visit) {
    at <- md[md$timepoint == visit, , drop = FALSE]
    at$sample_id[match(subjects, at$subject_id)]
  }
  pairs <- set$sharing$pairs[set$sharing$pairs$group == "related", , drop = FALSE]
  a <- sample(s$from); b <- sample(s$to)
  lapply(stats::setNames(msps, msps), function(m) {
    state <- function(x) ifelse(is.na(x), "", ifelse(key(m, x) %in% strain, "strain",
                                                     ifelse(key(m, x) %in% profiled, "low", "none")))
    y <- pairs[pairs$msp_name == m, , drop = FALSE]
    st <- y$status[match(a, y$sample1)]
    line <- ifelse(st %in% "same_strain", "same", ifelse(st %in% "different_strain", "different", ""))
    unname(Map(function(...) c(...), subjects, state(a), state(b), line))
  })
}

# Where the species rows of the figure just drawn by M9PlotSharing are, in pixels of the 72 dpi image, so that
# the page can put a click area over each. Empty when the last plot is not that figure.
.m9_wf_figure_rows <- function(msps, labels) {
  plt <- ggplot2::last_plot()
  if (!length(msps) || !inherits(plt, "ggplot") || !is.data.frame(plt$data) ||
      !identical(levels(plt$data$species), rev(labels))) return(list())
  n <- length(msps); H <- max(4, 1.8 + 0.28 * n)
  tmp <- tempfile("m9_rows_"); .m9_wf_device(tmp, "png", 72, 9, H)
  on.exit({ grDevices::dev.off(); unlink(paste0(tmp, ".png")) }, add = TRUE)
  g <- ggplot2::ggplotGrob(plt); h <- grid::convertHeight(g$heights, "in", valueOnly = TRUE)
  panel <- g$layout$t[g$layout$name == "panel"][1L]
  top <- sum(h[seq_len(panel - 1L)]); room <- H - sum(h[-panel])
  # a discrete axis of n values runs from 0.4 to n + 0.6
  y <- 72 * (top + room * (seq_len(n) - 0.4) / (n + 0.2)); row <- 72 * room / (n + 0.2)
  unname(Map(function(m, y) list(msp = m, y = round(y, 2), h = round(row, 2)), msps, y))
}

#' What the plots beside the sharing figure show, as JSON (strain_sharing_view.json): the assessed and same-strain
#' pairs of all species together, within and between subjects, and per species the strain of each subject at the
#' two visits. Call it right after M9PlotSharing with the same top; resources/jscripts/ma-sharing.js draws it.
#' @param top Most species shown in the figure.
#' @return Named character vector: species (written), rows (species rows found in the figure), file.
M9WriteSharingView <- function(top = 30L) {
  set <- .m9_wf_get(); s <- set$settings
  all <- .m9_wf_need(set, "sharing")$summary
  x <- .m9_wf_sharing_rows(all); shown <- utils::head(x, top)
  rows <- .m9_wf_figure_rows(shown$msp_name, .m9_wf_label(set, shown$msp_name))
  states <- .m9_wf_strain_states(set, x$msp_name)
  sp <- ifelse(is.na(x$species), x$msp_name, x$species)
  out <- list(from = s$from, to = s$to, at = s$between,
    within = c(sum(all$related_matched), sum(all$related_assessed)),
    between = c(sum(all$unrelated_matched), sum(all$unrelated_assessed)),
    species = stats::setNames(lapply(seq_len(nrow(x)), function(i)
      list(name = sp[i], subjects = states[[x$msp_name[i]]])), x$msp_name),
    rows = rows)
  writeLines(jsonlite::toJSON(out, auto_unbox = TRUE, digits = NA, na = "null"), "strain_sharing_view.json", useBytes = TRUE)
  c(species = nrow(x), rows = length(rows), file = "strain_sharing_view.json")
}

# Detection and comparability are two different questions, and are kept apart.
# Detected: Meteor2 wrote a strain profile for that species in that sample (sample_detection.txt). It does so when
#   enough of the species' signature genes are covered (Ghozlane et al. 2025, Microbiome 13:227).
# Comparable: two profiles share at least the minimum strict overlap of the strain settings. Pairs below it are
#   reported on their own and left out of the rates, as in Podlesny et al. 2022 (Microbiome 10:53) and
#   Lou et al. 2021 (Cell Rep Med 2:100393). A pair that cannot be compared is never read as a strain that has gone.
.m9_wf_detected_keys <- function(set) {
  det <- set$bundle$detection
  if (is.null(det)) {
    stop("This analysis needs the sample detection table: add sample_detection.txt to the strain ZIP and upload again.",
         call. = FALSE)
  }
  ok <- det$profile_status == "profiled"
  unique(paste(det$msp_name[ok], det$sample_id[ok], sep = "\t"))
}

# Every species the detection table knows, and its name. Meteor2 writes no comparison table for a species profiled
# in a single sample, so set$ids (the species that have one) would miss exactly the clearest single-visit changes.
.m9_wf_species_universe <- function(set) {
  det <- set$bundle$detection
  ids <- unique(c(set$ids, sort(unique(det$msp_name[det$profile_status == "profiled"]))))
  ids <- ids[!is.na(ids)]
  lab <- set$labels[intersect(names(set$labels), ids)]
  more <- setdiff(ids, names(lab))
  if (length(more)) {
    tax <- set$bundle$taxonomy
    v <- if (is.null(tax)) rep(NA_character_, length(more)) else
      as.character(tax$species[match(more, tax$msp_name)])
    v[!is.na(v) & !nzchar(trimws(v))] <- NA
    lab <- c(lab, stats::setNames(v, more))
  }
  list(ids = ids, labels = lab)
}

# How much of the alignment the profile of a species in a sample covers, for the tables. NA when the upload has no
# per-sample coverage columns, or when that sample has no comparison of this species.
.m9_wf_profile_coverage <- function(set) {
  p <- set$classified; cov <- c("noIUPAC_info_pc_sample1", "noIUPAC_info_pc_sample2")
  x <- data.frame(key = paste(rep(p$msp_name, 2L), c(p$sample1, p$sample2), sep = "\t"),
                  stringsAsFactors = FALSE)
  x$coverage <- if (all(cov %in% names(p)))
    suppressWarnings(as.numeric(c(p[[cov[1L]]], p[[cov[2L]]]))) else rep(NA_real_, nrow(x))
  x <- x[order(-.m9_wf_or(x$coverage, -Inf)), , drop = FALSE]
  x <- x[!duplicated(x$key), , drop = FALSE]
  stats::setNames(x$coverage, x$key)
}

# Groups of samples that all carry the same strain of one species: complete linkage on the Meteor2 distances, cut at
# the same-strain cutoff, so every member is within the cutoff of every other member. Ghozlane et al. 2025 also cluster
# Meteor2 strains by complete linkage, at a wider cutoff (0.005). A comparison that was not assessed never joins two samples.
.m9_wf_strain_groups <- function(samples, pairs, cutoff) {
  n <- length(samples)
  if (n < 2L) return(stats::setNames(seq_len(n), samples))
  d <- suppressWarnings(as.numeric(pairs$distance)); d[pairs$status == "not_assessed"] <- NA
  far <- max(1, cutoff * 10, d[!is.na(d)] * 10)
  m <- matrix(far, n, n, dimnames = list(samples, samples)); diag(m) <- 0
  i <- match(pairs$sample1, samples); j <- match(pairs$sample2, samples)
  keep <- !is.na(i) & !is.na(j) & !is.na(d)
  m[cbind(i[keep], j[keep])] <- d[keep]; m[cbind(j[keep], i[keep])] <- d[keep]
  stats::cutree(stats::hclust(stats::as.dist(m), method = "complete"), h = cutoff)
}

# The subjects in which a strain of one species is no longer (or newly) detected, and which of them carry the same
# strain. x: subject, sample; status: the comparison of two samples, NA when there is no comparison row at all;
# group: the strain group of each sample.
# subjects: how many subjects the strain changed in (the same number on every row); same: the other subjects with
# the same strain; reason: why this subject's strain could not be compared with any other ("alone", "low_overlap",
# "no_comparison", or "" when it could); counted: subjects whose strain could be compared with another subject's;
# most: the largest number of those carrying one and the same strain, or 0.
.m9_wf_shared_change <- function(x, status, group) {
  n <- nrow(x)
  if (n == 1L) return(list(subjects = 1L, same = "", reason = "alone", counted = 1L, most = 0L))
  st <- outer(seq_len(n), seq_len(n), Vectorize(function(i, j)
    if (i == j) NA_character_ else status(x$sample[i], x$sample[j])))
  able <- !is.na(st) & (st == "same_strain" | st == "different_strain")
  is.in <- rowSums(able) > 0
  g <- unname(group[x$sample])
  most <- if (any(is.in)) max(table(g[is.in])) else 0L
  same <- vapply(seq_len(n), function(i)
    if (!is.in[i]) "" else paste(x$subject[-i][is.in[-i] & g[-i] == g[i]], collapse = ", "), "")
  list(subjects = rep(n, n), same = same,
       reason = ifelse(is.in, "", ifelse(rowSums(!is.na(st)) > 0, "low_overlap", "no_comparison")),
       counted = sum(is.in), most = if (most > 1L) as.integer(most) else 0L)
}

# Why a subject has no other subject to compare with, or who carries the same strain, as one line for the page.
.m9_wf_same_text <- function(same, reason, overlap) {
  ifelse(reason == "alone", "only this subject",
         ifelse(reason == "low_overlap", paste0("overlap below ", format(overlap), "%"),
                ifelse(reason == "no_comparison", "no comparison",
                       ifelse(nzchar(same), same, "no other subject"))))
}

.m9_wf_loss_gain <- function(set) {
  x <- set$loss_gain
  if (is.null(x) || !identical(x$settings, set$settings)) stop("Submit the strain turnover settings first.", call. = FALSE)
  x
}

#' What happens to each species of a subject between two visits
#' @description Every subject and species with a strain profile at either visit falls in one of five groups. The species is
#' detected at both visits and the two profiles can be compared: the strain is **retained** when their distance is
#' within the same-strain cutoff and **replaced** when it is not (Valles-Colomer et al. 2023; Ansorge et al. 2026).
#' The species is detected at both visits but the profiles share less than the minimum strict overlap:
#' **not assessable**, left out of the rates and reported on its own (Podlesny et al. 2022; Lou et al. 2021).
#' A strain profile at one visit only: the strain is **no longer detected** or **newly detected** at the later visit
#' (similar to "strain vanishing" in Ansorge et al. 2026). The species may still be present.
#' Detected means that Meteor2 wrote a strain profile for it in that sample,
#' so a species profiled in a single sample counts too, although it has no comparison table.
#' Nothing here is adjusted for differences in sequencing depth, and nothing is tested: a strain that is no longer
#' detected may also have fallen below the depth needed to profile it.
#' @param before,after The two visits (before the earlier one in the visit order).
#' @return Named character vector: subjects (compared), left_out (subjects without a sample or a strain profile at a
#' visit, with the reason), lost, gained, retained, replaced, comparable (retained plus replaced), unassessable,
#' retention (retained of the comparable), before, after.
M9ComputeLossGain <- function(before, after) {
  set <- .m9_wf_get(); .m9_wf_need(set, "classified"); s <- set$settings; md <- set$bundle$metadata
  for (v in list(before, after)) {
    if (length(v) != 1L || is.na(v) || !v %in% s$order) stop("Unknown visit: ", paste(v, collapse = ", "), ".", call. = FALSE)
  }
  if (identical(before, after)) stop("Choose two different visits.", call. = FALSE)
  if (match(before, s$order) > match(after, s$order)) {
    stop("The before visit must come before the after visit in the visit order.", call. = FALSE)
  }
  detected <- .m9_wf_detected_keys(set)
  at.visit <- lapply(c(before, after), function(v) {
    at <- md[md$timepoint == v, , drop = FALSE]
    if (anyDuplicated(at$subject_id)) {
      stop("Visit ", v, " has more than one sample for subject(s) ", .m9_wf_some(at$subject_id[duplicated(at$subject_id)]),
           "; choose visits with one sample per subject.", call. = FALSE)
    }
    stats::setNames(at$sample_id, at$subject_id)
  })
  subjects <- sort(unique(c(names(at.visit[[1L]]), names(at.visit[[2L]]))))
  a <- unname(at.visit[[1L]][subjects]); b <- unname(at.visit[[2L]][subjects])
  # a sample with no strain profile at all cannot tell a strain that has gone from one that was never profiled
  profiled <- unique(sub("^[^\t]*\t", "", detected))
  gap <- function(x, visit) ifelse(is.na(x), paste("no sample at", visit),
                                   ifelse(x %in% profiled, "", paste("no strain profile at", visit)))
  why <- apply(cbind(gap(a, before), gap(b, after)), 1L, function(w) paste(w[nzchar(w)], collapse = " and "))
  out <- nzchar(why)
  if (all(out)) stop("No subject has a strain profile at both ", before, " and ", after, ".", call. = FALSE)
  left <- paste0(subjects[out], " (", why[out], ")", recycle0 = TRUE)
  subjects <- subjects[!out]; a <- a[!out]; b <- b[!out]

  cls <- set$classified
  pair <- stats::setNames(cls$status, paste(cls$msp_name, .m9_strain_key(cls$sample1, cls$sample2), sep = "\t"))
  cov <- .m9_wf_profile_coverage(set); key <- function(m, x) paste(m, x, sep = "\t")
  universe <- .m9_wf_species_universe(set); labels <- universe$labels
  all <- do.call(rbind, lapply(universe$ids, function(m) {
    da <- key(m, a) %in% detected; db <- key(m, b) %in% detected
    k <- which(da | db)
    if (!length(k)) return(NULL)
    st <- unname(.m9_wf_or(pair[key(m, .m9_strain_key(a[k], b[k]))], "not_assessed"))
    outcome <- ifelse(da[k] & db[k],
                      ifelse(st == "same_strain", "retained",
                             ifelse(st == "different_strain", "replaced", "not_assessable")),
                      ifelse(da[k], "lost", "gained"))
    data.frame(outcome = outcome, msp_name = m, subject = subjects[k],
               sample = ifelse(outcome == "gained", b[k], a[k]),
               before = unname(cov[key(m, a[k])]), after = unname(cov[key(m, b[k])]),
               detected_before = da[k], detected_after = db[k], stringsAsFactors = FALSE)
  }))
  if (is.null(all)) {
    all <- data.frame(outcome = character(), msp_name = character(), subject = character(), sample = character(),
                      before = numeric(), after = numeric(), detected_before = logical(), detected_after = logical())
  }
  ev <- all[all$outcome %in% c("lost", "gained"), , drop = FALSE]
  ev$change <- ev$outcome
  ev$species <- unname(labels[ev$msp_name]); ev$strain <- rep("", nrow(ev))
  ev$n <- rep(NA_integer_, nrow(ev)); ev$same <- rep("", nrow(ev)); ev$reason <- rep("", nrow(ev))

  # Strain names: Meteor2 names no strains. The samples of a species that form one complete-linkage group share one
  # name, numbered in subject order over the strains no longer detected and newly detected.
  sums <- list()
  for (m in unique(ev$msp_name)) {
    i <- which(ev$msp_name == m); i <- i[order(match(ev$subject[i], subjects))]
    sm <- unique(ev$sample[i])
    q <- cls[cls$msp_name == m & cls$sample1 %in% sm & cls$sample2 %in% sm, , drop = FALSE]
    g <- .m9_wf_strain_groups(sm, q, s$cutoff)
    ev$strain[i] <- paste0(m, "-S", match(g[ev$sample[i]], unique(g[ev$sample[i]])))
    st <- stats::setNames(q$status, .m9_strain_key(q$sample1, q$sample2))
    status <- function(u, v) unname(st[.m9_strain_key(u, v)])
    for (k in intersect(c("lost", "gained"), ev$change[i])) {
      r <- i[ev$change[i] == k]
      z <- .m9_wf_shared_change(ev[r, ], status, g)
      ev$n[r] <- z$subjects; ev$same[r] <- z$same; ev$reason[r] <- z$reason
      sums[[length(sums) + 1L]] <- data.frame(change = k, msp_name = m, species = ev$species[r[1L]],
                                              n = length(r), same = z$most, stringsAsFactors = FALSE)
    }
  }
  sums <- if (length(sums)) do.call(rbind, sums) else data.frame(change = character(), msp_name = character(),
    species = character(), n = integer(), same = integer(), stringsAsFactors = FALSE)
  name <- .m9_wf_or(sums$species, sums$msp_name)
  sums <- sums[order(-pmax(sums$n, 1L), -sums$same, tolower(name), sums$msp_name), , drop = FALSE]
  ev <- ev[order(match(paste(ev$change, ev$msp_name), paste(sums$change, sums$msp_name)),
                 match(ev$subject, subjects)), , drop = FALSE]
  count <- function(w) as.integer(table(factor(all$subject[all$outcome == w], levels = subjects)))
  per <- data.frame(subject = subjects, species_lost = count("lost"), species_gained = count("gained"),
                    strain_retained = count("retained"), strain_replaced = count("replaced"),
                    not_assessable = count("not_assessable"), stringsAsFactors = FALSE)
  set$loss_gain <- list(settings = s, before = before, after = after, events = ev, species = sums, subjects = per,
                        all = all)
  .m9_wf_put(set)

  for (k in c("lost", "gained")) {
    x <- ev[ev$change == k, , drop = FALSE]
    seen <- if (k == "lost") before else after
    y <- data.frame(species = x$species, msp_name = x$msp_name, strain = x$strain, subject = x$subject,
                    coverage = if (k == "lost") x$before else x$after, as.character(x$n),
                    .m9_wf_same_text(x$same, x$reason, s$overlap), stringsAsFactors = FALSE)
    names(y)[5:7] <- c(paste0("coverage_", seen, "_pct"),
                       paste0("subjects_in_which_a_strain_of_this_species_is_", if (k == "lost") "no_longer" else "newly", "_detected"),
                       "with_the_same_strain")
    .m9_wf_write(y, paste0("strains_", if (k == "lost") "no_longer" else "newly", "_detected.csv"))
  }
  .m9_wf_write(stats::setNames(per, c("subject", paste0("strains_no_longer_detected_at_", after),
                                      paste0("strains_newly_detected_at_", after),
                                      "strain_retained", "strain_replaced", "not_assessable")),
               "strain_subject_outcomes.csv")
  able <- sum(per$strain_retained) + sum(per$strain_replaced)
  c(subjects = as.character(nrow(per)), left_out = .m9_wf_some(left), lost = as.character(sum(per$species_lost)),
    gained = as.character(sum(per$species_gained)), retained = as.character(sum(per$strain_retained)),
    replaced = as.character(sum(per$strain_replaced)), comparable = as.character(able),
    unassessable = as.character(sum(per$not_assessable)),
    retention = if (able) trimws(.m9_wf_fmt(sum(per$strain_retained) / able)) else "",
    before = before, after = after)
}

#' Table of the strains no longer detected or newly detected, for the page
#' @param change "lost" (no longer detected at the later visit) or "gained" (newly detected there).
#' @return Data frame of character columns: species, msp_name, subject, strain, before, after (coverage of the
#' profile, in %, or "not detected"), subjects (how many subjects the strain changed in), same (the subjects
#' carrying the same strain, or why this one could not be compared).
M9GetLossGainTable <- function(change = "lost") {
  set <- .m9_wf_get(); x <- .m9_wf_loss_gain(set)$events
  x <- x[x$change == match.arg(change, c("lost", "gained")), , drop = FALSE]
  pct <- function(v, det) ifelse(!det, "not detected", ifelse(is.na(v), "", formatC(v, digits = 1L, format = "f")))
  data.frame(species = .m9_wf_or(x$species, ""), msp_name = x$msp_name, subject = x$subject, strain = x$strain,
             before = pct(x$before, x$detected_before), after = pct(x$after, x$detected_after),
             subjects = as.character(x$n), same = .m9_wf_same_text(x$same, x$reason, set$settings$overlap),
             stringsAsFactors = FALSE)
}

# One plot of the loss and gain figure: horizontal bars, the first row on top. d: label, n, same (NULL: one bar per
# row, with its number); fill: the colours, named by their legend text.
.m9_wf_loss_gain_bars <- function(d, title, xlab, fill, most, italic = FALSE) {
  d$row <- factor(seq_len(nrow(d)), levels = rev(seq_len(nrow(d))))
  whole <- names(fill)[1L]
  plt <- ggplot2::ggplot(d, ggplot2::aes(y = row)) +
    ggplot2::geom_col(ggplot2::aes(x = n, fill = whole), width = 0.68)
  if (length(fill) > 1L) {
    inner <- names(fill)[2L]
    plt <- plt + ggplot2::geom_col(ggplot2::aes(x = same, fill = inner), width = 0.34)
  } else {
    plt <- plt + ggplot2::geom_text(ggplot2::aes(x = n, label = n), hjust = -0.4, size = 3.2, colour = "grey20")
  }
  plt + ggplot2::scale_fill_manual(values = fill, breaks = names(fill), limits = names(fill)) +
    ggplot2::scale_x_continuous(limits = c(0, most * 1.1), expand = c(0, 0),
                                breaks = function(l) { b <- pretty(c(0, most), 5L); b[b == round(b) & b <= most] }) +
    ggplot2::scale_y_discrete(labels = stats::setNames(d$label, seq_len(nrow(d)))) +
    ggplot2::labs(title = title, x = xlab, y = NULL, fill = NULL) +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1L)) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 13, face = "bold"), plot.title.position = "plot",
                   panel.grid.major.y = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(face = if (italic) "italic" else "plain"),
                   legend.position = "bottom", legend.justification = "left", legend.key.size = grid::unit(12, "pt"),
                   legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.margin = ggplot2::margin(-4, 0, 0, 0))
}

#' Plot: strains no longer detected and newly detected, per subject and across subjects
#' @description Four plots, no longer detected on the left and newly detected on the right. Top: the same subjects
#' in the same order. Bottom: the species whose strain changed in two or more subjects, at most 20 on each side, with the
#' subjects among them that carry the same strain.
#' @param direction "lost" or "gained": what ranks the subjects.
#' @param top Most subjects shown.
M9PlotLossGain <- function(imgName, format = "png", dpi = 72, direction = "lost", top = 20L) {
  x <- .m9_wf_loss_gain(.m9_wf_get()); direction <- match.arg(direction, c("lost", "gained"))
  col <- list(lost = c("#FFC0CB", "#CD1076"), gained = c("#56B4E9", "#3A5FCD"))
  gone <- list(lost = "no longer detected", gained = "newly detected")
  short <- function(v, n) ifelse(nchar(v) > n, paste0(substr(v, 1L, n - 3L), "..."), v)
  p <- x$subjects; first <- p[[paste0("species_", direction)]]
  p <- utils::head(p[order(-first, -(p$species_lost + p$species_gained - first), p$subject), , drop = FALSE], top)
  sp <- lapply(c(lost = "lost", gained = "gained"), function(k) {
    y <- utils::head(x$species[x$species$change == k & x$species$n > 1L, , drop = FALSE], 20L)
    name <- .m9_wf_or(y$species, y$msp_name); twice <- name %in% name[duplicated(name)]
    y$label <- ifelse(twice, paste0(short(name, 18L), " (", y$msp_name, ")"), short(name, 30L))
    y
  })
  # one scale for each row of plots, so that lost and gained can be compared
  most.p <- max(1L, p$species_lost, p$species_gained); most.s <- max(1L, sp$lost$n, sp$gained$n)
  plots <- c(lapply(c("lost", "gained"), function(k) {
    d <- data.frame(label = short(p$subject, 16L), n = p[[paste0("species_", k)]], stringsAsFactors = FALSE)
    .m9_wf_loss_gain_bars(d, paste0(if (k == "lost") "1" else "2", ". Strains ", gone[[k]], ", per subject"),
                          "Number of strains", stats::setNames(col[[k]][1L], paste("Strains", gone[[k]])), most.p)
  }), lapply(c("lost", "gained"), function(k) {
    title <- paste0(if (k == "lost") "3" else "4", ". Species with a strain ", gone[[k]], " in several subjects")
    if (!nrow(sp[[k]])) {
      return(ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = "No species in 2 or more subjects.") +
               ggplot2::labs(title = title) + ggplot2::theme_void(base_size = 12) +
               ggplot2::theme(plot.title = ggplot2::element_text(size = 13, face = "bold")))
    }
    .m9_wf_loss_gain_bars(sp[[k]], title, "Number of subjects",
                          stats::setNames(col[[k]], c(paste("Subjects in which a strain of this species is", gone[[k]]),
                                                      "Subjects among them carrying the same strain")), most.s, TRUE)
  }))
  # heights in inches: every bar of the figure is equally thick, so a plot with fewer rows is shorter, not thicker;
  # all bars get thinner when one plot has many. A discrete axis of n values is n + 0.2 rows high
  rows <- c(nrow(p), nrow(p), nrow(sp$lost), nrow(sp$gained)); most <- max(rows)
  thick <- if (most > 30L) 0.21 else if (most > 12L) 0.25 else 0.32
  h <- function(n, legend) 1.1 + 0.22 * legend + (max(1L, n) + 0.2) * thick
  hp <- h(nrow(p), 1L); hs <- c(h(nrow(sp$lost), 2L), h(nrow(sp$gained), 2L)); W <- 1000 / 72; H <- hp + 0.2 + max(hs)
  .m9_wf_device(imgName, format, dpi, W, H)
  on.exit(grDevices::dev.off(), add = TRUE)
  grid::grid.newpage()
  g <- lapply(plots, ggplot2::ggplotGrob)
  # the same room for the row labels in all four plots: the bars start at the same place in the plots above each other,
  # and equal bars are equally long on both sides
  if (length(unique(lengths(lapply(g, `[[`, "widths")))) == 1L) {
    wide <- do.call(grid::unit.pmax, lapply(g, `[[`, "widths"))
    for (i in 1:4) g[[i]]$widths <- wide
  }
  for (i in which(rows > 0L)) {   # the room left over goes below the legend, so that plots side by side start at the same line
    g[[i]]$heights[g[[i]]$layout$t[g[[i]]$layout$name == "panel"]] <- grid::unit((rows[i] + 0.2) * thick, "in")
    g[[i]]$heights[length(g[[i]]$heights)] <- grid::unit(1, "null")
  }
  heights <- c(hp, hp, hs); tops <- c(H, H, H - hp - 0.2, H - hp - 0.2); left <- c(0, W / 2, 0, W / 2)
  for (i in 1:4) {
    grid::pushViewport(grid::viewport(x = left[i], y = tops[i], width = W / 2 - 0.15, height = heights[i],
                                      just = c("left", "top"), default.units = "inches"))
    grid::grid.draw(g[[i]])
    grid::popViewport()
  }
  "OK"
}

# Statistics of strain turnover. Strains no longer detected and strains newly detected are different strains: they are never
# merged in one test or plot. Detected is the definition of M9ComputeLossGain: Meteor2 wrote a strain profile.
# The two methods, named as in the MaAsLin2 menu (MultipleRegression.xhtml) and fitted with the same functions as there.
.m9_wf_turnover_words <- c(lost = "no longer detected", gained = "newly detected")
.m9_wf_loss_gain_methods <- c(LM = "Linear Model(LM)", NEGBIN = "Negative Binomial Model(NEGBIN)")

# Paired before/after test with the sequencing depth inside: strains ~ visit + log2(total reads of the sample) + (1 | subject).
# The subject is the blocking factor (random effect). The visit effect, at the same total reads, is tested against no change.
# LM: lmerTest::lmer, Satterthwaite degrees of freedom; the effect is a number of strains (fewer strains is given as a positive number).
# NEGBIN: glmmTMB::glmmTMB, nbinom2, Wald test; the effect is the average after as % of the average before.
# adjust = FALSE: the same model without the reads (for LM this is the paired t-test, unless the subjects do not differ at all).
# NULL with fewer than `least` subjects. status: "ok", or "not_converged" with no estimate at all.
# adjusted: the average after, at the reads of the before visit.
.m9_wf_paired_model <- function(before, after, reads.before, reads.after, subject, method = "LM", sign = 1, adjust = TRUE, least = 5L) {
  n <- length(before)
  if (n < least) return(NULL)
  d <- data.frame(strains = c(before, after), visit = rep(0:1, each = n), subject = factor(rep(subject, 2L)),
                  reads = log2(c(reads.before, reads.after)))
  d$reads <- d$reads - mean(d$reads)
  ratio <- log2(reads.after / reads.before); vary <- diff(range(ratio)) > 1e-9
  f <- if (adjust && vary) strains ~ visit + reads + (1 | subject) else strains ~ visit + (1 | subject)
  bad <- FALSE; quiet <- function(w) { bad <<- TRUE; invokeRestart("muffleWarning") }
  none <- list(status = "not_converged", effect = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_, before = mean(before), adjusted = NA_real_)
  if (adjust && !vary && abs(ratio[1L]) > 1e-9) return(none)   # the reads change by the same factor in every subject
  if (method == "LM") {
    m <- tryCatch(withCallingHandlers(suppressMessages(lmerTest::lmer(f, d)), warning = quiet), error = function(e) NULL)
    if (is.null(m) || bad) return(none)
    k <- stats::coef(summary(m))["visit", ]; ci <- sort(sign * (k[["Estimate"]] + c(-1, 1) * stats::qt(0.975, k[["df"]]) * k[["Std. Error"]]))
    r <- list(status = "ok", effect = sign * k[["Estimate"]], low = ci[1L], high = ci[2L], p = k[["Pr(>|t|)"]], before = mean(before),
              adjusted = mean(before) + k[["Estimate"]])
  } else {
    m <- tryCatch(withCallingHandlers(glmmTMB::glmmTMB(f, d, family = glmmTMB::nbinom2(link = "log")), warning = quiet), error = function(e) NULL)
    if (is.null(m) || bad || m$fit$convergence != 0 || !isTRUE(m$sdr$pdHess)) return(none)
    k <- summary(m)$coefficients$cond["visit", ]; ci <- 100 * exp(k[["Estimate"]] + c(-1, 1) * stats::qnorm(0.975) * k[["Std. Error"]])
    r <- list(status = "ok", effect = 100 * exp(k[["Estimate"]]), low = ci[1L], high = ci[2L], p = k[["Pr(>|z|)"]], before = mean(before),
              adjusted = mean(before) * exp(k[["Estimate"]]))
  }
  if (all(is.finite(unlist(r[-1L])))) r else none
}

# Can this metadata column be the subject of the comparison? "OK", or the message for the page.
.m9_wf_check_subject <- function(md, column, before, after) {
  if (length(column) != 1L || is.na(column) || !column %in% names(md)) return("Select the metadata column with the SubjectID.")
  a <- md[md$timepoint == before, ]; b <- md[md$timepoint == after, ]; u <- as.character(a[[column]]); w <- as.character(b[[column]])
  if (anyNA(c(u, w)) || anyDuplicated(u) || anyDuplicated(w) || !length(intersect(u, w)))
    return(sprintf("%s cannot be the SubjectID: each subject needs one sample at %s and one sample at %s.", column, before, after))
  # The strains were counted between the samples of one subject_id: another column has to pair the same samples.
  if (!identical(match(u, w), match(a$subject_id, b$subject_id)))
    return(sprintf("%s cannot be the SubjectID: it does not pair the same samples as subject_id.", column))
  "OK"
}

# Can this metadata column be the total reads of these samples? "OK", or the message for the page, which names the samples.
.m9_wf_check_reads <- function(md, column, samples) {
  if (length(column) != 1L || is.na(column) || !column %in% names(md)) return("Select the metadata column with the total reads.")
  v <- suppressWarnings(as.numeric(as.character(md[[column]][match(samples, md$sample_id)])))
  bad <- !is.finite(v) | v <= 0
  if (any(bad)) return(sprintf("%s cannot be the total reads: every compared sample needs a number above 0. Check %s.", column, .m9_wf_some(samples[bad])))
  "OK"
}

#' Columns of the sample metadata, for the SubjectID and total reads menus
M9GetMetadataColumns <- function() names(.m9_wf_get()$bundle$metadata)

#' The metadata column to start with for the total reads
#' @return total_reads or total_read_count (Meteor2) when the metadata has it, otherwise "".
M9GetLossGainReadsColumn <- function() {
  x <- M9GetMetadataColumns(); y <- x[tolower(x) %in% c("total_reads", "total_read_count")]
  if (length(y)) y[1L] else ""
}

#' Test of the strains no longer detected and newly detected between two visits
#' @description Two paired before/after tests, with the total reads as a required covariate; the same model without the reads
#' is given next to each. No longer detected: the strains detected before, against those of them still detected after. Newly
#' detected: the strains already detected before, against all strains detected after. A strain is detected at both visits when
#' it is retained, replaced or not assessable. Runs after M9ComputeLossGain, on its subjects and visits.
#' @param method "LM" (linear mixed model) or "NEGBIN" (negative binomial mixed model).
#' @param subject Metadata column that identifies the subject (blocking factor).
#' @param reads.column Metadata column with the total reads of each sample.
#' @return Named character vector: subjects, before, after, method, method_name, failed (which strains have no adjusted
#' result because the model did not converge, or "").
M9ComputeLossGainStats <- function(method = "LM", subject = "subject_id", reads.column) {
  if (length(method) != 1L || !method %in% names(.m9_wf_loss_gain_methods)) stop("Choose a statistical method from the list.", call. = FALSE)
  package <- c(LM = "lmerTest", NEGBIN = "glmmTMB")[[method]]
  if (!requireNamespace(package, quietly = TRUE)) stop("This statistical method needs the R package ", package, ".", call. = FALSE)
  set <- .m9_wf_get(); x <- .m9_wf_loss_gain(set); per <- x$subjects; md <- set$bundle$metadata
  if ((ok <- .m9_wf_check_subject(md, subject, x$before, x$after)) != "OK") stop(ok, call. = FALSE)
  id <- function(v) { at <- md[md$timepoint == v, ]; at$sample_id[match(per$subject, at$subject_id)] }
  a <- id(x$before); b <- id(x$after)
  if ((ok <- .m9_wf_check_reads(md, reads.column, c(a, b))) != "OK") stop(ok, call. = FALSE)
  reads <- stats::setNames(as.numeric(as.character(md[[reads.column]][match(c(a, b), md$sample_id)])), c(a, b))
  both <- per$strain_retained + per$strain_replaced + per$not_assessable
  d <- data.frame(subject = per$subject, reads_before = unname(reads[a]), reads_after = unname(reads[b]), before = both + per$species_lost,
                  both = both, after = both + per$species_gained, lost = per$species_lost, gained = per$species_gained)
  who <- as.character(md[[subject]][match(a, md$sample_id)])
  st <- lapply(c(adjusted = TRUE, unadjusted = FALSE), function(adjust)
    list(lost = .m9_wf_paired_model(d$before, d$both, d$reads_before, d$reads_after, who, method, -1, adjust),
         gained = .m9_wf_paired_model(d$both, d$after, d$reads_before, d$reads_after, who, method, 1, adjust)))
  set$loss_gain$stats <- list(subjects = d, tests = st, method = method, subject = subject, reads = reads.column); .m9_wf_put(set)
  y <- d
  names(y) <- c("subject", paste0("total_reads_", c(x$before, x$after)), paste0("strains_detected_at_", x$before), "strains_detected_at_both",
                paste0("strains_detected_at_", x$after), "strains_no_longer_detected", "strains_newly_detected")
  .m9_wf_write(y, "strain_turnover_reads_and_strains.csv")
  .m9_wf_write(do.call(rbind, lapply(c("lost", "gained"), function(k) do.call(rbind, lapply(names(st), function(how) {
    t <- st[[how]][[k]]; v <- function(i) if (is.null(t)) NA_real_ else signif(t[[i]], 6L)
    data.frame(strains = .m9_wf_turnover_words[[k]], adjustment = if (how == "adjusted") "adjusted for total reads" else "without adjustment",
               method = .m9_wf_loss_gain_methods[[method]], subject_column = subject, subjects = nrow(d), average_before = v("before"), average_after = v("adjusted"),
               effect = if (method == "LM") "average change (strains)" else "average after as % of average before",
               estimate = v("effect"), ci95_low = v("low"), ci95_high = v("high"), p_value = if (is.null(t)) NA_real_ else signif(t$p, 4L),
               result = if (is.null(t)) "too few subjects, no test" else if (t$status == "ok") "ok" else "the model did not converge, no result",
               model = paste0("strains ~ visit + ", if (how == "adjusted") "log2(total reads) + ", "(1 | ", subject, ")"), reads_column = reads.column)
  })))), "strain_turnover_statistics.csv")
  failed <- names(Filter(function(t) !is.null(t) && t$status != "ok", st$adjusted))
  c(subjects = as.character(nrow(d)), before = x$before, after = x$after, method = method, method_name = .m9_wf_loss_gain_methods[[method]],
    failed = paste(.m9_wf_turnover_words[failed], collapse = " and "))
}

.m9_wf_num <- function(v, k = 1L) formatC(v, digits = k, format = "f")   # a plain minus: any other is lost on the way to the page
.m9_wf_stats_theme <- function() ggplot2::theme_bw(base_size = 12) +
  ggplot2::theme(plot.title = ggplot2::element_text(size = 13, face = "bold"), plot.title.position = "plot",
                 panel.grid.minor = ggplot2::element_blank(), legend.position = "bottom", legend.justification = "left", legend.key.size = grid::unit(13, "pt"),
                 legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.margin = ggplot2::margin(-4, 0, 0, 0))

# Two plots side by side, equally large.
.m9_wf_pair <- function(plots, imgName, format, dpi, W, H) {
  .m9_wf_device(imgName, format, dpi, W, H); on.exit(grDevices::dev.off(), add = TRUE)
  grid::grid.newpage(); g <- lapply(plots, ggplot2::ggplotGrob); g[[1L]]$widths <- g[[2L]]$widths <- grid::unit.pmax(g[[1L]]$widths, g[[2L]]$widths)
  for (i in 1:2) {
    grid::pushViewport(grid::viewport(x = c(0, W / 2)[i], y = H, width = W / 2 - 0.15, height = H, just = c("left", "top"), default.units = "inches"))
    grid::grid.draw(g[[i]]); grid::popViewport()
  }
  "OK"
}

#' Plot: strains per subject before and after, and the average of the test
#' @description Light lines: the observed values, one line per subject. Dark line: the average, adjusted for total reads.
#' Left: the strains detected before, and those still detected after. Right: the strains already detected before, and all
#' strains after.
M9PlotLossGainAverage <- function(imgName, format = "png", dpi = 72) {
  x <- .m9_wf_loss_gain(.m9_wf_get()); d <- x$stats$subjects; n <- nrow(d); most <- max(1, d$before, d$after)
  col <- list(lost = c("#FFC0CB", "#CD1076"), gained = c("#56B4E9", "#3A5FCD"))
  plots <- lapply(c("lost", "gained"), function(k) {
    v <- if (k == "lost") c("before", "both") else c("both", "after")
    at <- if (k == "lost") c("Detected before", "Still detected after") else c("Already detected before", "Detected after")
    e <- data.frame(subject = rep(d$subject, 2L), x = rep(1:2, each = n), y = c(d[[v[1L]]], d[[v[2L]]]))
    t <- x$stats$tests$adjusted[[k]]
    fails <- !is.null(t) && t$status != "ok"      # no average line: there is no result to show
    m <- data.frame(x = 1:2, y = if (is.null(t)) c(mean(d[[v[1L]]]), mean(d[[v[2L]]])) else c(t$before, t$adjusted))
    who <- c("Observed value, one line per subject", if (fails) "No adjusted average: the model did not converge" else
      paste0("Average of the ", n, " subjects, ", if (is.null(t)) "not adjusted for total reads" else "adjusted for total reads"))
    if (fails) m$y <- NA_real_
    ggplot2::ggplot(e, ggplot2::aes(x, y)) +
      ggplot2::geom_line(ggplot2::aes(group = subject, colour = who[1L]), linewidth = 0.8) +
      ggplot2::geom_point(shape = 21, fill = col[[k]][1L], colour = "grey20", stroke = 0.4, size = 5, alpha = 0.6) +
      ggplot2::geom_line(data = m, ggplot2::aes(colour = who[2L]), linewidth = 1.8, na.rm = TRUE) +
      ggplot2::geom_point(data = m, colour = col[[k]][2L], size = 6.5, alpha = 0.6, na.rm = TRUE) +
      ggplot2::geom_text(data = m, ggplot2::aes(label = .m9_wf_num(y), hjust = c(1.6, -0.6)), size = 4, fontface = "bold", colour = col[[k]][2L], na.rm = TRUE) +
      ggplot2::scale_colour_manual(values = stats::setNames(if (fails) c(col[[k]][1L], NA) else col[[k]], who), breaks = who, na.value = NA) + ggplot2::guides(colour = ggplot2::guide_legend(ncol = 1L)) +
      ggplot2::scale_x_continuous(limits = c(0.5, 2.5), breaks = 1:2, labels = paste0(at, "\n(", c(x$before, x$after), ")")) +
      ggplot2::scale_y_continuous(limits = c(0, most * 1.05), expand = ggplot2::expansion(c(0.03, 0))) +
      ggplot2::labs(title = paste0(if (k == "lost") "1" else "2", ". Strains ", .m9_wf_turnover_words[[k]]), x = NULL, y = "Number of strains", colour = NULL) +
      .m9_wf_stats_theme() + ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(size = 12, colour = "grey20"))
  })
  .m9_wf_pair(plots, imgName, format, dpi, 720 / 72, 5.4)
}

#' Table of the test results, for the page
#' @return Data frame of character columns: strains, adjusted, subjects, before, after, change, ci, p_value.
M9GetLossGainStatsTable <- function() {
  x <- .m9_wf_loss_gain(.m9_wf_get())$stats; how <- c(Yes = "adjusted", No = "unadjusted"); lm <- x$method == "LM"
  do.call(rbind, lapply(c("lost", "gained"), function(k) do.call(rbind, lapply(names(how), function(a) {
    t <- x$tests[[how[[a]]]][[k]]; ok <- !is.null(t) && t$status == "ok"
    f <- function(i) if (!ok) "" else if (lm) .m9_wf_num(t[[i]]) else paste0(.m9_wf_num(t[[i]], 0L), "%")
    data.frame(strains = c(lost = "No longer detected", gained = "Newly detected")[[k]], adjusted = a, subjects = as.character(nrow(x$subjects)), before = if (is.null(t)) "" else .m9_wf_num(t$before),
               after = if (ok) .m9_wf_num(t$adjusted) else "", change = f("effect"), ci = if (ok) paste(f("low"), "to", f("high")) else "",
               p_value = if (is.null(t)) "too few subjects" else if (ok) .m9_wf_p(t$p) else "did not converge", stringsAsFactors = FALSE)
  }))))
}

#' Strain persistence between consecutive visits of the visit order
#' @return Named numeric vector: transitions, assessed (subject-species-transition comparisons assessed),
#' persisted (of those, same strain).
M9ComputePersistence <- function() {
  set <- .m9_wf_get(); p <- .m9_wf_need(set, "classified"); s <- set$settings
  why <- M9GetAvailability()[["persistence"]]
  if (nzchar(why)) stop("Strain persistence: ", why, call. = FALSE)
  x <- M9ComputeStrainPersistence(p, set$bundle$metadata, s$order, matches.only = FALSE, msp.ids = set$ids)
  x$species <- unname(set$labels[x$msp_name])
  x$transition <- paste(x$from, "to", x$to)
  set$persistence <- x
  .m9_wf_put(set)
  .m9_wf_write(x, "strain_persistence.csv")
  c(transitions = length(unique(x$transition)), assessed = sum(x$status != "not_assessed"),
    persisted = sum(x$status == "same_strain"))
}

.m9_wf_persistence_summary <- function(set) {
  x <- .m9_wf_need(set, "persistence")
  if (!nrow(x)) return(data.frame(msp_name = character(), transition = character(), subjects = integer(),
                                  same = integer(), different = integer(), not_assessed = integer(),
                                  assessed = integer(), fraction = numeric()))
  key <- unique(x[c("msp_name", "transition")])
  out <- do.call(rbind, lapply(seq_len(nrow(key)), function(i) {
    y <- x[x$msp_name == key$msp_name[i] & x$transition == key$transition[i], , drop = FALSE]
    data.frame(msp_name = key$msp_name[i], transition = key$transition[i], subjects = nrow(y),
               same = sum(y$status == "same_strain"), different = sum(y$status == "different_strain"),
               not_assessed = sum(y$status == "not_assessed"))
  }))
  out$assessed <- out$same + out$different
  out$fraction <- ifelse(out$assessed > 0, out$same / out$assessed, NA_real_)
  step <- match(out$transition, unique(x$transition))
  out[order(step, -out$assessed, -out$same, out$msp_name), , drop = FALSE]
}

#' Persistence table for the page: species and visit transitions with at least one assessed subject
M9GetPersistenceTable <- function() {
  set <- .m9_wf_get(); x <- .m9_wf_persistence_summary(set)
  x <- x[x$assessed > 0, , drop = FALSE]
  sp <- unname(set$labels[x$msp_name])
  data.frame(msp_name = x$msp_name, species = ifelse(is.na(sp), "", sp),
             transition = x$transition, kept = .m9_wf_of(x$same, x$assessed), fraction = .m9_wf_fmt(x$fraction),
             different = as.character(x$different), not_assessed = as.character(x$not_assessed),
             stringsAsFactors = FALSE)
}

#' Plot: per species, the fraction of assessed subjects that keep their strain between consecutive visits
M9PlotPersistence <- function(imgName, format = "png", dpi = 72, top = 30L) {
  set <- .m9_wf_get(); x <- .m9_wf_persistence_summary(set)
  x <- x[x$assessed > 0, , drop = FALSE]
  keep <- character()
  if (nrow(x)) {
    rank <- stats::aggregate(assessed ~ msp_name, x, sum)
    keep <- utils::head(rank$msp_name[order(-rank$assessed, rank$msp_name)], top)
  }
  x <- x[x$msp_name %in% keep, , drop = FALSE]
  x$species <- factor(.m9_wf_label(set, x$msp_name), levels = rev(.m9_wf_label(set, keep)))
  x$transition <- factor(x$transition, levels = unique(x$transition))
  w <- min(16, 4 + 3.2 * max(1L, nlevels(x$transition)))
  .m9_wf_device(imgName, format, dpi, w, max(4, 1.8 + 0.28 * length(keep)))
  on.exit(grDevices::dev.off(), add = TRUE)
  if (!nrow(x)) return(.m9_wf_empty_plot("No subject was assessed at consecutive visits."))
  plt <- ggplot2::ggplot(x, ggplot2::aes(x = fraction, y = species)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = fraction, yend = species), colour = "grey70") +
    ggplot2::geom_point(ggplot2::aes(size = assessed), colour = "#4C78A8", alpha = 0.85) +
    ggplot2::facet_wrap(~transition, nrow = 1L) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) + ggplot2::scale_size_area(max_size = 6) +
    ggplot2::labs(x = "Fraction of assessed subjects keeping the same strain", y = NULL, size = "Assessed subjects") +
    ggplot2::theme_bw(base_size = 12) + ggplot2::theme(legend.position = "bottom")
  print(plt)
  "OK"
}

# Which recipient visit is "after the transplant" and which is the baseline before it. The second
# within-subject visit of the settings when recipients have it; otherwise the last visit of the visit
# order with recipient samples. The baseline is the first within-subject visit when it differs.
.m9_wf_recipient_visits <- function(md, settings, recipient.samples) {
  v <- md$timepoint[md$sample_id %in% recipient.samples]
  post <- if (settings$to %in% v) settings$to else {
    have <- settings$order[settings$order %in% v]
    if (length(have)) have[length(have)] else NA_character_
  }
  pre <- if (!is.na(post) && settings$from %in% v && !identical(settings$from, post)) settings$from else NA_character_
  c(post = post, pre = pre)
}

#' Strain sharing between donors and recipients (pair_id and role columns of the metadata)
#'
#' The summary counts the recipient samples taken after the transplant; samples taken before it are
#' counted separately as the baseline. Each recipient's post-transplant sharing with its own donor is
#' also compared with its sharing with the other donors (M9CompareDonorStrainSharing).
#' @return Named numeric vector: pairs, species (with at least one assessed pair), shared (pair-species with the
#' same strain), assessed (pair-species assessed) - all for the post-transplant visit - then
#' baseline_pairs, baseline_species, baseline_shared, baseline_assessed, and recipients (recipients in
#' the own-donor versus other-donor test).
M9ComputeTransmission <- function() {
  set <- .m9_wf_get(); p <- .m9_wf_need(set, "classified"); s <- set$settings
  md <- set$bundle$metadata
  roles <- .m9_wf_roles(md)
  if (is.null(roles)) {
    stop("Strain transmission needs pair_id and role (donor / recipient) columns in the sample metadata.", call. = FALSE)
  }
  res <- M9ComputeStrainTransmission(p, md, roles[c("pair_id", "sample_id", "role")])
  x <- res$pairs
  x$group <- roles$group[match(x$pair_id, roles$pair_id)]
  x$recipient_subject <- md$subject_id[match(x$sample2, md$sample_id)]
  x$recipient_visit <- md$timepoint[match(x$sample2, md$sample_id)]
  x$species <- unname(set$labels[x$msp_name])
  visits <- .m9_wf_recipient_visits(md, s, unique(x$sample2))
  x$phase <- ifelse(!is.na(visits[["post"]]) & x$recipient_visit == visits[["post"]], "post",
                    ifelse(!is.na(visits[["pre"]]) & x$recipient_visit == visits[["pre"]], "pre", "other"))
  donors <- unique(data.frame(sample_id = roles$sample_id[roles$role == "donor"],
                              donor_id = roles$group[roles$role == "donor"], stringsAsFactors = FALSE))
  rec <- unique(data.frame(sample_id = roles$sample_id[roles$role == "recipient"],
                           donor_id = roles$group[roles$role == "recipient"], stringsAsFactors = FALSE))
  rec <- rec[rec$sample_id %in% x$sample2[x$phase == "post"], , drop = FALSE]
  rec$subject_id <- md$subject_id[match(rec$sample_id, md$sample_id)]
  cmp <- if (nrow(rec)) M9CompareDonorStrainSharing(p, md, donors, rec[c("sample_id", "subject_id", "donor_id")],
                                                    msp.ids = set$ids) else
    list(status = "no_recipient_samples", n_recipients = 0L, median_own = NA_real_, median_other = NA_real_,
         p_value = NA_real_, method = "Paired Wilcoxon signed-rank test (Wilcoxon 1945); one pair of rates per recipient",
         recipients = NULL)
  set$transmission <- x
  set$transmission_test <- c(cmp, list(visits = visits))
  .m9_wf_put(set)
  .m9_wf_write(x, "strain_transmission.csv")
  if (!is.null(cmp$recipients)) .m9_wf_write(cmp$recipients, "strain_transmission_donor_rates.csv")
  count <- function(phase) {
    y <- x[x$phase == phase, , drop = FALSE]; a <- y[y$status != "not_assessed", , drop = FALSE]
    c(pairs = length(unique(y$pair_id)), species = length(unique(a$msp_name)),
      shared = sum(a$status == "same_strain"), assessed = nrow(a))
  }
  post <- count("post"); pre <- count("pre")
  c(post, stats::setNames(pre, paste0("baseline_", names(pre))), recipients = cmp$n_recipients)
}

#' The own-donor versus other-donor test of the transmission page
#' @return Named character vector: status, note, n (recipients), first (median rate with the own donor),
#' second (median rate with the other donors), p_value, method, first_label, second_label, plus
#' post_visit and baseline_visit ("" when the metadata has none).
M9GetTransmissionTest <- function() {
  set <- .m9_wf_get(); .m9_wf_need(set, "transmission")
  x <- set$transmission_test
  row <- .m9_wf_rate_row(list(status = x$status, n = x$n_recipients, median_first = x$median_own,
                              median_second = x$median_other, p_value = x$p_value, method = x$method),
                         "own donor", "other donors")
  c(row, post_visit = .m9_wf_or(x$visits[["post"]], ""), baseline_visit = .m9_wf_or(x$visits[["pre"]], ""))
}

#' Transmission table for the page: one row per donor-recipient pair and species with an assessed comparison
M9GetTransmissionTable <- function() {
  set <- .m9_wf_get(); x <- .m9_wf_need(set, "transmission")
  x <- x[x$status != "not_assessed", , drop = FALSE]
  x <- x[order(x$phase != "post", x$status != "same_strain", x$group, x$recipient_subject, x$recipient_visit,
               x$msp_name), , drop = FALSE]
  data.frame(group = x$group, donor = x$sample1, recipient = x$sample2, recipient_subject = x$recipient_subject,
             recipient_visit = x$recipient_visit,
             phase = c(post = "After transplant", pre = "Before transplant", other = "Other visit")[x$phase],
             msp_name = x$msp_name,
             species = ifelse(is.na(x$species), "", x$species),
             status = ifelse(x$status == "same_strain", "Same strain", "Different strain"),
             distance = .m9_wf_fmt(x$distance), overlap = .m9_wf_fmt(x$overlap_noIUPAC_info_pc),
             stringsAsFactors = FALSE)
}

#' Plot: donor-recipient pairs by species, coloured by the strain status
M9PlotTransmission <- function(imgName, format = "png", dpi = 72, top = 40L) {
  set <- .m9_wf_get(); x <- .m9_wf_need(set, "transmission")
  a <- x[x$status != "not_assessed", , drop = FALSE]
  sp <- character()
  if (nrow(a)) {
    m <- table(a$msp_name)
    n <- table(factor(a$msp_name[a$status == "same_strain"], levels = names(m)))
    sp <- utils::head(names(m)[order(-as.integer(n), -as.integer(m), names(m))], top)
  }
  y <- x[x$msp_name %in% sp, , drop = FALSE]
  y$species <- factor(.m9_wf_label(set, y$msp_name), levels = rev(.m9_wf_label(set, sp)))
  y$pair <- sprintf("%s %s\n(donor %s)", y$recipient_subject, y$recipient_visit, y$group)
  y$status <- factor(c(same_strain = "Same strain", different_strain = "Different strain",
                       not_assessed = "Not assessed")[y$status], levels = c("Same strain", "Different strain", "Not assessed"))
  .m9_wf_device(imgName, format, dpi, min(16, 4.5 + 0.9 * length(unique(y$pair))), max(4, 1.8 + 0.28 * length(sp)))
  on.exit(grDevices::dev.off(), add = TRUE)
  if (!nrow(y)) return(.m9_wf_empty_plot("No donor-recipient pair was assessed."))
  plt <- ggplot2::ggplot(y, ggplot2::aes(x = pair, y = species, fill = status)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::scale_fill_manual(values = c("Same strain" = "#D55E00", "Different strain" = "#56B4E9",
                                          "Not assessed" = "grey88"), drop = FALSE) +
    ggplot2::labs(x = "Recipient sample", y = NULL, fill = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom", panel.grid = ggplot2::element_blank())
  print(plt)
  "OK"
}

#' Population structure: does genetic distance separate the two within-subject visits? (PERMANOVA per species,
#' permutations within subjects when subjects repeat)
#' @param permutations Permutations per test.
#' @return Named numeric vector: species (with a raw-distance table), tested (with a PERMANOVA p-value),
#' significant (FDR < 0.05).
M9ComputeStructure <- function(permutations = 999L) {
  set <- .m9_wf_get(); .m9_wf_need(set, "classified"); s <- set$settings
  if (!length(set$bundle$matrices)) stop("The strain ZIP has no raw-distance tables.", call. = FALSE)
  if (!is.numeric(permutations) || length(permutations) != 1L || !permutations %in% c(99, 199, 499, 999, 1999, 4999, 9999)) {
    stop("Choose 99, 199, 499, 999, 1999, 4999 or 9999 permutations.", call. = FALSE)
  }
  md <- set$bundle$metadata
  sub <- md[md$timepoint %in% c(s$from, s$to), , drop = FALSE]
  set.seed(13134L)
  rows <- lapply(names(set$bundle$matrices), function(m) {
    mat <- set$bundle$matrices[[m]]
    ids <- intersect(rownames(mat), sub$sample_id)
    meta <- sub[sub$sample_id %in% ids, , drop = FALSE]
    paired <- any(table(meta$subject_id) > 1L)
    fit <- if (length(ids) < 3L) list(status = "too_few_samples", n_samples = length(ids),
                                      n_subjects = length(unique(meta$subject_id)), results = NULL) else
      M9PerformStrainPermanova(mat[ids, ids, drop = FALSE], meta, "timepoint", paired = paired,
                               permutations = permutations)
    r <- fit$results
    g <- if (!is.null(r)) r[r$term == "group", , drop = FALSE] else r
    got <- !is.null(g) && nrow(g) > 0L
    data.frame(msp_name = m, species = unname(set$labels[m]), design = if (paired) "paired" else "unpaired",
               n_samples = fit$n_samples, n_subjects = fit$n_subjects, status = fit$status,
               F = if (got) g$F[1L] else NA_real_, R2 = if (got) g$R2[1L] else NA_real_,
               p_value = if (got) g[["Pr(>F)"]][1L] else NA_real_, stringsAsFactors = FALSE)
  })
  x <- do.call(rbind, rows)
  x$fdr <- stats::p.adjust(x$p_value, method = "BH", n = sum(!is.na(x$p_value)))
  x$from <- s$from; x$to <- s$to; x$permutations <- permutations
  set$permanova <- x
  .m9_wf_put(set)
  .m9_wf_write(x, "strain_permanova.csv")
  c(species = nrow(x), tested = sum(!is.na(x$p_value)), significant = sum(x$fdr < 0.05, na.rm = TRUE))
}

.m9_wf_permanova_text <- c(ok = "Tested", requires_two_groups = "Not tested: samples from one visit only",
  multiple_samples_per_subject_group = "Not tested: several samples per subject and visit",
  repeated_subjects_require_paired_design = "Not tested: repeated subjects",
  too_few_exchangeable_assignments = "Not tested: too few samples for a permutation test",
  incomplete_distances = "Not tested: missing distances", no_distance_variation = "Not tested: all distances are 0",
  permanova_not_estimable = "Not tested: not estimable", too_few_samples = "Not tested: fewer than 3 samples")

#' Population structure table for the page: tested species first, by p-value
M9GetStructureTable <- function() {
  x <- .m9_wf_need(.m9_wf_get(), "permanova")
  x <- x[order(is.na(x$p_value), x$p_value, -x$n_samples, x$msp_name), , drop = FALSE]
  data.frame(msp_name = x$msp_name, species = ifelse(is.na(x$species), "", x$species), design = x$design,
             samples = as.character(x$n_samples), subjects = as.character(x$n_subjects),
             F = .m9_wf_fmt(x$F), R2 = .m9_wf_fmt(x$R2), p_value = .m9_wf_p(x$p_value), fdr = .m9_wf_p(x$fdr),
             status = unname(.m9_wf_or(.m9_wf_permanova_text[x$status], x$status)), stringsAsFactors = FALSE)
}

#' Species the per-species views can show
#' @param kind "comparison" (species with at least one comparison; those with most same-strain comparisons
#' first once classified), "distance" or "tree".
#' @return Data frame (character): msp_name, label.
M9GetSpeciesChoices <- function(kind = "comparison") {
  set <- .m9_wf_get(); b <- set$bundle
  ids <- switch(kind, comparison = set$ids[set$ids %in% b$pairs$msp_name],
                distance = set$ids[set$ids %in% names(b$matrices)], tree = set$ids[set$ids %in% names(b$trees)],
                stop("Unknown species list.", call. = FALSE))
  if (!is.null(set$classified) && length(ids)) {
    same <- table(factor(set$classified$msp_name[set$classified$status == "same_strain"], levels = ids))
    ids <- ids[order(-as.integer(same), match(ids, set$ids))]
  }
  data.frame(msp_name = ids, label = .m9_wf_label(set, ids), stringsAsFactors = FALSE)
}

.m9_wf_check_species <- function(msp, pool) {
  if (length(msp) != 1L || is.na(msp) || !msp %in% pool) stop("Choose a species from the list.", call. = FALSE)
}

.m9_wf_check_color <- function(color.by) {
  if (length(color.by) != 1L || !color.by %in% M9GetColorColumns()) {
    stop("Choose a metadata column to colour by.", call. = FALSE)
  }
}

.m9_wf_legend <- function(pal, title, outside = FALSE) {
  if (!length(pal)) return(invisible())
  graphics::legend("topleft", legend = names(pal), pt.bg = unname(pal), col = "grey30", pch = 21, pt.cex = 1.4,
                   title = title, title.adj = 0, bty = "n", cex = 0.85, xpd = NA,
                   inset = if (outside) c(1.01, 0) else c(0, 0))
}

#' PCoA of one species' raw (pre-tree) genetic distances, samples coloured by a metadata column
M9PlotStrainPCoA <- function(msp, color.by = "timepoint", imgName, format = "png", dpi = 72) {
  set <- .m9_wf_get(); .m9_wf_check_species(msp, names(set$bundle$matrices)); .m9_wf_check_color(color.by)
  mat <- set$bundle$matrices[[msp]]; md <- set$bundle$metadata
  ok <- rownames(mat)[rowSums(!is.finite(mat)) == 0L]
  mat <- mat[ok, ok, drop = FALSE]
  .m9_wf_device(imgName, format, dpi, 7.5, 6.5)
  on.exit(grDevices::dev.off(), add = TRUE)
  ord <- if (nrow(mat) > 2L && max(mat) > 0) tryCatch(ape::pcoa(stats::as.dist(mat)), error = function(e) NULL) else NULL
  if (is.null(ord) || NCOL(ord$vectors) < 2L) {
    return(.m9_wf_empty_plot("Too few samples with complete, non-zero distances for a PCoA."))
  }
  coord <- ord$vectors
  eig <- ord$values$Eigenvalues
  share <- 100 * eig[1:2] / sum(eig[eig > 0])
  d <- data.frame(sample_id = ok, PCoA1 = coord[ok, 1L], PCoA2 = coord[ok, 2L],
                  group = as.character(md[[color.by]][match(ok, md$sample_id)]))
  plt <- ggplot2::ggplot(d, ggplot2::aes(x = PCoA1, y = PCoA2, colour = group)) +
    ggplot2::geom_point(size = 4, alpha = 0.75) +
    ggplot2::scale_colour_manual(values = .m9_wf_palette(d$group), na.value = "grey65") +
    ggplot2::labs(x = sprintf("PCoA1 (%.1f%%)", share[1L]), y = sprintf("PCoA2 (%.1f%%)", share[2L]), colour = color.by,
                  title = .m9_wf_label(set, msp), caption = "Raw (pre-tree) genetic distances; % of positive inertia") +
    ggplot2::theme_bw(base_size = 12)
  if (nrow(d) <= 20L) {
    plt <- plt + ggplot2::geom_text(ggplot2::aes(label = sample_id), size = 2.6, vjust = -1.1,
                                    colour = "grey35", show.legend = FALSE)
  }
  print(plt)
  "OK"
}

#' Strain-sharing network of one species: samples are nodes, same-strain comparisons are edges
M9PlotNetwork <- function(msp, color.by = "subject_id", imgName, format = "png", dpi = 72) {
  set <- .m9_wf_get(); p <- .m9_wf_need(set, "classified")
  .m9_wf_check_species(msp, set$ids); .m9_wf_check_color(color.by)
  net <- M9PlotStrainNetwork(p, set$bundle$metadata, msp, color.by = color.by, draw = FALSE)
  pal <- .m9_wf_palette(net$nodes$color_group)
  .m9_wf_device(imgName, format, dpi, 8, 7)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(1, 1, 3, 9))
  set.seed(13134L)
  g <- net$graph
  graphics::plot(g, layout = igraph::layout_with_fr(g), vertex.color = igraph::V(g)$color, vertex.size = 9,
                 vertex.label.cex = 0.7, vertex.label.color = "grey15", vertex.label.dist = 1.3, vertex.frame.color = "grey40",
                 edge.color = "#D55E00", edge.width = 2, main = .m9_wf_label(set, msp))
  graphics::mtext(paste0(nrow(net$edges), " same-strain comparison(s) among ", nrow(net$nodes), " samples"),
                  side = 3, line = 0.2, cex = 0.85, col = "grey30")
  .m9_wf_legend(pal, color.by, outside = TRUE)
  "OK"
}

#' Assessed comparisons of one species (same strain first), for the table under the network
M9GetNetworkEdges <- function(msp) {
  set <- .m9_wf_get(); p <- .m9_wf_need(set, "classified"); .m9_wf_check_species(msp, set$ids)
  md <- set$bundle$metadata
  y <- p[p$msp_name == msp & p$status != "not_assessed", , drop = FALSE]
  y <- y[order(y$status != "same_strain", y$distance), , drop = FALSE]
  s <- function(id) md$subject_id[match(id, md$sample_id)]
  v <- function(id) md$timepoint[match(id, md$sample_id)]
  data.frame(sample1 = y$sample1, sample2 = y$sample2,
             subjects = ifelse(s(y$sample1) == s(y$sample2), paste0("same (", s(y$sample1), ")"),
                               paste(s(y$sample1), s(y$sample2), sep = " / ")),
             visits = paste(v(y$sample1), v(y$sample2), sep = " / "),
             status = ifelse(y$status == "same_strain", "Same strain", "Different strain"),
             distance = .m9_wf_fmt(y$distance), overlap = .m9_wf_fmt(y$overlap_noIUPAC_info_pc),
             stringsAsFactors = FALSE)
}

#' The saved strain tree of one species, tips coloured by a metadata column
M9PlotTree <- function(msp, color.by = "subject_id", imgName, format = "png", dpi = 72) {
  set <- .m9_wf_get(); .m9_wf_check_species(msp, names(set$bundle$trees)); .m9_wf_check_color(color.by)
  tr <- M9PlotStrainTree(set$bundle$trees, set$bundle$metadata, msp, color.by = color.by, draw = FALSE)
  pal <- .m9_wf_palette(as.character(tr$tips[[color.by]]))
  n <- length(tr$tree$tip.label)
  .m9_wf_device(imgName, format, dpi, 8, max(5, 1.5 + 0.22 * n))
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(3, 1, 3, 9))
  ape::plot.phylo(tr$tree, tip.color = tr$tip_colors, cex = 0.8, label.offset = 0, no.margin = FALSE,
                  main = .m9_wf_label(set, msp))
  ape::add.scale.bar()
  .m9_wf_legend(pal, color.by, outside = TRUE)
  "OK"
}
