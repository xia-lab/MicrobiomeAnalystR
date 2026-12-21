################################################
### Module 7: HUMAnN result import
###
### Reads HUMAnN gene-family and pathway tables without changing HUMAnN values.
### Community totals and species-stratified rows are retained separately.

.humann_bundle_files <- function(bundle) {
  if (!is.character(bundle) || length(bundle) != 1 || is.na(bundle) || !nzchar(bundle)) {
    stop("bundle must be one folder, ZIP file, or HUMAnN TSV file.")
  }
  if (dir.exists(bundle)) {
    return(list(
      paths = list.files(bundle, pattern = "\\.tsv$", full.names = TRUE, recursive = TRUE),
      temporary = NULL
    ))
  }
  if (!file.exists(bundle)) {
    stop("HUMAnN bundle does not exist: ", bundle)
  }
  if (grepl("\\.tsv$", bundle, ignore.case = TRUE)) {
    return(list(paths = bundle, temporary = NULL))
  }
  if (!grepl("\\.zip$", bundle, ignore.case = TRUE)) {
    stop("bundle must be a HUMAnN results folder, ZIP file, or TSV table.")
  }

  members <- utils::unzip(bundle, list = TRUE)$Name
  members <- members[grepl("\\.tsv$", members, ignore.case = TRUE)]
  normalised <- gsub("\\\\", "/", members)
  unsafe <- startsWith(normalised, "/") |
    grepl("^[A-Za-z]:/", normalised) |
    grepl("(^|/)\\.\\.(/|$)", normalised)
  if (any(unsafe)) {
    stop("The ZIP contains an unsafe file path.")
  }
  if (length(members) == 0) {
    stop("The ZIP contains no TSV tables.")
  }

  extract.dir <- tempfile("humann_bundle_")
  dir.create(extract.dir)
  utils::unzip(bundle, files = members, exdir = extract.dir)
  paths <- list.files(extract.dir, pattern = "\\.tsv$", full.names = TRUE, recursive = TRUE)
  list(paths = paths, temporary = extract.dir)
}

.humann_table_key <- function(feature.type) {
  switch(feature.type,
    pathway_abundance = "pathway.abundance",
    gene_families = "gene.families",
    pathway_coverage = "pathway.coverage",
    stop("Unsupported HUMAnN table: ", feature.type)
  )
}

.humann_table_type <- function(path) {
  name <- tolower(basename(path))
  if (grepl("(_[0-9]+)?_genefamilies([_-][[:alnum:]]+)*\\.tsv$", name, perl = TRUE)) {
    return("gene_families")
  }
  if (grepl("(_[0-9]+)?_pathabundance([_-][[:alnum:]]+)*\\.tsv$", name, perl = TRUE)) {
    return("pathway_abundance")
  }
  if (grepl("(_[0-9]+)?_pathcoverage([_-][[:alnum:]]+)*\\.tsv$", name, perl = TRUE)) {
    return("pathway_coverage")
  }

  header <- tryCatch(
    names(utils::read.delim(path, check.names = FALSE, nrows = 0, quote = "",
                             comment.char = ""))[1],
    error = function(...) NA_character_
  )
  header <- tolower(gsub("^#\\s*", "", header))
  if (is.na(header)) return("")
  if (grepl("gene\\s*famil", header)) return("gene_families")
  if (grepl("pathway.*coverage|coverage.*pathway", header, perl = TRUE)) {
    return("pathway_coverage")
  }
  if (grepl("pathway", header)) return("pathway_abundance")
  ""
}

.humann_unit <- function(text, type) {
  if (type == "pathway_coverage") return("coverage")
  text <- toupper(text)
  if (grepl("CPM", text, fixed = TRUE)) return("CPM")
  if (grepl("RELAB|RELATIVE[_ -]?ABUNDANCE", text, perl = TRUE)) {
    return("relative abundance")
  }
  if (grepl("RPK", text, fixed = TRUE)) return("RPK")
  # Standard unnormalized HUMAnN abundance output is in RPK units.
  "RPK"
}

.humann_sample_name <- function(column, path, type) {
  sample <- sub("_Abundance(?:-[[:alnum:]_-]+)?$", "", column,
                ignore.case = TRUE, perl = TRUE)
  sample <- sub("^Abundance(?:-[[:alnum:]_-]+)?$", "", sample,
                ignore.case = TRUE, perl = TRUE)
  if (nzchar(sample)) return(sample)

  suffix <- switch(
    type,
    gene_families = "(_[0-9]+)?_genefamilies([_-][[:alnum:]]+)*\\.tsv$",
    pathway_abundance = "(_[0-9]+)?_pathabundance([_-][[:alnum:]]+)*\\.tsv$",
    pathway_coverage = "(_[0-9]+)?_pathcoverage([_-][[:alnum:]]+)*\\.tsv$"
  )
  base <- sub(suffix, "", basename(path), ignore.case = TRUE, perl = TRUE)
  if (!nzchar(base) || identical(base, basename(path))) {
    base <- tools::file_path_sans_ext(basename(path))
  }
  base
}

.humann_read_one <- function(path, type) {
  x <- tryCatch(
    utils::read.delim(
      path, check.names = FALSE, quote = "", comment.char = "",
      stringsAsFactors = FALSE, na.strings = c("", "NA")
    ),
    error = function(e) stop("Could not read ", basename(path), ": ", conditionMessage(e))
  )
  if (ncol(x) < 2) {
    stop(basename(path), " must contain a feature column and at least one sample column.")
  }

  feature <- as.character(x[[1]])
  if (anyNA(feature) || any(!nzchar(feature))) {
    stop(basename(path), " contains an empty feature name.")
  }
  if (anyDuplicated(feature)) {
    stop(basename(path), " contains duplicate feature names.")
  }

  value.columns <- colnames(x)[-1]
  sample.names <- vapply(value.columns, .humann_sample_name, character(1),
                         path = path, type = type)
  if (any(!nzchar(sample.names)) || anyDuplicated(sample.names)) {
    stop(basename(path), " has empty or duplicate sample names.")
  }

  values <- lapply(value.columns, function(column) {
    raw <- as.character(x[[column]])
    missing <- is.na(raw) | !nzchar(trimws(raw))
    value <- suppressWarnings(as.numeric(raw))
    bad <- !missing & is.na(value)
    if (any(bad)) {
      stop(basename(path), " contains a non-numeric abundance in column '", column, "'.")
    }
    value[missing] <- 0
    if (any(!is.finite(value)) || any(value < 0)) {
      stop(basename(path), " contains a non-finite or negative abundance.")
    }
    value
  })

  abundance <- do.call(cbind, values)
  rownames(abundance) <- feature
  colnames(abundance) <- sample.names
  storage.mode(abundance) <- "double"

  units <- vapply(value.columns, function(column) {
    .humann_unit(paste(column, basename(path)), type)
  }, character(1))
  if (length(unique(units)) != 1) {
    stop(basename(path), " mixes abundance units across sample columns.")
  }
  list(abundance = abundance, units = unique(units), file = basename(path))
}

.humann_merge_type <- function(paths, type) {
  if (length(paths) == 0) return(NULL)
  tables <- lapply(paths, .humann_read_one, type = type)
  joined <- which(vapply(tables, function(x) ncol(x$abundance) > 1, logical(1)))

  if (length(joined) > 1) {
    stop("More than one joined ", type, " table was supplied. Keep one table per HUMAnN output type.")
  }
  if (length(joined) == 1) {
    selected <- tables[[joined]]
    selected$files <- selected$file
    ignored <- setdiff(vapply(tables, function(x) x$file, character(1)), selected$file)
    messages <- if (length(ignored) > 0) {
      paste0("Used the joined ", type, " table; ignored separate sample tables: ",
             paste(ignored, collapse = ", "))
    } else {
      character(0)
    }
    selected$features <- .humann_feature_map(rownames(selected$abundance))
    selected$validation <- messages
    return(selected)
  }

  sample.names <- unlist(lapply(tables, function(x) colnames(x$abundance)), use.names = FALSE)
  if (anyDuplicated(sample.names)) {
    stop("Separate ", type, " files contain duplicate sample names.")
  }
  units <- unique(vapply(tables, function(x) x$units, character(1)))
  if (length(units) != 1) {
    stop("Separate ", type, " files use different abundance units.")
  }

  feature.names <- unique(unlist(lapply(tables, function(x) rownames(x$abundance)),
                                 use.names = FALSE))
  abundance <- matrix(
    0, nrow = length(feature.names), ncol = length(sample.names),
    dimnames = list(feature.names, sample.names)
  )
  for (table in tables) {
    abundance[rownames(table$abundance), colnames(table$abundance)] <- table$abundance
  }
  list(
    abundance = abundance,
    features = .humann_feature_map(rownames(abundance)),
    units = units,
    files = vapply(tables, function(x) x$file, character(1)),
    validation = character(0)
  )
}

.humann_feature_map <- function(labels) {
  pipe <- regexpr("|", labels, fixed = TRUE)
  stratified <- pipe > 0
  feature <- labels
  taxon <- rep(NA_character_, length(labels))
  feature[stratified] <- substring(labels[stratified], 1, pipe[stratified] - 1)
  taxon[stratified] <- substring(labels[stratified], pipe[stratified] + 1)

  colon <- regexpr(": ", feature, fixed = TRUE)
  has.description <- colon > 0
  feature.id <- feature
  description <- rep(NA_character_, length(labels))
  feature.id[has.description] <- substring(feature[has.description], 1, colon[has.description] - 1)
  description[has.description] <- substring(feature[has.description], colon[has.description] + 2)

  special <- toupper(feature.id) %in% c("UNMAPPED", "READS_UNMAPPED", "UNINTEGRATED", "UNGROUPED")
  data.frame(
    row = labels,
    feature_id = feature.id,
    description = description,
    taxon = taxon,
    stratified = stratified,
    special = special,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

.humann_read_taxonomic_profile <- function(path) {
  if (is.null(path)) return(NULL)
  if (!is.character(path) || length(path) != 1 || is.na(path) || !file.exists(path)) {
    stop("MetaPhlAn species table does not exist.")
  }
  x <- .ctx_read_table(path)
  if (ncol(x) < 2) {
    stop("MetaPhlAn species table must contain a taxon column and sample columns.")
  }
  id.column <- sub("^#", "", colnames(x)[1])
  colnames(x)[1] <- id.column
  abundance <- .ctx_numeric_matrix(x, id.column, "MetaPhlAn species table")
  list(abundance = abundance, units = "relative abundance as supplied", file = basename(path))
}

#' Read HUMAnN result tables for Module 7
#'
#' @description Reads native HUMAnN gene-family, pathway-abundance, and optional
#' pathway-coverage TSV files from a folder, ZIP archive, or single TSV file.
#' It accepts per-sample outputs or HUMAnN-joined multi-sample tables. Community
#' rows and species-stratified rows are retained in the same matrices and described
#' in each table's feature map.
#' @param bundle A HUMAnN results folder, ZIP file, or one HUMAnN TSV file.
#' @param metadata Optional CSV/TSV metadata file or data frame. Its first column
#' contains sample IDs.
#' @return A \code{humann_data} object containing feature-by-sample matrices for
#' gene families, pathway abundance, and pathway coverage, feature maps, units,
#' sample IDs, metadata, and validation messages.
ReadHumannBundle <- function(bundle, metadata = NULL, taxonomic.profile = NULL) {
  found <- .humann_bundle_files(bundle)
  if (!is.null(found$temporary)) {
    on.exit(unlink(found$temporary, recursive = TRUE, force = TRUE), add = TRUE)
  }
  if (length(found$paths) == 0) {
    stop("No TSV tables were found in ", bundle, ".")
  }

  types <- vapply(found$paths, .humann_table_type, character(1))
  recognized <- found$paths[nzchar(types)]
  types <- types[nzchar(types)]
  if (length(recognized) == 0) {
    stop("No HUMAnN gene-family, pathway-abundance, or pathway-coverage tables were found.")
  }

  paths.by.type <- split(recognized, factor(
    types, levels = c("gene_families", "pathway_abundance", "pathway_coverage")
  ))
  tables <- lapply(names(paths.by.type), function(type) {
    .humann_merge_type(paths.by.type[[type]], type)
  })
  names(tables) <- names(paths.by.type)
  tables <- tables[!vapply(tables, is.null, logical(1))]

  if (!any(c("gene_families", "pathway_abundance") %in% names(tables))) {
    stop("HUMAnN output must include gene-family or pathway-abundance data.")
  }

  primary <- if (!is.null(tables$pathway_abundance)) {
    tables$pathway_abundance$abundance
  } else {
    tables$gene_families$abundance
  }
  required.samples <- colnames(primary)
  taxonomic.profile <- .humann_read_taxonomic_profile(taxonomic.profile)
  if (!is.null(taxonomic.profile) &&
      !setequal(colnames(taxonomic.profile$abundance), required.samples)) {
    stop("MetaPhlAn and HUMAnN pathway tables must contain the same sample IDs.")
  }
  if (!is.null(tables$gene_families) && !is.null(tables$pathway_abundance)) {
    common.primary <- intersect(required.samples, colnames(tables$gene_families$abundance))
    if (length(common.primary) == 0) {
      stop("Gene-family and pathway-abundance tables do not share any sample IDs.")
    }
    required.samples <- required.samples[required.samples %in% common.primary]
  }

  validation <- unlist(lapply(tables, function(x) x$validation), use.names = FALSE)
  sample.sets <- list()
  for (type in intersect(names(tables), c("gene_families", "pathway_abundance"))) {
    sample.sets[[type]] <- colnames(tables[[type]]$abundance)
  }

  metadata <- .ctx_read_metadata(metadata)
  if (!is.null(metadata)) {
    sample.sets$metadata <- rownames(metadata)
  }
  if (!is.null(taxonomic.profile)) {
    sample.sets$taxonomic.profile <- colnames(taxonomic.profile$abundance)
  }
  common <- Reduce(intersect, sample.sets)
  common <- required.samples[required.samples %in% common]
  if (length(common) == 0) {
    stop("No sample is shared by the HUMAnN tables and supplied metadata.")
  }

  for (type in names(tables)) {
    table.samples <- colnames(tables[[type]]$abundance)
    retained <- intersect(common, table.samples)
    dropped <- setdiff(table.samples, retained)
    if (length(dropped) > 0) {
      validation <- c(validation, paste0(type, ": dropped unmatched samples ",
                                          paste(dropped, collapse = ", ")))
    }
    if (length(retained) == 0) {
      validation <- c(validation, paste0(type, ": no samples overlap the primary HUMAnN tables"))
      tables[[type]] <- NULL
    } else {
      tables[[type]]$abundance <- tables[[type]]$abundance[, retained, drop = FALSE]
    }
  }
  primary.name <- if (!is.null(tables$pathway_abundance)) "pathway_abundance" else "gene_families"
  common <- common[common %in% colnames(tables[[primary.name]]$abundance)]
  if (!is.null(metadata)) metadata <- metadata[common, , drop = FALSE]
  if (!is.null(taxonomic.profile)) {
    taxonomic.profile$abundance <- taxonomic.profile$abundance[, common, drop = FALSE]
  }

  result <- list(
    gene.families = tables$gene_families,
    pathway.abundance = tables$pathway_abundance,
    pathway.coverage = tables$pathway_coverage,
    taxonomic.profile = taxonomic.profile,
    metadata = metadata,
    samples = common,
    source = "humann",
    files = lapply(tables, function(x) x$files),
    validation = unique(validation)
  )
  class(result) <- c("humann_data", "list")
  result
}

#' Read HUMAnN result tables for Module 7
#'
#' Compatibility name used by the Module 7 interface for the HUMAnN reader.
#' @inheritParams ReadHumannBundle
#' @return A \code{humann_data} object returned by \code{ReadHumannBundle()}.
#' @export
ReadHumannCtx <- function(bundle, metadata = NULL, taxonomic.profile = NULL) {
  ReadHumannBundle(bundle, metadata = metadata, taxonomic.profile = taxonomic.profile)
}

#' Check HUMAnN tables before Module 7 analysis
#'
#' @param x An object returned by \code{ReadHumannBundle()}.
#' @return A \code{humann_check} object with a summary and one row per sample.
ValidateHumannData <- function(x) {
  if (!inherits(x, "humann_data")) {
    stop("x must be an object returned by ReadHumannBundle().")
  }
  table.names <- c("gene.families", "pathway.abundance", "pathway.coverage")
  table.labels <- c("Gene-family features", "Pathway features", "Pathway-coverage features")
  table.values <- lapply(table.names, function(name) {
    table <- x[[name]]
    if (is.null(table)) "not supplied" else paste0(nrow(table$abundance), " (", table$units, ")")
  })
  names(table.values) <- table.labels
  taxonomic.value <- if (is.null(x$taxonomic.profile)) {
    "not supplied"
  } else {
    paste0(nrow(x$taxonomic.profile$abundance), " (", x$taxonomic.profile$units, ")")
  }

  metadata.variables <- if (is.null(x$metadata)) {
    "none"
  } else {
    paste(setdiff(colnames(x$metadata), colnames(x$metadata)[1]), collapse = ", ")
  }
  if (!nzchar(metadata.variables)) metadata.variables <- "none"

  primary <- if (!is.null(x$pathway.abundance)) x$pathway.abundance else x$gene.families
  community.features <- sum(!primary$features$stratified & !primary$features$special)
  observed.taxa <- unique(primary$features$taxon[primary$features$stratified])
  observed.taxa <- observed.taxa[!is.na(observed.taxa) & nzchar(observed.taxa)]
  summary <- data.frame(
    item = c("Source", "Samples", names(table.values), "MetaPhlAn taxonomic features", "Community pathways/features",
             "Species represented in strata", "Mapping rate", "Reference catalogue",
             "HUMAnN version", "Metadata variables"),
    value = c("MetaPhlAn + HUMAnN", length(x$samples), unlist(table.values, use.names = FALSE),
              taxonomic.value, community.features, length(unique(observed.taxa)),
              "Not reported in the imported abundance tables", "Not embedded in the imported tables",
              "Not embedded in the imported tables", metadata.variables),
    stringsAsFactors = FALSE
  )
  sample.summary <- data.frame(sample = x$samples, stringsAsFactors = FALSE)
  species.counts <- setNames(integer(length(x$samples)), x$samples)
  for (sample in x$samples) {
    rows <- which(primary$features$stratified & !is.na(primary$features$taxon))
    positive.rows <- rows[colSums(primary$abundance[rows, sample, drop = FALSE] > 0) > 0]
    species.counts[sample] <- length(unique(primary$features$taxon[positive.rows]))
  }
  sample.summary$species_strata <- unname(species.counts[x$samples])
  if (!is.null(x$taxonomic.profile)) {
    sample.summary$metaphlan_taxa <- as.integer(colSums(x$taxonomic.profile$abundance > 0)[x$samples])
  }
  sample.summary$mapping_rate <- rep("Not reported in imported tables", length(x$samples))
  for (i in seq_along(table.names)) {
    table <- x[[table.names[i]]]
    if (!is.null(table)) {
      present <- intersect(x$samples, colnames(table$abundance))
      counts <- rep(NA_integer_, length(x$samples))
      names(counts) <- x$samples
      if (length(present) > 0) {
        observed <- colSums(table$abundance[, present, drop = FALSE] > 0)
        counts[present] <- as.integer(observed[present])
      }
      sample.summary[[paste0(table.names[i], "_features")]] <- unname(counts[x$samples])
    }
  }
  messages <- x$validation
  if (is.null(x$metadata)) {
    messages <- c(messages, "No metadata were supplied; group comparisons are unavailable.")
  }
  messages <- c(messages,
    "Mapping rate, reference catalogue and HUMAnN version are not reported by the imported abundance tables.",
    "Species counts reflect taxa present in HUMAnN-stratified rows; this is not a full species profile.")
  if (length(messages) == 0) messages <- "HUMAnN tables passed the current input checks."

  result <- list(
    summary = summary,
    sample.summary = sample.summary,
    messages = messages,
    can.run.module7 = !is.null(x$pathway.abundance) || !is.null(x$gene.families)
  )
  class(result) <- c("humann_check", "list")
  result
}

#' Read Module 7 data from Meteor2 or HUMAnN
#'
#' @description Common Module 7 entry point. Selects the source-specific reader
#' while keeping the original output tables and abundance values.
#' @param bundle A Meteor2 or HUMAnN results folder, ZIP archive, or supported TSV.
#' @param source Either "Meteor2" or "HUMAnN".
#' @param metadata Optional CSV/TSV metadata file or data frame.
#' @return A source-specific object returned by ReadCtxBundle() or
#' ReadHumannBundle().
ReadModule7Data <- function(bundle, source = c("Meteor2", "HUMAnN"), metadata = NULL, taxonomic.profile = NULL) {
  source <- match.arg(source)
  if (identical(source, "Meteor2")) {
    return(ReadCtxBundle(bundle, metadata = metadata))
  }
  ReadHumannCtx(bundle, metadata = metadata, taxonomic.profile = taxonomic.profile)
}

#' Validate data loaded for Module 7
#'
#' @param x An object returned by ReadModule7Data(), ReadCtxBundle(), or
#' ReadHumannBundle().
#' @return A source-specific input summary and one row per sample.
ValidateModule7Data <- function(x) {
  if (inherits(x, "ctx_data")) {
    return(ValidateCtxData(x))
  }
  if (inherits(x, "humann_data")) {
    return(ValidateHumannData(x))
  }
  stop("x must be data read from Meteor2 or HUMAnN output.")
}

#' Filter and normalize HUMAnN pathway or gene-family data
#'
#' HUMAnN does not report Meteor2-style completeness values. This processor
#' calculates full-input TSS percentages before filtering, applies prevalence
#' and mean-abundance filters to community features, and retains separate TSS
#' and log2(TSS + min(TSS)/2) matrices. Matching species-stratified rows are kept
#' for contributor views; a supplied MetaPhlAn table is processed independently.
ProcessHumannData <- function(x, feature.type = c("pathway_abundance", "gene_families"),
                             prevalence = 0, mean.abundance = 0,
                             normalization = c("none", "relative")) {
  if (!inherits(x, "humann_data")) {
    stop("x must be an object returned by ReadHumannBundle().")
  }
  feature.type <- match.arg(feature.type)
  normalization <- match.arg(normalization)
  prevalence <- .ctx_proportion(prevalence, "prevalence")
  mean.abundance <- .ctx_nonnegative(mean.abundance, "mean.abundance")
  table <- x[[.humann_table_key(feature.type)]]
  if (is.null(table)) {
    stop("The selected HUMAnN table was not supplied.")
  }

  abundance <- table$abundance
  features <- table$features
  community <- !features$stratified & !features$special
  if (!any(community)) {
    stop("The selected HUMAnN table has no community-level features to filter.")
  }
  community.raw <- abundance[community, , drop = FALSE]
  community.totals <- colSums(community.raw)
  sample.scale <- numeric(length(community.totals))
  names(sample.scale) <- colnames(abundance)
  nonzero <- is.finite(community.totals) & community.totals > 0
  sample.scale[nonzero] <- 100 / community.totals[nonzero]
  tss.full <- sweep(abundance, 2, sample.scale, `*`)
  community.tss.full <- tss.full[community, , drop = FALSE]
  feature.ids <- features$feature_id[community]
  unique.ids <- unique(feature.ids)
  prevalence.by.id <- vapply(unique.ids, function(id) {
    rows <- which(community & features$feature_id == id)
    mean(colSums(community.tss.full[match(rows, which(community)), , drop = FALSE] > 0) > 0)
  }, numeric(1))
  mean.by.id <- vapply(unique.ids, function(id) {
    rows <- which(community & features$feature_id == id)
    mean(colSums(community.tss.full[match(rows, which(community)), , drop = FALSE]))
  }, numeric(1))
  keep.ids <- unique.ids[prevalence.by.id > prevalence & mean.by.id >= mean.abundance]
  if (length(keep.ids) == 0) {
    stop("The HUMAnN feature filters removed every community-level feature.")
  }

  keep.rows <- features$feature_id %in% keep.ids & !features$special
  filtered.raw <- abundance[keep.rows, , drop = FALSE]
  filtered.tss <- tss.full[keep.rows, , drop = FALSE]
  filtered.features <- features[keep.rows, , drop = FALSE]
  community.rows <- !filtered.features$stratified
  filtered <- if (normalization == "relative") filtered.tss else filtered.raw
  filtered.log2 <- .ctx_log2_tss(filtered.tss)
  community.tss <- filtered.tss[community.rows, , drop = FALSE]
  community.log2 <- .ctx_log2_tss(community.tss)

  taxonomic.raw <- taxonomic.tss <- taxonomic.log2 <- NULL
  taxonomic.pseudocount <- NA_real_
  if (!is.null(x$taxonomic.profile)) {
    profile <- x$taxonomic.profile$abundance
    profile.tss.full <- .ctx_tss_percent(profile)
    profile.prevalence <- rowMeans(profile.tss.full > 0)
    profile.mean <- rowMeans(profile.tss.full)
    keep.taxa <- profile.prevalence > prevalence & profile.mean >= mean.abundance
    taxonomic.raw <- profile[keep.taxa, , drop = FALSE]
    taxonomic.tss <- profile.tss.full[keep.taxa, , drop = FALSE]
    if (nrow(taxonomic.tss) > 0) {
      taxonomic.log2.result <- .ctx_log2_tss(taxonomic.tss)
      taxonomic.log2 <- taxonomic.log2.result$matrix
      taxonomic.pseudocount <- taxonomic.log2.result$pseudocount
    } else {
      taxonomic.log2 <- taxonomic.tss
    }
  }

  result <- list(
    source = "humann",
    feature.type = feature.type,
    abundance = filtered,
    raw.abundance = filtered.raw,
    tss = filtered.tss,
    log2 = filtered.log2$matrix,
    log2.pseudocount = filtered.log2$pseudocount,
    community.abundance = filtered[community.rows, , drop = FALSE],
    community.tss = community.tss,
    community.log2 = community.log2$matrix,
    community.log2.pseudocount = community.log2$pseudocount,
    features = filtered.features,
    taxonomic.abundance = if (normalization == "relative") taxonomic.tss else taxonomic.raw,
    taxonomic.raw = taxonomic.raw,
    taxonomic.tss = taxonomic.tss,
    taxonomic.log2 = taxonomic.log2,
    taxonomic.log2.pseudocount = taxonomic.pseudocount,
    metadata = x$metadata,
    samples = x$samples,
    units = if (normalization == "relative") "TSS (%)" else table$units,
    abundance.units = if (normalization == "relative") "TSS (%)" else table$units,
    normalization = normalization,
    filters = list(prevalence = prevalence, mean.abundance = mean.abundance),
    filter.summary = data.frame(
      feature = c("Community features", "Rows including species strata"),
      before = c(length(unique.ids), nrow(abundance)),
      after = c(length(keep.ids), sum(keep.rows)),
      removed = c(length(unique.ids) - length(keep.ids), nrow(abundance) - sum(keep.rows)),
      stringsAsFactors = FALSE
    ),
    carrier.rows = filtered.features[filtered.features$stratified, , drop = FALSE]
  )
  class(result) <- c("humann_processed", "list")
  result
}

#' Process Module 7 data from either supported source
#'
#' @param x Meteor2 or HUMAnN data returned by ReadModule7Data().
#' @param completeness Meteor2 module completeness threshold.
#' @param prevalence Minimum feature prevalence for HUMAnN, or species/module
#' prevalence for Meteor2.
#' @param mean.abundance Minimum abundance for HUMAnN, or species/module
#' abundance for Meteor2.
#' @param normalization Either none or relative.
#' @param feature.type HUMAnN table to process.
#' @param completeness.cache Optional Meteor2 cache from
#' [PrepareModule7Completeness()].
ProcessModule7Data <- function(x, completeness = 0.9,
                               species.prevalence = 0, species.mean.abundance = 0,
                               module.prevalence = 0, module.mean.abundance = 0,
                               feature.prevalence = 0, feature.mean.abundance = 0,
                               normalization = "none",
                               feature.type = "pathway_abundance",
                               completeness.cache = NULL) {
  if (inherits(x, "ctx_data")) {
    return(ProcessCtxData(
      x, completeness = completeness,
      species.prevalence = species.prevalence,
      module.prevalence = module.prevalence,
      species.mean.abundance = species.mean.abundance,
      module.mean.abundance = module.mean.abundance,
      normalization = normalization,
      completeness.cache = completeness.cache
    ))
  }
  if (inherits(x, "humann_data")) {
    return(ProcessHumannData(
      x, feature.type = feature.type,
      prevalence = feature.prevalence,
      mean.abundance = feature.mean.abundance,
      normalization = normalization
    ))
  }
  stop("x must be data read from Meteor2 or HUMAnN output.")
}

#' Preview the remaining feature counts for the Module 7 processing steps
#'
#' Counts use the same TSS, completeness, prevalence, and mean-abundance rules
#' as [ProcessModule7Data()], without replacing or modifying the input object.
#' For Meteor2, module abundance is recalculated at the selected completeness
#' threshold before prevalence and mean-abundance filters are applied.
#' @param x Meteor2 or HUMAnN data returned by ReadModule7Data().
#' @param completeness Meteor2 module completeness threshold.
#' @param prevalence Minimum prevalence fraction.
#' @param mean.abundance Minimum mean TSS percentage.
#' @param feature.type HUMAnN table to summarize.
#' @param completeness.cache Optional Meteor2 cache from
#' [PrepareModule7Completeness()].
#' @return Named integer counts for input and retained taxa and functional features.
#' @export
PreviewModule7FilterCounts <- function(x, completeness = 0.9, prevalence = 0,
                                       mean.abundance = 0,
                                       feature.type = "pathway_abundance",
                                       completeness.cache = NULL) {
  completeness <- .ctx_proportion(completeness, "completeness")
  prevalence <- .ctx_proportion(prevalence, "prevalence")
  mean.abundance <- .ctx_nonnegative(mean.abundance, "mean.abundance")

  if (inherits(x, "ctx_data")) {
    module.abundance <- if (is.null(completeness.cache)) {
      ComputeModuleContribution(x, threshold = completeness)$module.abundance
    } else {
      if (!.ctx_module7_cache_matches(x, completeness, completeness.cache)) {
        stop("The cached module abundance does not match this dataset and completeness threshold.")
      }
      completeness.cache$module.abundance
    }
    module.tss <- .ctx_tss_percent(module.abundance)
    module.keep <- rowMeans(module.tss > 0) > prevalence &
      rowMeans(module.tss) >= mean.abundance
    species.tss <- .ctx_tss_percent(x$species)
    species.keep <- rowMeans(species.tss > 0) > prevalence &
      rowMeans(species.tss) >= mean.abundance
    return(c(
      module_total = nrow(x$modules),
      module_after_completeness = sum(rowSums(module.abundance > 0) > 0),
      taxon_total = nrow(x$species),
      taxon_after_filter = sum(species.keep),
      feature_total = sum(rowSums(module.abundance > 0) > 0),
      feature_after_filter = sum(module.keep)
    ))
  }

  if (inherits(x, "humann_data")) {
    feature.type <- match.arg(feature.type, c("pathway_abundance", "gene_families"))
    table <- x[[.humann_table_key(feature.type)]]
    if (is.null(table)) stop("The selected HUMAnN table was not supplied.")
    features <- table$features
    community <- !features$stratified & !features$special
    abundance <- table$abundance
    community.raw <- abundance[community, , drop = FALSE]
    community.totals <- colSums(community.raw)
    sample.scale <- numeric(length(community.totals))
    nonzero <- is.finite(community.totals) & community.totals > 0
    sample.scale[nonzero] <- 100 / community.totals[nonzero]
    community.tss <- sweep(abundance, 2, sample.scale, `*`)[community, , drop = FALSE]
    community.ids <- features$feature_id[community]
    feature.ids <- unique(community.ids)
    feature.keep <- vapply(feature.ids, function(id) {
      rows <- which(community.ids == id)
      values <- community.tss[rows, , drop = FALSE]
      mean(colSums(values > 0) > 0) > prevalence &&
        mean(colSums(values)) >= mean.abundance
    }, logical(1))

    taxa.total <- taxa.retained <- 0L
    if (!is.null(x$taxonomic.profile)) {
      taxonomic.tss <- .ctx_tss_percent(x$taxonomic.profile$abundance)
      taxa.total <- nrow(taxonomic.tss)
      taxa.retained <- sum(rowMeans(taxonomic.tss > 0) > prevalence &
        rowMeans(taxonomic.tss) >= mean.abundance)
    }
    return(c(
      module_total = NA_integer_,
      module_after_completeness = NA_integer_,
      taxon_total = taxa.total,
      taxon_after_filter = taxa.retained,
      feature_total = length(feature.ids),
      feature_after_filter = sum(feature.keep)
    ))
  }

  stop("x must be data read from Meteor2 or HUMAnN output.")
}

.ctx_heatmap_short_label <- function(value, width = 52L) {
  value <- as.character(value)
  ifelse(nchar(value, type = "width") > width,
         paste0(substr(value, 1L, width - 3L), "..."), value)
}

#' Format concise, reusable taxon labels for Module 7 heatmaps
#'
#' Accepts either a taxonomy table aligned by an ID column or MetaPhlAn-style
#' lineage IDs. MSP IDs are retained in display labels; other sources display
#' genus and species when available. Full names are returned for hover text.
#' @param taxon.ids Taxon or MSP identifiers, in display order.
#' @param taxonomy Optional taxonomy data frame. It may contain an ID column or
#' have row names matching `taxon.ids`.
#' @param max.width Maximum displayed label width before adding an ellipsis.
#' @return A data frame with `id`, short `label`, and full `full_name` columns.
#' @export
FormatModule7TaxonNames <- function(taxon.ids, taxonomy = NULL, max.width = 52L) {
  ids <- as.character(taxon.ids)
  ids[is.na(ids) | !nzchar(ids)] <- "Unknown taxon"
  if (!is.numeric(max.width) || length(max.width) != 1 || is.na(max.width) || max.width < 8) {
    stop("max.width must be one number of at least 8 characters.")
  }

  tax <- NULL
  id.column <- NA_character_
  if (!is.null(taxonomy)) {
    if (!is.data.frame(taxonomy)) stop("taxonomy must be a data frame.")
    tax <- taxonomy
    normal.names <- tolower(gsub("[^[:alnum:]]", "", names(tax)))
    id.matches <- match(c("mspname", "taxonid", "featureid", "taxon", "id"), normal.names)
    id.matches <- id.matches[!is.na(id.matches)]
    if (length(id.matches) > 0) {
      id.column <- names(tax)[id.matches[1]]
      tax <- tax[match(ids, as.character(tax[[id.column]])), , drop = FALSE]
    } else if (!is.null(rownames(tax)) && all(ids %in% rownames(tax))) {
      tax <- tax[match(ids, rownames(tax)), , drop = FALSE]
    } else if (nrow(tax) != length(ids)) {
      stop("taxonomy must have one row per taxon or a matching ID column.")
    }
  }

  clean.rank <- function(value) {
    value <- as.character(value)[1]
    if (is.na(value) || !nzchar(value) || value == "NA") return("")
    gsub("_", " ", sub("^[A-Za-z]__", "", value), fixed = TRUE)
  }
  rank.column <- function(candidates) {
    if (is.null(tax)) return(NA_character_)
    normal.names <- tolower(gsub("[^[:alnum:]]", "", names(tax)))
    index <- match(candidates, normal.names)
    index <- index[!is.na(index)]
    if (length(index) == 0) NA_character_ else names(tax)[index[1]]
  }
  column.values <- function(column) {
    if (is.na(column)) rep("", length(ids)) else vapply(tax[[column]], clean.rank, character(1))
  }
  genus <- column.values(rank.column(c("genus", "genusname")))
  species <- column.values(rank.column(c("species", "speciesname", "scientificname")))
  extract.lineage.rank <- function(id, rank) {
    parts <- strsplit(id, "|", fixed = TRUE)[[1]]
    prefix <- paste0(rank, "__")
    value <- parts[startsWith(parts, prefix)]
    if (length(value) == 0) "" else clean.rank(substring(value[1], nchar(prefix) + 1L))
  }
  for (i in seq_along(ids)) {
    if (!nzchar(genus[i])) genus[i] <- extract.lineage.rank(ids[i], "g")
    if (!nzchar(species[i])) species[i] <- extract.lineage.rank(ids[i], "s")
  }
  taxon.name <- vapply(seq_along(ids), function(i) {
    if (!nzchar(species[i])) return(genus[i])
    if (!nzchar(genus[i]) || startsWith(tolower(species[i]), tolower(genus[i]))) {
      return(species[i])
    }
    paste(genus[i], species[i])
  }, character(1))
  taxon.name[!nzchar(taxon.name)] <- ids[!nzchar(taxon.name)]

  full.names <- vapply(seq_along(ids), function(i) {
    if (!is.null(tax)) {
      values <- vapply(tax[i, , drop = FALSE], clean.rank, character(1))
      if (!is.na(id.column)) values <- values[names(values) != id.column]
      values <- values[nzchar(values)]
      if (length(values) > 0) return(paste0(ids[i], " | ", paste(values, collapse = " / ")))
    }
    if (grepl("|", ids[i], fixed = TRUE)) ids[i] else taxon.name[i]
  }, character(1))
  display.names <- ifelse(grepl("^msp_", ids, ignore.case = TRUE),
                          paste0(ids, "| ", taxon.name), taxon.name)
  display.names[!nzchar(display.names)] <- ids[!nzchar(display.names)]

  data.frame(
    id = ids,
    label = .ctx_heatmap_short_label(display.names, width = as.integer(max.width)),
    full_name = full.names,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

.ctx_heatmap_features <- function(ids, full.names, raw, normalized, types = NULL,
                                  axis.names = full.names, label.width = 52L) {
  ids <- as.character(ids)
  full.names <- as.character(full.names)
  axis.names <- as.character(axis.names)
  raw <- as.matrix(raw)
  normalized <- as.matrix(normalized)
  if (nrow(raw) != length(ids) || nrow(normalized) != length(ids) ||
      length(full.names) != length(ids) || length(axis.names) != length(ids) ||
      ncol(raw) != ncol(normalized)) {
    stop("Heatmap feature labels and abundance matrices do not match.")
  }
  if (is.null(types)) types <- rep("", length(ids))
  types <- as.character(types)
  lapply(seq_along(ids), function(i) list(
    label = .ctx_heatmap_short_label(axis.names[i], width = label.width),
    name = full.names[i],
    type = types[i],
    raw = as.list(unname(as.numeric(raw[i, , drop = TRUE]))),
    norm = as.list(unname(as.numeric(normalized[i, , drop = TRUE])))
  ))
}

#' Build a JSON payload for the Module 7 clustered heatmap
#'
#' The payload is built from processed session data and retains original and TSS
#' abundances, metadata fields, and descriptive labels. It can be rendered by
#' the browser without re-reading files or changing the processed object.
#' @param x A processed Meteor2 or HUMAnN object.
#' @param feature.type HUMAnN functional table used in the processing step.
#' @return A JSON string with metadata, sample IDs, and source-specific tables.
#' @export
BuildModule7HeatmapPayload <- function(x, feature.type = "pathway_abundance") {
  if (inherits(x, "ctx_processed")) {
    samples <- colnames(x$species.tss)
    ids <- rownames(x$species.tss)
    tax <- x$taxonomy[match(ids, x$taxonomy$msp_name), , drop = FALSE]
    taxon.names <- FormatModule7TaxonNames(ids, taxonomy = tax)
    taxonomy.features <- .ctx_heatmap_features(
      ids, taxon.names$full_name, x$raw.species[ids, samples, drop = FALSE],
      x$species.tss[ids, samples, drop = FALSE], axis.names = taxon.names$label
    )

    module.ids <- rownames(x$module.tss)
    module.info <- x$module.info[match(module.ids, x$module.info$id), , drop = FALSE]
    module.names <- as.character(module.info$name)
    module.names[is.na(module.names) | !nzchar(module.names)] <- module.ids[is.na(module.names) | !nzchar(module.names)]
    module.full.names <- paste0(module.ids, "| ", module.names)
    module.features <- .ctx_heatmap_features(
      module.ids, module.full.names,
      x$raw.module.abundance[module.ids, samples, drop = FALSE],
      x$module.tss[module.ids, samples, drop = FALSE],
      module.info$type
    )
    tables <- list(
      taxonomy = list(
        label = "MSP taxonomy", kind = "abundance",
        normLabel = "Relative MSP abundance (% of sample total)",
        rawLabel = "Original MSP abundance (input units)",
        features = taxonomy.features
      ),
      `function` = list(
        label = "Module potential", kind = "module",
        normLabel = "Relative module potential (% of sample total)",
        rawLabel = "Original module potential (input units)",
        features = module.features
      )
    )
    source <- "Meteor2"
  } else if (inherits(x, "humann_processed")) {
    samples <- x$samples
    taxonomy.features <- list()
    if (!is.null(x$taxonomic.tss) && nrow(x$taxonomic.tss) > 0) {
      tax.ids <- rownames(x$taxonomic.tss)
      taxon.names <- FormatModule7TaxonNames(tax.ids)
      taxonomy.features <- .ctx_heatmap_features(
        tax.ids, taxon.names$full_name,
        x$taxonomic.raw[tax.ids, samples, drop = FALSE],
        x$taxonomic.tss[tax.ids, samples, drop = FALSE],
        axis.names = taxon.names$label
      )
    }

    community <- !x$features$stratified & !x$features$special
    community.features.map <- x$features[community, , drop = FALSE]
    feature.ids <- unique(as.character(community.features.map$feature_id))
    raw.community <- x$raw.abundance[community, , drop = FALSE]
    tss.community <- x$community.tss
    raw.by.id <- do.call(rbind, lapply(feature.ids, function(id) {
      rows <- which(community.features.map$feature_id == id)
      colSums(raw.community[rows, samples, drop = FALSE])
    }))
    tss.by.id <- do.call(rbind, lapply(feature.ids, function(id) {
      rows <- which(community.features.map$feature_id == id)
      colSums(tss.community[rows, samples, drop = FALSE])
    }))
    rownames(raw.by.id) <- rownames(tss.by.id) <- feature.ids
    descriptions <- vapply(feature.ids, function(id) {
      rows <- which(community.features.map$feature_id == id)
      value <- as.character(community.features.map$description[rows[1]])
      if (is.na(value) || !nzchar(value)) id else value
    }, character(1))
    function.full.names <- paste0(feature.ids, "|", descriptions)
    function.features <- .ctx_heatmap_features(
      feature.ids, function.full.names, raw.by.id, tss.by.id
    )
    table.label <- if (identical(x$feature.type, "pathway_abundance")) {
      "HUMAnN pathways (community)"
    } else {
      "HUMAnN gene families (community)"
    }
    norm.label <- if (identical(x$feature.type, "pathway_abundance")) {
      "Relative pathway abundance (% of sample total)"
    } else {
      "Relative gene-family abundance (% of sample total)"
    }
    raw.label <- if (identical(x$feature.type, "pathway_abundance")) {
      "HUMAnN pathway abundance (input units)"
    } else {
      "HUMAnN gene-family abundance (input units)"
    }
    tables <- list(
      taxonomy = list(
        label = "MetaPhlAn species", kind = "abundance",
        normLabel = "Relative species abundance (% of sample total)",
        rawLabel = "MetaPhlAn input abundance", features = taxonomy.features
      ),
      `function` = list(
        label = table.label, kind = "abundance",
        normLabel = norm.label, rawLabel = raw.label,
        features = function.features
      )
    )
    source <- "HUMAnN"
  } else {
    stop("x must be a processed Meteor2 or HUMAnN object.")
  }

  metadata <- x$metadata
  metadata.fields <- if (is.null(metadata)) character(0) else names(metadata)
  if (is.null(metadata.fields)) metadata.fields <- character(0)
  metadata.keys <- tolower(gsub("[^[:alnum:]]", "", metadata.fields))
  metadata.fields <- metadata.fields[metadata.keys != "studysampleid"]
  sample.data <- lapply(samples, function(sample) {
    values <- list()
    if (!is.null(metadata) && sample %in% rownames(metadata)) {
      row <- metadata[match(sample, rownames(metadata)), , drop = FALSE]
      values <- lapply(metadata.fields, function(field) {
        value <- row[[field]][1]
        if (is.na(value)) "Unspecified" else as.character(value)
      })
      names(values) <- metadata.fields
    }
    list(id = sample, meta = values)
  })
  metadata.levels <- lapply(metadata.fields, function(field) {
    value <- metadata[[field]]
    order <- if (is.factor(value)) levels(value) else unique(as.character(value))
    order[!is.na(order) & nzchar(order)]
  })
  names(metadata.levels) <- metadata.fields

  payload <- list(
    source = source,
    metadataFields = as.list(metadata.fields),
    metadataLevels = metadata.levels,
    samples = sample.data,
    tables = tables
  )
  as.character(jsonlite::toJSON(
    payload, auto_unbox = TRUE, null = "null", na = "null",
    digits = NA, dataframe = "rows", force = TRUE, pretty = FALSE
  ))
}
