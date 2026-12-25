################################################
### Module 7: Species-resolved function profiling
###
### The server reads merged Meteor2 tables only. Raw FASTQ processing remains in
### shotgun_proc.R and runs on the user's computer.

if (getRversion() >= "2.15.1") {
  utils::globalVariables(c("carrier", "direction", "group", "module", "value"))
}

.m7_read_table <- function(path) {
  utils::read.delim(
    path,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    na.strings = c("", "NA")
  )
}

.m7_numeric_matrix <- function(x, id.column, label, allow.na = FALSE) {
  if (!id.column %in% colnames(x)) {
    stop(label, " must contain a '", id.column, "' column.")
  }
  ids <- as.character(x[[id.column]])
  if (anyNA(ids) || any(!nzchar(ids))) {
    stop(label, " contains an empty feature ID.")
  }
  if (anyDuplicated(ids)) {
    stop(label, " contains duplicate feature IDs: ",
         paste(utils::head(unique(ids[duplicated(ids)]), 5), collapse = ", "), ".")
  }

  sample.columns <- setdiff(colnames(x), id.column)
  if (length(sample.columns) == 0) {
    stop(label, " has no sample columns.")
  }
  values <- lapply(sample.columns, function(nm) {
    raw <- as.character(x[[nm]])
    value <- suppressWarnings(as.numeric(raw))
    bad <- !is.na(raw) & nzchar(raw) & is.na(value)
    if (any(bad)) {
      stop(label, " contains a non-numeric value in sample '", nm, "'.")
    }
    value
  })
  mat <- do.call(cbind, values)
  colnames(mat) <- sample.columns
  rownames(mat) <- ids
  storage.mode(mat) <- "double"

  if (!allow.na && anyNA(mat)) {
    stop(label, " contains missing abundance values.")
  }
  if (any(!is.finite(mat[!is.na(mat)]))) {
    stop(label, " contains a non-finite value.")
  }
  if (any(mat < 0, na.rm = TRUE)) {
    stop(label, " contains a negative value.")
  }
  mat
}

# Convert a feature-by-sample abundance matrix to within-sample TSS percentages.
# Zero-total samples remain zero; zeros are not replaced before normalization.
.m7_tss_percent <- function(x) {
  x <- as.matrix(x)
  totals <- colSums(x)
  scale <- numeric(length(totals))
  names(scale) <- colnames(x)
  nonzero <- is.finite(totals) & totals > 0
  scale[nonzero] <- 100 / totals[nonzero]
  sweep(x, 2, scale, `*`)
}

# Apply the agreed log2(TSS + min(TSS)/2) transform using positive TSS values.
.m7_log2_tss <- function(x) {
  positive <- x[is.finite(x) & x > 0]
  if (length(positive) == 0) {
    return(list(matrix = x, pseudocount = NA_real_))
  }
  pseudocount <- min(positive) / 2
  list(matrix = log2(x + pseudocount), pseudocount = pseudocount)
}

.m7_read_metadata <- function(metadata) {
  if (is.null(metadata)) {
    return(NULL)
  }
  if (is.character(metadata) && length(metadata) == 1) {
    if (!file.exists(metadata)) {
      stop("Metadata file does not exist: ", metadata)
    }
    if (grepl("\\.csv$", metadata, ignore.case = TRUE)) {
      metadata <- utils::read.csv(metadata, check.names = FALSE, stringsAsFactors = FALSE)
    } else {
      metadata <- utils::read.delim(metadata, check.names = FALSE, stringsAsFactors = FALSE)
    }
  }
  if (!is.data.frame(metadata) || ncol(metadata) == 0) {
    stop("metadata must be a data frame or a CSV/TSV file.")
  }

  sample.ids <- as.character(metadata[[1]])
  if (anyNA(sample.ids) || any(!nzchar(sample.ids))) {
    stop("Metadata contains an empty sample ID.")
  }
  if (anyDuplicated(sample.ids)) {
    stop("Metadata contains duplicate sample IDs: ",
         paste(utils::head(unique(sample.ids[duplicated(sample.ids)]), 5), collapse = ", "), ".")
  }
  rownames(metadata) <- sample.ids
  metadata
}

.m7_bundle_tables <- function(bundle) {
  if (dir.exists(bundle)) {
    paths <- list.files(bundle, pattern = "\\.tsv$", full.names = TRUE, recursive = TRUE)
    return(list(paths = paths, temporary = NULL))
  }
  if (!file.exists(bundle)) {
    stop("Meteor2 bundle does not exist: ", bundle)
  }
  if (!grepl("\\.zip$", bundle, ignore.case = TRUE)) {
    stop("bundle must be a Meteor2 results folder or ZIP file.")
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

  extract.dir <- tempfile("ctx_bundle_")
  dir.create(extract.dir)
  utils::unzip(bundle, files = members, exdir = extract.dir)
  paths <- list.files(extract.dir, pattern = "\\.tsv$", full.names = TRUE, recursive = TRUE)
  list(paths = paths, temporary = extract.dir)
}

.m7_report_values <- function(report, candidates) {
  nm <- candidates[candidates %in% colnames(report)][1]
  if (is.na(nm)) {
    return(character(0))
  }
  unique(as.character(report[[nm]][!is.na(report[[nm]]) & nzchar(report[[nm]])]))
}

#' Read a merged Meteor2 bundle for Module 7
#'
#' @description Reads and validates the tables written by `meteor merge`. `bundle`
#' may be the merged-results folder or the ZIP prepared for upload. The Meteor2
#' filename prefix is detected automatically, so both `output_msp.tsv` and a custom
#' name such as `study_full_msp.tsv` are accepted. When
#' `<prefix>_modules_definition_full.tsv` is present, its complete module names and
#' KO definitions are used; older bundles with only Meteor2's filtered definition
#' table remain supported.
#' @param bundle Path to a merged Meteor2 folder or ZIP file.
#' @param metadata Optional standard MicrobiomeAnalyst metadata data frame or CSV/TSV
#' file. Its first column contains sample IDs.
#' @param prefix Optional Meteor2 filename prefix. By default it is detected from
#' the single file ending in `_msp.tsv`.
#' @return A `ctx_data` object containing species, taxonomy, module abundance,
#' module definitions, long-form completeness, functional tables, report,
#' metadata, source and version information. A light catalogue returns species
#' data with `module7.available = FALSE`.
#' @export
M7ReadMeteor2Bundle <- function(bundle, metadata = NULL, prefix = NULL) {
  found <- .m7_bundle_tables(bundle)
  if (!is.null(found$temporary)) {
    on.exit(unlink(found$temporary, recursive = TRUE, force = TRUE), add = TRUE)
  }
  if (length(found$paths) == 0) {
    stop("No TSV tables were found in ", bundle, ".")
  }
  if (anyDuplicated(basename(found$paths))) {
    stop("The bundle contains duplicate TSV file names in different folders.")
  }

  if (is.null(prefix)) {
    msp.files <- basename(found$paths)[grepl("_msp\\.tsv$", basename(found$paths))]
    if (length(msp.files) != 1) {
      stop("Could not detect one Meteor2 prefix: found ", length(msp.files),
           " files ending in '_msp.tsv'.")
    }
    prefix <- sub("_msp\\.tsv$", "", msp.files)
  }
  if (!is.character(prefix) || length(prefix) != 1 || !nzchar(prefix)) {
    stop("prefix must be one non-empty filename prefix.")
  }

  table.path <- function(suffix, required = FALSE) {
    target <- paste0(prefix, "_", suffix, ".tsv")
    hit <- found$paths[basename(found$paths) == target]
    if (length(hit) > 1) {
      stop("The bundle contains more than one ", target, ".")
    }
    if (length(hit) == 0) {
      if (required) {
        stop("The bundle is missing required table ", target, ".")
      }
      return(NULL)
    }
    hit
  }
  read.table <- function(suffix, required = FALSE) {
    path <- table.path(suffix, required)
    if (is.null(path)) NULL else .m7_read_table(path)
  }

  species.table <- read.table("msp", required = TRUE)
  species <- .m7_numeric_matrix(species.table, "msp_name", "MSP table")
  taxonomy <- read.table("msp_taxonomy", required = TRUE)
  if (!"msp_name" %in% colnames(taxonomy) || anyDuplicated(taxonomy$msp_name)) {
    stop("MSP taxonomy must contain one unique 'msp_name' row per species.")
  }
  missing.taxonomy <- setdiff(rownames(species), taxonomy$msp_name)
  if (length(missing.taxonomy) > 0) {
    stop("Taxonomy is missing MSPs: ", paste(utils::head(missing.taxonomy, 5), collapse = ", "), ".")
  }
  taxonomy <- taxonomy[match(rownames(species), taxonomy$msp_name), , drop = FALSE]
  rownames(taxonomy) <- taxonomy$msp_name

  validation <- character(0)
  report <- read.table("report", required = FALSE)
  if (is.null(report)) {
    report <- data.frame(sample_name = colnames(species), stringsAsFactors = FALSE)
    validation <- c(validation,
      "Meteor2 report table was not supplied; run-level and mapping metrics are unavailable.")
  }
  report.id <- c("sample_name", "sample")[c("sample_name", "sample") %in% colnames(report)][1]
  if (is.na(report.id) || anyDuplicated(report[[report.id]])) {
    stop("Meteor2 report must contain unique 'sample_name' or 'sample' values.")
  }

  module.tables <- c(
    modules = !is.null(table.path("modules")),
    definition = !is.null(table.path("modules_definition")),
    completeness = !is.null(table.path("modules_completeness"))
  )
  if (any(module.tables) && !all(module.tables)) {
    stop("The full-catalogue bundle is incomplete; missing: ",
         paste(names(module.tables)[!module.tables], collapse = ", "), ".")
  }

  modules <- module.info <- completeness <- NULL
  completeness.samples <- character(0)
  if (all(module.tables)) {
    modules <- .m7_numeric_matrix(read.table("modules"), "mod_id", "Module table")
    module.info <- read.table("modules_definition")
    if (!"id" %in% colnames(module.info) || anyDuplicated(module.info$id)) {
      stop("Module definitions must contain one unique 'id' row per module.")
    }
    full.module.info <- read.table("modules_definition_full")
    if (!is.null(full.module.info)) {
      required.definition.columns <- c("id", "type", "name", "definition")
      if (!all(required.definition.columns %in% colnames(full.module.info)) ||
          anyDuplicated(full.module.info$id)) {
        stop("Complete module definitions must contain unique id, type, name and definition columns.")
      }
      module.info <- full.module.info
    }

    wide <- read.table("modules_completeness")
    if (!all(c("msp_name", "mod_id") %in% colnames(wide))) {
      stop("Module completeness must contain 'msp_name' and 'mod_id' columns.")
    }
    if (anyDuplicated(wide[c("msp_name", "mod_id")])) {
      stop("Module completeness contains duplicate MSP-module pairs.")
    }
    unknown.msp <- setdiff(unique(wide$msp_name), rownames(species))
    if (length(unknown.msp) > 0) {
      stop("Module completeness contains MSP IDs absent from the abundance table.")
    }

    # Meteor2 writes completeness rows for partially complete modules but leaves
    # modules with zero abundance at the run threshold out of modules.tsv. Retain
    # those IDs with zero baseline abundance so lowering the threshold can make
    # them available without another profiling run.
    all.module.ids <- unique(c(rownames(modules), as.character(wide$mod_id)))
    absent.modules <- setdiff(all.module.ids, rownames(modules))
    if (length(absent.modules) > 0) {
      zero <- matrix(
        0,
        nrow = length(absent.modules),
        ncol = ncol(modules),
        dimnames = list(absent.modules, colnames(modules))
      )
      modules <- rbind(modules, zero)
    }
    modules <- modules[all.module.ids, , drop = FALSE]

    missing.info <- setdiff(all.module.ids, module.info$id)
    if (length(missing.info) > 0) {
      extra.info <- as.data.frame(
        matrix(NA_character_, nrow = length(missing.info), ncol = ncol(module.info)),
        stringsAsFactors = FALSE
      )
      colnames(extra.info) <- colnames(module.info)
      extra.info$id <- missing.info
      module.info <- rbind(module.info, extra.info)
      validation <- c(
        validation,
        paste0(
          length(missing.info),
          " partial-completeness modules were absent from the supplied module definitions; IDs retained without type or name"
        )
      )
    }
    module.info <- module.info[match(all.module.ids, module.info$id), , drop = FALSE]
    rownames(module.info) <- module.info$id
    completeness.samples <- setdiff(colnames(wide), c("msp_name", "mod_id"))
    values <- .m7_numeric_matrix(
      transform(wide, key = paste(wide$msp_name, wide$mod_id, sep = "\r"))[
        c("key", completeness.samples)
      ],
      "key",
      "Module completeness",
      allow.na = TRUE
    )
    if (any(values > 1, na.rm = TRUE)) {
      stop("Module completeness contains a value above 1.")
    }
    completeness <- data.frame(
      msp_name = rep(as.character(wide$msp_name), length(completeness.samples)),
      mod_id = rep(as.character(wide$mod_id), length(completeness.samples)),
      sample = rep(completeness.samples, each = nrow(wide)),
      completeness = as.vector(values),
      stringsAsFactors = FALSE
    )
    completeness <- completeness[!is.na(completeness$completeness), , drop = FALSE]
    rownames(completeness) <- NULL
  }

  bases <- basename(found$paths)
  function.prefix <- paste0(prefix, "_")
  function.files <- found$paths[
    startsWith(bases, function.prefix) & grepl("_as_(genes|msp)_sum\\.tsv$", bases)
  ]
  functions <- lapply(function.files, function(path) {
    suffix <- substring(basename(path), nchar(function.prefix) + 1)
    suffix <- sub("\\.tsv$", "", suffix)
    .m7_numeric_matrix(.m7_read_table(path), "annotation", paste0(suffix, " table"))
  })
  if (length(function.files) > 0) {
    names(functions) <- sub("\\.tsv$", "", substring(basename(function.files), nchar(function.prefix) + 1))
  } else {
    functions <- NULL
  }

  info <- list(
    kegg = read.table("kegg_as_genes_sum_description"),
    mustard = read.table("mustard_as_genes_sum_antimicrobial")
  )
  info <- info[!vapply(info, is.null, logical(1))]
  if (length(info) == 0) info <- NULL

  carrier.files <- found$paths[
    startsWith(bases, function.prefix) & grepl("_carriers\\.tsv$", bases)
  ]
  carriers <- lapply(carrier.files, function(path) {
    x <- .m7_read_table(path)
    if (!all(c("msp_name", "annotation") %in% colnames(x))) {
      stop(basename(path), " must contain 'msp_name' and 'annotation'.")
    }
    x
  })
  if (length(carrier.files) > 0) {
    names(carriers) <- sub("_carriers\\.tsv$", "", substring(basename(carrier.files), nchar(function.prefix) + 1))
  } else {
    carriers <- NULL
  }

  metadata <- .m7_read_metadata(metadata)
  sample.sets <- list(species = colnames(species), report = as.character(report[[report.id]]))
  if (!is.null(modules)) {
    sample.sets$modules <- colnames(modules)
    sample.sets$completeness <- completeness.samples
  }
  if (!is.null(functions)) {
    for (nm in names(functions)) sample.sets[[nm]] <- colnames(functions[[nm]])
  }
  if (!is.null(metadata)) sample.sets$metadata <- rownames(metadata)

  common <- Reduce(intersect, sample.sets)
  common <- colnames(species)[colnames(species) %in% common]
  if (length(common) == 0) {
    stop("No sample is shared by all supplied Meteor2 tables and metadata.")
  }
  for (nm in names(sample.sets)) {
    dropped <- setdiff(sample.sets[[nm]], common)
    if (length(dropped) > 0) {
      validation <- c(validation, paste0(nm, ": dropped unmatched samples ", paste(dropped, collapse = ", ")))
    }
  }

  species <- species[, common, drop = FALSE]
  report <- report[match(common, report[[report.id]]), , drop = FALSE]
  if (!is.null(modules)) {
    modules <- modules[, common, drop = FALSE]
    completeness <- completeness[completeness$sample %in% common, , drop = FALSE]
  }
  if (!is.null(functions)) {
    functions <- lapply(functions, function(x) x[, common, drop = FALSE])
  }
  if (!is.null(metadata)) metadata <- metadata[common, , drop = FALSE]

  result <- list(
    species = species,
    taxonomy = taxonomy,
    modules = modules,
    module.info = module.info,
    completeness = completeness,
    functions = functions,
    function.info = info,
    carriers = carriers,
    report = report,
    metadata = metadata,
    source = "meteor2",
    versions = list(
      meteor = .m7_report_values(report, c("profiling_meteor_version", "mapping_meteor_version")),
      catalogue = .m7_report_values(report, c("profiling_reference_name", "reference_name")),
      normalization = .m7_report_values(report, "normalization")
    ),
    prefix = prefix,
    samples = common,
    module7.available = all(module.tables),
    validation = validation
  )
  class(result) <- c("ctx_data", "list")
  result
}

#' Compute species contributions to Meteor2 modules
#'
#' @description A species contributes its abundance to a module in a sample when
#' its module completeness is at least `threshold`; otherwise its contribution is
#' zero. Module abundance is the sum of those carrier contributions.
#' @param ctx A full-catalogue object returned by [M7ReadMeteor2Bundle()].
#' @param threshold Module completeness threshold from 0 to 1.
#' @param modules Optional module IDs to retain.
#' @param abundance.cache Optional module-by-sample abundance matrix from
#' [M7PrepareCompleteness()].
#' @return A `ctx_contribution` object with the recalculated module abundance matrix,
#' long-form species contributions, a carrier summary and, when applicable, the
#' maximum difference from Meteor2's own module table.
#' @export
M7ComputeContribution <- function(ctx, threshold = 0.9, modules = NULL,
                                     abundance.cache = NULL) {
  if (!inherits(ctx, "ctx_data") || !isTRUE(ctx$module7.available)) {
    stop("Module contributions require a full Meteor2 catalogue bundle.")
  }
  if (!is.numeric(threshold) || length(threshold) != 1 || is.na(threshold) ||
      threshold < 0 || threshold > 1) {
    stop("threshold must be one number from 0 to 1.")
  }

  available <- rownames(ctx$modules)
  if (is.null(modules)) {
    modules <- available
  } else {
    modules <- unique(as.character(modules))
    if (length(modules) == 0) {
      stop("modules cannot be empty.")
    }
    unknown <- setdiff(modules, available)
    if (length(unknown) > 0) {
      stop("Unknown module IDs: ", paste(utils::head(unknown, 5), collapse = ", "), ".")
    }
  }

  x <- ctx$completeness[ctx$completeness$mod_id %in% modules, , drop = FALSE]
  species.index <- match(x$msp_name, rownames(ctx$species))
  sample.index <- match(x$sample, colnames(ctx$species))
  x$contribution <- 0
  keep <- x$completeness >= threshold
  x$contribution[keep] <- ctx$species[cbind(species.index[keep], sample.index[keep])]

  if (is.null(abundance.cache)) {
    module.abundance <- matrix(
      0,
      nrow = length(modules),
      ncol = ncol(ctx$species),
      dimnames = list(modules, colnames(ctx$species))
    )
    if (nrow(x) > 0) {
      summed <- stats::aggregate(contribution ~ mod_id + sample, data = x, FUN = sum)
      module.abundance[cbind(match(summed$mod_id, modules), match(summed$sample, colnames(ctx$species)))] <- summed$contribution
    }
  } else {
    abundance.cache <- as.matrix(abundance.cache)
    if (!identical(rownames(abundance.cache), modules) ||
        !identical(colnames(abundance.cache), colnames(ctx$species))) {
      stop("Cached module abundance does not match the requested modules and samples.")
    }
    module.abundance <- abundance.cache
  }

  carrier.table <- stats::aggregate(
    cbind(
      completeness.sum = x$completeness,
      prevalence.count = as.numeric(x$completeness >= threshold),
      contribution.sum = x$contribution
    ) ~ mod_id + msp_name,
    data = x,
    FUN = sum
  )
  sample.count <- ncol(ctx$species)
  carrier.table$mean_completeness <- carrier.table$completeness.sum / sample.count
  carrier.table$prevalence <- carrier.table$prevalence.count / sample.count
  carrier.table$mean_contribution <- carrier.table$contribution.sum / sample.count
  carrier.table$completeness.sum <- NULL
  carrier.table$prevalence.count <- NULL
  carrier.table$contribution.sum <- NULL
  tax.index <- match(carrier.table$msp_name, ctx$taxonomy$msp_name)
  tax.columns <- setdiff(colnames(ctx$taxonomy), "msp_name")
  if (length(tax.columns) > 0) {
    carrier.table <- cbind(
      carrier.table,
      ctx$taxonomy[tax.index, tax.columns, drop = FALSE],
      stringsAsFactors = FALSE
    )
  }

  meteor.difference <- NA_real_
  report.threshold <- unique(ctx$report$module_completeness)
  report.threshold <- suppressWarnings(as.numeric(as.character(report.threshold)))
  report.threshold <- report.threshold[is.finite(report.threshold)]
  if (length(report.threshold) == 1 && isTRUE(all.equal(report.threshold, threshold)) &&
      all(modules %in% rownames(ctx$modules))) {
    meteor.difference <- max(
      abs(module.abundance - ctx$modules[modules, colnames(module.abundance), drop = FALSE]),
      na.rm = TRUE
    )
  }

  result <- list(
    threshold = threshold,
    module.abundance = module.abundance,
    contributions = x,
    carrier.table = carrier.table,
    meteor.max.abs.difference = meteor.difference
  )
  class(result) <- c("ctx_contribution", "list")
  result
}

#' Prepare and cache Meteor2 module contributions for a completeness threshold
#'
#' @param ctx A full-catalogue object returned by [M7ReadMeteor2Bundle()].
#' @param completeness Completeness threshold from 0 to 1.
#' @param cache An optional cache previously returned by this function.
#' @return A `ctx_completeness_cache` object with module abundance and counts.
#' @export
M7PrepareCompleteness <- function(ctx, completeness = 0.9, cache = NULL) {
  if (!inherits(ctx, "ctx_data") || !isTRUE(ctx$module7.available)) {
    stop("Module completeness preparation requires a full Meteor2 catalogue bundle.")
  }
  completeness <- .m7_proportion(completeness, "completeness")
  if (completeness < 0.5) {
    stop("completeness must be between 0.5 and 1 for Module 7 processing.")
  }

  cache.matches <- inherits(cache, "ctx_completeness_cache") &&
    isTRUE(all.equal(cache$completeness, completeness)) &&
    identical(cache$module.ids, rownames(ctx$modules)) &&
    identical(cache$samples, colnames(ctx$species))
  module.abundance <- if (cache.matches) cache$module.abundance else {
    .m7_compute_module_abundance(ctx, completeness)
  }
  present <- rowSums(module.abundance > 0) > 0
  result <- list(
    source = "Meteor2",
    completeness = completeness,
    module.ids = rownames(ctx$modules),
    samples = colnames(ctx$species),
    module.total = nrow(ctx$modules),
    module.after.completeness = sum(present),
    module.abundance = module.abundance
  )
  class(result) <- c("ctx_completeness_cache", "list")
  result
}

.m7_compute_module_abundance <- function(ctx, completeness) {
  x <- ctx$completeness
  species.index <- match(x$msp_name, rownames(ctx$species))
  sample.index <- match(x$sample, colnames(ctx$species))
  keep <- x$completeness >= completeness
  contribution <- numeric(nrow(x))
  contribution[keep] <- ctx$species[cbind(species.index[keep], sample.index[keep])]
  x$contribution <- contribution

  module.abundance <- matrix(
    0,
    nrow = nrow(ctx$modules),
    ncol = ncol(ctx$species),
    dimnames = list(rownames(ctx$modules), colnames(ctx$species))
  )
  if (nrow(x) > 0) {
    summed <- stats::aggregate(contribution ~ mod_id + sample, data = x, FUN = sum)
    module.abundance[cbind(match(summed$mod_id, rownames(module.abundance)),
                           match(summed$sample, colnames(module.abundance)))] <- summed$contribution
  }
  module.abundance
}

.m7_cache_matches <- function(ctx, completeness, cache) {
  inherits(cache, "ctx_completeness_cache") &&
    isTRUE(all.equal(cache$completeness, completeness)) &&
    identical(cache$module.ids, rownames(ctx$modules)) &&
    identical(cache$samples, colnames(ctx$species))
}

.m7_contribution <- function(ctx, completeness, completeness.cache = NULL) {
  if (is.null(completeness.cache)) {
    return(M7ComputeContribution(ctx, threshold = completeness))
  }
  if (!.m7_cache_matches(ctx, completeness, completeness.cache)) {
    stop("The cached module contributions do not match this dataset and completeness threshold.")
  }
  M7ComputeContribution(ctx, threshold = completeness,
                            abundance.cache = completeness.cache$module.abundance)
}

#' Summarize a Module 7 input bundle
#'
#' @description Builds the information needed by the Module 7 data-check page
#' without changing the input data.
#' @param ctx An object returned by [M7ReadMeteor2Bundle()].
#' @return A `ctx_check` object containing an overall summary, one row per sample,
#' validation messages and whether Module 7 can run.
#' @export
M7ValidateMeteor2Data <- function(ctx) {
  if (!inherits(ctx, "ctx_data")) {
    stop("ctx must be an object returned by M7ReadMeteor2Bundle().")
  }

  sample.summary <- data.frame(sample = ctx$samples, stringsAsFactors = FALSE)
  report.id <- c("sample_name", "sample")[c("sample_name", "sample") %in% colnames(ctx$report)][1]
  report.index <- match(ctx$samples, as.character(ctx$report[[report.id]]))
  report.columns <- c(
    "overall_alignment_rate", "final_mapping_rate", "total_read_count",
    "mapped_reads", "counted_reads", "gene_count", "msp_count",
    "normalization", "module_completeness"
  )
  report.columns <- report.columns[report.columns %in% colnames(ctx$report)]
  for (nm in report.columns) {
    sample.summary[[nm]] <- ctx$report[[nm]][report.index]
  }

  named.modules <- if (is.null(ctx$module.info)) {
    0L
  } else {
    sum(!is.na(ctx$module.info$name) & nzchar(as.character(ctx$module.info$name)))
  }
  metadata.variables <- if (is.null(ctx$metadata)) {
    "none"
  } else {
    paste(setdiff(colnames(ctx$metadata), colnames(ctx$metadata)[1]), collapse = ", ")
  }
  if (!nzchar(metadata.variables)) metadata.variables <- "none"
  function.tables <- if (is.null(ctx$functions)) "none" else paste(names(ctx$functions), collapse = ", ")

  summary <- data.frame(
    item = c(
      "Source", "Samples", "Species/MSPs", "Module 7 available",
      "Candidate modules", "Named modules", "Meteor2 version", "Catalogue",
      "Meteor2 normalization", "Metadata variables", "Functional tables"
    ),
    value = c(
      ctx$source,
      length(ctx$samples),
      nrow(ctx$species),
      isTRUE(ctx$module7.available),
      if (is.null(ctx$modules)) 0 else nrow(ctx$modules),
      named.modules,
      if (length(ctx$versions$meteor) == 0) "unknown" else paste(ctx$versions$meteor, collapse = ", "),
      if (length(ctx$versions$catalogue) == 0) "unknown" else paste(ctx$versions$catalogue, collapse = ", "),
      if (length(ctx$versions$normalization) == 0) "unknown" else paste(ctx$versions$normalization, collapse = ", "),
      metadata.variables,
      function.tables
    ),
    stringsAsFactors = FALSE
  )

  messages <- ctx$validation
  if (!isTRUE(ctx$module7.available)) {
    messages <- c(messages, "This is a light/species-only bundle; Module 7 requires a full catalogue bundle.")
  }
  if (is.null(ctx$metadata)) {
    messages <- c(messages, "No metadata were supplied; group comparisons are unavailable.")
  }
  if (length(messages) == 0) messages <- "Input tables passed the current Module 7 checks."

  result <- list(
    summary = summary,
    sample.summary = sample.summary,
    messages = messages,
    can.run.module7 = isTRUE(ctx$module7.available)
  )
  class(result) <- c("ctx_check", "list")
  result
}

.m7_proportion <- function(value, name) {
  if (!is.numeric(value) || length(value) != 1 || is.na(value) || value < 0 || value > 1) {
    stop(name, " must be one number from 0 to 1.")
  }
  value
}

.m7_nonnegative <- function(value, name) {
  if (!is.numeric(value) || length(value) != 1 || is.na(value) || value < 0) {
    stop(name, " must be one non-negative number.")
  }
  value
}

.m7_positive_integer <- function(value, name) {
  if (!is.numeric(value) || length(value) != 1 || is.na(value) ||
      value < 1 || value != as.integer(value)) {
    stop(name, " must be one positive integer.")
  }
  as.integer(value)
}

#' Filter and normalize Module 7 data
#'
#' @description Calculates full-input TSS profiles before filtering. It filters
#' taxonomy and completeness-derived module matrices independently, then retains
#' separate log2(TSS + min(TSS)/2) matrices.
#' @param ctx A full-catalogue object returned by [M7ReadMeteor2Bundle()].
#' @param completeness Completeness threshold from 0 to 1.
#' @param species.prevalence Minimum fraction of samples in which a species has
#' positive TSS abundance; the prevalence comparison is strict (`>`).
#' @param species.mean.abundance Minimum mean species TSS percentage.
#' @param module.prevalence Minimum fraction of samples in which a recalculated
#' module has positive TSS abundance; the prevalence comparison is strict (`>`).
#' @param module.mean.abundance Minimum mean module TSS percentage.
#' @param normalization `"none"` keeps original module units in module.abundance;
#' `"relative"` returns module TSS percentages there. TSS and log2 matrices are
#' returned in separate fields either way.
#' @param completeness.cache Optional cache from [M7PrepareCompleteness()].
#' @return A `ctx_processed` object with filtered species and module TSS matrices,
#' separate log2 matrices, contributions, carrier summaries, module information,
#' and a filter summary.
#' @export
M7ProcessMeteor2Data <- function(ctx, completeness = 0.9,
                           species.prevalence = 0,
                           species.mean.abundance = 0,
                           module.prevalence = 0,
                           module.mean.abundance = 0,
                           normalization = c("none", "relative"),
                           completeness.cache = NULL) {
  if (!inherits(ctx, "ctx_data") || !isTRUE(ctx$module7.available)) {
    stop("Module 7 processing requires a full Meteor2 catalogue bundle.")
  }
  completeness <- .m7_proportion(completeness, "completeness")
  if (completeness < 0.5) {
    stop("completeness must be between 0.5 and 1 for Module 7 processing.")
  }
  species.prevalence <- .m7_proportion(species.prevalence, "species.prevalence")
  module.prevalence <- .m7_proportion(module.prevalence, "module.prevalence")
  species.mean.abundance <- .m7_nonnegative(species.mean.abundance, "species.mean.abundance")
  module.mean.abundance <- .m7_nonnegative(module.mean.abundance, "module.mean.abundance")
  normalization <- match.arg(normalization)

  species.tss.full <- .m7_tss_percent(ctx$species)
  species.prevalence.value <- rowMeans(species.tss.full > 0)
  species.mean.value <- rowMeans(species.tss.full)
  keep.species <- species.prevalence.value > species.prevalence &
    species.mean.value >= species.mean.abundance
  if (!any(keep.species)) {
    stop("The species filters removed every species.")
  }

  # Build function abundance from the complete input taxonomy before applying
  # the independent species and module filters.
  contribution <- .m7_contribution(ctx, completeness, completeness.cache)
  raw.module.abundance.full <- contribution$module.abundance
  module.tss.full <- .m7_tss_percent(raw.module.abundance.full)
  module.prevalence.value <- rowMeans(module.tss.full > 0)
  module.mean.value <- rowMeans(module.tss.full)
  keep.modules <- module.prevalence.value > module.prevalence &
    module.mean.value >= module.mean.abundance
  if (!any(keep.modules)) {
    stop("The module filters removed every module.")
  }
  retained.modules <- rownames(raw.module.abundance.full)[keep.modules]
  raw.module.abundance <- raw.module.abundance.full[retained.modules, , drop = FALSE]
  module.tss <- module.tss.full[retained.modules, , drop = FALSE]

  filtered.ctx <- ctx
  filtered.ctx$raw.species <- ctx$species[keep.species, , drop = FALSE]
  filtered.ctx$species <- species.tss.full[keep.species, , drop = FALSE]
  filtered.ctx$taxonomy <- ctx$taxonomy[
    match(rownames(filtered.ctx$species), ctx$taxonomy$msp_name), , drop = FALSE
  ]
  filtered.ctx$completeness <- ctx$completeness[
    ctx$completeness$msp_name %in% rownames(filtered.ctx$species), , drop = FALSE
  ]

  contribution$contributions <- contribution$contributions[
    contribution$contributions$msp_name %in% rownames(filtered.ctx$species), , drop = FALSE
  ]
  contribution$carrier.table <- contribution$carrier.table[
    contribution$carrier.table$msp_name %in% rownames(filtered.ctx$species), , drop = FALSE
  ]
  contribution$contributions <- contribution$contributions[
    contribution$contributions$mod_id %in% retained.modules, , drop = FALSE
  ]
  contribution$carrier.table <- contribution$carrier.table[
    contribution$carrier.table$mod_id %in% retained.modules, , drop = FALSE
  ]
  contribution$meteor.max.abs.difference <- NA_real_

  totals.full <- colSums(raw.module.abundance.full)
  sample.scale <- rep(0, length(totals.full))
  sample.scale[totals.full > 0] <- 100 / totals.full[totals.full > 0]
  names(sample.scale) <- colnames(raw.module.abundance.full)
  module.abundance <- raw.module.abundance
  if (normalization == "relative") {
    module.abundance <- module.tss
    contribution$contributions$contribution <- contribution$contributions$contribution *
      sample.scale[match(contribution$contributions$sample, names(sample.scale))]
  }
  contribution$module.abundance <- module.abundance

  contribution$carrier.table$mean_contribution <- 0
  if (nrow(contribution$contributions) > 0) {
    mean.contribution <- stats::aggregate(
      contribution ~ mod_id + msp_name,
      data = contribution$contributions,
      FUN = sum
    )
    mean.contribution$contribution <- mean.contribution$contribution / ncol(filtered.ctx$species)
    carrier.key <- paste(contribution$carrier.table$mod_id, contribution$carrier.table$msp_name, sep = "\r")
    mean.key <- paste(mean.contribution$mod_id, mean.contribution$msp_name, sep = "\r")
    contribution$carrier.table$mean_contribution <- mean.contribution$contribution[
      match(carrier.key, mean.key)
    ]
    contribution$carrier.table$mean_contribution[
      is.na(contribution$carrier.table$mean_contribution)
    ] <- 0
  }

  module.info <- ctx$module.info[
    match(retained.modules, ctx$module.info$id), , drop = FALSE
  ]
  species.log2 <- .m7_log2_tss(filtered.ctx$species)
  module.log2 <- .m7_log2_tss(module.tss)
  filter.summary <- data.frame(
    feature = c("Species/MSPs", "Modules"),
    before = c(nrow(ctx$species), nrow(ctx$modules)),
    after = c(sum(keep.species), sum(keep.modules)),
    removed = c(nrow(ctx$species) - sum(keep.species), nrow(ctx$modules) - sum(keep.modules)),
    stringsAsFactors = FALSE
  )

  result <- list(
    ctx = filtered.ctx,
    species = filtered.ctx$species,
    raw.species = filtered.ctx$raw.species,
    species.tss = filtered.ctx$species,
    species.log2 = species.log2$matrix,
    species.log2.pseudocount = species.log2$pseudocount,
    taxonomy = filtered.ctx$taxonomy,
    module.abundance = module.abundance,
    raw.module.abundance = raw.module.abundance,
    module.tss = module.tss,
    module.log2 = module.log2$matrix,
    module.log2.pseudocount = module.log2$pseudocount,
    module.info = module.info,
    contribution = contribution,
    metadata = filtered.ctx$metadata,
    completeness = completeness,
    normalization = normalization,
    abundance.units = if (normalization == "relative") "TSS (%)" else "original Meteor2 module units",
    filters = list(
      species.prevalence = species.prevalence,
      species.mean.abundance = species.mean.abundance,
      module.prevalence = module.prevalence,
      module.mean.abundance = module.mean.abundance
    ),
    filter.summary = filter.summary
  )
  class(result) <- c("ctx_processed", "list")
  result
}

.m7_base_data <- function(x) {
  if (inherits(x, "ctx_processed")) return(x$ctx)
  if (inherits(x, "ctx_data")) return(x)
  stop("Expected a ctx_data or ctx_processed object.")
}

.m7_contribution_for <- function(x, threshold = 0.9, modules = NULL) {
  if (inherits(x, "ctx_processed")) {
    contribution <- x$contribution
    available <- rownames(contribution$module.abundance)
    if (is.null(modules)) modules <- available
    modules <- unique(as.character(modules))
    if (length(modules) == 0) stop("modules cannot be empty.")
    unknown <- setdiff(modules, available)
    if (length(unknown) > 0) {
      stop("Unknown or filtered module IDs: ", paste(utils::head(unknown, 5), collapse = ", "), ".")
    }
    contribution$module.abundance <- contribution$module.abundance[modules, , drop = FALSE]
    contribution$contributions <- contribution$contributions[
      contribution$contributions$mod_id %in% modules, , drop = FALSE
    ]
    contribution$carrier.table <- contribution$carrier.table[
      contribution$carrier.table$mod_id %in% modules, , drop = FALSE
    ]
    return(contribution)
  }
  M7ComputeContribution(x, threshold, modules)
}

.m7_group_vector <- function(ctx, group, group.levels = NULL) {
  ctx <- .m7_base_data(ctx)
  samples <- colnames(ctx$species)
  if (is.character(group) && length(group) == 1 && !is.null(ctx$metadata) &&
      group %in% colnames(ctx$metadata)) {
    values <- ctx$metadata[[group]]
    names(values) <- rownames(ctx$metadata)
  } else {
    values <- group
    if (is.null(names(values))) {
      if (length(values) != length(samples)) {
        stop("An unnamed group vector must have one value per sample.")
      }
      names(values) <- samples
    }
  }
  values <- as.character(values[samples])
  names(values) <- samples
  if (anyNA(values) || any(!nzchar(values))) {
    stop("Every retained sample must have a group value.")
  }
  present <- unique(values)
  if (is.null(group.levels)) {
    if (length(present) != 2) {
      stop("Choose two group.levels when the metadata contains ", length(present), " groups.")
    }
    group.levels <- present
  }
  if (length(group.levels) != 2 || length(unique(group.levels)) != 2 ||
      !all(group.levels %in% present)) {
    stop("group.levels must name two distinct groups present in the data.")
  }
  list(values = values, levels = as.character(group.levels))
}

#' Compute the carrier-species shift between two groups
#'
#' @param ctx A full-catalogue object returned by [M7ReadMeteor2Bundle()] or a processed
#' object returned by [M7ProcessMeteor2Data()]. For processed input, its selected threshold,
#' filters and normalization are retained.
#' @param module One module ID.
#' @param group A metadata column name, or a group vector named by sample.
#' @param threshold Module completeness threshold from 0 to 1.
#' @param group.levels Optional two groups in the order `A`, `B`; shift is B minus A.
#' @return One row per carrier species with its mean contribution in both groups and
#' the contribution shift from group A to group B.
#' @export
M7ComputeContributionShift <- function(ctx, module, group, threshold = 0.9, group.levels = NULL) {
  if (length(module) != 1) stop("module must be one module ID.")
  base.ctx <- .m7_base_data(ctx)
  groups <- .m7_group_vector(ctx, group, group.levels)
  contribution <- .m7_contribution_for(ctx, threshold, module)
  x <- contribution$contributions
  species <- unique(x$msp_name)
  means <- matrix(0, nrow = length(species), ncol = 2,
                  dimnames = list(species, c("mean_a", "mean_b")))
  for (i in seq_along(groups$levels)) {
    samples <- names(groups$values)[groups$values == groups$levels[i]]
    part <- x[x$sample %in% samples, , drop = FALSE]
    if (nrow(part) > 0) {
      total <- stats::aggregate(contribution ~ msp_name, part, sum)
      means[match(total$msp_name, species), i] <- total$contribution / length(samples)
    }
  }
  result <- data.frame(
    mod_id = module,
    msp_name = species,
    group_a = groups$levels[1],
    group_b = groups$levels[2],
    mean_a = means[, 1],
    mean_b = means[, 2],
    shift = means[, 2] - means[, 1],
    stringsAsFactors = FALSE
  )
  result <- result[result$mean_a > 0 | result$mean_b > 0, , drop = FALSE]
  tax.index <- match(result$msp_name, base.ctx$taxonomy$msp_name)
  tax.columns <- setdiff(colnames(base.ctx$taxonomy), "msp_name")
  if (length(tax.columns) > 0) {
    result <- cbind(result, base.ctx$taxonomy[tax.index, tax.columns, drop = FALSE], stringsAsFactors = FALSE)
  }
  result <- result[order(abs(result$shift), decreasing = TRUE), , drop = FALSE]
  rownames(result) <- NULL
  result
}

#' Compute functional redundancy of module carriers
#'
#' @param ctx A full-catalogue object returned by [M7ReadMeteor2Bundle()] or a processed
#' object returned by [M7ProcessMeteor2Data()]. For processed input, its selected threshold,
#' filters and normalization are retained.
#' @param threshold Module completeness threshold from 0 to 1.
#' @param modules Optional module IDs to retain.
#' @return A data frame with module, sample, carrier count and Shannon diversity of
#' positive species contributions.
#' @export
M7ComputeRedundancy <- function(ctx, threshold = 0.9, modules = NULL) {
  base.ctx <- .m7_base_data(ctx)
  contribution <- .m7_contribution_for(ctx, threshold, modules)
  module.ids <- rownames(contribution$module.abundance)
  sample.ids <- colnames(contribution$module.abundance)
  result <- expand.grid(
    mod_id = module.ids,
    sample = sample.ids,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  result$carrier_count <- 0L
  result$shannon <- 0

  positive <- contribution$contributions[contribution$contributions$contribution > 0, , drop = FALSE]
  if (nrow(positive) > 0) {
    key <- paste(positive$mod_id, positive$sample, sep = "\r")
    split.values <- split(positive$contribution, key)
    result.key <- paste(result$mod_id, result$sample, sep = "\r")
    hit <- match(names(split.values), result.key)
    result$carrier_count[hit] <- vapply(split.values, length, integer(1))
    result$shannon[hit] <- vapply(split.values, function(value) {
      proportion <- value / sum(value)
      -sum(proportion * log(proportion))
    }, numeric(1))
  }

  if (!is.null(base.ctx$module.info)) {
    info.index <- match(result$mod_id, base.ctx$module.info$id)
    info.columns <- setdiff(colnames(base.ctx$module.info), "id")
    result <- cbind(result, base.ctx$module.info[info.index, info.columns, drop = FALSE], stringsAsFactors = FALSE)
  }
  rownames(result) <- NULL
  result
}

############ Module 7 differential abundance: LinDA, ANCOM-BC2, MaAsLin2 ############
# Functions named .m7_da_*. They fit the same models, with the same settings, as the Multiple Regression page
# (PerformLinDA, PerformANCOMBC2, .perform.my.maaslin in general_anal.R and utils_maaslin.R):
#   .m7_da_run      checks the method and calls the three steps below
#   .m7_da_prepare  aligns samples, builds the model terms, checks groups and covariates
#   .m7_da_linda / .m7_da_ancombc2 / .m7_da_maaslin2   one fit each, returning the shared columns
#   .m7_da_finish   the result table M7PerformModuleDA and M7PerformHumannDA return
# The abundances are analysed as they are: never rounded or scaled. Whole numbers are read as counts; anything else
# (Meteor2 and HUMAnN abundances are almost always fractions) as relative abundances, the way the Multiple
# Regression page reads a table uploaded as Normalized data.
.m7_da_methods <- c("linda", "ancombc2", "maaslin2")

.m7_da_run <- function(abundance, metadata, group, group.levels, method,
                        covariates = NULL, min.replicates = 2) {
  if (!method %in% .m7_da_methods) stop("Unsupported covariate-adjusted differential abundance method.")
  prep <- .m7_da_prepare(abundance, metadata, group, group.levels, covariates, min.replicates)
  fit <- switch(method,
                linda = .m7_da_linda(prep),
                ancombc2 = .m7_da_ancombc2(prep),
                maaslin2 = .m7_da_maaslin2(prep))
  .m7_da_finish(prep, fit, method)
}

.m7_da_prepare <- function(abundance, metadata, group, group.levels, covariates, min.replicates) {
  if (is.null(metadata) || !group %in% names(metadata)) {
    stop("The selected group column is not available in the metadata.")
  }
  covariates <- unique(as.character(covariates))
  covariates <- setdiff(covariates[nzchar(covariates)], group)
  if (length(covariates) == 0) {
    stop("Choose at least one covariate for LinDA, ANCOM-BC2, or MaAsLin2.")
  }
  if (any(!covariates %in% names(metadata))) {
    stop("One or more selected covariates are not present in the metadata.")
  }
  if (length(group.levels) != 2 || !all(group.levels %in% unique(as.character(metadata[[group]])))) {
    stop("Choose two valid levels for the group comparison.")
  }

  abundance <- as.matrix(abundance)
  metadata <- as.data.frame(metadata, check.names = FALSE)
  samples <- intersect(colnames(abundance), rownames(metadata))
  if (length(samples) == 0) stop("No samples overlap between abundance and metadata.")
  abundance <- abundance[, samples, drop = FALSE]
  metadata <- metadata[samples, , drop = FALSE]
  keep <- as.character(metadata[[group]]) %in% group.levels
  keep <- keep & stats::complete.cases(metadata[, unique(c(group, covariates)), drop = FALSE])
  abundance <- abundance[, keep, drop = FALSE]
  metadata <- metadata[keep, , drop = FALSE]
  # the first level is the reference, so the effect is group.levels[2] relative to group.levels[1]
  metadata[[group]] <- factor(as.character(metadata[[group]]), levels = group.levels)
  for (variable in covariates) {
    if (is.character(metadata[[variable]]) || is.logical(metadata[[variable]])) {
      metadata[[variable]] <- factor(metadata[[variable]])
    }
    if (is.factor(metadata[[variable]])) metadata[[variable]] <- droplevels(metadata[[variable]])
    if (length(unique(metadata[[variable]])) < 2) {
      stop("The selected covariate has fewer than two observed values: ", variable)
    }
  }
  group.counts <- table(metadata[[group]])
  if (length(group.counts) != 2 || any(group.counts < min.replicates)) {
    stop("Each selected group needs at least ", min.replicates,
         " complete samples after removing missing covariate values.")
  }

  # metadata names as model terms: syntactic, so they can be pasted into a formula
  terms <- make.names(c(group, covariates), unique = TRUE)
  meta <- metadata[, c(group, covariates), drop = FALSE]
  names(meta) <- terms
  list(abundance = abundance, meta = meta, group.levels = group.levels, group.counts = group.counts,
       group.term = terms[1], fixed.terms = terms,
       # the coefficient of the comparison, named as the model matrix names it (group term + compared level)
       target = colnames(stats::model.matrix(stats::reformulate(terms[1]), meta))[2],
       is.count = .is.whole(abundance))
}

# Each fit returns data.frame(feature, log2FoldChange, lfcSE, stat, pvalue, padj), the columns .cov_da_finish reads.
.m7_da_coef <- function(out, label) {
  if (is.null(out) || nrow(out) == 0) stop(label, " did not return the selected group contrast.")
  data.frame(feature = rownames(out), log2FoldChange = out$log2FoldChange, lfcSE = out$lfcSE,
             stat = out$stat, pvalue = out$pvalue, padj = out$padj, stringsAsFactors = FALSE)
}

# As PerformLinDA: formula as text, winsorised at 0.97, no prevalence cut; counts as type "count" with a library-size
# cut of 1, relative abundances as type "proportion" with no cut (.linda.input).
.m7_da_linda <- function(prep) {
  formula <- paste0("~", paste(prep$fixed.terms, collapse = "+"))
  type <- if (prep$is.count) "count" else "proportion"
  fit <- .linda_core(prep$abundance, prep$meta, formula = formula, type = type,
                     prev.cut = 0, lib.cut = if (prep$is.count) 1 else 0, winsor.quan = 0.97)
  term <- intersect(prep$target, fit$variables)
  .m7_da_coef(if (length(term)) fit$output[[term]] else NULL, "LinDA")
}

# As PerformANCOMBC2, which models read counts: a table that is not whole numbers is refused, never rounded.
.m7_da_ancombc2 <- function(prep) {
  if (!prep$is.count) {
    stop("ANCOM-BC2 models read counts, and these abundances are not whole numbers ",
         "(Meteor2 and HUMAnN report relative abundances). Use LinDA, MaAsLin2, the Wilcoxon test or the t-test instead.")
  }
  fit <- .ancombc2_core(prep$abundance, prep$meta, paste(prep$fixed.terms, collapse = " + "),
                        group = prep$group.term, alpha = 0.05)
  if (is.null(fit)) {
    stop("ANCOM-BC2 could not fit this model. Check that it is installed and the data support the selected covariates.")
  }
  .m7_da_coef(.ancombc2_coef(fit$res, prep$target), "ANCOM-BC2")
}

# As .perform.my.maaslin: a linear model; counts are TSS-normalised and log-transformed, relative abundances are
# taken as they are. The first level of each factor is its reference. .prepare.maaslin2 reads its settings from the
# global maaslin.para and writes dat.in.qs to the working folder, so both are set for the call and restored after it.
.m7_da_maaslin2 <- function(prep) {
  if (!exists(".prepare.maaslin2", mode = "function")) .load.scripts.on.demand("utils_maaslin.Rc")
  norm <- if (prep$is.count) "TSS" else "NONE"
  trans <- if (prep$is.count) "LOG" else "NONE"
  refs <- vapply(prep$fixed.terms, function(term) {
    value <- prep$meta[[term]]
    if (is.factor(value)) paste(term, levels(value)[1], sep = ",") else ""
  }, character(1))
  reference <- paste(refs[nzchar(refs)], collapse = ";")
  data <- as.data.frame(t(prep$abundance), check.names = FALSE)
  features <- colnames(data)
  colnames(data) <- make.names(features, unique = TRUE)
  feature.map <- stats::setNames(features, colnames(data))

  had.para <- exists("maaslin.para", envir = .GlobalEnv, inherits = FALSE)
  old.para <- if (had.para) get("maaslin.para", envir = .GlobalEnv) else NULL
  old.dir <- getwd()
  work.dir <- tempfile("module7-maaslin-")
  dir.create(work.dir, recursive = TRUE)
  on.exit({
    setwd(old.dir)
    unlink(work.dir, recursive = TRUE)
    if (had.para) assign("maaslin.para", old.para, envir = .GlobalEnv)
    else if (exists("maaslin.para", envir = .GlobalEnv, inherits = FALSE)) rm("maaslin.para", envir = .GlobalEnv)
  }, add = TRUE)
  assign("maaslin.para", list(
    input_data = data, input_metadata = prep$meta, fixed_effects = prep$fixed.terms, reference = reference,
    max_significance = 0.05, min_abundance = 0, min_prevalence = 0, min_variance = 0,
    normalization = norm, transform = trans
  ), envir = .GlobalEnv)
  setwd(work.dir)
  .prepare.maaslin2(case = 1, input_data = data, input_metadata = prep$meta, analysis_method = "LM",
                    normalization = norm, transform = trans, max_significance = 0.05,
                    min_abundance = 0, min_prevalence = 0, min_variance = 0, cores = 1, reference = reference)
  res <- ov_qs_read("dat.in.qs")$my.res$results
  if (is.null(res) || nrow(res) == 0) stop("MaAsLin2 returned no feature results.")
  res <- res[res$metadata == prep$group.term & res$value == prep$group.levels[2], , drop = FALSE]
  out <- data.frame(log2FoldChange = res$coef, lfcSE = res$stderr, stat = res$coef / res$stderr,
                    pvalue = res$pval, padj = res$qval,
                    row.names = make.unique(unname(feature.map[as.character(res$feature)])))
  .m7_da_coef(out, "MaAsLin2")
}

.m7_da_finish <- function(prep, fit, method) {
  result <- data.frame(
    feature_id = fit$feature, group_a = prep$group.levels[1], group_b = prep$group.levels[2],
    n_a = unname(prep$group.counts[1]), n_b = unname(prep$group.counts[2]),
    estimate = fit$log2FoldChange, stderr = fit$lfcSE, statistic = fit$stat,
    p.value = fit$pvalue, FDR = fit$padj, method = method, stringsAsFactors = FALSE
  )
  result <- result[!is.na(result$feature_id), , drop = FALSE]
  result <- result[order(result$FDR, result$p.value, na.last = TRUE), , drop = FALSE]
  rownames(result) <- NULL
  attr(result, "input") <- if (prep$is.count) "counts" else "relative abundance"
  result
}

#' Compare module abundance between two groups
#'
#' @description Compares retained modules between two selected groups using
#' Wilcoxon, t-test, LinDA, ANCOM-BC2, or MaAsLin2. The latter three use the
#' selected covariates as fixed effects.
#' @param x A `ctx_data` or `ctx_processed` object.
#' @param group A metadata column name, or a group vector named by sample.
#' @param method `"wilcox"` (default) or `"t.test"`.
#' @param group.levels Optional two groups in the order `A`, `B`; the reported
#' difference is mean B minus mean A.
#' @param min.replicates Minimum number of samples required in each group.
#' @param p.adjust.method Method passed to [stats::p.adjust()].
#' @param threshold Completeness threshold used only when `x` is unprocessed.
#' @return A `ctx_da` data frame with group summaries, effect, test statistic,
#' p-value and adjusted p-value.
#' @export
M7PerformModuleDA <- function(x, group, method = c("wilcox", "t.test", "linda", "ancombc2", "maaslin2"),
                            group.levels = NULL, covariates = NULL, min.replicates = 2,
                            p.adjust.method = "BH", threshold = 0.9) {
  method <- match.arg(method)
  min.replicates <- .m7_positive_integer(min.replicates, "min.replicates")
  if (min.replicates < 2) {
    stop("min.replicates must be at least 2.")
  }
  processed <- if (inherits(x, "ctx_processed")) x else M7ProcessMeteor2Data(x, completeness = threshold)
  base.ctx <- processed$ctx
  if (method %in% c("linda", "ancombc2", "maaslin2")) {
    group.levels <- if (is.null(group.levels)) {
      values <- unique(as.character(base.ctx$metadata[[group]]))
      values[!is.na(values)]
    } else group.levels
    return(.m7_da_run(
      processed$module.abundance, base.ctx$metadata, group, group.levels,
      method, covariates = covariates, min.replicates = min.replicates
    ))
  }
  groups <- .m7_group_vector(base.ctx, group, group.levels)
  group.a <- names(groups$values)[groups$values == groups$levels[1]]
  group.b <- names(groups$values)[groups$values == groups$levels[2]]
  if (length(group.a) < min.replicates || length(group.b) < min.replicates) {
    stop(
      "Group comparison requires at least ", min.replicates,
      " samples in each selected group; found ", groups$levels[1], " = ", length(group.a),
      " and ", groups$levels[2], " = ", length(group.b), "."
    )
  }

  abundance <- processed$module.abundance
  test.one <- function(value.a, value.b) {
    if (length(unique(c(value.a, value.b))) < 2) {
      return(c(statistic = 0, p.value = 1))
    }
    fit <- tryCatch(
      if (method == "wilcox") {
        suppressWarnings(stats::wilcox.test(value.a, value.b, exact = FALSE))
      } else {
        suppressWarnings(stats::t.test(value.a, value.b))
      },
      error = function(...) NULL
    )
    if (is.null(fit)) return(c(statistic = NA_real_, p.value = NA_real_))
    c(statistic = unname(fit$statistic), p.value = fit$p.value)
  }

  tested <- t(vapply(seq_len(nrow(abundance)), function(i) {
    test.one(abundance[i, group.a], abundance[i, group.b])
  }, numeric(2)))
  result <- data.frame(
    mod_id = rownames(abundance),
    group_a = groups$levels[1],
    group_b = groups$levels[2],
    n_a = length(group.a),
    n_b = length(group.b),
    mean_a = rowMeans(abundance[, group.a, drop = FALSE]),
    mean_b = rowMeans(abundance[, group.b, drop = FALSE]),
    median_a = apply(abundance[, group.a, drop = FALSE], 1, stats::median),
    median_b = apply(abundance[, group.b, drop = FALSE], 1, stats::median),
    prevalence_a = rowMeans(abundance[, group.a, drop = FALSE] > 0),
    prevalence_b = rowMeans(abundance[, group.b, drop = FALSE] > 0),
    difference = rowMeans(abundance[, group.b, drop = FALSE]) -
      rowMeans(abundance[, group.a, drop = FALSE]),
    statistic = tested[, "statistic"],
    p.value = tested[, "p.value"],
    stringsAsFactors = FALSE
  )
  result$FDR <- stats::p.adjust(result$p.value, method = p.adjust.method)
  info <- processed$module.info[match(result$mod_id, processed$module.info$id), , drop = FALSE]
  info.columns <- setdiff(colnames(info), c("id", "definition"))
  if (length(info.columns) > 0) {
    result <- cbind(result[c("mod_id")], info[info.columns], result[setdiff(colnames(result), "mod_id")])
  }
  result <- result[order(result$FDR, result$p.value, na.last = TRUE), , drop = FALSE]
  rownames(result) <- NULL
  attr(result, "method") <- method
  attr(result, "p.adjust.method") <- p.adjust.method
  class(result) <- c("ctx_da", "data.frame")
  result
}

#' Export Module 7 result tables
#'
#' @param x A processed object returned by [M7ProcessMeteor2Data()].
#' @param out.dir Folder that receives the CSV files.
#' @param differential Optional result from [M7PerformModuleDA()].
#' @param shifts Optional contribution-shift data frame, or a list of such tables.
#' @param redundancy Optional redundancy table. It is calculated from `x` when NULL.
#' @param prefix Safe filename prefix.
#' @return A named character vector of written CSV paths.
#' @export
M7ExportResults <- function(x, out.dir, differential = NULL, shifts = NULL,
                             redundancy = NULL, prefix = "module7") {
  if (!inherits(x, "ctx_processed")) {
    stop("x must be an object returned by M7ProcessMeteor2Data().")
  }
  if (!is.character(prefix) || length(prefix) != 1 ||
      !grepl("^[A-Za-z0-9_.-]+$", prefix)) {
    stop("prefix may contain only letters, numbers, dot, underscore and hyphen.")
  }
  dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)
  out.dir <- normalizePath(out.dir)

  module.abundance <- data.frame(
    mod_id = rownames(x$module.abundance),
    as.data.frame(x$module.abundance, check.names = FALSE),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  completeness <- x$ctx$completeness[
    x$ctx$completeness$msp_name %in% rownames(x$species) &
      x$ctx$completeness$mod_id %in% rownames(x$module.abundance), , drop = FALSE
  ]
  if (is.null(redundancy)) redundancy <- M7ComputeRedundancy(x)
  processing.parameters <- data.frame(
    parameter = c("completeness", "normalization", names(x$filters)),
    value = as.character(c(x$completeness, x$normalization, unlist(x$filters, use.names = FALSE))),
    stringsAsFactors = FALSE
  )
  tables <- list(
    module_abundance = module.abundance,
    module_information = x$module.info,
    contributions = x$contribution$contributions,
    carriers = x$contribution$carrier.table,
    functional_redundancy = redundancy,
    completeness = completeness,
    filter_summary = x$filter.summary,
    processing_parameters = processing.parameters
  )
  if (!is.null(differential)) tables$differential <- as.data.frame(differential)
  if (!is.null(shifts)) {
    if (is.list(shifts) && !is.data.frame(shifts)) {
      shifts <- do.call(rbind, shifts)
      rownames(shifts) <- NULL
    }
    tables$contribution_shifts <- shifts
  }

  paths <- vapply(names(tables), function(nm) {
    path <- file.path(out.dir, paste0(prefix, "_", nm, ".csv"))
    utils::write.csv(tables[[nm]], path, row.names = FALSE, na = "")
    path
  }, character(1))
  paths
}

.m7_species_label <- function(ctx, ids) {
  index <- match(ids, ctx$taxonomy$msp_name)
  label <- rep(NA_character_, length(ids))
  for (rank in c("species", "genus", "family")) {
    if (rank %in% colnames(ctx$taxonomy)) {
      value <- as.character(ctx$taxonomy[[rank]][index])
      use <- (is.na(label) | !nzchar(label)) & !is.na(value) & nzchar(value)
      label[use] <- value[use]
    }
  }
  label[is.na(label) | !nzchar(label)] <- ids[is.na(label) | !nzchar(label)]
  paste0(label, " [", ids, "]")
}

.m7_module_title <- function(ctx, module) {
  index <- match(module, ctx$module.info$id)
  name <- if (is.na(index) || !"name" %in% colnames(ctx$module.info)) NA_character_ else as.character(ctx$module.info$name[index])
  if (is.na(name) || !nzchar(name)) module else paste0(module, ": ", name)
}

.m7_save_plot <- function(plot, file, width, height) {
  if (is.null(file)) return(invisible(plot))
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(filename = file, plot = plot, width = width, height = height, dpi = 300, limitsize = FALSE)
  invisible(plot)
}

#' Plot carrier-species contributions to one module
#'
#' @param x A `ctx_data` or `ctx_processed` object.
#' @param module One module ID.
#' @param group Optional metadata column name or sample-named group vector.
#' @param group.levels Optional two selected groups.
#' @param threshold Completeness threshold used only for unprocessed input.
#' @param top.carriers Number of carrier species shown separately; the remainder
#' are combined as `Other`.
#' @param file Optional image filename.
#' @param width,height Image size in inches.
#' @return A ggplot object.
#' @export
M7PlotContribution <- function(x, module, group = NULL, group.levels = NULL,
                                   threshold = 0.9, top.carriers = 10,
                                   file = NULL, width = 9, height = 6) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required.")
  if (length(module) != 1) stop("module must be one module ID.")
  top.carriers <- .m7_positive_integer(top.carriers, "top.carriers")
  base.ctx <- .m7_base_data(x)
  contribution <- .m7_contribution_for(x, threshold, module)
  values <- contribution$contributions[
    contribution$contributions$contribution > 0, c("sample", "msp_name", "contribution"), drop = FALSE
  ]
  if (nrow(values) == 0) stop("The selected module has no positive carrier contributions.")
  values <- stats::aggregate(contribution ~ sample + msp_name, values, sum)
  totals <- stats::aggregate(contribution ~ msp_name, values, sum)
  totals <- totals[order(totals$contribution, decreasing = TRUE), , drop = FALSE]
  top.ids <- utils::head(totals$msp_name, top.carriers)
  values$carrier_id <- ifelse(values$msp_name %in% top.ids, values$msp_name, "Other")
  values <- stats::aggregate(contribution ~ sample + carrier_id, values, sum)
  values$carrier <- values$carrier_id
  known <- values$carrier_id != "Other"
  values$carrier[known] <- .m7_species_label(base.ctx, values$carrier_id[known])
  values$sample <- factor(values$sample, levels = colnames(base.ctx$species))

  plot <- ggplot2::ggplot(values, ggplot2::aes(x = sample, y = contribution, fill = carrier)) +
    ggplot2::geom_col(width = 0.85) +
    ggplot2::labs(
      title = .m7_module_title(base.ctx, module),
      x = "Sample",
      y = if (inherits(x, "ctx_processed") && x$normalization == "relative") "Contribution (%)" else "Contribution",
      fill = "Carrier species"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  if (!is.null(group)) {
    groups <- .m7_group_vector(base.ctx, group, group.levels)
    values$group <- groups$values[as.character(values$sample)]
    values <- values[values$group %in% groups$levels, , drop = FALSE]
    values$group <- factor(values$group, levels = groups$levels)
    values$sample <- droplevels(values$sample)
    plot <- ggplot2::ggplot(values, ggplot2::aes(x = sample, y = contribution, fill = carrier)) +
      ggplot2::geom_col(width = 0.85) +
      ggplot2::facet_grid(. ~ group, scales = "free_x", space = "free_x") +
      ggplot2::labs(
        title = .m7_module_title(base.ctx, module),
        x = "Sample",
        y = if (inherits(x, "ctx_processed") && x$normalization == "relative") "Contribution (%)" else "Contribution",
        fill = "Carrier species"
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  }
  .m7_save_plot(plot, file, width, height)
  plot
}

#' Plot the carrier contribution shift for one module
#'
#' @param shift A table returned by [M7ComputeContributionShift()].
#' @param top.carriers Maximum number of carriers shown.
#' @param file Optional image filename.
#' @param width,height Image size in inches.
#' @return A ggplot object.
#' @export
M7PlotContributionShift <- function(shift, top.carriers = 20, file = NULL,
                                  width = 8, height = 7) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required.")
  if (!is.data.frame(shift) || nrow(shift) == 0 ||
      !all(c("msp_name", "shift", "group_a", "group_b", "mean_a", "mean_b") %in% colnames(shift))) {
    stop("shift must be a non-empty table returned by M7ComputeContributionShift().")
  }
  top.carriers <- .m7_positive_integer(top.carriers, "top.carriers")
  ordered <- shift[order(abs(shift$shift), decreasing = TRUE), , drop = FALSE]
  shown <- utils::head(ordered, top.carriers)
  remainder <- if (nrow(ordered) > top.carriers) {
    ordered[seq.int(top.carriers + 1L, nrow(ordered)), , drop = FALSE]
  } else {
    ordered[0, , drop = FALSE]
  }
  if (nrow(remainder) > 0) {
    other <- shown[1, , drop = FALSE]
    other$msp_name <- "Other carriers"
    other$mean_a <- sum(remainder$mean_a)
    other$mean_b <- sum(remainder$mean_b)
    other$shift <- sum(remainder$shift)
    shown <- rbind(shown, other)
  }
  species <- if ("species" %in% colnames(shown)) as.character(shown$species) else shown$msp_name
  species[is.na(species) | !nzchar(species)] <- shown$msp_name[is.na(species) | !nzchar(species)]
  carrier <- paste0(species, " [", shown$msp_name, "]")
  carrier[shown$msp_name == "Other carriers"] <- "Other carriers"
  shown$carrier <- carrier
  shown <- shown[order(shown$shift, decreasing = TRUE), , drop = FALSE]
  starting.total <- sum(shift$mean_a)
  ending.total <- sum(shift$mean_b)
  shown$start <- starting.total + c(0, head(cumsum(shown$shift), -1))
  shown$end <- shown$start + shown$shift
  shown$step <- seq_len(nrow(shown)) + 1L
  shown$kind <- ifelse(shown$shift >= 0, shown$group_b, shown$group_a)
  bars <- data.frame(
    carrier = c(paste0("Group A total (", shift$group_a[1], ")"), shown$carrier,
                paste0("Group B total (", shift$group_b[1], ")")),
    start = c(0, shown$start, 0),
    end = c(starting.total, shown$end, ending.total),
    kind = c("Group total", shown$kind, "Group total"),
    step = seq_len(nrow(shown) + 2L),
    stringsAsFactors = FALSE
  )
  bars$carrier <- factor(bars$carrier, levels = rev(bars$carrier))
  plot <- ggplot2::ggplot(bars) +
    ggplot2::geom_rect(ggplot2::aes(xmin = pmin(start, end), xmax = pmax(start, end),
                                   ymin = step - 0.38, ymax = step + 0.38, fill = kind)) +
    ggplot2::scale_y_continuous(breaks = bars$step, labels = as.character(bars$carrier)) +
    ggplot2::labs(
      title = paste0(unique(shift$mod_id), ": contribution shift"),
      x = "Mean module contribution from group A total to group B total",
      y = "Carrier species or group total",
      fill = "Shift direction"
    ) + ggplot2::theme_bw()
  .m7_save_plot(plot, file, width, height)
  plot
}

#' Plot functional redundancy between two groups
#'
#' @param x A `ctx_data` or `ctx_processed` object.
#' @param module One module ID.
#' @param group A metadata column name or sample-named group vector.
#' @param metric `"carrier_count"` or `"shannon"`.
#' @param group.levels Optional two selected groups.
#' @param threshold Completeness threshold used only for unprocessed input.
#' @param file Optional image filename.
#' @param width,height Image size in inches.
#' @return A ggplot object.
#' @export
M7PlotRedundancy <- function(x, module, group,
                                     metric = c("carrier_count", "shannon"),
                                     group.levels = NULL, threshold = 0.9,
                                     file = NULL, width = 7.2, height = 7.2) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required.")
  metric <- match.arg(metric)
  base.ctx <- .m7_base_data(x)
  redundancy <- M7ComputeRedundancy(x, threshold, module)
  groups <- .m7_group_vector(base.ctx, group, group.levels)
  redundancy$group <- groups$values[redundancy$sample]
  redundancy <- redundancy[redundancy$group %in% groups$levels, , drop = FALSE]
  redundancy$value <- redundancy[[metric]]

  plot <- ggplot2::ggplot(
    redundancy,
    ggplot2::aes(x = group, y = value, fill = group)
  ) +
    ggplot2::geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.7) +
    ggplot2::geom_jitter(width = 0.12, size = 2) +
    ggplot2::labs(
      title = .m7_module_title(base.ctx, module),
      x = "Group",
      y = if (metric == "carrier_count") "Number of carrier species" else "Shannon diversity of contributions"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "none")
  .m7_save_plot(plot, file, width, height)
  plot
}

#' Plot a clustered module-completeness heatmap
#'
#' @param x A `ctx_data` or `ctx_processed` object.
#' @param modules Optional module IDs. When NULL, the 20 modules with the largest
#' mean abundance are shown.
#' @param mode `"mean"` completeness across samples, with missing values treated as
#' zero, or `"prevalence"`, the fraction of samples meeting `threshold`.
#' @param threshold Completeness threshold for prevalence mode and for unprocessed
#' module ranking.
#' @param top.species Maximum number of species shown, ranked by mean abundance.
#' @param cluster TRUE to cluster the displayed rows and columns.
#' @param file Optional image filename.
#' @param width,height Image size in inches.
#' @return A ggplot heatmap.
#' @export
M7PlotCompletenessHeatmap <- function(x, modules = NULL,
                                    mode = c("mean", "prevalence"),
                                    threshold = 0.9, top.species = 30,
                                    cluster = TRUE, file = NULL,
                                    width = 9, height = 8) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required.")
  mode <- match.arg(mode)
  threshold <- .m7_proportion(threshold, "threshold")
  top.species <- .m7_positive_integer(top.species, "top.species")
  base.ctx <- .m7_base_data(x)
  contribution <- .m7_contribution_for(x, threshold)
  abundance <- contribution$module.abundance
  if (is.null(modules)) {
    modules <- utils::head(rownames(abundance)[order(rowMeans(abundance), decreasing = TRUE)], 20)
  }
  modules <- unique(as.character(modules))
  if (length(modules) == 0) stop("modules cannot be empty.")
  unknown <- setdiff(modules, rownames(abundance))
  if (length(unknown) > 0) {
    stop("Unknown or filtered module IDs: ", paste(utils::head(unknown, 5), collapse = ", "), ".")
  }
  species.abundance <- if (inherits(x, "ctx_processed")) x$species else base.ctx$species
  species <- utils::head(
    rownames(species.abundance)[order(rowMeans(species.abundance), decreasing = TRUE)],
    top.species
  )

  matrix.value <- matrix(0, nrow = length(species), ncol = length(modules),
                         dimnames = list(species, modules))
  completeness <- base.ctx$completeness[
    base.ctx$completeness$msp_name %in% species &
      base.ctx$completeness$mod_id %in% modules, , drop = FALSE
  ]
  if (nrow(completeness) > 0) {
    completeness$value <- if (mode == "mean") {
      completeness$completeness
    } else {
      as.numeric(completeness$completeness >= threshold)
    }
    aggregated <- stats::aggregate(value ~ msp_name + mod_id, completeness, sum)
    aggregated$value <- aggregated$value / ncol(base.ctx$species)
    matrix.value[cbind(match(aggregated$msp_name, species), match(aggregated$mod_id, modules))] <- aggregated$value
  }

  safe.order <- function(value) {
    if (nrow(value) < 2) return(seq_len(nrow(value)))
    tryCatch(stats::hclust(stats::dist(value))$order, error = function(...) seq_len(nrow(value)))
  }
  row.order <- if (isTRUE(cluster)) safe.order(matrix.value) else seq_len(nrow(matrix.value))
  col.order <- if (isTRUE(cluster)) safe.order(t(matrix.value)) else seq_len(ncol(matrix.value))
  matrix.value <- matrix.value[row.order, col.order, drop = FALSE]

  species.labels <- .m7_species_label(base.ctx, rownames(matrix.value))
  module.names <- base.ctx$module.info$name[match(colnames(matrix.value), base.ctx$module.info$id)]
  module.names <- as.character(module.names)
  long.name <- !is.na(module.names) & nchar(module.names) > 42
  module.names[long.name] <- paste0(substr(module.names[long.name], 1, 39), "...")
  module.labels <- ifelse(
    is.na(module.names) | !nzchar(module.names),
    colnames(matrix.value),
    paste0(colnames(matrix.value), ": ", module.names)
  )
  long <- as.data.frame(as.table(matrix.value), stringsAsFactors = FALSE)
  colnames(long) <- c("msp_name", "mod_id", "value")
  long$species <- factor(
    species.labels[match(long$msp_name, rownames(matrix.value))],
    levels = rev(species.labels)
  )
  long$module <- factor(
    module.labels[match(long$mod_id, colnames(matrix.value))],
    levels = module.labels
  )

  plot <- ggplot2::ggplot(long, ggplot2::aes(x = module, y = species, fill = value)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient(low = "white", high = "#2166AC", limits = c(0, 1)) +
    ggplot2::labs(
      title = "Species-by-module completeness",
      x = "Module",
      y = "Species/MSP",
      fill = if (mode == "mean") "Mean completeness" else paste0("Prevalence ≥ ", threshold)
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8))
  .m7_save_plot(plot, file, width, height)
  plot
}

.m7_module_abundance_matrix <- function(x) {
  if (inherits(x, "ctx_processed")) {
    matrix <- x$module.abundance
    info <- x$module.info
    id <- rownames(matrix)
    type <- as.character(info$type[match(id, info$id)])
    name <- as.character(info$name[match(id, info$id)])
    return(list(matrix = matrix, id = id, type = type, name = name))
  }
  if (inherits(x, "humann_processed")) {
    source.matrix <- x$community.abundance
    source.features <- x$features[!x$features$stratified & !x$features$special, , drop = FALSE]
    ids <- unique(source.features$feature_id)
    matrix <- do.call(cbind, lapply(ids, function(id) {
      rows <- source.features$row[source.features$feature_id == id]
      colSums(source.matrix[rows, , drop = FALSE])
    }))
    if (is.null(dim(matrix))) matrix <- matrix(matrix, ncol = length(ids))
    rownames(matrix) <- colnames(source.matrix)
    matrix <- t(matrix)
    rownames(matrix) <- ids
    colnames(matrix) <- colnames(source.matrix)
    return(list(matrix = matrix, id = ids, type = rep("HUMAnN pathway/feature", length(ids)), name = ids))
  }
  stop("Expected a processed Meteor2 or HUMAnN object.")
}

#' Build a Module 7 heatmap with MicrobiomeAnalyst's interactive renderer
#'
#' The input payload is produced by \code{M7BuildHeatmapPayload}. This
#' adapter keeps Module 7's data and selection controls while using the same
#' iheatmapr-to-Plotly rendering path as MicrobiomeAnalyst's clustering page.
#' Samples are clustered within the selected metadata groups; without a group
#' annotation, all samples are clustered together. Features are clustered
#' within each module category when all module categories are shown.
#' @param payload JSON string from \code{M7BuildHeatmapPayload}.
#' @param table One of \code{"taxonomy"} or \code{"function"}.
#' @param category Module category to show, or \code{"all"}.
#' @param metadata.mode \code{"group"} or \code{"sample_id"}.
#' @param metadata.field Metadata column used to define groups.
#' @param data.source \code{"norm"} for TSS values or \code{"raw"}.
#' @param palette One of the Module 7 heatmap palettes.
#' @return MicrobiomeAnalyst-compatible Plotly widget JSON.
#' @export
M7BuildHeatmapWidget <- function(payload, table = "taxonomy",
                                      category = "all",
                                      metadata.mode = "group",
                                      metadata.field = NULL,
                                      data.source = "norm",
                                      palette = "blackLight") {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("jsonlite is required to build the Module 7 heatmap.")
  }
  suppressMessages(library(iheatmapr))

  if (length(payload) != 1 || is.na(payload) || !nzchar(payload)) {
    stop("The Module 7 heatmap data are empty.")
  }
  if (!table %in% c("taxonomy", "function")) {
    stop("Choose a taxonomy or functional table.")
  }
  if (!metadata.mode %in% c("group", "sample_id")) {
    stop("Choose sample ID or group for the heatmap labels.")
  }
  if (!data.source %in% c("norm", "raw")) {
    stop("Choose normalized or original data for the heatmap.")
  }

  heatmap.data <- jsonlite::fromJSON(payload, simplifyVector = FALSE)
  table.data <- heatmap.data$tables[[table]]
  if (is.null(table.data) || length(table.data$features) == 0) {
    stop("No features are available for this heatmap table.")
  }
  features <- table.data$features
  types <- vapply(features, function(feature) {
    value <- feature$type
    if (is.null(value) || !nzchar(as.character(value))) "" else as.character(value)
  }, character(1))
  if (identical(table.data$kind, "module") && category != "all") {
    keep <- which(types == category)
    if (length(keep) == 0) {
      stop("No retained modules remain in the selected category.")
    }
    features <- features[keep]
    types <- types[keep]
  } else {
    category <- "all"
  }

  samples <- vapply(heatmap.data$samples, function(sample) {
    as.character(sample$id)
  }, character(1))
  if (length(samples) < 1) stop("No samples are available for this heatmap.")

  # HUMAnN descriptions can contain HTML entities such as &beta;. Replace
  # those with Unicode for display and normalize any remaining XML-sensitive
  # characters before iheatmapr passes labels to Plotly's SVG renderer.
  safe_plot_label <- function(value) {
    value <- enc2utf8(as.character(value))
    value[is.na(value)] <- ""
    entities <- c("&alpha;" = "\u03B1", "&beta;" = "\u03B2",
                  "&gamma;" = "\u03B3")
    for (entity in names(entities)) {
      value <- gsub(entity, entities[[entity]], value, fixed = TRUE)
    }
    value <- gsub("&", "\uFF06", value, fixed = TRUE)
    value <- gsub("<", "\u2039", value, fixed = TRUE)
    value <- gsub(">", "\u203A", value, fixed = TRUE)
    value
  }
  sample.labels <- make.unique(safe_plot_label(samples))

  matrix_for <- function(field) {
    values <- lapply(features, function(feature) {
      as.numeric(unlist(feature[[field]], use.names = FALSE))
    })
    if (any(lengths(values) != length(samples))) {
      stop("Heatmap feature values do not match the sample list.")
    }
    result <- do.call(rbind, values)
    if (is.null(dim(result))) result <- matrix(result, nrow = length(values))
    rownames(result) <- make.unique(safe_plot_label(vapply(features, function(feature) {
      as.character(feature$label)
    }, character(1))))
    colnames(result) <- sample.labels
    result[!is.finite(result)] <- 0
    result
  }
  normalized <- matrix_for("norm")
  original <- matrix_for("raw")

  if (metadata.mode == "group") {
    if (is.null(metadata.field) || length(metadata.field) != 1 ||
        !nzchar(metadata.field)) {
      stop("Choose a metadata feature for grouping samples.")
    }
    groups <- vapply(heatmap.data$samples, function(sample) {
      value <- sample$meta[[metadata.field]]
      if (is.null(value) || !length(value) || is.na(value[1]) ||
          !nzchar(as.character(value[1]))) {
        "Unspecified"
      } else {
        as.character(value[1])
      }
    }, character(1))
    declared.levels <- heatmap.data$metadataLevels[[metadata.field]]
    declared.levels <- unique(as.character(unlist(declared.levels, use.names = FALSE)))
    group.order <- unique(c(
      declared.levels[declared.levels %in% groups],
      groups[!groups %in% declared.levels]
    ))
    sample.blocks <- lapply(group.order, function(level) which(groups == level))
    display.group.levels <- make.unique(safe_plot_label(group.order))
    display.groups <- display.group.levels[match(groups, group.order)]
    annotation <- data.frame(
      Group = factor(display.groups, levels = display.group.levels),
      stringsAsFactors = FALSE,
      row.names = sample.labels,
      check.names = FALSE
    )
    names(annotation) <- safe_plot_label(metadata.field)
  } else {
    groups <- rep("All samples", length(samples))
    group.order <- "All samples"
    sample.blocks <- list(seq_along(samples))
    annotation <- NULL
  }

  positive <- normalized[is.finite(normalized) & normalized > 0]
  if (length(positive) == 0) {
    cluster.data <- matrix(0, nrow = nrow(normalized), ncol = ncol(normalized),
                           dimnames = dimnames(normalized))
  } else {
    cluster.data <- log2(pmax(normalized, 0) + min(positive) / 2)
  }
  cluster.data[!is.finite(cluster.data)] <- 0
  row.sd <- apply(cluster.data, 1, stats::sd)
  row.sd[!is.finite(row.sd) | row.sd == 0] <- 1
  cluster.rows <- sweep(
    sweep(cluster.data, 1, rowMeans(cluster.data), "-"),
    1, row.sd, "/"
  )

  cluster_order <- function(matrix) {
    if (nrow(matrix) < 2) return(seq_len(nrow(matrix)))
    distance <- stats::dist(matrix, method = "euclidean")
    tree <- stats::hclust(distance, method = "average")
    as.integer(stats::order.dendrogram(stats::as.dendrogram(tree)))
  }
  if (identical(table.data$kind, "module") && category == "all") {
    type.order <- c("Pathway Module", "Signature Module", "GMM", "GBM")
    type.order <- unique(c(type.order, types[!types %in% type.order]))
    feature.blocks <- lapply(type.order, function(type) which(types == type))
    feature.blocks <- Filter(length, feature.blocks)
  } else {
    feature.blocks <- list(seq_len(nrow(cluster.rows)))
  }
  cluster_blocks <- function(blocks, matrix, transpose = FALSE) {
    lapply(blocks, function(block) {
      values <- if (transpose) t(matrix[, block, drop = FALSE]) else matrix[block, , drop = FALSE]
      block[cluster_order(values)]
    })
  }
  cluster.jobs <- list(
    list(blocks = sample.blocks, matrix = cluster.data, transpose = TRUE),
    list(blocks = feature.blocks, matrix = cluster.rows, transpose = FALSE)
  )
  run_cluster_job <- function(job) {
    cluster_blocks(job$blocks, job$matrix, job$transpose)
  }
  cluster.results <- if (.Platform$OS.type == "unix") {
    tryCatch(parallel::mclapply(cluster.jobs, run_cluster_job, mc.cores = 2L),
             error = function(e) NULL)
  } else {
    NULL
  }
  if (is.null(cluster.results) ||
      any(vapply(cluster.results, inherits, logical(1), what = "try-error"))) {
    cluster.results <- lapply(cluster.jobs, run_cluster_job)
  }
  column.order <- unlist(cluster.results[[1]], use.names = FALSE)
  row.order <- unlist(cluster.results[[2]], use.names = FALSE)

  display.matrix <- if (data.source == "norm") normalized else original
  display.matrix <- display.matrix[row.order, column.order, drop = FALSE]
  if (is.null(rownames(display.matrix)) || any(!nzchar(rownames(display.matrix)))) {
    stop("Heatmap feature labels are missing.")
  }
  if (!is.null(annotation)) annotation <- annotation[sample.labels[column.order], , drop = FALSE]

  palette.stops <- switch(
    palette,
    blackLight = c("#000000", "#00BFFF", "#ADD8E6"),
    whiteDeep = c("#FFFFFF", "#87CEEB", "#00BFFF"),
    grayGreen = c("#F0F0F0", "#C7E9C0", "#74C476", "#238B45", "#00441B"),
    c("#FFFFFF", "#2166AC")
  )
  colors <- grDevices::colorRampPalette(palette.stops, space = "Lab")(256)
  legend.label <- if (data.source == "norm") {
    as.character(table.data$normLabel)
  } else {
    as.character(table.data$rawLabel)
  }
  width <- max(980, min(6000, 260 + ncol(display.matrix) * 7))
  if (identical(heatmap.data$source, "HUMAnN") && ncol(display.matrix) > 50L) {
    width <- max(900, floor(width / 2))
  }
  height <- max(900, min(12000, 260 + nrow(display.matrix) * 14))
  p <- iheatmap(
    display.matrix,
    name = legend.label,
    x_categorical = TRUE,
    layout = list(font = list(family = "Arial, Helvetica, sans-serif", size = 10)),
    colors = colors,
    colorbar_grid = setup_colorbar_grid(
      nrows = 3, x_start = 1.1, y_start = 0.85, x_spacing = 0.15
    )
  )
  if (!is.null(annotation)) {
    # Plotly 1.27.1 expands axes below 1% of plot height to the full plot.
    # This size stays above 1% after iheatmapr allocates space for sample labels.
    p <- p %>% add_col_annotation(
      annotation, side = "top", size = 0.013,
      buffer = 0.01, inner_buffer = 0.003
    )
  }
  if (ncol(display.matrix) <= 50) {
    p <- p %>% add_col_labels(size = 0.2, font = list(size = 8))
  }
  label.size <- if (table == "function") 0.42 else 0.2
  p <- p %>% add_row_labels(size = label.size, font = list(size = 8), side = "left")
  as.list <- to_plotly_list(p)
  # The first trace is the abundance heatmap. Plotly draws this title vertically.
  as.list[["data"]][[1L]][["colorbar"]][["titleside"]] <- "right"
  as.list[["layout"]][["width"]] <- width
  as.list[["layout"]][["height"]] <- height

  if (!is.null(annotation)) {
    # Place the 10 px group band and its 8 px gap on the abundance axis.
    # A tiny separate axis can cover the whole plot in older Plotly browsers.
    layout <- as.list[["layout"]]
    group.band.px <- 10
    group.gap.px <- 8
    plot.height <- height - layout$margin$t - layout$margin$b
    axis.height <- (1 - layout$yaxis$domain[1L]) * plot.height
    units.per.pixel <- diff(layout$yaxis$range) / (axis.height - group.band.px - group.gap.px)
    group.start <- layout$yaxis$range[2L] + group.gap.px * units.per.pixel
    group.end <- group.start + group.band.px * units.per.pixel

    group.trace <- as.list[["data"]][[2L]]
    group.trace$yaxis <- "y"
    group.trace$y <- sort(c(group.start, group.end))
    group.trace$colorbar$titleside <- "right"
    as.list[["data"]][[2L]] <- group.trace

    layout$yaxis$domain[2L] <- 1
    layout$yaxis$range[2L] <- group.end
    layout$annotations <- c(layout$annotations, list(list(
      text = layout$yaxis2$ticktext[[1L]], xref = "paper",
      x = layout$xaxis$domain[1L], xanchor = "right", xshift = -5,
      yref = "y", y = mean(c(group.start, group.end)), yanchor = "middle",
      showarrow = FALSE
    )))
    layout$yaxis2 <- NULL

    # Sample columns are numbered from 1. Draw each divider between cells.
    group.ends <- cumsum(lengths(cluster.results[[1L]]))
    if (length(group.ends) > 1L) {
      boundaries <- head(group.ends, -1L) + 0.5
      layout$shapes <- lapply(boundaries, function(boundary) {
        list(type = "line", xref = "x", yref = "y",
             x0 = boundary, x1 = boundary, y0 = layout$yaxis$range[1L], y1 = group.end,
             line = list(color = "#64748B", width = 1.5))
      })
    }
    as.list[["layout"]] <- layout
  }

  as.json <- attr(as.list, "TOJSON_FUNC")(as.list)
  paste0("{ \"x\":", as.json, ",\"evals\": [],\"jsHooks\": []}")
}

#' Plot a heatmap of retained module or pathway abundances
M7PlotModuleAbundanceHeatmap <- function(x, top.features = 50, file = NULL,
                                       width = 10, height = 8) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required.")
  top.features <- .m7_positive_integer(top.features, "top.features")
  info <- .m7_module_abundance_matrix(x)
  mat <- info$matrix
  keep <- utils::head(rownames(mat)[order(rowMeans(mat), decreasing = TRUE)], top.features)
  mat <- mat[keep, , drop = FALSE]
  long <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
  colnames(long) <- c("feature", "sample", "abundance")
  long$feature <- factor(long$feature, levels = rev(keep))
  plot <- ggplot2::ggplot(long, ggplot2::aes(x = sample, y = feature, fill = abundance)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient(low = "white", high = "#2166AC") +
    ggplot2::labs(title = "Module/pathway abundance", x = "Sample", y = "Module or pathway", fill = "Abundance") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  .m7_save_plot(plot, file, width, height)
  plot
}

#' Plot stacked module or pathway abundance across samples
M7PlotModuleAbundanceBars <- function(x, top.features = 12, file = NULL,
                                    width = 10, height = 6) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required.")
  top.features <- .m7_positive_integer(top.features, "top.features")
  info <- .m7_module_abundance_matrix(x)
  mat <- info$matrix
  keep <- utils::head(rownames(mat)[order(rowMeans(mat), decreasing = TRUE)], top.features)
  long <- as.data.frame(as.table(mat[keep, , drop = FALSE]), stringsAsFactors = FALSE)
  colnames(long) <- c("feature", "sample", "abundance")
  long$type <- info$type[match(long$feature, info$id)]
  plot <- ggplot2::ggplot(long, ggplot2::aes(x = sample, y = abundance, fill = feature)) +
    ggplot2::geom_col(width = 0.85) +
    ggplot2::facet_grid(. ~ type, scales = "free_x", space = "free_x") +
    ggplot2::labs(title = "Top modules/pathways by sample and type", x = "Sample", y = "Abundance", fill = "Feature") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  .m7_save_plot(plot, file, width, height)
  plot
}

#' Compute HUMAnN species-stratified contribution shifts between two groups
M7ComputeHumannContributionShift <- function(x, feature, group, group.levels = NULL) {
  if (!inherits(x, "humann_processed")) stop("x must be a processed HUMAnN object.")
  if (length(feature) != 1 || !feature %in% x$features$feature_id) stop("Choose one retained HUMAnN feature.")
  if (is.character(group) && length(group) == 1 && !is.null(x$metadata) && group %in% colnames(x$metadata)) {
    values <- x$metadata[[group]]
    names(values) <- rownames(x$metadata)
  } else {
    values <- group
  }
  if (is.null(names(values))) {
    if (length(values) != length(x$samples)) stop("The group vector must have one value per sample.")
    names(values) <- x$samples
  }
  values <- as.character(values[x$samples])
  names(values) <- x$samples
  if (anyNA(values) || any(!nzchar(values))) stop("Every sample needs a group value.")
  present <- unique(values)
  if (is.null(group.levels)) {
    if (length(present) != 2) stop("Choose two group levels when metadata has more than two groups.")
    group.levels <- present
  }
  if (length(group.levels) != 2 || length(unique(group.levels)) != 2 ||
      !all(group.levels %in% present)) stop("Choose two distinct groups present in metadata.")

  rows <- which(x$features$feature_id == feature & x$features$stratified & !is.na(x$features$taxon))
  taxa <- unique(x$features$taxon[rows])
  if (length(taxa) == 0) return(data.frame())
  means <- matrix(0, nrow = length(taxa), ncol = 2, dimnames = list(taxa, c("mean_a", "mean_b")))
  for (i in seq_along(group.levels)) {
    samples <- names(values)[values == group.levels[i]]
    for (taxon in taxa) {
      taxon.rows <- rows[x$features$taxon[rows] == taxon]
      means[taxon, i] <- sum(x$abundance[taxon.rows, samples, drop = FALSE]) / length(samples)
    }
  }
  result <- data.frame(
    feature_id = feature, taxon = taxa, group_a = group.levels[1], group_b = group.levels[2],
    mean_a = means[, 1], mean_b = means[, 2], shift = means[, 2] - means[, 1],
    stringsAsFactors = FALSE
  )
  result <- result[result$mean_a > 0 | result$mean_b > 0, , drop = FALSE]
  result[order(abs(result$shift), decreasing = TRUE), , drop = FALSE]
}

#' Compute HUMAnN carrier count and Shannon diversity by pathway and sample
M7ComputeHumannRedundancy <- function(x, features = NULL) {
  if (!inherits(x, "humann_processed")) stop("x must be a processed HUMAnN object.")
  if (is.null(features)) features <- unique(x$features$feature_id)
  result <- expand.grid(feature_id = features, sample = x$samples,
                        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  result$carrier_count <- 0L
  result$shannon <- 0
  # stratified rows with a named taxon, summed per feature and taxon in every sample at once
  f <- x$features
  rows <- which(f$stratified & !is.na(f$taxon) & nzchar(f$taxon) & f$feature_id %in% features)
  if (length(rows) == 0) return(result)
  ab <- as.matrix(x$abundance[rows, x$samples, drop = FALSE])
  ab[is.na(ab)] <- 0
  pair <- paste(f$feature_id[rows], f$taxon[rows], sep = "\r")
  S <- rowsum(ab, pair, reorder = FALSE)                       # feature-taxon x sample
  feat <- f$feature_id[rows][match(rownames(S), pair)]
  pos <- S > 0
  count <- rowsum(pos * 1, feat, reorder = FALSE)              # carriers: taxa with abundance > 0
  tot <- rowsum(S * pos, feat, reorder = FALSE)
  slog <- rowsum(ifelse(pos, S * log(ifelse(pos, S, 1)), 0), feat, reorder = FALSE)
  # Shannon of the carriers' shares: -sum(p log p) = log(T) - sum(S log S) / T
  H <- ifelse(tot > 0, log(ifelse(tot > 0, tot, 1)) - slog / ifelse(tot > 0, tot, 1), 0)
  i <- match(result$feature_id, rownames(count))
  j <- match(result$sample, colnames(count))
  hit <- !is.na(i) & !is.na(j)
  result$carrier_count[hit] <- as.integer(count[cbind(i[hit], j[hit])])
  result$shannon[hit] <- H[cbind(i[hit], j[hit])]
  result
}

#' Compare HUMAnN pathway or feature abundance between two groups
M7PerformHumannDA <- function(x, group, method = c("wilcox", "t.test", "linda", "ancombc2", "maaslin2"),
                                  group.levels = NULL, covariates = NULL, min.replicates = 2,
                                  p.adjust.method = "BH") {
  if (!inherits(x, "humann_processed")) stop("x must be a processed HUMAnN object.")
  method <- match.arg(method)
  min.replicates <- .m7_positive_integer(min.replicates, "min.replicates")
  if (is.character(group) && length(group) == 1 && !is.null(x$metadata) && group %in% colnames(x$metadata)) {
    values <- x$metadata[[group]]
    names(values) <- rownames(x$metadata)
  } else {
    values <- group
  }
  if (is.null(names(values))) {
    if (length(values) != length(x$samples)) stop("The group vector must have one value per sample.")
    names(values) <- x$samples
  }
  values <- as.character(values[x$samples])
  names(values) <- x$samples
  if (anyNA(values) || any(!nzchar(values))) stop("Every sample needs a group value.")
  present <- unique(values)
  if (is.null(group.levels)) {
    if (length(present) != 2) stop("Choose two group levels when metadata has more than two groups.")
    group.levels <- present
  }
  if (length(group.levels) != 2 || length(unique(group.levels)) != 2 ||
      !all(group.levels %in% present)) stop("Choose two distinct groups present in metadata.")
  samples.a <- names(values)[values == group.levels[1]]
  samples.b <- names(values)[values == group.levels[2]]
  if (length(samples.a) < min.replicates || length(samples.b) < min.replicates) {
    stop("Each group needs at least ", min.replicates, " samples for differential testing.")
  }
  abundance <- .m7_module_abundance_matrix(x)$matrix
  if (method %in% c("linda", "ancombc2", "maaslin2")) {
    return(.m7_da_run(
      abundance, x$metadata, group, group.levels,
      method, covariates = covariates, min.replicates = min.replicates
    ))
  }
  test.one <- function(a, b) {
    if (length(unique(c(a, b))) < 2) return(c(statistic = 0, p.value = 1))
    fit <- tryCatch(if (method == "wilcox") {
      suppressWarnings(stats::wilcox.test(a, b, exact = FALSE))
    } else {
      suppressWarnings(stats::t.test(a, b))
    }, error = function(...) NULL)
    if (is.null(fit)) return(c(statistic = NA_real_, p.value = NA_real_))
    c(statistic = unname(fit$statistic), p.value = fit$p.value)
  }
  tested <- t(vapply(seq_len(nrow(abundance)), function(i) {
    test.one(abundance[i, samples.a], abundance[i, samples.b])
  }, numeric(2)))
  result <- data.frame(
    feature_id = rownames(abundance), group_a = group.levels[1], group_b = group.levels[2],
    n_a = length(samples.a), n_b = length(samples.b),
    mean_a = rowMeans(abundance[, samples.a, drop = FALSE]),
    mean_b = rowMeans(abundance[, samples.b, drop = FALSE]),
    difference = rowMeans(abundance[, samples.b, drop = FALSE]) - rowMeans(abundance[, samples.a, drop = FALSE]),
    statistic = tested[, "statistic"], p.value = tested[, "p.value"], stringsAsFactors = FALSE
  )
  result$FDR <- stats::p.adjust(result$p.value, method = p.adjust.method)
  result[order(result$FDR, result$p.value, na.last = TRUE), , drop = FALSE]
}

#' Compare functional redundancy measures between two groups
M7PerformRedundancyDA <- function(x, feature, group,
                                          metric = c("carrier_count", "shannon"),
                                          method = c("wilcox", "t.test"),
                                          group.levels = NULL) {
  metric <- match.arg(metric)
  method <- match.arg(method)
  if (inherits(x, "ctx_processed")) {
    groups <- .m7_group_vector(x, group, group.levels)
    redundancy <- M7ComputeRedundancy(x, modules = feature)
  } else if (inherits(x, "humann_processed")) {
    group.values <- if (is.character(group) && length(group) == 1 &&
                        !is.null(x$metadata) && group %in% colnames(x$metadata)) {
      values <- x$metadata[[group]]
      names(values) <- rownames(x$metadata)
      values
    } else group
    if (is.null(names(group.values))) names(group.values) <- x$samples
    group.values <- as.character(group.values[x$samples])
    names(group.values) <- x$samples
    present <- unique(group.values)
    if (is.null(group.levels)) {
      if (length(present) != 2) stop("Choose two group levels when metadata has more than two groups.")
      group.levels <- present
    }
    if (anyNA(group.values) || length(group.levels) != 2 || length(unique(group.levels)) != 2 ||
        !all(group.levels %in% present)) {
      stop("Choose two groups present for every sample.")
    }
    groups <- list(values = group.values, levels = group.levels)
    redundancy <- M7ComputeHumannRedundancy(x, features = feature)
    names(redundancy)[names(redundancy) == "feature_id"] <- "mod_id"
  } else stop("Expected processed Meteor2 or HUMAnN data.")
  redundancy <- redundancy[redundancy$mod_id == feature, , drop = FALSE]
  redundancy$group <- groups$values[redundancy$sample]
  a <- redundancy[[metric]][redundancy$group == groups$levels[1]]
  b <- redundancy[[metric]][redundancy$group == groups$levels[2]]
  if (length(a) < 2 || length(b) < 2) stop("Each group needs at least two samples for a redundancy test.")
  fit <- if (method == "wilcox") suppressWarnings(stats::wilcox.test(a, b, exact = FALSE)) else stats::t.test(a, b)
  data.frame(
    feature = feature, metric = metric,
    group_a = groups$levels[1], group_b = groups$levels[2],
    mean_a = mean(a), mean_b = mean(b), difference = mean(b) - mean(a),
    statistic = unname(fit$statistic), p.value = fit$p.value,
    stringsAsFactors = FALSE
  )
}

#' Plot sample-level PCoA from species or available HUMAnN strata
M7PlotSpeciesDiversity <- function(x, group = NULL, file = NULL, width = 7, height = 6) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required.")
  if (inherits(x, "ctx_processed")) {
    abundance <- x$species
    metadata <- x$metadata
  } else if (inherits(x, "humann_processed")) {
    if (!is.null(x$taxonomic.abundance) && nrow(x$taxonomic.abundance) > 0) {
      abundance <- x$taxonomic.abundance
    } else {
      i <- which(x$features$stratified & !is.na(x$features$taxon))
      if (length(i) == 0) stop("No MetaPhlAn profile or HUMAnN species-stratified rows are available.")
      taxa <- unique(x$features$taxon[i])
      abundance <- do.call(rbind, lapply(taxa, function(taxon) {
        rows <- i[x$features$taxon[i] == taxon]
        colSums(x$abundance[rows, , drop = FALSE])
      }))
      rownames(abundance) <- taxa
      colnames(abundance) <- x$samples
    }
    metadata <- x$metadata
  } else stop("Expected processed Meteor2 or HUMAnN data.")
  if (ncol(abundance) < 2) stop("At least two samples are required for a PCoA plot.")
  coordinates <- stats::cmdscale(stats::dist(t(abundance)), k = min(2, ncol(abundance) - 1))
  if (is.null(dim(coordinates))) {
    coordinate.names <- names(coordinates)
    coordinates <- matrix(coordinates, ncol = 1,
                          dimnames = list(coordinate.names, NULL))
  }
  if (is.null(rownames(coordinates))) rownames(coordinates) <- colnames(abundance)
  if (ncol(coordinates) == 1) coordinates <- cbind(coordinates, PCoA2 = 0)
  colnames(coordinates)[1:2] <- c("PCoA1", "PCoA2")
  scores <- data.frame(sample = rownames(coordinates), coordinates[, 1:2, drop = FALSE], stringsAsFactors = FALSE)
  if (!is.null(group) && !is.null(metadata) && group %in% names(metadata)) {
    scores$group <- metadata[[group]][match(scores$sample, rownames(metadata))]
    plot <- ggplot2::ggplot(scores, ggplot2::aes(x = PCoA1, y = PCoA2, color = group)) +
      ggplot2::geom_point(size = 3)
  } else {
    plot <- ggplot2::ggplot(scores, ggplot2::aes(x = PCoA1, y = PCoA2)) +
      ggplot2::geom_point(size = 3)
  }
  plot <- plot + ggplot2::labs(title = "Species-profile PCoA", x = "PCoA 1", y = "PCoA 2", color = "Group") + ggplot2::theme_bw()
  .m7_save_plot(plot, file, width, height)
  plot
}
