#'Species-Resolved Function Profiling (Modules 7, 8 and 9): checks of the shared shotgun upload
#'@description Called by the Data Integrity Check, Data Filtering and Normalization pages (ShotgunIntegrity.java)
#'for a Species-Resolved upload. Each function was a script the page read from resources/rscripts and ran
#'as an unnamed function; the arguments are the same.

#' Data Integrity Check of the uploaded tables; returns received/retained/sample counts, overlap and warnings
SrCheckInputs <- function(files, labels, kinds, types, normalized, singleton, constants) {
    # Run the existing single-table checks in isolated work directories.
    # Preserve the active analysis and metadata editor's R state.
    home <- getwd()
    old <- mbSet
    old.msg <- current.msg
    old.err <- err.vec
    had.proc <- exists("current.proc", envir=.GlobalEnv, inherits=FALSE)
    if (had.proc) old.proc <- get("current.proc", envir=.GlobalEnv)
    scratch <- tempfile("sdp-check-", tmpdir=home)
    if (!dir.create(scratch)) stop("Cannot prepare the integrity check.", call.=FALSE)
    on.exit({
        setwd(home)
        mbSet <<- old
        current.msg <<- old.msg
        err.vec <<- old.err
        if (had.proc) assign("current.proc", old.proc, envir=.GlobalEnv)
        unlink(scratch, recursive=TRUE)
    }, add=TRUE)
    setwd(scratch)
    show.ids <- function(ids) paste0(paste(head(ids, 8L), collapse=", "),
        if (length(ids) > 8L) paste0(" (", length(ids), " total)") else "")
    fail <- function(i, message) stop(paste0(labels[i], ": ", message), call.=FALSE)
    check.ids <- function(keys, i, description) {
        if (!length(keys) || anyNA(keys) || any(!nzchar(trimws(keys))))
            fail(i, paste("empty", description))
        if (anyDuplicated(keys))
            fail(i, paste0("duplicate ", description, ": ", show.ids(unique(keys[duplicated(keys)]))))
    }
    native <- function(expr, i) {
        err.vec <<- ""
        result <- tryCatch(force(expr), error=function(e) fail(i, conditionMessage(e)))
        if (!length(result) || !isTRUE(result[1L] == 1L)) {
            details <- paste(err.vec[nzchar(err.vec)], collapse=" ")
            fail(i, if (nzchar(details)) details else "the MicrobiomeAnalyst check did not pass.")
        }
        result
    }
    peek <- function(i, ...) data.table::fread(files[i], ..., header=TRUE, check.names=FALSE,
        strip.white=FALSE, data.table=FALSE, showProgress=FALSE)
    meta <- which(kinds == "metadata")
    primary <- if (any(kinds == "functional")) which(kinds == "functional") else which(kinds == "taxonomy")
    mids <- peek(meta, select=1L, colClasses="character")[[1L]]
    check.ids(mids, meta, "sample IDs")
    native(ReadSampleTable(NA, files[meta]), meta)
    if (!identical(rownames(mbSet$dataSet$sample_data), mids))
        fail(meta, "sample IDs changed while reading the file. Check numeric IDs or leading zeros.")
    prepared <- mbSet
    keys <- lapply(seq_along(files), function(i) {
        if (i == meta) return(mids)
        header <- names(peek(i, nrows=0L))
        ids <- header[-seq_len(if (kinds[i] == "completeness") 2L else 1L)]
        check.ids(ids, i, "sample IDs")
        ids
    })
    ref <- keys[[primary]]
    for (i in setdiff(seq_along(files), meta)) {
        absent <- setdiff(ref, keys[[i]])
        additional <- setdiff(keys[[i]], ref)
        if (length(absent) || length(additional))
            fail(i, paste0("sample IDs differ from ", labels[primary], ". Missing: ",
                if (length(absent)) show.ids(absent) else "none", "; extra: ",
                if (length(additional)) show.ids(additional) else "none", "."))
    }
    absent <- setdiff(ref, mids)
    if (length(absent)) fail(meta, paste0("missing sample IDs: ", show.ids(absent)))
    extras <- setdiff(mids, ref)
    received <- retained <- samples <- integer(length(files))
    post <- vector("list", length(files))
    features <- vector("list", length(files))
    for (i in seq_along(files)) {
        samples[i] <- length(keys[[i]])
        if (i == meta) {
            received[i] <- length(mids)
            retained[i] <- length(ref)
            next
        }
        if (kinds[i] == "completeness") {
            values <- tryCatch(peek(i, colClasses=list(character=1:2)),
                error=function(e) fail(i, conditionMessage(e)))
            if (ncol(values) != length(keys[[i]]) + 2L || !nrow(values))
                fail(i, "expected two identifiers followed by sample columns.")
            if (anyNA(values[[1L]]) || anyNA(values[[2L]]) ||
                any(!nzchar(trimws(values[[1L]]))) || any(!nzchar(trimws(values[[2L]]))))
                fail(i, "empty species or module identifier.")
            if (anyDuplicated(values[1:2]))
                fail(i, "duplicate species and module identifier pair.")
            scores <- values[-c(1L,2L)]
            if (!all(vapply(scores,function(x) is.numeric(x) || all(is.na(x)),logical(1))) ||
                any(vapply(scores,function(x) any(!is.na(x) & (!is.finite(x) | x < 0 | x > 1)),logical(1))))
                fail(i, "completeness scores must be between 0 and 1, or missing.")
            received[i] <- retained[i] <- nrow(values)
            next
        }
        mbSet <<- prepared
        native(ReadShotgunTabData(NA, files[i], types[i], normalized[i]), i)
        original <- mbSet$dataSet$data.orig
        if (!identical(colnames(original), keys[[i]]))
            fail(i, "the sample columns changed while reading the file.")
        check.ids(rownames(original), i, "feature IDs")
        if (any(!is.finite(original)) || any(original < 0))
            fail(i, "abundance values must be finite and non-negative.")
        features[[i]] <- rownames(original)
        received[i] <- nrow(original)
        native(SanityCheckData(NA, "text", singleton, constants), i)
        native(SanityCheckSampleData(NA), meta)
        native(SetMetaAttributes(NA, "1"), meta)
        processed <- readDataQs("data.proc", "sdp", basename(files[i]))
        retained[i] <- nrow(processed)
        missing <- setdiff(keys[[i]], colnames(processed))
        zero <- colnames(processed)[colSums(processed > 0) == 0]
        if (length(missing) || length(zero)) {
            post[[i]] <- paste0(labels[i], ": ",
                if (length(missing)) paste0("all-zero in input, excluded by the native check: ", show.ids(missing), ". ") else "",
                if (length(zero)) paste0("all-zero after default feature filtering: ", show.ids(zero), ".") else "")
        }
    }
    companion <- which(kinds == "stratified")
    overlap <- ""
    if (length(companion)) {
        base <- function(x) trimws(sub(":.*$", "", sub("\\|.*$", "", x)))
        st <- features[[companion]]
        if (any(!grepl("\\|[^|]+$", st))) fail(companion, "expected pathway IDs with a taxon suffix.")
        functional <- which(kinds == "functional")
        if (any(grepl("\\|", features[[functional]])))
            fail(functional, "the community pathway file contains stratified rows.")
        a <- unique(base(features[[functional]]))
        b <- unique(base(st))
        if (any(!nzchar(c(a,b)))) fail(companion, "empty pathway ID.")
        overlap <- sprintf("%d shared pathway IDs; %d community-only; %d stratified-only. Unmatched pathways are kept, but cannot be paired for species follow-up.",
            length(intersect(a,b)), length(setdiff(a,b)), length(setdiff(b,a)))
    }
    list(received=received, retained=retained, samples=samples, matched=length(ref),
        extra=if (length(extras)) paste0("Metadata-only sample IDs (not used): ", show.ids(extras)) else "",
        warnings=as.character(unlist(post)), overlap=overlap)
}

#' Rebuild the module abundance table from a module completeness threshold
SrApplyCompleteness <- function(threshold, taxonomy, completeness, functional, singleton, constants) {
    # Species-Resolved Function Profiling, Module 7 (Meteor2): rebuild the module abundance
    # table from a module completeness threshold.
    # Same rule as .m7_compute_module_abundance() in m7_function.R: in each sample, a species
    # adds its abundance to a module only when its completeness for that module is at or
    # above the threshold; module abundance is the sum of these contributions.
    # The rebuilt table replaces the primary table's pre-filter baseline (data.prefilt), so the
    # module abundance filters must be submitted again. Source files are not modified.
    if (!is.numeric(threshold) || length(threshold) != 1L || is.na(threshold) || threshold < 0.5 || threshold > 1)
        stop("The completeness threshold must be between 0.50 and 1.00.", call.=FALSE)
    home <- getwd()
    read <- function(f, ...) data.table::fread(f, ..., header=TRUE, check.names=FALSE,
        data.table=FALSE, showProgress=FALSE)
    current <- ov_qs_read(file.path(home, "data.prefilt"))
    if (is.null(dim(current))) stop("Continue from the Data Integrity Check first.", call.=FALSE)
    samples <- colnames(current)

    # Species abundance: first column holds the MSP ID, optionally followed by |lineage.
    tax <- read(taxonomy)
    msp <- sub("\\|.*$", "", as.character(tax[[1L]]))
    if (!all(samples %in% colnames(tax))) stop("The taxonomic table does not contain every active sample.", call.=FALSE)
    species <- as.matrix(tax[, samples, drop=FALSE])
    species[is.na(species)] <- 0
    rownames(species) <- msp
    if (anyDuplicated(msp)) species <- rowsum(species, msp)

    # Module IDs: those of the uploaded Meteor2 module abundance table.
    modules <- as.character(read(functional, select=1L, colClasses="character")[[1L]])

    comp <- read(completeness, colClasses=list(character=1:2))
    if (!all(samples %in% colnames(comp))) stop("The completeness table does not contain every active sample.", call.=FALSE)
    sp.index <- match(as.character(comp[[1L]]), rownames(species))
    mod <- as.character(comp[[2L]])
    usable <- !is.na(sp.index) & mod %in% modules
    sp.index <- sp.index[usable]
    mod <- factor(mod[usable], levels=modules)

    rebuilt <- matrix(0, nrow=length(modules), ncol=length(samples), dimnames=list(modules, samples))
    carriers <- 0
    for (s in samples) {
        score <- comp[[s]][usable]
        keep <- !is.na(score) & score >= threshold - 1e-12
        contribution <- ifelse(keep, species[sp.index, s], 0)
        carriers <- carriers + sum(keep & contribution > 0)
        rebuilt[, s] <- as.numeric(rowsum(contribution, mod, reorder=TRUE)[modules, 1L])
    }
    rebuilt[is.na(rebuilt)] <- 0
    total <- length(modules)
    kept <- sum(rowSums(rebuilt > 0) > 0)

    # Same pre-filters as the Data Integrity Check (singleton and constant features).
    out <- rebuilt
    if (identical(singleton, "sample")) out <- out[rowSums(out > 0) > 1L, , drop=FALSE]
    if (identical(singleton, "count")) out <- out[rowSums(out) > 1, , drop=FALSE]
    if (identical(constants, "true")) {
        v <- apply(out, 1L, stats::var, na.rm=TRUE)
        out <- out[!(is.na(v) | v == 0), , drop=FALSE]
    }
    if (nrow(out) < 2L) stop("Fewer than two modules have carrier species at this threshold. Lower the threshold.", call.=FALSE)
    if (is.data.frame(current)) out <- as.data.frame(out, check.names=FALSE)
    ov_qs_save(out, file.path(home, "data.prefilt"))
    c(total=total, kept=kept, rows=nrow(out), carriers=carriers)
}

#' Data Filtering of one uploaded table
SrFilterTable <- function(primary, file, type, normalized, singleton, constants, low, minimum, prevalence, variance, removal, kind) {
    home <- getwd()
    old <- mbSet
    old.msg <- current.msg
    old.err <- err.vec
    had.proc <- exists("current.proc", envir=.GlobalEnv, inherits=FALSE)
    if (had.proc) old.proc <- get("current.proc", envir=.GlobalEnv)
    scratch <- tempfile("sdp-filter-", tmpdir=home)
    if (!dir.create(scratch)) stop("Cannot prepare the filtering workspace.", call.=FALSE)
    committed <- FALSE
    on.exit({
        setwd(home)
        if (!committed) {
            mbSet <<- old
            current.msg <<- old.msg
            err.vec <<- old.err
            if (had.proc) assign("current.proc", old.proc, envir=.GlobalEnv)
        }
        unlink(scratch, recursive=TRUE)
    }, add=TRUE)
    setwd(scratch)
    step <- function(expr) {
        err.vec <<- ""
        result <- force(expr)
        if (!length(result) || !isTRUE(result[1L] == 1L)) {
            detail <- paste(err.vec[nzchar(err.vec)], collapse=" ")
            stop(if (nzchar(detail)) detail else "MicrobiomeAnalyst filtering did not complete.", call.=FALSE)
        }
    }
    if (primary) {
        baseline <- ov_qs_read(file.path(home,"data.prefilt"))
    } else {
        step(ReadShotgunTabData(NA, file, type, normalized))
        step(SanityCheckData(NA, "text", singleton, constants))
        baseline <- readDataQs("data.prefilt", "sdp", basename(file))
        ids <- rownames(old$dataSet$sample_data)
        if (!setequal(ids, colnames(baseline))) stop("The abundance table and active metadata no longer have the same samples.", call.=FALSE)
        baseline <- baseline[,ids,drop=FALSE]
    }
    if (is.null(dim(baseline)) || !nrow(baseline))
        stop("The table has no usable features after the integrity check.", call.=FALSE)
    saveDataQs(baseline, "data.prefilt", "sdp", basename(file))
    step(ApplyAbundanceFilter(NA, low, minimum, prevalence))
    after <- mbSet$dataSet$filt.data
    if (is.null(dim(after)) || nrow(after) < 2L)
        stop("Fewer than two features would remain. Lower the abundance cutoff.", call.=FALSE)
    step(ApplyVarianceFilter(NA, variance, removal))
    output <- mbSet$dataSet$filt.data
    if (is.null(dim(output)) || nrow(output) < 2L)
        stop("Fewer than two features would remain. Lower the variance cutoff.", call.=FALSE)
    empty <- colnames(output)[colSums(output > 0) == 0]
    if (length(empty))
        stop(sprintf("Filtering would leave %d sample(s) with no positive abundance. Lower the thresholds to keep the same samples across tables.", length(empty)), call.=FALSE)
    target <- if (primary) file.path(home, "filt.data.orig") else {
        companion.name <- switch(kind, taxonomy="taxonomy.filtered.qs", stratified="stratified.filtered.qs",
            stop("Unsupported companion abundance table.", call.=FALSE))
        file.path(dirname(file), companion.name)
    }
    if (!file.rename(file.path(scratch, "filt.data.orig"), target))
        stop("The filtered result could not be saved.", call.=FALSE)
    committed <- primary
    c(before=nrow(baseline), abundance=nrow(after), retained=nrow(output), samples=ncol(output))
}

#' Normalization of one filtered table
SrNormalizeTable <- function(primary, input, output, scale, transform, label) {
    home <- getwd()
    old <- mbSet
    old.msg <- current.msg
    old.err <- err.vec
    had.proc <- exists("current.proc", envir=.GlobalEnv, inherits=FALSE)
    if (had.proc) old.proc <- get("current.proc", envir=.GlobalEnv)
    scratch <- tempfile("sdp-norm-", tmpdir=home)
    if (!dir.create(scratch)) stop("Cannot prepare the normalization workspace.", call.=FALSE)
    committed <- FALSE
    on.exit({
        setwd(home)
        if (!committed) {
            mbSet <<- old
            current.msg <<- old.msg
            err.vec <<- old.err
            if (had.proc) assign("current.proc", old.proc, envir=.GlobalEnv)
        }
        unlink(scratch, recursive=TRUE)
    }, add=TRUE)
    fail <- function(detail) stop(paste0(label, ": ", detail), call.=FALSE)
    data <- as.matrix(ov_qs_read(input))
    ids <- rownames(old$dataSet$sample_data)
    if (!length(ids) || !setequal(ids, colnames(data)))
        fail("the filtered table and metadata no longer have the same samples.")
    data <- data[, ids, drop=FALSE]
    totals <- colSums(data)
    invalid <- names(totals)[!is.finite(totals) | totals <= 0]
    if (length(invalid))
        fail(paste0("no positive finite total for sample(s) ", paste(head(invalid, 8L), collapse=", "),
            if (length(invalid) > 8L) paste0(" (", length(invalid), " total)") else "",
            ". Adjust the filtering thresholds first."))

    setwd(scratch)
    ov_qs_save(data, "filt.data.orig")
    if (!primary) {
        # Build the feature-level object the stock shotgun engine expects,
        # without reusing functional feature IDs or modifying the primary result.
        ms <- old
        ms$dataSet$sample_data$sample_id <- ids
        metadata <- phyloseq::sample_data(ms$dataSet$sample_data, errorIfNULL=TRUE)
        ms$dataSet$filt.data <- data
        ms$dataSet$taxa_table <- NULL
        ms$dataSet$proc.phyobj <- phyloseq::phyloseq(
            phyloseq::otu_table(data, taxa_are_rows=TRUE), metadata)
        mbSet <<- ms
    }
    err.vec <<- ""
    if (!isTRUE(PerformNormalization(NA, "none", scale, transform, FALSE, 0L) == 1L)) {
        detail <- paste(err.vec[nzchar(err.vec)], collapse=" ")
        fail(if (nzchar(detail)) detail else "MicrobiomeAnalyst normalization did not complete.")
    }
    normalized <- ov_qs_read("phyloseq_objs.qs")$count_tables[["OTU"]]
    if (!setequal(colnames(normalized), ids) || !setequal(rownames(normalized), rownames(data))
        || any(!is.finite(normalized)))
        fail("normalization did not return a finite result for every feature and sample.")
    if (!primary) {
        ov_qs_save(normalized[rownames(data), ids, drop=FALSE], "companion.qs")
        if (!file.rename("companion.qs", output)) fail("the normalized table could not be saved.")
        return(1L)
    }

    # Publish the native results only after they pass validation; leave filt.data.orig intact.
    files <- c("orig.phyobj", "phyloseq_prenorm_objs.qs", "phyloseq_objs.qs", "prescale.phyobj.qs")
    files <- files[file.exists(files)]
    targets <- file.path(output, files)
    backups <- paste0("previous-", files)
    existing <- file.exists(targets)
    if (any(existing) && !all(file.copy(targets[existing], backups[existing])))
        fail("could not preserve the previous normalization files.")
    published <- logical(length(files))
    for (i in seq_along(files)) {
        if (!file.rename(files[i], targets[i])) {
            if (any(published & existing))
                file.rename(backups[published & existing], targets[published & existing])
            if (any(published & !existing)) unlink(targets[published & !existing])
            fail("the normalized results could not be saved.")
        }
        published[i] <- TRUE
    }
    committed <- TRUE
    1L
}
