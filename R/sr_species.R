#'Species-Resolved Function Profiling: species profile tables for the Composition, Alpha and Beta diversity pages
#'@description Called by SpeciesResolvedBean.java; was resources/rscripts/_species_profiles.R.
SrSpeciesProfiles <- function(mode, raw, filtered, scale, transform) {
    # Species-Resolved Function Profiling, Module 7 "Species profiles".
    # The Composition, Alpha diversity and Beta diversity pages are copies of the Marker Data
    # Profiling pages and call the same MDP R functions. Those functions read mbSet$dataSet
    # (proc.phyobj, norm.phyobj, filt.data, taxa_table) and phyloseq_objs.qs / orig.phyobj in
    # the home folder. While a Species profiles page is open, "enter" swaps in an MDP-style
    # dataset built from the species table; "leave" puts the function table back unchanged.
    home <- getwd()
    swapped <- c("phyloseq_objs.qs", "orig.phyobj", "phyloseq_prenorm_objs.qs", "prescale.phyobj.qs")
    backup <- file.path(home, "species-profiles-function")
    state <- if (exists(".speciesProfiles", envir=.GlobalEnv, inherits=FALSE))
        get(".speciesProfiles", envir=.GlobalEnv) else NULL

    restore <- function() {
        if (is.null(state)) return(invisible(NULL))
        assign("mbSet", state$mbSet, envir=.GlobalEnv)
        for (f in swapped) {
            target <- file.path(home, f)
            if (isTRUE(state$had[[f]])) {
                if (!file.copy(file.path(backup, f), target, overwrite=TRUE))
                    stop("The function table files could not be restored.", call.=FALSE)
            } else if (file.exists(target)) {
                unlink(target)
            }
        }
        unlink(backup, recursive=TRUE)
        rm(".speciesProfiles", envir=.GlobalEnv)
        state <<- NULL
        invisible(NULL)
    }

    if (mode == "leave") {
        restore()
        return(character(0))
    }
    if (mode != "enter") stop("Unknown mode.", call.=FALSE)

    # Always rebuild from the function state, so the species dataset follows the current
    # filtering and normalization of the species table.
    restore()
    fun <- get("mbSet", envir=.GlobalEnv)
    ids <- rownames(fun$dataSet$sample_data)
    if (!length(ids)) stop("The sample metadata is not available.", call.=FALSE)

    # MDP code is not part of the sdp session; load it with the app's own on-demand loader.
    if (!exists("PlotTaxaAundanceBar", mode="function")) .load.scripts.on.demand("mdp_utils.Rc")
    if (!exists("PlotSelectedSample", mode="function")) .load.scripts.on.demand("mdp_io.Rc")
    if (!exists("my.pcoa.3d", mode="function")) .load.scripts.on.demand("utils_pcoa3d.Rc")
    if (!exists("PlotTaxaAundanceBar", mode="function") || !exists("PlotSelectedSample", mode="function"))
        stop("The Marker Data Profiling R code could not be loaded.", call.=FALSE)

    # Species table as uploaded (used for "Original Data", as orig.phyobj is in MDP).
    tab <- .readDataTable(raw)
    if (inherits(tab, "try-error") || is.null(dim(tab)) || ncol(tab) < 2L)
        stop("The species table could not be read.", call.=FALSE)
    features <- trimws(as.character(tab[[1L]]))
    if (anyDuplicated(features)) stop("The species table has duplicated feature IDs.", call.=FALSE)
    missing <- setdiff(ids, colnames(tab))
    if (length(missing))
        stop(paste0("The species table has no column for sample(s) ", paste(head(missing, 8L), collapse=", "), "."), call.=FALSE)
    counts <- matrix(unlist(lapply(ids, function(s) suppressWarnings(as.numeric(tab[[s]])))),
                     nrow=length(features), dimnames=list(features, ids))
    counts[is.na(counts)] <- 0

    # Lineage from the feature IDs.
    # Meteor2 MSP taxonomy: msp|kingdom|phylum|class|order|family|genus|species
    # MetaPhlAn: k__...|p__...|c__...|o__...|f__...|g__...|s__... (species rows only)
    parts <- strsplit(features, "|", fixed=TRUE)
    n <- lengths(parts)
    ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
    if (any(grepl("^k__", features))) {
        keep <- grepl("^k__", features) & n == 7L & grepl("\\|s__[^|]*$", features)
        tax <- do.call(rbind, lapply(parts[keep], function(p) sub("^[a-z]__", "", p)))
        otu <- tax[, 7L]
    } else {
        keep <- n == 8L
        tax <- do.call(rbind, lapply(parts[keep], function(p) p[2:8]))
        otu <- vapply(parts[keep], function(p) p[1L], "")
    }
    if (sum(keep) < 2L)
        stop("Species profiles need MetaPhlAn species IDs (k__...|s__...) or Meteor2 MSP IDs with lineage (msp|kingdom|...|species).", call.=FALSE)
    tax <- trimws(tax)
    tax[tax == ""] <- NA
    otu <- make.unique(trimws(otu))
    names(otu) <- features[keep]
    dimnames(tax) <- list(otu, ranks)
    counts <- counts[keep, , drop=FALSE]
    rownames(counts) <- otu

    # Filtered species table from Module 7 Data Filtering (same rule as the other tables).
    filt <- as.matrix(ov_qs_read(filtered))
    if (!setequal(colnames(filt), ids))
        stop("The filtered species table and the metadata no longer have the same samples.", call.=FALSE)
    filt <- filt[rownames(filt) %in% names(otu), ids, drop=FALSE]
    if (nrow(filt) < 2L) stop("Fewer than two species remain after filtering.", call.=FALSE)
    rownames(filt) <- unname(otu[rownames(filt)])

    old.msg <- current.msg
    old.err <- err.vec
    had.proc <- exists("current.proc", envir=.GlobalEnv, inherits=FALSE)
    if (had.proc) old.proc <- get("current.proc", envir=.GlobalEnv)
    scratch <- tempfile("species-profiles-", tmpdir=home)
    if (!dir.create(scratch)) stop("Cannot prepare the species profiles workspace.", call.=FALSE)
    committed <- FALSE
    on.exit({
        setwd(home)
        if (!committed) assign("mbSet", fun, envir=.GlobalEnv)
        # The function table stays the active processed data for the rest of the module.
        if (had.proc) assign("current.proc", old.proc, envir=.GlobalEnv)
        current.msg <<- old.msg
        err.vec <<- old.err
        unlink(scratch, recursive=TRUE)
    }, add=TRUE)
    setwd(scratch)

    # Same steps as MDP: proc.phyobj holds the uploaded table, filt.data.orig the filtered one,
    # then PerformNormalization builds proc/norm.phyobj and phyloseq_objs.qs for every rank.
    ms <- fun
    ms$module.type <- "mdp"
    ms$micDataType <- "otu"
    ms$dataSet$sample_data$sample_id <- ids
    taxa.table <- phyloseq::tax_table(tax)
    ms$dataSet$taxa_table <- taxa.table
    ms$dataSet$data.orig <- counts
    ms$dataSet$filt.data <- filt
    ms$dataSet$proc.phyobj <- phyloseq::phyloseq(phyloseq::otu_table(counts, taxa_are_rows=TRUE),
        phyloseq::sample_data(ms$dataSet$sample_data, errorIfNULL=TRUE), taxa.table)
    ms$dataSet$norm.phyobj <- NULL
    assign("mbSet", ms, envir=.GlobalEnv)
    ov_qs_save(filt, "filt.data.orig")
    err.vec <<- ""
    if (!isTRUE(PerformNormalization(NA, "none", scale, transform, FALSE, 0L) == 1L)) {
        detail <- paste(err.vec[nzchar(err.vec)], collapse=" ")
        stop(if (nzchar(detail)) detail else "The species table could not be prepared.", call.=FALSE)
    }
    levels <- GetMetaTaxaInfo(NA)
    if (!length(levels)) stop("No taxonomic level has more than one group.", call.=FALSE)

    # Publish: keep the function table files aside, then move the species files in.
    if (dir.exists(backup)) unlink(backup, recursive=TRUE)
    if (!dir.create(backup)) stop("Cannot keep the function table files aside.", call.=FALSE)
    had <- setNames(as.list(file.exists(file.path(home, swapped))), swapped)
    for (f in swapped[unlist(had)]) {
        if (!file.copy(file.path(home, f), file.path(backup, f), overwrite=TRUE))
            stop("Cannot keep the function table files aside.", call.=FALSE)
    }
    assign(".speciesProfiles", list(mbSet=fun, had=had), envir=.GlobalEnv)
    for (f in swapped) {
        target <- file.path(home, f)
        if (file.exists(f)) {
            if (!file.copy(f, target, overwrite=TRUE)) {
                state <- get(".speciesProfiles", envir=.GlobalEnv)
                restore()
                stop("The species dataset could not be saved.", call.=FALSE)
            }
        } else if (file.exists(target)) {
            unlink(target)
        }
    }
    committed <- TRUE
    as.character(levels)
}
