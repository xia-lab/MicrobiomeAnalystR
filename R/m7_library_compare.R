#'Module 7 Species-pathway page: the finished MaAsLin 3 results, as the Community Reference Library compares them
#'@description Called by ShotgunMaaslin3.java for "Compare with Community Reference Library". It reads the result
#'files that M7PathwayMaaslin3 (m7_pathway_maaslin3.R) left in the workspace of the run; no model is fitted here.
#'Values are returned as saved: raw p, FDR of its own test, coefficient, and the null each coefficient was tested
#'against (0 for prevalence, the median for abundance).
#'@param run workspace folder of the finished run
#'@return a list: compared, reference (samples per group), taxa, path (one row a test) and shares (percent of the
#'community pathway carried by a species, all samples of both groups together, 0.5 percent or more). A table that
#'was not fitted is an empty list.
M7LibraryCompare <- function(run) {
    file <- file.path(run, "view_state.rds")
    if (!nzchar(run) || !file.exists(file)) stop("Run the analysis first.", call.=FALSE)
    state <- readRDS(file)
    if (!isTRUE(state$discrete))
        stop("The Library compares two groups. Choose a categorical comparison.", call.=FALSE)
    group <- as.character(state$meta$primary)
    path <- .m7_library_tests(run, state, "functional")
    if (length(path)) {
        # the Library names a pathway by its MetaCyc ID; an ID that is not unique cannot be matched exactly
        path$feature <- .m7_library_pathway(path$feature)
        key <- paste(path$feature, path$model)
        path <- lapply(path, function(x) x[!(key %in% key[duplicated(key)])])
    }
    list(compared=sum(group == "comparison"), reference=sum(group == "reference"),
         taxa=.m7_library_tests(run, state, "taxonomy"), path=path,
         shares=if (length(path)) .m7_library_shares(state) else list())
}

.m7_library_pathway <- function(x) trimws(sub(":.*$", "", sub("\\|.*$", "", x)))

# One row a feature and test of the primary comparison, from the native MaAsLin 3 result table.
.m7_library_tests <- function(run, state, kind) {
    file <- file.path(run, kind, "all_results.tsv")
    if (is.null(state[[kind]]) || !file.exists(file)) return(list())
    a <- utils::read.delim(file, check.names=FALSE, stringsAsFactors=FALSE)
    a <- a[a$metadata == "primary" & a$value == "comparison" & a$model %in% c("prevalence", "abundance"), , drop=FALSE]
    if (!nrow(a)) return(list())
    # the fit named the rows feature_1, feature_2, ... in the order of the table it was given
    feature <- rownames(state[[kind]])[as.integer(sub("^feature_", "", a$feature))]
    if (anyNA(feature)) stop("The saved results name an unknown feature.", call.=FALSE)
    warning <- as.character(a$error)
    warning[is.na(warning)] <- ""
    list(feature=feature, model=ifelse(a$model == "prevalence", 0, 1),
         p=as.numeric(a$pval_individual), q=as.numeric(a$qval_individual), coef=as.numeric(a$coef),
         null=as.numeric(a$null_hypothesis), warning=warning)
}

# Share of each community pathway carried by a named species: the same sum as the Library's.
.m7_library_shares <- function(state) {
    if (!nzchar(state$paths[3L]) || !nzchar(state$paths[5L])) return(list())
    ids <- rownames(state$meta)
    sums <- function(file) {
        a <- data.table::fread(file, check.names=FALSE, data.table=FALSE, showProgress=FALSE)
        if (!all(ids %in% names(a))) stop("The pathway tables do not hold the samples of this run.", call.=FALSE)
        list(id=as.character(a[[1L]]), sum=unname(rowSums(a[, ids, drop=FALSE])))
    }
    total <- sums(state$paths[3L])
    total$id <- .m7_library_pathway(total$id)
    ok <- !(total$id %in% total$id[duplicated(total$id)]) & total$sum > 0
    part <- sums(state$paths[5L])
    path <- .m7_library_pathway(part$id)
    species <- sub("^[^|]*\\|", "", part$id)
    row <- match(path, total$id[ok])
    keep <- grepl("|", part$id, fixed=TRUE) & grepl("s__", species, fixed=TRUE) & !is.na(row)
    if (!any(keep)) return(list())
    a <- stats::aggregate(list(sum=part$sum[keep]), list(path=path[keep], species=species[keep]), sum)
    share <- 100 * a$sum / total$sum[ok][match(a$path, total$id[ok])]
    list(path=a$path[share >= 0.5], species=a$species[share >= 0.5], share=share[share >= 0.5])
}
