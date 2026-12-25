##################################################
## R script for MicrobiomeAnalyst
## Microbial Metabolomics: metatranscriptomics and metaproteomics
##
## Two uses of a community expression table keyed by KEGG Orthology (KO):
##   1. with metabolomics: the table takes the place of the microbiome table in the paired workflow.
##      A metatranscriptome follows the read-count path (MaAsLin2); a metaproteome is intensities with
##      missing values and has its own filter, normalization and test here.
##   2. with a metagenome KO table of the same samples: expression relative to gene abundance, per KO
##      and sample, compared between two groups.
##
## The kind of data is stored in mbSetObj$micOmics (marker, metagenome, metatranscriptome, metaproteome).
## micDataType stays "ko" for the three KO tables: it says how the features are named, not what was measured.
## Uploaded values are never changed in mbSetObj$dataSet$data.orig.
###################################################

.mmp_omics_types <- c("marker", "metagenome", "metatranscriptome", "metaproteome");

#' Record what the uploaded microbial table measures
#' @param omics "marker", "metagenome", "metatranscriptome" or "metaproteome"
MMPSetOmicsType <- function(mbSetObj = NA, omics){
  if(!omics %in% .mmp_omics_types){
    AddErrMsg(paste0("Unknown microbial data type: ", omics));
    return(0);
  }
  mbSetObj <- .get.mbSetObj(mbSetObj);
  mbSetObj$micOmics <- omics;
  return(.set.mbSetObj(mbSetObj));
}

.mmp_is_proteome <- function(mbSetObj) identical(mbSetObj$micOmics, "metaproteome");
.mmp_is_expression <- function(mbSetObj) isTRUE(mbSetObj$micOmics %in% c("metatranscriptome", "metaproteome"));

# How the microbial layer is named in figures.
.mmp_mic_label <- function(mbSetObj){
  if(!is.list(mbSetObj)) return("Microbiome");
  switch(if(is.null(mbSetObj$micOmics)) "marker" else mbSetObj$micOmics,
         metatranscriptome = "Metatranscriptome", metaproteome = "Metaproteome", "Microbiome");
}

######################### reading #########################

# The kind of feature id in the first column, decided by the community-level rows: KEGG Orthology (ko), EC number
# (ec), CAZy family (cazy) or anything else the two tables share (other: UniRef, eggNOG, Pfam, CARD, MAG genes...).
.mmp_id_types <- c(ko = "KO", ec = "EC number", cazy = "CAZy family", other = "feature");
.mmp_unassigned <- "^(UNMAPPED|UNGROUPED|UNINTEGRATED|UNCLASSIFIED|UNKNOWN|NA|-)$";
.mmp_id_clean <- function(raw.id){
  raw.id[is.na(raw.id)] <- "";
  id <- sub("^(ko|ec|kegg):", "", raw.id, ignore.case = TRUE);
  # HUMAnN and others append ": name"; ids with a colon of their own (ARO:3000001, GO:0008150) are kept whole
  trimws(sub(":\\s.*$", "", id));
}
.mmp_id_detect <- function(id){
  id <- id[nzchar(id) & !grepl("|", id, fixed = TRUE) & !grepl(.mmp_unassigned, id, ignore.case = TRUE)];
  if(!length(id)) return("other");
  f <- function(re) mean(grepl(re, id));
  if(f("^K[0-9]{5}$") >= 0.5) return("ko");
  if(f("^[1-7]\\.([0-9]+|-)\\.([0-9]+|-)\\.(n?[0-9]+|-)$") >= 0.5) return("ec");
  if(f("^(GH|GT|PL|CE|AA|CBM)[0-9]+(_[0-9]+)?$") >= 0.5) return("cazy");
  "other";
}
.mmp_id_label <- function(type, plural = FALSE){
  l <- .mmp_id_types[[if(is.null(type)) "ko" else type]];
  if(plural) paste0(l, "s") else l;
}

# Feature table of a data frame as read (first column the feature ids): a numeric matrix with the values as uploaded.
# KO ids may be written "K00001", "ko:K00001" or "K00001: name". Rows that are not a community-level feature (UNMAPPED,
# UNGROUPED, per-species "K00001|g__..." rows) are left out and counted. attr "idtype" is the kind of id, attr "names"
# the names given after the ids, if any.
.mmp_ko_matrix <- function(dat, what){
  if(inherits(dat, "try-error") || is.null(dim(dat)) || nrow(dat) == 0 || ncol(dat) < 2){
    stop("The ", what, " table could not be read. The first column holds the feature ids (KO, EC, CAZy or any id both tables share) and each other column a sample.", call. = FALSE);
  }
  raw.id <- trimws(as.character(dat[[1]])); raw.id[is.na(raw.id)] <- "";
  id <- .mmp_id_clean(raw.id);
  type <- .mmp_id_detect(id);
  keep <- switch(type, ko = grepl("^K[0-9]{5}$", id),
                 nzchar(id) & !grepl("|", raw.id, fixed = TRUE) & !grepl(.mmp_unassigned, id, ignore.case = TRUE));
  if(!any(keep)){
    stop("No feature ids were found in the first column of the ", what, " table.", call. = FALSE);
  }
  given <- ifelse(grepl(":\\s", raw.id), trimws(sub("^.*?:\\s", "", raw.id, perl = TRUE)), "");
  smpl <- colnames(dat)[-1];
  if(anyDuplicated(smpl)){
    stop("Duplicate sample names in the ", what, " table: ", paste(unique(smpl[duplicated(smpl)]), collapse = ", "), call. = FALSE);
  }
  vals <- lapply(dat[-1], function(x){
    if(is.character(x)){
      x <- trimws(x);
      x[x %in% c("", "NA", "NaN", "na")] <- NA;
      num <- suppressWarnings(as.numeric(x));
      if(any(is.na(num) & !is.na(x))) return(NULL);
      return(num);
    }
    as.numeric(x);    # also integer64, which large intensities are read as
  });
  bad <- vapply(vals, is.null, logical(1));
  if(any(bad)){
    stop("The ", what, " table has values that are not numbers (sample ", smpl[which(bad)[1]], ").", call. = FALSE);
  }
  mat <- do.call(cbind, vals);
  dimnames(mat) <- list(id, smpl);
  mat <- mat[keep, , drop = FALSE];
  if(anyDuplicated(rownames(mat))){
    d <- unique(rownames(mat)[duplicated(rownames(mat))]);
    stop("Each ", .mmp_id_label(type), " must have one row in the ", what, " table. Repeated: ", paste(utils::head(d, 5), collapse = ", "), call. = FALSE);
  }
  attr(mat, "idtype") <- type;
  nm <- given[keep]; names(nm) <- id[keep]; attr(mat, "names.given") <- nm[nzchar(nm)];
  if(any(is.infinite(mat))) stop("The ", what, " table has infinite values.", call. = FALSE);
  attr(mat, "dropped") <- sum(!keep);
  attr(mat, "unannotated") <- .mmp_unannotated_share(do.call(cbind, vals), keep, raw.id);
  attr(mat, "strat") <- .mmp_strat_rows(do.call(cbind, vals), raw.id, smpl, type);
  mat;
}

# Species-stratified rows ("K00001|g__Genus.s__species", as HUMAnN writes them) of a table, kept for the species
# analysis: a matrix with one row per feature and species (rows without any value above zero left out), attr
# "feature" and "taxon". The "unclassified" stratum (abundance HUMAnN could not assign to a species) is kept as its
# own taxon. NULL when the table has no such rows.
.mmp_strat_rows <- function(vals, raw.id, smpl, type){
  st <- grepl("|", raw.id, fixed = TRUE);
  if(!any(st)) return(NULL);
  feat <- .mmp_id_clean(sub("\\|.*$", "", raw.id[st]));
  tax <- trimws(sub("^[^|]*\\|", "", raw.id[st]));
  ok <- nzchar(tax) & (if(identical(type, "ko")) grepl("^K[0-9]{5}$", feat) else nzchar(feat));
  if(!any(ok)) return(NULL);
  v <- vals[st, , drop = FALSE][ok, , drop = FALSE]; v[is.na(v) | v < 0] <- 0;
  feat <- feat[ok]; tax <- tax[ok];
  pos <- rowSums(v) > 0;
  if(!any(pos)) return(NULL);
  v <- v[pos, , drop = FALSE]; feat <- feat[pos]; tax <- tax[pos];
  key <- paste(feat, tax, sep = "|");
  if(anyDuplicated(key)) v <- rowsum(v, key, reorder = FALSE) else rownames(v) <- key;
  key <- rownames(v);
  dimnames(v) <- list(key, smpl);
  attr(v, "feature") <- sub("\\|.*$", "", key); attr(v, "taxon") <- sub("^[^|]*\\|", "", key);
  v;
}

# Share of each sample's abundance in community-level rows without a KO id (UNMAPPED, UNGROUPED, gene families
# with no KO), the rows .mmp_ko_matrix leaves out. NULL when the table has none: a table of KO rows only cannot tell
# how much of the community its KOs cover. Rows with "|" split a row by species and are not counted twice.
.mmp_unannotated_share <- function(vals, keep, raw.id){
  community <- !grepl("|", raw.id, fixed = TRUE);
  if(!any(!keep & community)) return(NULL);
  v <- vals[community, , drop = FALSE]; v[is.na(v) | v < 0] <- 0;
  tot <- colSums(v);
  out <- colSums(v[!keep[community], , drop = FALSE]) / tot;
  out[tot > 0];
}

.mmp_check_values <- function(mat, omics, normalized, what){
  if(omics != "metaproteome" && anyNA(mat)){
    stop("The ", what, " table has empty cells or NA. Enter 0 where a gene had no reads.", call. = FALSE);
  }
  if(!normalized && any(mat < 0, na.rm = TRUE)){
    stop("The ", what, " table has negative values. ",
         if(omics == "metagenome") "Gene abundance must be on its original scale (counts, RPK, TPM or CPM), not log-transformed."
         else "If the table is already normalized and log2-transformed, tick that option.", call. = FALSE);
  }
  if(all(is.na(mat) | mat == 0)) stop("The ", what, " table has no values above zero.", call. = FALSE);
  invisible(TRUE);
}

.mmp_flag <- function(x) isTRUE(x) || toupper(as.character(x)[1]) %in% c("TRUE", "T");

#' Read a metatranscriptome or metaproteome KO table
#' @param normalized TRUE when the values are already normalized and log2-transformed; otherwise read counts or
#' abundances (metatranscriptome), or intensities or spectral counts (metaproteome).
MMPReadExpression <- function(mbSetObj = NA, fileName, omics, normalized = FALSE){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  what <- omics;
  normalized <- .mmp_flag(normalized);
  mat <- tryCatch({
    if(!omics %in% c("metatranscriptome", "metaproteome")) stop("Unknown expression data type: ", omics, call. = FALSE);
    m <- .mmp_ko_matrix(.readDataTable(fileName), what);
    .mmp_check_values(m, omics, normalized, what);
    m;
  }, error = function(e){ AddErrMsg(conditionMessage(e)); NULL; });
  if(is.null(mat)) return(0);
  dropped <- attr(mat, "dropped"); attr(mat, "dropped") <- NULL;
  mbSetObj$dataSet$mmp.idtype.expr <- attr(mat, "idtype"); attr(mat, "idtype") <- NULL;
  mbSetObj$dataSet$mmp.names.expr <- attr(mat, "names.given"); attr(mat, "names.given") <- NULL;
  mbSetObj$dataSet$unann.expr <- if(normalized) NULL else attr(mat, "unannotated"); attr(mat, "unannotated") <- NULL;
  mbSetObj$dataSet$mmp.strat.expr <- if(normalized) NULL else attr(mat, "strat"); attr(mat, "strat") <- NULL;
  mbSetObj$micOmics <- omics;
  mbSetObj$micDataType <- "ko";
  mbSetObj$dataSet$name <- basename(fileName);
  mbSetObj$dataSet$data.orig <- mat;
  mbSetObj$dataSet$smpl_nm <- colnames(mat);
  mbSetObj$dataSet$data.type <- "text";
  mbSetObj$dataSet$gene.id <- "ko";
  mbSetObj$dataSet$is.normalized <- if(normalized) "true" else "false";
  mbSetObj$dataSet$n.dropped.expr <- dropped;
  current.msg <<- paste0("A total of ", ncol(mat), " samples and ", nrow(mat), " ", .mmp_id_label(mbSetObj$dataSet$mmp.idtype.expr, TRUE), " are present.");
  if(!is.null(mbSetObj$dataSet$mmp.strat.expr)) current.msg <<- paste0(current.msg, " Species rows (", nrow(mbSetObj$dataSet$mmp.strat.expr), ") are kept for the species analysis.");
  mbSetObj$dataSet$read.msg <- current.msg;
  mbSetObj$analSet$mmp.expr <- NULL; mbSetObj$analSet$mmp.species <- NULL;
  return(.set.mbSetObj(mbSetObj));
}

#' Read the metagenome KO table an expression table is compared with
MMPReadGeneTable <- function(mbSetObj = NA, fileName){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  mat <- tryCatch({
    m <- .mmp_ko_matrix(.readDataTable(fileName), "metagenome");
    .mmp_check_values(m, "metagenome", FALSE, "metagenome");
    m;
  }, error = function(e){ AddErrMsg(conditionMessage(e)); NULL; });
  if(is.null(mat)) return(0);
  mbSetObj$dataSet$n.dropped.gene <- attr(mat, "dropped"); attr(mat, "dropped") <- NULL;
  mbSetObj$dataSet$mmp.idtype.gene <- attr(mat, "idtype"); attr(mat, "idtype") <- NULL;
  mbSetObj$dataSet$mmp.names.gene <- attr(mat, "names.given"); attr(mat, "names.given") <- NULL;
  mbSetObj$dataSet$unann.gene <- attr(mat, "unannotated"); attr(mat, "unannotated") <- NULL;
  mbSetObj$dataSet$mmp.strat.gene <- attr(mat, "strat"); attr(mat, "strat") <- NULL;
  mbSetObj$dataSet$mmp.gene <- mat;
  mbSetObj$analSet$mmp.expr <- NULL; mbSetObj$analSet$mmp.species <- NULL;
  return(.set.mbSetObj(mbSetObj));
}

#' Read an optional species-stratified table ("K00001|g__Genus.s__species" rows, as HUMAnN writes them) for the
#' expression or the metagenome layer, when the main tables hold community rows only
#' @param layer "expr" (metatranscriptome or metaproteome) or "gene" (metagenome)
MMPReadStratTable <- function(mbSetObj = NA, fileName, layer = "expr"){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  what <- if(identical(layer, "gene")) "metagenome" else "expression";
  st <- tryCatch({
    dat <- .readDataTable(fileName);
    if(inherits(dat, "try-error") || is.null(dim(dat)) || ncol(dat) < 2) stop("The species-stratified ", what, " table could not be read.", call. = FALSE);
    raw.id <- trimws(as.character(dat[[1]])); raw.id[is.na(raw.id)] <- "";
    vals <- sapply(dat[-1], function(x) suppressWarnings(as.numeric(x)));
    if(is.null(dim(vals))) vals <- matrix(vals, nrow = nrow(dat));
    type <- if(identical(layer, "gene")) mbSetObj$dataSet$mmp.idtype.gene else mbSetObj$dataSet$mmp.idtype.expr;
    x <- .mmp_strat_rows(vals, raw.id, colnames(dat)[-1], if(is.null(type)) .mmp_id_detect(.mmp_id_clean(sub("\\|.*$", "", raw.id))) else type);
    if(is.null(x)) stop("No rows of the form feature|species (for example K00001|g__Bacteroides.s__Bacteroides_ovatus) were found in the ", what, " table.", call. = FALSE);
    x;
  }, error = function(e){ AddErrMsg(conditionMessage(e)); stop(conditionMessage(e), call. = FALSE); });
  if(identical(layer, "gene")) mbSetObj$dataSet$mmp.strat.gene <- st else mbSetObj$dataSet$mmp.strat.expr <- st;
  current.msg <<- paste0("Species-stratified ", what, " table: ", length(unique(attr(st, "feature"))), " features in ",
                         length(unique(attr(st, "taxon"))), " species, ", ncol(st), " samples.");
  mbSetObj$analSet$mmp.species <- NULL;
  return(.set.mbSetObj(mbSetObj));
}

######################### metaproteome processing #########################

# log2 intensities with the undetected values missing. In a table of intensities 0 means not detected; in a table
# already on the log2 scale 0 is a value and only empty cells are missing.
.mmp_protein_log2 <- function(mat, normalized){
  if(normalized) return(mat);
  mat[!is.na(mat) & mat <= 0] <- NA;
  log2(mat);
}

.mmp_median_center <- function(x){
  med <- apply(x, 2, stats::median, na.rm = TRUE);
  sweep(x, 2, med - stats::median(med, na.rm = TRUE), "-");
}

# Missing values filled for the methods that need a complete table: each KO's smallest detected value less log2(5),
# the 1/5-of-minimum rule the metabolomics table of this module uses.
.mmp_impute_low <- function(x){
  low <- apply(x, 1, min, na.rm = TRUE) - log2(5);
  inx <- which(is.na(x), arr.ind = TRUE);
  if(nrow(inx)) x[inx] <- low[inx[, 1]];
  x;
}

#' Keep the KOs detected in enough samples (metaproteome)
#' @param smpl.perc smallest share of samples, 0 to 1, in which a KO must be detected
MMPFilterProteome <- function(mbSetObj = NA, smpl.perc = 0.5){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  dataName <- mbSetObj$dataSet$name; module.type <- mbSetObj$module.type;
  data <- as.matrix(readDataQs("data.prefilt", module.type, dataName));
  det <- if(.is.normalized.input(mbSetObj)) !is.na(data) else !is.na(data) & data > 0;
  keep <- rowMeans(det) >= smpl.perc & rowSums(det) >= 2;
  if(!any(keep)){
    AddErrMsg(paste0("No KO is detected in ", round(100 * smpl.perc), "% of the samples. Lower the percentage."));
    return(0);
  }
  data <- data[keep, , drop = FALSE];
  mbSetObj$dataSet$filt.data <- data;
  mbSetObj$dataSet$ab.filtered <- TRUE;
  mbSetObj$dataSet$var.filtered <- FALSE;
  saveDataQs(data, "filt.data.orig", module.type, dataName);
  current.proc$mic$data.proc <<- .mmp_impute_low(.mmp_protein_log2(data, .is.normalized.input(mbSetObj)));
  current.msg <<- paste0(sum(!keep), " KOs detected in fewer than ", round(100 * smpl.perc), "% of the samples were removed; ",
                         nrow(data), " remain.");
  mbSetObj$dataSet$filt.msg <- current.msg;
  return(.set.mbSetObj(mbSetObj));
}

#' Normalize a metaproteome
#'
#' Intensities are log2-transformed, then each sample is centred on the median of its detected KOs
#' (method "median") or left as is ("none"). A table uploaded as normalized is used as uploaded.
#' The values tested between groups keep their missing values; the complete table with low values filled in serves
#' only the methods that cannot take missing values (PCA, Procrustes, DIABLO, MOFA, correlation, global test).
MMPNormalizeProteome <- function(mbSetObj = NA, method = "median", autoScale = FALSE){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  dataName <- mbSetObj$dataSet$name; module.type <- mbSetObj$module.type;
  normalized <- .is.normalized.input(mbSetObj);
  data <- mbSetObj$dataSet$filt.data;
  if(is.null(data)) data <- readDataQs("data.prefilt", module.type, dataName);
  data <- as.matrix(data);

  mbSetObj$dataSet$sample_data$sample_id <- rownames(mbSetObj$dataSet$sample_data);
  sam <- phyloseq::sample_data(mbSetObj$dataSet$sample_data);
  data <- data[, colnames(data) %in% rownames(sam), drop = FALSE];

  lg <- .mmp_protein_log2(data, normalized);
  lg <- lg[rowSums(!is.na(lg)) >= 2, colSums(!is.na(lg)) > 0, drop = FALSE];
  if(nrow(lg) < 2){
    AddErrMsg("Fewer than two KOs are detected in at least two samples.");
    return(0);
  }
  nrm <- if(method == "median" && !normalized) .mmp_median_center(lg) else lg;
  full <- .mmp_impute_low(nrm);
  make.list <- function(x){
    ps <- phyloseq::merge_phyloseq(phyloseq::otu_table(x, taxa_are_rows = TRUE), sam);
    # merge_phyloseq may reorder the samples; keep table and object in the same order
    list(merged_obj = list(OTU = ps), count_tables = list(OTU = as(phyloseq::otu_table(ps), "matrix")));
  }
  norm.list <- make.list(full);
  ord <- colnames(norm.list$count_tables$OTU);
  saveDataQs(make.list(.mmp_impute_low(lg)), "phyloseq_prenorm_objs.qs", module.type, dataName);
  saveDataQs(norm.list, "phyloseq_objs.qs", module.type, dataName);
  shadow_save(norm.list, "prescale.phyobj.qs");
  mbSetObj$dataSet$proc.phyobj <- norm.list$merged_obj$OTU;
  mbSetObj$dataSet$norm.phyobj <- norm.list$merged_obj$OTU;
  mbSetObj$dataSet$mmp.protein <- nrm[rownames(norm.list$count_tables$OTU), ord, drop = FALSE];

  tab <- norm.list$count_tables$OTU;
  current.proc$mic$data.norm.orig <<- tab;
  if(.mmp_flag(autoScale)){
    tab <- t(scale(t(tab)));
    attr(tab, "scaled:center") <- attr(tab, "scaled:scale") <- NULL;
    tab[!is.finite(tab)] <- 0;
  }
  current.proc$mic$data.norm <<- tab;
  current.proc$mic$data.proc <<- tab;

  n.mis <- sum(is.na(nrm));
  msg <- c(if(normalized) "The values were uploaded as normalized and log2-transformed and are used as they are."
           else if(method == "median") "Intensities were log2-transformed and each sample was centred on the median of its detected KOs."
           else "Intensities were log2-transformed; samples were not adjusted.",
           paste0(n.mis, " values (", round(100 * n.mis / length(nrm), 1), "%) are not detected. ",
                  "The group comparison leaves them out; the multivariate and correlation methods use one fifth of the KO's smallest detected value."));
  current.msg <<- paste(msg, collapse = " ");
  mbSetObj$dataSet$norm.msg <- current.msg;
  return(.set.mbSetObj(mbSetObj));
}

######################### linear model with missing values #########################

# limma on a matrix with missing values. meta: data frame with the samples of mat as row names. var is a factor compared
# comp - ref, or a numeric variable (disc = FALSE). A KO is tested when each group has at least min.n values
# (numeric variable: at least 2 * min.n values).
# returns data frame Log2FC (or Coefficient), St.Error, P_value, FDR and n per group, one row per KO tested.
# How repeated samples of one block (subject, site) are handled. Up to 200 samples: limma's within-block correlation
# (duplicateCorrelation, generalised least squares), which uses both within- and between-block information. Beyond
# that it costs minutes, so: when the effect varies within most blocks (a time course, paired samples) the block is a
# fixed effect and the test is within blocks; when it is constant within blocks (diagnosis, sex) each block's samples
# are averaged and blocks are compared.
.mmp_block_max <- 200L;
.mmp_block_mode <- function(x, bl){
  if(length(x) <= .mmp_block_max) return("cor");
  multi <- names(which(table(bl) >= 2));
  if(!length(multi)) return("none");
  varies <- vapply(multi, function(b) length(unique(x[bl == b])) > 1, logical(1));
  if(mean(varies) >= 0.5) "fixed" else "mean";
}
.mmp_block_label <- c(cor = "correlation within blocks (limma duplicateCorrelation)", fixed = "within blocks (block as a fixed effect)",
                      mean = "block means (samples of one block averaged)",
                      meancor = "block means per group, with the correlation within blocks (limma duplicateCorrelation)", none = "none");
# Averages the samples of each block. cv (optional) is the per-sample covariate design; its columns are averaged the
# same way (numeric covariates become block means, factor levels the share of the block's samples at each level),
# which is the design of a linear model fitted to the block means.
.mmp_block_means <- function(mat, meta, x, bl, cv = NULL){
  lv <- unique(as.character(bl)); idx <- split(seq_along(bl), factor(as.character(bl), levels = lv));
  m <- vapply(idx, function(i) rowMeans(mat[, i, drop = FALSE], na.rm = TRUE), numeric(nrow(mat)));
  m <- matrix(m, nrow = nrow(mat), dimnames = list(rownames(mat), lv)); m[is.nan(m)] <- NA;
  md <- meta[vapply(idx, `[`, 1L, 1L), , drop = FALSE]; rownames(md) <- lv;
  if(!is.null(cv) && ncol(cv)){
    cv <- t(vapply(idx, function(i) colMeans(cv[i, , drop = FALSE]), numeric(ncol(cv))));
    if(ncol(cv) == 1L && nrow(cv) != length(lv)) cv <- t(cv);
    cv <- matrix(cv, nrow = length(lv), dimnames = list(lv, colnames(cv)));
  }
  list(mat = m, meta = md, x = vapply(idx, function(i) mean(x[i]), 0), cv = cv);
}

# The covariate columns of the design, one row per sample: numeric covariates as they are, factors as indicator columns
# (first level dropped); a factor with a single level adds nothing.
.mmp_cov_design <- function(meta, covars, num.vars){
  cv <- matrix(numeric(0), nrow = nrow(meta), ncol = 0);
  for(c in covars){
    z <- as.character(meta[[c]]);
    if(c %in% num.vars){
      z <- suppressWarnings(as.numeric(z));
      if(anyNA(z)) stop("The covariate ", c, " has values that are not numbers.", call. = FALSE);
      cv <- cbind(cv, z); colnames(cv)[ncol(cv)] <- c;
    }else if(length(unique(z)) > 1){
      mm <- stats::model.matrix(~ factor(z))[, -1, drop = FALSE];
      colnames(mm) <- paste0(c, sub("^factor\\(z\\)", "", colnames(mm))); cv <- cbind(cv, mm);
    }
  }
  cv;
}
# keep the columns of a design that are not collinear with earlier ones (the effect stays: it comes first after the intercept)
.mmp_full_rank <- function(d){ q <- qr(d); d[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE] }

# Within-block correlation for limma, estimated from at most 500 features (a fixed random subset of those with the
# fewest missing values): the consensus correlation is a single number, and estimating it from every feature costs
# minutes on large tables for no gain in precision.
.mmp_block_cor <- function(y, design, bl, max.n = 500L){
  if(nrow(y) > max.n){
    cand <- order(rowSums(is.na(y)))[seq_len(min(nrow(y), 2L * max.n))];
    set.seed(1L); y <- y[sort(sample(cand, max.n)), , drop = FALSE];
  }
  limma::duplicateCorrelation(y, design, block = bl)$consensus.correlation;
}

.mmp_limma <- function(mat, meta, var, comp = NULL, ref = NULL, disc = TRUE, covars = character(), num.vars = character(),
                       block = "NA", min.n = 3L){
  meta <- as.data.frame(meta, stringsAsFactors = FALSE)[colnames(mat), , drop = FALSE];
  if(disc){
    keep <- as.character(meta[[var]]) %in% c(comp, ref);
    mat <- mat[, keep, drop = FALSE]; meta <- meta[keep, , drop = FALSE];
    x <- as.numeric(as.character(meta[[var]]) == comp);
  }else{
    x <- suppressWarnings(as.numeric(as.character(meta[[var]])));
    mat <- mat[, is.finite(x), drop = FALSE]; meta <- meta[is.finite(x), , drop = FALSE]; x <- x[is.finite(x)];
  }
  bmode <- "none"; bl <- NULL; smp.n1 <- smp.n0 <- NULL;
  # samples missing a covariate value sit out of the comparison (complete cases), as samples without a group do
  if(length(covars)){
    okc <- Reduce(`&`, lapply(covars, function(cn) !.mmp_missing(meta[[cn]])), rep(TRUE, nrow(meta)));
    mat <- mat[, okc, drop = FALSE]; meta <- meta[okc, , drop = FALSE]; x <- x[okc];
  }
  if(!is.null(block) && !block %in% c("NA", "")){
    known <- !.mmp_missing(meta[[block]]);           # samples without a block are left out, not pooled into one block
    mat <- mat[, known, drop = FALSE]; meta <- meta[known, , drop = FALSE]; x <- x[known];
    bl <- factor(as.character(meta[[block]])); bmode <- .mmp_block_mode(x, bl);
  }
  cv <- .mmp_cov_design(meta, covars, num.vars);     # per sample, before any averaging
  if(bmode == "mean"){
    ok0 <- !is.na(mat); bl0 <- bl; x0 <- x;          # sample counts are reported per sample, not per mean
    if(disc){
      # the samples of one block in one group are averaged; a block seen in both groups keeps one mean per group, and
      # when that leaves at most 200 means the within-block correlation is estimated on them (limma duplicateCorrelation)
      key <- paste(as.character(bl), x, sep = "\r");
      a <- .mmp_block_means(mat, meta, x, factor(key, levels = unique(key)), cv);
      mat <- a$mat; meta <- a$meta; x <- a$x; cv <- a$cv; bl <- factor(sub("\r.*$", "", colnames(mat)));
      colnames(mat) <- rownames(meta) <- make.unique(as.character(bl));
      kept <- rep(TRUE, length(bl0));
      if(anyDuplicated(as.character(bl))){
        if(ncol(mat) <= .mmp_block_max){
          bmode <- "meancor";
        }else{   # too many means for the correlation: blocks seen in both groups are left out
          dup <- as.character(bl)[duplicated(as.character(bl))];
          k <- !as.character(bl) %in% dup;
          mat <- mat[, k, drop = FALSE]; meta <- meta[k, , drop = FALSE]; x <- x[k]; cv <- cv[k, , drop = FALSE]; bl <- droplevels(bl[k]);
          kept <- !as.character(bl0) %in% dup;
        }
      }
      smp.n1 <- rowSums(ok0[, kept & x0 == 1, drop = FALSE]); smp.n0 <- rowSums(ok0[, kept & x0 == 0, drop = FALSE]);
    }else{
      a <- .mmp_block_means(mat, meta, x, bl, cv);
      mat <- a$mat; meta <- a$meta; x <- a$x; cv <- a$cv;
      smp.n1 <- rowSums(ok0);
    }
  }
  if(ncol(mat) < 2 * min.n) stop("Too few samples for the comparison.", call. = FALSE);
  if(disc && (sum(x == 1) < min.n || sum(x == 0) < min.n)){
    stop("Each group needs at least ", min.n, " samples (", comp, ": ", sum(x == 1), ", ", ref, ": ", sum(x == 0), ").", call. = FALSE);
  }
  design <- cbind(Intercept = 1, effect = x);
  if(ncol(cv)) design <- cbind(design, cv);
  if(bmode == "fixed"){
    design <- .mmp_full_rank(cbind(design, stats::model.matrix(~ bl)[, -1, drop = FALSE]));
    if(!"effect" %in% colnames(design)) stop(var, " cannot be separated from ", block, ".", call. = FALSE);
  }
  if(qr(design)$rank < ncol(design)) stop("The covariates cannot be separated from ", var, " in these samples.", call. = FALSE);
  ok <- !is.na(mat);
  n1 <- if(disc) rowSums(ok[, x == 1, drop = FALSE]) else rowSums(ok);
  n0 <- if(disc) rowSums(ok[, x == 0, drop = FALSE]) else NULL;
  tested <- if(disc) n1 >= min.n & n0 >= min.n else n1 >= 2 * min.n;
  if(sum(tested) < 2) stop("Fewer than two KOs have at least ", min.n, " values in each group.", call. = FALSE);
  y <- mat[tested, , drop = FALSE];
  if(bmode %in% c("cor", "meancor")){
    if(all(table(bl) == 1)) stop("The blocking factor ", block, " has no level with two samples of this comparison.", call. = FALSE);
    cr <- .mmp_block_cor(y, design, bl);
    if(!is.finite(cr)) stop("The within-", block, " correlation could not be estimated.", call. = FALSE);
    fit <- limma::lmFit(y, design, block = bl, correlation = cr);
  }else{
    fit <- suppressWarnings(limma::lmFit(y, design));
  }
  fit <- limma::eBayes(fit);
  res <- data.frame(Log2FC = fit$coefficients[, "effect"],
                    St.Error = fit$stdev.unscaled[, "effect"] * sqrt(fit$s2.post),
                    P_value = fit$p.value[, "effect"], row.names = rownames(y));
  res$FDR <- stats::p.adjust(res$P_value, "fdr");
  res$df <- rep_len(fit$df.total, nrow(res));
  res$n.comp <- if(is.null(smp.n1)) n1[tested] else smp.n1[rownames(y)];   # samples, also when blocks are averaged
  if(disc) res$n.ref <- if(is.null(smp.n0)) n0[tested] else smp.n0[rownames(y)] else names(res)[1] <- "Coefficient";
  res <- res[is.finite(res$P_value), , drop = FALSE];
  if(!nrow(res)) stop("No KO could be tested with this design.", call. = FALSE);
  attr(res, "n.untested") <- nrow(mat) - nrow(res);
  attr(res, "block.mode") <- bmode;
  attr(res, "fit") <- fit; attr(res, "y") <- y;
  res;
}

#' Compare a metaproteome between groups (called by CompareMic, which prepares current.proc$meta_para)
#' @return 3 when done, 0 otherwise
MMPCompareProteome <- function(mbSetObj = NA, plvl = 0.05){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  p <- current.proc$meta_para;
  disc <- p$analysis.type == "disc";
  covars <- setdiff(p$fixed.effects, p$analysis.var);
  mat <- mbSetObj$dataSet$mmp.protein;
  if(is.null(mat)){
    AddErrMsg("Normalize the metaproteome first (Data Processing).");
    return(0);
  }
  res <- tryCatch(.mmp_limma(mat, p$input.meta, p$analysis.var, p$comp, p$ref, disc, covars,
                             setdiff(covars, p$disc.effects), p$block),
                  error = function(e){ AddErrMsg(conditionMessage(e)); NULL; });
  if(is.null(res)) return(0);
  sig <- res$FDR < plvl;
  res <- res[order(!sig, res$P_value), , drop = FALSE];
  untested <- attr(res, "n.untested"); if(is.null(untested)) untested <- nrow(mat) - nrow(res);

  # detected / not detected per group for every KO: a KO seen in one group only has no test, not no difference
  if(disc){
    g <- as.character(p$input.meta[colnames(mat), p$analysis.var]);
    det <- data.frame(KO = rownames(mat), detected.comp = rowSums(!is.na(mat[, g == p$comp, drop = FALSE])), samples.comp = sum(g == p$comp),
                      detected.ref = rowSums(!is.na(mat[, g == p$ref, drop = FALSE])), samples.ref = sum(g == p$ref),
                      tested = rownames(mat) %in% rownames(res));
    names(det)[2:5] <- c(paste0("detected_", p$comp), paste0("samples_", p$comp), paste0("detected_", p$ref), paste0("samples_", p$ref));
    fast.write(det, file = "metaproteome_detection.csv", row.names = FALSE);
  }
  tab <- signif(res[, 1:4], 3);
  current.proc$mic$res_deAnal <<- tab;
  current.proc$mic$sigfeat <<- rownames(tab)[seq_len(sum(sig))];
  mbSetObj$analSet$maaslin$taxalvl <- "OTU";
  current.msg <<- if(untested > 0) paste0(untested, " KOs were not tested because a group had fewer than 3 detected values",
                                          if(disc) " (metaproteome_detection.csv lists the detection per group). " else ". ") else "";
  .set.mbSetObj(mbSetObj);
  return(3);
}

######################### expression relative to gene abundance #########################

# Per-sample log2 ratio of expression to gene abundance.
#   gene abundance:    each sample divided by its total over the KOs, log2
#   metatranscriptome: the same; a KO without reads whose gene is detected is not expressed there and takes half of the
#                      KO's smallest detected relative abundance
#   metaproteome:      log2 intensity; not detected stays missing
#   normalized expression (log2 already): used as uploaded
# The two tables have no common scale, so each sample's expression is then shifted by one number, which puts the median
# ratio of its KOs (detected in both tables) at 0: a ratio reads as "relative to the typical gene of the sample". Scaling
# each table by its own total or median instead leaves an offset that differs between groups and moves every KO with it.
# A gene not detected in the metagenome of a sample gives no ratio in that sample: no pseudo-count is added to the
# denominator, which would turn missing coverage into high expression.
# Features detected in fewer than this share of samples, in either table, are left out (prevalence filter)
.mmp_min_prev <- 0.1;
# g.tot, e.tot: totals to take shares of (default: the column sums of the tables); offset: per-sample centring to use
# instead of the median over features (the species analysis takes both from the community tables).
# strict: a ratio only where the transcript was detected too (species rows; MTXmodel's strict rule), not from the filled value
.mmp_expr_ratio <- function(expr, gene, omics, normalized, g.tot = NULL, e.tot = NULL, offset = NULL, strict = FALSE){
  smp <- intersect(colnames(expr), colnames(gene));
  kos <- intersect(rownames(expr), rownames(gene));
  g.sum <- if(is.null(g.tot)) colSums(gene[, smp, drop = FALSE]) else g.tot[smp];
  if(any(g.sum <= 0)) stop("Samples without any metagenome reads: ", paste(smp[g.sum <= 0], collapse = ", "), call. = FALSE);
  g <- sweep(gene[kos, smp, drop = FALSE], 2, g.sum, "/");
  g[g <= 0] <- NA;
  G <- log2(g);
  e0 <- expr[, smp, drop = FALSE];
  if(normalized){
    detected <- !is.na(e0);
    E <- e0;
  }else if(omics == "metaproteome"){
    E <- .mmp_protein_log2(e0, FALSE);
    detected <- !is.na(E);
  }else{
    e.sum <- if(is.null(e.tot)) colSums(e0) else e.tot[smp];
    if(any(e.sum <= 0)) stop("Samples without any metatranscriptome reads: ", paste(smp[e.sum <= 0], collapse = ", "), call. = FALSE);
    e <- sweep(e0, 2, e.sum, "/");
    detected <- e > 0;
    e[!detected] <- NA;
    low <- suppressWarnings(apply(e, 1, min, na.rm = TRUE)) / 2;    # Inf for a KO without any read
    inx <- which(is.na(e), arr.ind = TRUE);
    if(nrow(inx)) e[inx] <- low[inx[, 1]];
    e[!is.finite(e)] <- NA;
    E <- log2(e);
  }
  # prevalence filter: detected in at least 10% of samples in both tables (shares above are of the whole table)
  keep <- rowMeans(detected[kos, , drop = FALSE]) >= .mmp_min_prev & rowMeans(!is.na(G)) >= .mmp_min_prev;
  n.rare <- sum(!keep); kos <- kos[keep]; G <- G[kos, , drop = FALSE];
  if(length(kos) < 10) stop("Fewer than 10 features are detected in at least ", 100 * .mmp_min_prev, "% of samples in both tables.", call. = FALSE);
  E <- E[kos, , drop = FALSE]; detected <- detected[kos, , drop = FALSE];
  no.gene <- is.na(G);
  E[no.gene] <- NA;
  G[is.na(E)] <- NA;
  both <- E - G;
  both[!detected] <- NA;       # the median is taken over KOs measured in both tables, not over filled-in values
  n.both <- colSums(!is.na(both));
  if(is.null(offset) && any(n.both < 10)) stop("Fewer than 10 KOs are detected in both tables in: ", paste(utils::head(smp[n.both < 10], 5), collapse = ", "),
                            ". Remove these samples.", call. = FALSE);
  E.raw <- E;                  # log2 shares before the median normalization, for the covariate model
  off <- if(is.null(offset)) apply(both, 2, stats::median, na.rm = TRUE) else offset[smp];
  E <- sweep(E, 2, off, "-");
  ratio <- E - G;
  if(strict) ratio[!detected] <- NA;
  list(offset = off, totals = list(gene = g.sum, expr = if(exists("e.sum", inherits = FALSE)) e.sum else NULL), expr = E, gene = G, ratio = ratio, expr.raw = E.raw, expr.without.gene = rowSums(detected & no.gene), detected = detected, n.rare = n.rare);
}

.mmp_expr_need <- function(mbSetObj){
  if(!.mmp_is_expression(mbSetObj) || is.null(mbSetObj$dataSet$data.orig)) stop("Upload a metatranscriptome or metaproteome KO table first.", call. = FALSE);
  if(is.null(mbSetObj$dataSet$mmp.gene)) stop("Upload the metagenome KO table of the same samples first.", call. = FALSE);
  if(is.null(mbSetObj$dataSet$sample_data)) stop("Upload the metadata first.", call. = FALSE);
  te <- .mmp_idtype(mbSetObj, "expr"); tg <- .mmp_idtype(mbSetObj, "gene");
  if(te != tg) stop("The expression table has ", .mmp_id_label(te), " ids and the metagenome table ", .mmp_id_label(tg),
                    " ids. Both tables must use the same kind of id.", call. = FALSE);
  invisible(TRUE);
}

# kind of feature id of a table ("ko" for a table read before ids other than KO were accepted)
.mmp_idtype <- function(mbSetObj, which = "expr"){
  x <- mbSetObj$dataSet[[paste0("mmp.idtype.", which)]];
  if(is.null(x)) "ko" else x;
}

#' Kind of feature id of the expression table: ko, ec, cazy or other
MMPExprIdType <- function(mbSetObj = NA){
  .mmp_idtype(.get.mbSetObj(mbSetObj), "expr");
}

# metadata as text, one row per sample that is in the two tables and the metadata
.mmp_expr_meta <- function(mbSetObj){
  md <- mbSetObj$dataSet$sample_data;
  rn <- rownames(md);
  md <- as.data.frame(lapply(as.list(data.frame(md, check.names = FALSE)), as.character), stringsAsFactors = FALSE, check.names = FALSE);
  rownames(md) <- rn;
  md <- md[, setdiff(colnames(md), "sample_id"), drop = FALSE];
  smp <- Reduce(intersect, list(colnames(mbSetObj$dataSet$data.orig), colnames(mbSetObj$dataSet$mmp.gene), rn));
  md[smp, , drop = FALSE];
}

#' Check that the expression, metagenome, metadata and (if uploaded) metabolomics tables belong together
#' @return named vector of counts and shares, one entry per row of the integrity page
MMPExprIntegrity <- function(mbSetObj = NA){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  .mmp_expr_need(mbSetObj);
  e <- mbSetObj$dataSet$data.orig; g <- mbSetObj$dataSet$mmp.gene; md <- .mmp_expr_meta(mbSetObj);
  if(nrow(md) < 6) stop("Only ", nrow(md), " samples have the same name in the two tables and the metadata; at least 6 are needed (3 per group).", call. = FALSE);
  kos <- intersect(rownames(e), rownames(g));
  if(length(kos) < 10) stop("The two tables share only ", length(kos), " KOs; at least 10 are needed.", call. = FALSE);
  normalized <- .is.normalized.input(mbSetObj);
  e2 <- e[kos, rownames(md), drop = FALSE]; g2 <- g[kos, rownames(md), drop = FALSE];
  e.mis <- if(normalized) is.na(e2) else is.na(e2) | e2 <= 0;
  pct <- function(x) paste0(round(100 * mean(x), 1), "%");
  share <- function(x){
    if(is.null(x) || !length(x)) return("not in the table");
    q <- round(100 * stats::quantile(x, c(0, .5, 1)), 1);
    paste0(q[2], "% (", q[1], "-", q[3], "%)");
  }
  out <- c(expr_samples = ncol(e), gene_samples = ncol(g), meta_samples = nrow(mbSetObj$dataSet$sample_data), matched = nrow(md),
           expr_kos = nrow(e), gene_kos = nrow(g), shared_kos = length(kos),
           expr_dropped = mbSetObj$dataSet$n.dropped.expr, gene_dropped = mbSetObj$dataSet$n.dropped.gene,
           expr_unannotated = share(mbSetObj$dataSet$unann.expr), gene_unannotated = share(mbSetObj$dataSet$unann.gene),
           expr_undetected = pct(e.mis), gene_undetected = pct(g2 <= 0), expr_without_gene = pct(!e.mis & g2 <= 0));
  met <- mbSetObj$dataSet$metabolomics$data.orig;
  if(!is.null(met)){
    out <- c(out, met_samples = ncol(met), met_features = nrow(met), met_matched = length(intersect(colnames(met), rownames(md))),
             met_undetected = pct(is.na(met) | met <= 0));
  }
  ref <- .mmp_reference(mbSetObj, md);
  sw <- .mmp_sample_pairs(mbSetObj, md);
  out <- c(out, id_type = .mmp_idtype(mbSetObj), id_label = .mmp_id_label(.mmp_idtype(mbSetObj)), swap_own_best = paste0(round(100 * sw$own.best), "%"), swap_informative = as.character(sw$informative),
           swap_pairs = nrow(sw$pairs), ref_reliable = as.character(ref$reliable), ref_steady = ref$steady);
  c(out, ref_hk_found = paste0(ref$n.hk, " of ", length(.mmp_ref_housekeeping)), ref_ribo_found = paste0(ref$n.ribo, " of ", length(.mmp_ref_ribosomal)),
    ref_samples = sum(is.finite(ref$table$Housekeeping_offset)),
    ref_hk_offset = if(any(is.finite(ref$table$Housekeeping_offset))) {
      q <- round(stats::quantile(ref$table$Housekeeping_offset, c(0, .5, 1), na.rm = TRUE), 2); paste0(q[2], " (", q[1], " to ", q[3], ")") } else "not enough housekeeping genes",
    ref_growth = if(any(is.finite(ref$table$Growth_index))) {
      q <- round(stats::quantile(ref$table$Growth_index, c(0, .5, 1), na.rm = TRUE), 2); paste0(q[2], " (", q[1], " to ", q[3], ")") } else "not enough reference genes");
}

######################### second reference: housekeeping genes #########################

# Per-copy ratios are centred on the median KO of each sample, which assumes the typical KO is not expressed more per
# copy in one group than in another. Genes every bacterium carries once and expresses steadily give a second reference:
# if their per-copy ratio sits at different heights in different groups, the centring and the housekeeping genes
# disagree, and a per-copy difference of that size across all KOs may be a shift of the whole community, not of the
# KOs. Ribosomal proteins track growth rate rather than copy number; ribosomal minus housekeeping is a growth index.
# Non-ribosomal single-copy genes (as used by MUSiCC and AMPHORA), named as such in the KO dictionary:
.mmp_ref_housekeeping <- c(pheS = "K01889", argS = "K01887", rpoB = "K03043", rpoC = "K03046", serS = "K01875", secY = "K03076",
                           rpoA = "K03040", cysS = "K01883", leuS = "K01869", valS = "K01873", ffh = "K03106", ftsY = "K03110",
                           recA = "K03553", hisS = "K01892", ileS = "K01870", tyrS = "K01866", alaS = "K01872");
# Bacterial ribosomal proteins (L1-L36, L7/L12, S1-S21):
.mmp_ref_ribosomal <- c("K02863", "K02864", "K02867", "K02871", "K02874", "K02876", "K02878", "K02879", "K02881", "K02884",
                        "K02886", "K02887", "K02888", "K02890", "K02892", "K02895", "K02897", "K02899", "K02902", "K02904",
                        "K02906", "K02907", "K02909", "K02911", "K02913", "K02914", "K02916", "K02919", "K02926", "K02931",
                        "K02933", "K02935", "K02939", "K02945", "K02946", "K02948", "K02950", "K02952", "K02954", "K02956",
                        "K02959", "K02961", "K02963", "K02965", "K02967", "K02968", "K02970", "K02982", "K02986", "K02988",
                        "K02990", "K02992", "K02994", "K02996");
.mmp_ref_min <- c(hk = 5L, ribo = 10L);

# per sample: median per-copy ratio of the housekeeping and of the ribosomal genes, after the usual centring
.mmp_reference <- function(mbSetObj, md = .mmp_expr_meta(mbSetObj)){
  smp <- rownames(md);
  r <- .mmp_expr_ratio(mbSetObj$dataSet$data.orig[, smp, drop = FALSE], mbSetObj$dataSet$mmp.gene[, smp, drop = FALSE],
                       mbSetObj$micOmics, .is.normalized.input(mbSetObj))$ratio;
  med <- function(ids, min.n){
    ids <- intersect(ids, rownames(r));
    m <- r[ids, , drop = FALSE];
    n <- colSums(is.finite(m));
    v <- apply(m, 2, function(x) if(sum(is.finite(x))) stats::median(x, na.rm = TRUE) else NA_real_);
    v[n < min.n] <- NA_real_;
    list(v = v, n = n, found = length(ids));
  }
  hk <- med(.mmp_ref_housekeeping, .mmp_ref_min[["hk"]]); rb <- med(.mmp_ref_ribosomal, .mmp_ref_min[["ribo"]]);
  # a reference needs genes seen in most samples: in a metaproteome the housekeeping proteins are often below detection
  ids <- intersect(.mmp_ref_housekeeping, rownames(r));
  steady <- sum(rowMeans(is.finite(r[ids, , drop = FALSE])) >= 0.5);
  tab <- data.frame(Sample = smp, Housekeeping_genes = hk$n, Housekeeping_offset = round(hk$v, 3),
                    Ribosomal_genes = rb$n, Ribosomal_offset = round(rb$v, 3), Growth_index = round(rb$v - hk$v, 3),
                    check.names = FALSE, stringsAsFactors = FALSE);
  list(table = tab, n.hk = hk$found, n.ribo = rb$found, steady = steady, reliable = steady >= .mmp_ref_steady);
}
.mmp_ref_steady <- 8L;   # housekeeping genes with a ratio in at least half of the samples

# largest difference between the groups of one column in the housekeeping level, NA when it cannot be measured
.mmp_ref_diff <- function(tab, g){
  ok <- is.finite(tab$Housekeeping_offset) & !is.na(g);
  tb <- table(g[ok]); lv <- names(tb)[tb >= 3];
  if(length(lv) < 2) return(NA_real_);
  m <- tapply(tab$Housekeeping_offset[ok & g %in% lv], g[ok & g %in% lv], stats::median);
  max(m, na.rm = TRUE) - min(m, na.rm = TRUE);
}

#' The housekeeping reference of every sample (mmp_reference_check.csv)
MMPExprReference <- function(mbSetObj = NA){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  .mmp_expr_need(mbSetObj);
  tab <- .mmp_reference(mbSetObj)$table;
  fast.write(tab, file = "mmp_reference_check.csv", row.names = FALSE);
  tab;
}

#' For each grouping column: do the housekeeping genes sit at the same per-copy height in every group?
#' @return one row per column: groups, median offset per group, largest difference, Kruskal-Wallis P, verdict
#' @references Universal single-copy genes as a reference: Manor O, Borenstein E (2015) Genome Biol 16:53 (MUSiCC);
#'   Kruskal WH, Wallis WA (1952) J Am Stat Assoc 47:583-621.
MMPExprReferenceByFactor <- function(mbSetObj = NA){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  .mmp_expr_need(mbSetObj);
  md <- .mmp_expr_meta(mbSetObj);
  ref <- .mmp_reference(mbSetObj, md); tab <- ref$table;
  fac <- if(.mmp_idtype(mbSetObj) == "ko") tryCatch(MMPExprFactors(mbSetObj), error = function(e) character()) else character();
  rows <- lapply(fac, function(f){
    g <- md[[f]]; ok <- is.finite(tab$Housekeeping_offset) & !is.na(g);
    tb <- table(g[ok]); lv <- names(tb)[tb >= 3];
    ok <- ok & g %in% lv;
    if(length(lv) < 2) return(NULL);
    m <- tapply(tab$Housekeeping_offset[ok], g[ok], stats::median);
    m <- m[lv];
    p <- tryCatch(stats::kruskal.test(tab$Housekeeping_offset[ok], factor(g[ok]))$p.value, error = function(e) NA_real_);
    d <- max(m) - min(m);
    verdict <- if(!ref$reliable) "too few genes" else if(is.finite(p) && p < 0.05 && d >= 0.25) "disagree" else "agree";
    data.frame(Factor = f, Groups = paste(paste0(lv, " ", sprintf("%+.2f", m)), collapse = "; "),
               Difference = sprintf("%.2f", d), P_value = if(is.finite(p)) signif(p, 2) else NA, Verdict = verdict,
               stringsAsFactors = FALSE);
  });
  rows <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))]);
  if(is.null(rows)) rows <- data.frame(Factor = character(), Groups = character(), Difference = character(),
                                       P_value = numeric(), Verdict = character(), stringsAsFactors = FALSE);
  rows;
}

######################### swapped labels and sequencing depth #########################

# Do a sample's expression and metagenome belong together? Each KO is centred across samples, so what is compared is how a
# sample differs from the others, then expression is correlated with every metagenome. A pair is flagged when each sample's
# expression matches the other's metagenome better than its own: swapped labels, or two nearly identical samples. The check
# is withheld when fewer than half the samples match their own metagenome best: the tables then carry too little
# sample-specific signal (often a sparse metaproteome) and would flag pairs at random.
.mmp_sample_pairs <- function(mbSetObj, md = .mmp_expr_meta(mbSetObj)){
  smp <- rownames(md);
  e <- mbSetObj$dataSet$data.orig[, smp, drop = FALSE]; g <- mbSetObj$dataSet$mmp.gene[, smp, drop = FALSE];
  k <- intersect(rownames(e), rownames(g)); e <- e[k, , drop = FALSE]; g <- g[k, , drop = FALSE];
  normalized <- .is.normalized.input(mbSetObj);
  lg <- function(m, logged){
    if(logged){ m[is.na(m)] <- min(m, na.rm = TRUE); }
    else{ m[is.na(m) | m < 0] <- 0; m <- sweep(m, 2, pmax(colSums(m), 1e-12), "/"); m <- log2(m + min(m[m > 0]) / 2); }
    m - rowMeans(m);
  }
  keep <- rowMeans(!is.na(e) & (normalized | e > 0)) >= 0.5 & rowMeans(g > 0) >= 0.5;
  empty <- list(own.best = NA_real_, informative = FALSE, pairs = data.frame(Kind = character(), Samples = character(),
                Detail = character(), stringsAsFactors = FALSE));
  if(sum(keep) < 20) return(empty);
  C <- suppressWarnings(stats::cor(lg(e[keep, , drop = FALSE], normalized), lg(g[keep, , drop = FALSE], FALSE)));
  if(anyNA(C)) return(empty);
  n <- nrow(C); o <- diag(C);
  own.best <- mean(apply(C, 1, which.max) == seq_len(n));
  M <- (C > matrix(o, n, n)) & (t(C) > matrix(o, n, n, byrow = TRUE)); M[lower.tri(M, diag = TRUE)] <- FALSE;
  w <- which(M, arr.ind = TRUE);
  # a pair whose two samples are in no other flagged pair may be a swap; a sample in several pairs is one that matches
  # other metagenomes better than its own (a poor or mixed-up sample, or one of a set of near-identical samples)
  hits <- table(factor(smp[c(w[, 1], w[, 2])], levels = smp));
  clean <- hits[smp[w[, 1]]] == 1 & hits[smp[w[, 2]]] == 1;
  f3 <- function(x) sprintf("%.2f", x);
  out <- data.frame(Kind = character(), Samples = character(), Detail = character(), stringsAsFactors = FALSE);
  if(any(clean)) out <- rbind(out, data.frame(Kind = "possible swap", Samples = paste(smp[w[clean, 1]], "and", smp[w[clean, 2]]),
      Detail = paste0("own pairs r = ", f3(o[w[clean, 1]]), " and ", f3(o[w[clean, 2]]), "; crossed r = ", f3(C[w[clean, , drop = FALSE]]),
                      " and ", f3(t(C)[w[clean, , drop = FALSE]])), stringsAsFactors = FALSE));
  many <- names(hits)[hits > 1];
  for(x in many){
    i <- match(x, smp); others <- setdiff(smp[C[i, ] > o[i]], x);
    out <- rbind(out, data.frame(Kind = "poor match", Samples = x, Detail = paste0("its expression matches ", length(others),
        " other metagenomes better than its own (r = ", f3(o[i]), "), e.g. ", paste(utils::head(others, 3), collapse = ", ")), stringsAsFactors = FALSE));
  }
  list(own.best = own.best, informative = own.best >= 0.5, pairs = if(own.best >= 0.5) out else empty$pairs);
}

#' Sample pairs whose labels may be swapped
MMPExprSwapPairs <- function(mbSetObj = NA){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  .mmp_expr_need(mbSetObj);
  .mmp_sample_pairs(mbSetObj)$pairs;
}

#' For each grouping column: does the depth of each layer (total of the uploaded values) differ between groups?
#' Ratios use shares, so depth does not enter them directly, but a shallower group detects fewer genes and transcripts.
MMPExprDepthByFactor <- function(mbSetObj = NA){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  .mmp_expr_need(mbSetObj);
  md <- .mmp_expr_meta(mbSetObj); smp <- rownames(md);
  empty <- data.frame(Factor = character(), Layer = character(), Groups = character(), Ratio = character(), P_value = numeric(),
                      Verdict = character(), stringsAsFactors = FALSE);
  layers <- list(Metagenome = colSums(mbSetObj$dataSet$mmp.gene[, smp, drop = FALSE]));
  if(!.is.normalized.input(mbSetObj)) layers[[.mmp_mic_label(mbSetObj)]] <- colSums(mbSetObj$dataSet$data.orig[, smp, drop = FALSE], na.rm = TRUE);
  fac <- tryCatch(MMPExprFactors(mbSetObj), error = function(e) character());
  fmt <- function(x) formatC(x, format = "g", digits = 3);
  rows <- list();
  for(f in fac) for(L in names(layers)){
    g <- md[[f]]; tb <- table(g); lv <- names(tb)[tb >= 3]; ok <- g %in% lv & layers[[L]] > 0;
    if(length(lv) < 2) next;
    m <- tapply(layers[[L]][ok], g[ok], stats::median)[lv];
    p <- tryCatch(stats::kruskal.test(log10(layers[[L]][ok]), factor(g[ok]))$p.value, error = function(e) NA_real_);
    r <- max(m) / min(m);
    rows[[length(rows) + 1]] <- data.frame(Factor = f, Layer = L, Groups = paste(paste(lv, fmt(m)), collapse = "; "),
                                           Ratio = sprintf("%.1f", r), P_value = if(is.finite(p)) signif(p, 2) else NA,
                                           Verdict = if(is.finite(p) && p < 0.05 && r >= 1.5) "differs" else "similar", stringsAsFactors = FALSE);
  }
  if(!length(rows)) return(empty);
  do.call(rbind, rows);
}

#' Discrete metadata columns with two or more groups of at least three matched samples
MMPExprFactors <- function(mbSetObj = NA){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  .mmp_expr_need(mbSetObj);
  md <- .mmp_expr_meta(mbSetObj);
  disc <- mbSetObj$dataSet$meta_info$disc.inx;
  nms <- if(is.null(names(disc))) colnames(md) else intersect(colnames(md), names(disc)[disc]);
  # text columns with empty cells (the sample data keeps complete columns only): samples without a value sit out
  extra <- setdiff(colnames(.mmp_expr_meta_all(mbSetObj)), colnames(md));
  extra <- extra[vapply(extra, function(n) is.null(.mmp_gradient(.mmp_expr_meta_all(mbSetObj)[[n]])), logical(1))];
  nms <- c(nms, extra);
  md <- .mmp_meta_with(mbSetObj, md, nms);
  ok <- vapply(nms, function(n) sum(table(md[[n]]) >= 3) >= 2, logical(1));
  if(!any(ok)) stop("No metadata column has two groups of at least three matched samples.", call. = FALSE);
  nms[ok];
}

# The metadata with these columns added from the full upload when the sample data dropped them (empty cells as NA)
.mmp_meta_with <- function(mbSetObj, md, vars){
  vars <- setdiff(vars[nzchar(vars) & vars != "NA"], colnames(md));
  if(!length(vars)) return(md);
  raw <- .mmp_expr_meta_all(mbSetObj);
  for(v in intersect(vars, colnames(raw))){ z <- as.character(raw[rownames(md), v]); z[.mmp_missing(z)] <- NA; md[[v]] <- z; }
  md;
}

MMPExprGroups <- function(mbSetObj = NA, var){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  tb <- table(.mmp_meta_with(mbSetObj, .mmp_expr_meta(mbSetObj), var)[[var]]);
  names(tb)[tb >= 3];
}

#' Metadata columns that can be covariates or a blocking factor
MMPExprColumns <- function(mbSetObj = NA) colnames(.mmp_expr_meta(.get.mbSetObj(mbSetObj)));

.mmp_ko_names <- function(kos, mbSetObj = NULL){
  given <- if(is.list(mbSetObj)) c(mbSetObj$dataSet$mmp.names.expr, mbSetObj$dataSet$mmp.names.gene) else NULL;
  nm <- rep(NA_character_, length(kos));
  if(is.null(mbSetObj) || .mmp_idtype(mbSetObj) == "ko"){
    dic <- tryCatch(.read.microbiomeanalyst.lib.rds("ko_dic.rds", "ko"), error = function(e) NULL);
    if(!is.null(dic) && all(c("KO", "Name") %in% colnames(dic))) nm <- as.character(dic$Name)[match(kos, dic$KO)];
  }
  if(length(given)){ g <- given[kos]; nm[is.na(nm) & !is.na(g)] <- g[is.na(nm) & !is.na(g)]; }
  ifelse(is.na(nm), "", nm);
}

# Expression with gene abundance as a covariate (Zhang et al. 2021, Bioinformatics 37:i34; the model of MTXmodel):
# for each feature, log2 expression share ~ the design of the per-copy test + log2 gene share, by least squares, with
# Benjamini-Hochberg FDR. Samples where the gene is not detected are left out. A blocking factor enters as a fixed effect.
.mmp_cov_model <- function(r, fit, meta, block){
  des <- attr(fit, "fit")$design; y0 <- attr(fit, "y"); smp <- colnames(y0); kos <- rownames(fit);
  if(attr(fit, "block.mode") %in% c("mean", "meancor")) stop("The covariate model is not available when blocks are averaged (more than 200 samples with a blocking factor constant within blocks).", call. = FALSE);
  if(!is.null(block) && !block %in% c("NA", "")){
    bl <- factor(as.character(meta[smp, block]));
    des <- .mmp_full_rank(cbind(des, stats::model.matrix(~ bl)[, -1, drop = FALSE]));
  }
  E <- r$expr.raw[kos, smp, drop = FALSE]; G <- r$gene[kos, smp, drop = FALSE];
  out <- matrix(NA_real_, length(kos), 4, dimnames = list(kos, c("Log2FC", "St.Error", "P_value", "df")));
  ie <- which(colnames(des) == "effect");
  for(i in seq_along(kos)){
    ok <- is.finite(E[i, ]) & is.finite(G[i, ]);
    X <- cbind(des[ok, , drop = FALSE], gene = G[i, ok]); yy <- E[i, ok];
    dfr <- sum(ok) - ncol(X);
    if(dfr < 2 || length(unique(X[, ie])) < 2) next;
    q <- qr(X); if(q$rank < ncol(X)) next;
    b <- qr.coef(q, yy); res <- yy - X %*% b; s2 <- sum(res^2) / dfr;
    se <- sqrt(diag(chol2inv(qr.R(q))) * s2)[ie];
    out[i, ] <- c(b[ie], se, 2 * stats::pt(-abs(b[ie] / se), dfr), dfr);
  }
  out <- as.data.frame(out); out$FDR <- stats::p.adjust(out$P_value, "fdr");
  out;
}

# How far the per-copy changes mirror the gene changes. A log ratio assumes expression rises 1:1 with gene copies; where it
# rises less (fitted slope below 1), a fall in carriers reads as a rise in use per copy (Zhang et al. 2021). Reported, not
# corrected: cor = Spearman correlation over tested features between the gene log2FC and the per-copy log2FC; slope = median
# over features of the least-squares slope of log expression on log gene abundance across samples (centred per feature).
.mmp_coupling <- function(gene.fc, ratio.fc, E, G){
  ok <- is.finite(gene.fc) & is.finite(ratio.fc);
  cr <- if(sum(ok) >= 10) suppressWarnings(stats::cor(gene.fc[ok], ratio.fc[ok], method = "spearman")) else NA_real_;
  both <- !is.na(E) & !is.na(G); E[!both] <- NA; G[!both] <- NA;
  n <- rowSums(both); Ec <- E - rowMeans(E, na.rm = TRUE); Gc <- G - rowMeans(G, na.rm = TRUE);
  sl <- rowSums(Ec * Gc, na.rm = TRUE) / rowSums(Gc^2, na.rm = TRUE);
  sl <- sl[n >= 10 & is.finite(sl)];
  c(cor = round(cr, 2), slope = if(length(sl)) round(stats::median(sl), 2) else NA_real_);
}

#' Test expression relative to gene abundance between two groups
#' @param min.n smallest number of samples with a ratio in each group
#' @return named vector: tested, up, down, untested
#' @references Per-copy (RNA/DNA) ratio: Klingenberg H, Meinicke P (2017) PeerJ 5:e3859; Zhang Y, Thompson KN,
#'   Huttenhower C, Franzosa EA (2021) Bioinformatics 37:i34-i41.
#'   limma: Ritchie ME et al. (2015) Nucleic Acids Res 43:e47; within-block correlation: Smyth GK, Michaud J, Scott HS
#'   (2005) Bioinformatics 21:2067-2075; FDR: Benjamini Y, Hochberg Y (1995) J R Stat Soc B 57:289-300.
#'   treat: McCarthy DJ, Smyth GK (2009) Bioinformatics 25:765-771. camera: Wu D, Smyth GK (2012) Nucleic Acids Res
#'   40:e133. KEGG: Kanehisa M et al. (2023) Nucleic Acids Res 51:D587-D592. Half-minimum replacement: Wei R et al.
#'   (2018) Sci Rep 8:663.
#' @param model "ratio" (per-copy ratio, default) or "covariate" (gene abundance as a covariate, Zhang et al. 2021)
MMPExprCompare <- function(mbSetObj = NA, var, comp, ref, covars = character(), block = "NA", min.n = 3L, plvl = 0.05, model = "ratio"){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  .mmp_expr_need(mbSetObj);
  if(identical(comp, ref)) stop("Choose two different groups.", call. = FALSE);
  covars <- setdiff(covars[nzchar(covars)], "NA");
  if(var %in% c(covars, block) || block %in% covars) stop("The comparison, the covariates and the blocking factor must be different columns.", call. = FALSE);
  if(!is.finite(plvl) || plvl <= 0 || plvl > 1) stop("The FDR cutoff must be between 0 and 1.", call. = FALSE);
  min.n <- max(3L, as.integer(min.n));
  md <- .mmp_meta_with(mbSetObj, .mmp_expr_meta(mbSetObj), var);
  smp <- rownames(md);
  normalized <- .is.normalized.input(mbSetObj);
  r <- .mmp_expr_ratio(mbSetObj$dataSet$data.orig[, smp, drop = FALSE], mbSetObj$dataSet$mmp.gene[, smp, drop = FALSE],
                       mbSetObj$micOmics, normalized);
  num <- names(mbSetObj$dataSet$meta_info$cont.inx)[mbSetObj$dataSet$meta_info$cont.inx];
  num <- if(is.null(num)) character() else num;
  # a KO whose ratio does not vary carries no information
  vary <- apply(r$ratio, 1, function(x) isTRUE(stats::var(x, na.rm = TRUE) > 0));
  if(sum(vary) < 2) stop("Fewer than two KOs have a ratio that varies between samples.", call. = FALSE);
  fit <- .mmp_limma(r$ratio[vary, , drop = FALSE], md, var, comp, ref, TRUE, covars, num, block, min.n);
  kos <- rownames(fit);
  g <- md[[var]];
  # the two parts of the change, tested with the same design: gene abundance (carriers) and total expression
  part <- function(m){
    f <- tryCatch(.mmp_limma(m[kos, , drop = FALSE], md, var, comp, ref, TRUE, covars, num, block, min.n), error = function(e) NULL);
    out <- data.frame(Log2FC = rep(NA_real_, length(kos)), FDR = NA_real_, t = NA_real_, row.names = kos);
    if(!is.null(f)) out[rownames(f), ] <- data.frame(f$Log2FC, f$FDR, f$Log2FC / f$St.Error);
    attr(out, "y") <- if(is.null(f)) NULL else attr(f, "y"); attr(out, "design") <- if(is.null(f)) NULL else attr(f, "fit")$design;
    out;
  }
  gfit <- part(r$gene); efit <- part(r$expr);
  model <- if(identical(model, "covariate")) "covariate" else "ratio";
  if(model == "covariate"){   # the expression change at equal gene abundance replaces the per-copy test
    cm <- .mmp_cov_model(r, fit, md, block); af <- attributes(fit)[c("fit", "y", "block.mode", "n.untested")];
    fit$Log2FC <- cm$Log2FC; fit$St.Error <- cm$St.Error; fit$P_value <- cm$P_value; fit$FDR <- cm$FDR; fit$df <- cm$df;
    for(a in names(af)) attr(fit, a) <- af[[a]];
  }
  cls <- .mmp_expr_class(gfit$Log2FC, gfit$FDR, fit$Log2FC, fit$FDR, efit$Log2FC, efit$FDR, plvl);
  # robust to a global shift: limma::treat (McCarthy and Smyth 2009), testing the per-copy change against a minimum of
  # delta, the size of a shift the median-KO centring cannot rule out: a fold change of 1.2 (the treat default suggested
  # by its authors), or the housekeeping difference of this grouping when larger
  rv <- tryCatch(MMPExprReferenceByFactor(mbSetObj), error = function(e) NULL);
  rd <- if(!is.null(rv) && any(rv$Factor == var & rv$Verdict == "disagree")) as.numeric(rv$Difference[rv$Factor == var][1]) else NA_real_;
  delta <- round(max(log2(1.2), if(is.finite(rd)) rd else 0), 2);
  robust <- if(model == "ratio") .mmp_treat(fit, delta, plvl) else rep("", nrow(fit));   # treat needs the limma fit
  prev <- .mmp_expr_prevalence(r, g, comp, ref, plvl);
  mean.in <- function(m, grp) rowMeans(m[kos, which(g == grp), drop = FALSE], na.rm = TRUE);
  res <- data.frame(KO = kos, Name = .mmp_ko_names(kos, mbSetObj),
                    ratio.comp = mean.in(r$ratio, comp), ratio.ref = mean.in(r$ratio, ref),
                    expr.diff = mean.in(r$expr, comp) - mean.in(r$expr, ref),
                    gene.diff = mean.in(r$gene, comp) - mean.in(r$gene, ref),
                    Log2FC = fit$Log2FC, St.Error = fit$St.Error, P_value = fit$P_value, FDR = fit$FDR,
                    n.comp = fit$n.comp, n.ref = fit$n.ref, expr.without.gene = r$expr.without.gene[kos],
                    gene.Log2FC = gfit$Log2FC, gene.FDR = gfit$FDR, expr.Log2FC = efit$Log2FC, expr.FDR = efit$FDR,
                    Class = cls, Prevalence = prev$label[match(kos, prev$KO)], Robust = robust,
                    stringsAsFactors = FALSE);
  # a KO switched on or off is often too sparse in one group for a ratio test: it is listed all the same
  extra <- prev[prev$label != "" & !prev$KO %in% kos, , drop = FALSE];
  if(nrow(extra)){
    add <- res[rep(NA_integer_, nrow(extra)), , drop = FALSE];
    add$KO <- extra$KO; add$Name <- .mmp_ko_names(extra$KO, mbSetObj); add$Class <- "Not tested"; add$Prevalence <- extra$label;
    add$expr.without.gene <- r$expr.without.gene[extra$KO];
    res <- rbind(res, add);
  }
  res <- res[order(res$P_value, na.last = TRUE), , drop = FALSE];
  rownames(res) <- NULL;
  out <- res;
  names(out) <- c("KO", "Name", paste0("Mean log2 ratio (", comp, ")"), paste0("Mean log2 ratio (", ref, ")"),
                  "Expression difference (log2)", "Gene abundance difference (log2)", if(model == "covariate") "Expression log2FC at equal gene abundance (covariate model)" else "Ratio log2FC", "Standard error", "P value", "FDR",
                  paste0("Samples with a ratio (", comp, ")"), paste0("Samples with a ratio (", ref, ")"),
                  "Samples with expression but no gene detected", "Gene abundance log2FC (limma)", "Gene abundance FDR",
                  "Expression log2FC (limma)", "Expression FDR", "Class", "Expressed in", paste0("Per-copy change beyond ", delta, " log2 (limma treat; robust to a global shift of that size)"));
  utils::write.csv(out, "expression_vs_gene.csv", row.names = FALSE);
  utils::write.csv(data.frame(KO = rownames(r$ratio), signif(r$ratio, 6), check.names = FALSE), "expression_gene_log2ratio.csv", row.names = FALSE);
  tstat <- data.frame(ratio = fit$Log2FC / fit$St.Error, gene = gfit$t, expr = efit$t, ratio.fc = fit$Log2FC, gene.fc = gfit$Log2FC,
                      expr.fc = efit$Log2FC, row.names = kos);
  sets <- if(model == "covariate") NULL else tryCatch(.mmp_expr_sets(tstat, .mmp_idtype(mbSetObj), plvl,
                                  resid = list(ratio = list(y = attr(fit, "y"), design = attr(fit, "fit")$design),
                                               gene = list(y = attr(gfit, "y"), design = attr(gfit, "design")),
                                               expr = list(y = attr(efit, "y"), design = attr(efit, "design")))), error = function(e) NULL);
  if(!is.null(sets)) utils::write.csv(sets, "expression_sets.csv", row.names = FALSE) else unlink("expression_sets.csv");   # no stale file from an earlier run
  cp <- .mmp_coupling(gfit$Log2FC, fit$Log2FC, r$expr[kos, , drop = FALSE], r$gene[kos, , drop = FALSE]);
  mbSetObj$analSet$mmp.expr <- list(res = res, r = r, var = var, comp = comp, ref = ref, covars = covars, block = block, group = g, sets = sets,
                                    plvl = plvl, omics = mbSetObj$micOmics, model = model, coupling = cp);
  .set.mbSetObj(mbSetObj);
  sig <- !is.na(res$FDR) & res$FDR < plvl;
  n.tested <- sum(res$Class != "Not tested");
  c(shared = nrow(r$ratio), rare = r$n.rare, tested = n.tested, untested = nrow(r$ratio) - n.tested, up = sum(sig & res$Log2FC > 0, na.rm = TRUE),
    down = sum(sig & res$Log2FC < 0, na.rm = TRUE), switched = sum(res$Prevalence != "", na.rm = TRUE),
    robust = sum(res$Robust == "yes", na.rm = TRUE), delta = round(delta, 2),
    sets = if(is.null(sets)) 0 else nrow(sets), sets.sig = if(is.null(sets)) 0 else sum(sets$Class != "No change"),
    blocking = .mmp_block_label[[attr(fit, "block.mode")]], model = model,
    coupling = if(model == "ratio") cp[["cor"]] else NA, slope = cp[["slope"]]);
}

######################### gradients and time #########################

# Values of a metadata column as a gradient: numbers, or dates as months since the first sample. NULL when the column
# is neither (fewer than 80% of its filled values parse).
.mmp_missing <- function(v) is.na(v) | !nzchar(trimws(v)) | toupper(trimws(v)) %in% c("NA", "NAN", "NOT AVAILABLE", "NOT_AVAILABLE", "UNKNOWN");
.mmp_gradient <- function(v){
  v <- as.character(v); filled <- !.mmp_missing(v); v[!filled] <- NA;
  if(!any(filled)) return(NULL);
  num <- suppressWarnings(as.numeric(v));
  if(mean(is.finite(num[filled])) >= 0.8) return(list(x = num, unit = "unit", date = FALSE));
  dt <- suppressWarnings(as.Date(v, tryFormats = c("%Y-%m-%d", "%Y/%m/%d", "%d/%m/%Y", "%m/%d/%Y"), optional = TRUE));
  if(mean(!is.na(dt[filled])) >= 0.8) return(list(x = as.numeric(dt - min(dt, na.rm = TRUE)) / 30.44, unit = "month", date = TRUE));
  NULL;
}

# The metadata of the matched samples with every uploaded column (the sample data keeps grouping and complete numeric
# columns only); the sample data when no copy was kept
.mmp_expr_meta_all <- function(mbSetObj){
  md <- .mmp_expr_meta(mbSetObj); raw <- mbSetObj$dataSet$sample_data_raw;
  if(is.null(raw) || !all(rownames(md) %in% rownames(raw))) return(md);
  raw[rownames(md), , drop = FALSE];
}

#' Metadata columns that can be a gradient or time: numbers or dates with at least 4 distinct values in 10 samples
MMPExprGradients <- function(mbSetObj = NA){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  .mmp_expr_need(mbSetObj);
  md <- .mmp_expr_meta_all(mbSetObj);
  ok <- vapply(colnames(md), function(n){ g <- .mmp_gradient(md[[n]]); !is.null(g) && sum(is.finite(g$x)) >= 10 && length(unique(g$x[is.finite(g$x)])) >= 4 }, logical(1));
  colnames(md)[ok];
}


# limma along a gradient x (named by sample). Linear: slope per unit, t test. Curve: natural spline with 3 df, F test
# of the spline terms, with the linear slope kept for display. Returns Log2FC (slope), St.Error, P_value, FDR, df,
# n.comp (samples with a value), stat (t, or the F test as an unsigned z) per feature tested.
.mmp_limma_trend <- function(mat, meta, x, shape, covars, num.vars, block, min.n){
  keep <- is.finite(x[colnames(mat)]);
  mat <- mat[, keep, drop = FALSE]; meta <- as.data.frame(meta, stringsAsFactors = FALSE)[colnames(mat), , drop = FALSE]; xx <- x[colnames(mat)];
  if(length(covars)){   # complete cases for the covariates
    okc <- Reduce(`&`, lapply(covars, function(cn) !.mmp_missing(meta[[cn]])), rep(TRUE, nrow(meta)));
    mat <- mat[, okc, drop = FALSE]; meta <- meta[okc, , drop = FALSE]; xx <- xx[okc];
  }
  bmode <- "none"; bl <- NULL;
  if(!is.null(block) && !block %in% c("NA", "")){
    known <- !.mmp_missing(meta[[block]]);
    mat <- mat[, known, drop = FALSE]; meta <- meta[known, , drop = FALSE]; xx <- xx[known];
    bl <- factor(as.character(meta[[block]])); bmode <- .mmp_block_mode(xx, bl);
  }
  cv <- .mmp_cov_design(meta, covars, num.vars); smp.n <- NULL;   # per sample, averaged with the blocks below
  if(bmode == "mean"){
    smp.n <- rowSums(!is.na(mat));                                 # sample counts are reported per sample, not per mean
    a <- .mmp_block_means(mat, meta, xx, bl, cv); mat <- a$mat; meta <- a$meta; cv <- a$cv; xx <- stats::setNames(a$x, colnames(a$mat));
  }
  lin <- cbind(Intercept = 1, effect = xx); if(ncol(cv)) lin <- cbind(lin, cv);
  des <- if(shape == "curve"){ d <- cbind(Intercept = 1, splines::ns(xx, df = 3)); if(ncol(cv)) d <- cbind(d, cv); d } else lin;
  if(shape == "curve") colnames(des)[2:4] <- paste0("s", 1:3);
  if(bmode == "fixed"){
    bd <- stats::model.matrix(~ bl)[, -1, drop = FALSE];
    lin <- .mmp_full_rank(cbind(lin, bd)); des <- .mmp_full_rank(cbind(des, bd));
    if(!"effect" %in% colnames(lin) || (shape == "curve" && !all(paste0("s", 1:3) %in% colnames(des))))
      stop("The gradient cannot be separated from ", block, ".", call. = FALSE);
  }
  if(qr(des)$rank < ncol(des)) stop("The covariates cannot be separated from the gradient in these samples.", call. = FALSE);
  need <- max(2L * min.n, ncol(des) + 3L);
  n <- rowSums(!is.na(mat)); tested <- n >= need;
  if(sum(tested) < 2) stop("Fewer than two features have values in at least ", need, " samples.", call. = FALSE);
  y <- mat[tested, , drop = FALSE];
  fitter <- function(d){
    if(bmode == "cor"){
      if(all(table(bl) == 1)) stop("The blocking factor ", block, " has no level with two samples.", call. = FALSE);
      cr <- .mmp_block_cor(y, d, bl);
      if(!is.finite(cr)) stop("The within-", block, " correlation could not be estimated.", call. = FALSE);
      limma::eBayes(limma::lmFit(y, d, block = bl, correlation = cr));
    }else limma::eBayes(suppressWarnings(limma::lmFit(y, d)));
  }
  if(shape == "curve"){
    # one fit: the slope shown is the curve's overall change across the gradient divided by its range
    fl <- fitter(des);
    tt <- limma::topTable(fl, coef = paste0("s", 1:3), number = Inf, sort.by = "none");
    ends <- predict(splines::ns(xx, df = 3), range(xx)) %*% t(fl$coefficients[, paste0("s", 1:3), drop = FALSE]);   # fitted values at both ends
    res <- data.frame(Log2FC = (ends[2, ] - ends[1, ]) / diff(range(xx)), St.Error = NA_real_, P_value = tt$P.Value, row.names = rownames(y));
    res$stat <- stats::qnorm(pmax(tt$P.Value, 1e-300) / 2, lower.tail = FALSE);
  }else{
    fl <- fitter(lin);
    res <- data.frame(Log2FC = fl$coefficients[, "effect"], St.Error = fl$stdev.unscaled[, "effect"] * sqrt(fl$s2.post),
                      P_value = fl$p.value[, "effect"], row.names = rownames(y));
    res$stat <- res$Log2FC / res$St.Error;
  }
  res$FDR <- stats::p.adjust(res$P_value, "fdr");
  res$df <- rep_len(fl$df.total, nrow(res));
  res$n.comp <- if(is.null(smp.n)) n[tested] else smp.n[rownames(y)]; res$n.ref <- NA_integer_;
  res <- res[is.finite(res$P_value), , drop = FALSE];
  if(!nrow(res)) stop("No feature could be tested with this design.", call. = FALSE);
  attr(res, "block.mode") <- bmode;
  attr(res, "fit") <- fl; attr(res, "y") <- y;
  res;
}

# Shape of each significant per-copy curve and where it departs from the low end of the gradient: DRomics (Larras et
# al. 2018, Environ Sci Technol 52:14461; Delignette-Muller et al. 2023, Peer Community Journal 3:e90). For each feature drcfit chooses,
# by AICc, among the linear, exponential, Hill, Gauss-probit and log-Gauss-probit models, and labels the trend
# (increasing, decreasing, bell, U); bmdcalc gives the benchmark dose for a change of one residual standard deviation
# (BMD-zSD, z = 1). For observational gradients the lowest value is the background (backgrounddose). Only features
# with a value in every sample; at most the 1000 with the smallest P value, to keep the wait under a minute.
.mmp_dro_max <- 1000L;
.mmp_dro_trend <- c(inc = "increasing", dec = "decreasing", bell = "bell (peak)", U = "U (dip)");
.mmp_dromics <- function(mat, x, kos){
  if(!requireNamespace("DRomics", quietly = TRUE)) return(NULL);
  m <- mat[intersect(kos, rownames(mat)), names(x), drop = FALSE];
  m <- m[rowSums(!is.finite(m)) == 0, , drop = FALSE];
  if(nrow(m) < 1) return(NULL);
  m <- m[seq_len(min(nrow(m), .mmp_dro_max)), , drop = FALSE];
  d <- data.frame(item = c("dose", rownames(m)), rbind(as.numeric(x), unname(m)), stringsAsFactors = FALSE, check.names = FALSE);
  par <- if(.Platform$OS.type == "unix" && parallel::detectCores() > 2) "multicore" else "no";
  out <- tryCatch(suppressWarnings(suppressMessages({
    o <- DRomics::continuousomicdata(d, check = TRUE, backgrounddose = min(x));
    s <- DRomics::itemselect(o, select.method = "quadratic", FDR = 0.9999);
    s$selectindex <- seq_len(nrow(m)); s$adjpvalue <- rep(0, nrow(m));       # the features limma selected, all fitted
    f <- DRomics::drcfit(s, progressbar = FALSE, parallel = par, ncpus = min(4L, parallel::detectCores() - 1L));
    b <- DRomics::bmdcalc(f, z = 1)$res;
    data.frame(KO = as.character(b$id), Shape = unname(.mmp_dro_trend[as.character(b$trend)]), Model = as.character(b$model),
               Threshold = b$BMD.zSD, stringsAsFactors = FALSE)
  })), error = function(e) NULL);
  out;
}

#' Expression relative to gene abundance along a gradient or over time
#' @param var a numeric or date column; @param shape "linear" (rises or falls) or "curve" (natural spline, 3 df)
#' @param block e.g. the subject of a time course: repeated samples of one subject are correlated
#' @references Per-copy (RNA/DNA) ratio: Klingenberg H, Meinicke P (2017) PeerJ 5:e3859; Zhang Y, Thompson KN,
#'   Huttenhower C, Franzosa EA (2021) Bioinformatics 37:i34-i41.
#'   limma: Ritchie ME et al. (2015) Nucleic Acids Res 43:e47; within-block correlation: Smyth GK, Michaud J, Scott HS
#'   (2005) Bioinformatics 21:2067-2075; FDR: Benjamini Y, Hochberg Y (1995) J R Stat Soc B 57:289-300.
#'   treat: McCarthy DJ, Smyth GK (2009) Bioinformatics 25:765-771. camera: Wu D, Smyth GK (2012) Nucleic Acids Res
#'   40:e133. KEGG: Kanehisa M et al. (2023) Nucleic Acids Res 51:D587-D592. Half-minimum replacement: Wei R et al.
#'   (2018) Sci Rep 8:663.
#'   Spline trends in limma: limma User's Guide (Smyth GK et al.), section on time-course experiments.
#'   Curve models, trends and benchmark doses: DRomics, Larras F et al. (2018) Environ Sci Technol 52:14461-14468;
#'   Delignette-Muller ML et al. (2023) Peer Community Journal 3:e90; BMD-zSD: EFSA Scientific Committee (2017) EFSA J
#'   15:4658.
MMPExprTrend <- function(mbSetObj = NA, var, shape = "linear", covars = character(), block = "NA", min.n = 3L, plvl = 0.05){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  .mmp_expr_need(mbSetObj);
  shape <- if(identical(shape, "curve")) "curve" else "linear";
  covars <- setdiff(covars[nzchar(covars)], "NA");
  if(var %in% c(covars, block) || block %in% covars) stop("The gradient, the covariates and the blocking factor must be different columns.", call. = FALSE);
  if(!is.finite(plvl) || plvl <= 0 || plvl > 1) stop("The FDR cutoff must be between 0 and 1.", call. = FALSE);
  min.n <- max(3L, as.integer(min.n));
  md <- .mmp_expr_meta(mbSetObj); smp <- rownames(md);
  gr <- .mmp_gradient(.mmp_expr_meta_all(mbSetObj)[[var]]);
  if(is.null(gr)) stop(var, " is not a column of numbers or dates.", call. = FALSE);
  x <- stats::setNames(gr$x, smp);
  for(cv in covars) x[.mmp_missing(md[[cv]])] <- NA;
  if(sum(is.finite(x)) < 10) stop("Fewer than 10 samples have a value of ", var, ".", call. = FALSE);
  normalized <- .is.normalized.input(mbSetObj);
  r <- .mmp_expr_ratio(mbSetObj$dataSet$data.orig[, smp, drop = FALSE], mbSetObj$dataSet$mmp.gene[, smp, drop = FALSE],
                       mbSetObj$micOmics, normalized);
  num <- names(mbSetObj$dataSet$meta_info$cont.inx)[mbSetObj$dataSet$meta_info$cont.inx];
  num <- if(is.null(num)) character() else num;
  vary <- apply(r$ratio, 1, function(z) isTRUE(stats::var(z, na.rm = TRUE) > 0));
  if(sum(vary) < 2) stop("Fewer than two features have a ratio that varies between samples.", call. = FALSE);
  fit <- .mmp_limma_trend(r$ratio[vary, , drop = FALSE], md, x, shape, covars, num, block, min.n);
  kos <- rownames(fit);
  part <- function(m){
    f <- tryCatch(.mmp_limma_trend(m[kos, , drop = FALSE], md, x, shape, covars, num, block, min.n), error = function(e) NULL);
    out <- data.frame(Log2FC = rep(NA_real_, length(kos)), FDR = NA_real_, stat = NA_real_, Shape = NA_character_, row.names = kos);
    if(!is.null(f)) out[rownames(f), ] <- data.frame(f$Log2FC, f$FDR, f$stat, if(is.null(f$Shape)) ifelse(f$Log2FC >= 0, "rises", "falls") else f$Shape);
    attr(out, "y") <- if(is.null(f)) NULL else attr(f, "y"); attr(out, "design") <- if(is.null(f)) NULL else attr(f, "fit")$design;
    out;
  }
  gfit <- part(r$gene); efit <- part(r$expr);
  cls <- if(shape == "curve") .mmp_expr_class_curve(gfit$FDR, fit$FDR, efit$FDR, plvl)
         else .mmp_expr_class(gfit$Log2FC, gfit$FDR, fit$Log2FC, fit$FDR, efit$Log2FC, efit$FDR, plvl);
  # robust to a global shift: limma::treat against a change of 1.2-fold across the interquartile range of the gradient
  # (straight trends only)
  iqr <- stats::IQR(x, na.rm = TRUE); delta <- if(iqr > 0) log2(1.2) / iqr else NA_real_;
  robust <- if(shape == "linear" && is.finite(delta)) .mmp_treat(fit, delta, plvl) else rep("", length(kos));
  unit <- if(gr$date) "month" else paste("unit of", var);
  res <- data.frame(KO = kos, Name = .mmp_ko_names(kos, mbSetObj), ratio.comp = NA_real_, ratio.ref = NA_real_,
                    expr.diff = efit$Log2FC, gene.diff = gfit$Log2FC,
                    Log2FC = fit$Log2FC, St.Error = fit$St.Error, P_value = fit$P_value, FDR = fit$FDR,
                    n.comp = fit$n.comp, n.ref = NA_integer_, expr.without.gene = r$expr.without.gene[kos],
                    gene.Log2FC = gfit$Log2FC, gene.FDR = gfit$FDR, expr.Log2FC = efit$Log2FC, expr.FDR = efit$FDR,
                    Class = cls, Prevalence = "", Robust = robust, stringsAsFactors = FALSE);
  # shape of each significant per-copy curve, its model and where it departs from the low end: DRomics (curved trends
  # without covariates or a blocking factor, which DRomics does not model)
  res$Shape <- ""; res$Model <- ""; res$Threshold <- NA_real_; dro <- "";
  if(shape == "curve"){
    sigk <- kos[!is.na(fit$FDR) & fit$FDR < plvl]; sigk <- sigk[order(fit[sigk, "P_value"])];
    if(length(covars) || !block %in% c("NA", "")) dro <- "not available with covariates or a blocking factor"
    else if(length(sigk)){
      t0 <- Sys.time(); dr <- .mmp_dromics(r$ratio, x[is.finite(x)], sigk);
      if(is.null(dr)) dro <- "could not be fitted" else {
        i <- match(dr$KO, kos); res$Shape[i] <- dr$Shape; res$Model[i] <- dr$Model; res$Threshold[i] <- dr$Threshold;
        dro <- paste0(nrow(dr), " of ", length(sigk), " significant features fitted");
      }
    }
  }else res$Shape <- ifelse(!is.na(fit$FDR) & fit$FDR < plvl, ifelse(fit$Log2FC >= 0, "rises", "falls"), "");
  if(gr$date) res$Threshold <- round(res$Threshold, 1) else res$Threshold <- signif(res$Threshold, 3);
  res <- res[order(res$P_value), , drop = FALSE]; rownames(res) <- NULL;
  out <- res[, c("KO", "Name", "gene.Log2FC", "gene.FDR", "Log2FC", "St.Error", "P_value", "FDR", "expr.Log2FC", "expr.FDR", "Class", "n.comp", "expr.without.gene", "Robust", "Shape", "Model", "Threshold")];
  names(out) <- c(.mmp_id_label(.mmp_idtype(mbSetObj)), "Name", paste0("Gene abundance slope (log2 per ", unit, ")"),
                  if(shape == "curve") "Gene abundance FDR (curve)" else "Gene abundance FDR",
                  paste0("Per-copy slope (log2 per ", unit, ")"), "Standard error", if(shape == "curve") "P value (curve)" else "P value",
                  if(shape == "curve") "FDR (curve)" else "FDR", paste0("Expression slope (log2 per ", unit, ")"),
                  if(shape == "curve") "Expression FDR (curve)" else "Expression FDR", "Class", "Samples with a ratio",
                  "Samples with expression but no gene detected",
                  if(shape == "linear") paste0("Per-copy change beyond 1.2-fold across the interquartile range of ", var, " (limma treat)") else "Robust (straight trends only)",
                  "Per-copy trend (DRomics)", "DRomics model",
                  paste0("Benchmark dose, 1 SD (DRomics BMD-zSD), in ", if(gr$date) "months since the first sample" else var));
  utils::write.csv(out, "expression_vs_gene.csv", row.names = FALSE);
  utils::write.csv(data.frame(KO = rownames(r$ratio), signif(r$ratio, 6), check.names = FALSE), "expression_gene_log2ratio.csv", row.names = FALSE);
  tstat <- data.frame(ratio = fit$stat, gene = gfit$stat, expr = efit$stat, ratio.fc = fit$Log2FC, gene.fc = gfit$Log2FC,
                      expr.fc = efit$Log2FC, row.names = kos);
  sets <- tryCatch(.mmp_expr_sets(tstat, .mmp_idtype(mbSetObj), plvl, curve = shape == "curve",
                                  resid = list(ratio = list(y = attr(fit, "y"), design = attr(fit, "fit")$design),
                                               gene = list(y = attr(gfit, "y"), design = attr(gfit, "design")),
                                               expr = list(y = attr(efit, "y"), design = attr(efit, "design")))), error = function(e) NULL);
  if(!is.null(sets)){ s2 <- sets; names(s2) <- sub("log2FC", "slope", names(s2)); utils::write.csv(s2, "expression_sets.csv", row.names = FALSE); }
  mbSetObj$analSet$mmp.expr <- list(res = res, r = r, var = var, comp = var, ref = "", covars = covars, block = block, group = x, sets = sets,
                                    plvl = plvl, omics = mbSetObj$micOmics, design = "trend", shape = shape, unit = unit, date = gr$date);
  .set.mbSetObj(mbSetObj);
  sig <- !is.na(res$FDR) & res$FDR < plvl;
  c(shared = nrow(r$ratio), rare = r$n.rare, tested = length(kos), untested = nrow(r$ratio) - length(kos),
    up = if(shape == "linear") sum(sig & res$Log2FC > 0) else sum(sig), down = if(shape == "linear") sum(sig & res$Log2FC < 0) else 0,
    switched = 0, robust = sum(res$Robust == "yes"), delta = if(is.finite(delta)) signif(delta, 2) else NA,
    sets = if(is.null(sets)) 0 else nrow(sets), sets.sig = if(is.null(sets)) 0 else sum(sets$Class != "No change"),
    samples = sum(is.finite(x)), unit = unit, shape = shape, blocking = .mmp_block_label[[attr(fit, "block.mode")]], dromics = dro);
}

# The classes, from three tests with the same design: gene abundance (carriers), expression per gene copy, and total
# expression. Names say what changed in the first group of the comparison against the second. At community level a
# per-copy change is a shift, not regulation: the same carriers, or other carriers of the same gene, may be behind it.
.mmp_expr_classes <- c(
  "More carriers" = "More copies of the gene; expression per copy unchanged, so expression follows the gene.",
  "Fewer carriers" = "Fewer copies of the gene; expression per copy unchanged.",
  "More use per copy" = "Expression per gene copy higher; gene abundance unchanged.",
  "Less use per copy" = "Expression per gene copy lower; gene abundance unchanged.",
  "Carriers and use per copy" = "Gene abundance and expression per copy change in the same direction.",
  "Opposing" = "Gene abundance and expression per copy change in opposite directions, and total expression changes.",
  "Buffered" = "Gene abundance and expression per copy change in opposite directions, and total expression stays the same.",
  "Indeterminate" = "Total expression changes, but neither gene abundance nor expression per copy does on its own.",
  "No change" = "No significant change in gene abundance, expression per copy or total expression.",
  "Not tested" = "Too few samples with a ratio in a group for the tests; listed because it is expressed in more samples of one group.",
  "Carriers change" = "Gene abundance changes along the gradient; expression per copy does not.",
  "Use per copy changes" = "Expression per gene copy changes along the gradient; gene abundance does not.",
  "Carriers and use per copy change" = "Both gene abundance and expression per copy change along the gradient.");
.mmp_curve_classes <- c("Carriers change", "Use per copy changes", "Carriers and use per copy change", "Indeterminate", "No change");

# Classes of a curved trend: a curve need not rise or fall, so the classes say what changes, not in which direction
.mmp_expr_class_curve <- function(gFDR, rFDR, eFDR, plvl){
  s <- function(q) !is.na(q) & q < plvl;
  gs <- s(gFDR); rs <- s(rFDR); es <- s(eFDR);
  out <- rep("No change", length(gs));
  out[es & !gs & !rs] <- "Indeterminate";
  out[gs & !rs] <- "Carriers change"; out[rs & !gs] <- "Use per copy changes"; out[gs & rs] <- "Carriers and use per copy change";
  out;
}

.mmp_expr_class <- function(gFC, gFDR, rFC, rFDR, eFC, eFDR, plvl){
  s <- function(q) !is.na(q) & q < plvl;
  gs <- s(gFDR); rs <- s(rFDR); es <- s(eFDR);
  same <- sign(gFC) == sign(rFC);
  out <- rep("No change", length(gFC));
  out[es & !gs & !rs] <- "Indeterminate";
  out[gs & !rs] <- ifelse(gFC[gs & !rs] > 0, "More carriers", "Fewer carriers");
  out[rs & !gs] <- ifelse(rFC[rs & !gs] > 0, "More use per copy", "Less use per copy");
  both <- gs & rs;
  out[both & same] <- "Carriers and use per copy";
  out[both & !same & es] <- "Opposing";
  out[both & !same & !es] <- "Buffered";
  out;
}

# Expressed in more samples of one group: Fisher's test on the samples with expression detected, FDR over all
# shared features (no effect-size cutoff). Whether the gene is present in both groups tells a function
# switched on in the same carriers from one that arrived with new carriers.
.mmp_expr_prevalence <- function(r, g, comp, ref, plvl){
  ic <- !is.na(g) & g == comp; ir <- !is.na(g) & g == ref;
  det <- r$detected; gene <- !is.na(r$gene);
  ec <- rowSums(det[, ic, drop = FALSE]); er <- rowSums(det[, ir, drop = FALSE]);
  gc <- rowSums(gene[, ic, drop = FALSE]); gr <- rowSums(gene[, ir, drop = FALSE]);
  nc <- sum(ic); nr <- sum(ir);
  fisher <- function(a, b){
    p <- rep(1, length(a)); idx <- which(a / nc != b / nr);     # Fisher's exact test, BH FDR over all features
    for(i in idx) p[i] <- stats::fisher.test(matrix(c(a[i], nc - a[i], b[i], nr - b[i]), 2))$p.value;
    stats::p.adjust(p, "fdr");
  }
  pe <- fisher(ec, er); pg <- fisher(gc, gr);
  flag <- pe < plvl;
  where <- ifelse(ec / nc > er / nr, paste("more", comp), paste("more", ref));
  how <- ifelse(pg < plvl, "with its carriers", "gene in both groups");
  data.frame(KO = rownames(det), label = ifelse(flag, paste0(where, " samples (", ec, "/", nc, " vs ", er, "/", nr, "; ", how, ")"), ""),
             stringsAsFactors = FALSE);
}

######################### modules and pathways #########################

# Collections of features to roll the per-feature tests up to: KEGG modules and pathways for KO ids (pathways of
# organismal systems and human diseases left out), EC sub-subclasses and subclasses for EC numbers, CAZy classes and
# families (subfamilies joined) for CAZy. Other ids have none.
.mmp_set_collections <- function(type, ids){
  if(type == "ko"){
    m <- .read.microbiomeanalyst.lib.rds("ko_modules.rds", "ko"); p <- .read.microbiomeanalyst.lib.rds("ko_pathways.rds", "ko");
    mods <- do.call(c, unname(m$sets)); pw <- do.call(c, unname(p$sets[c("Metabolism", "Genetic Information Processing",
                                                                   "Environmental Information Processing", "Cellular Processes")]));
    return(list(Module = list(sets = mods, names = unlist(m$term)), Pathway = list(sets = pw, names = unlist(p$term))));
  }
  grp <- function(key, label){ k <- split(ids, key); k <- k[!is.na(names(k)) & nzchar(names(k))];
                               list(sets = k, names = stats::setNames(label(names(k)), names(k))) }
  if(type == "ec"){
    lv <- strsplit(ids, ".", fixed = TRUE);
    sub3 <- vapply(lv, function(x) if(length(x) == 4 && x[3] != "-") paste(x[1:3], collapse = ".") else NA_character_, "");
    sub2 <- vapply(lv, function(x) if(length(x) == 4 && x[2] != "-") paste(x[1:2], collapse = ".") else NA_character_, "");
    return(list("EC sub-subclass" = grp(sub3, function(k) paste0("EC ", k, ".-")),
                "EC subclass" = grp(sub2, function(k) paste0("EC ", k, ".-.-"))));
  }
  if(type == "cazy"){
    cls <- c(GH = "Glycoside hydrolases", GT = "Glycosyltransferases", PL = "Polysaccharide lyases", CE = "Carbohydrate esterases",
             AA = "Auxiliary activities", CBM = "Carbohydrate-binding modules");
    return(list("CAZy class" = grp(sub("[0-9].*$", "", ids), function(k) unname(cls[k])),
                "CAZy family" = grp(sub("_[0-9]+$", "", ids), function(k) k)));
  }
  list();
}

# Each set tested as a whole on the moderated t statistics of its features (limma::cameraPR), for each of the three
# fits. The correlation between the members of each set is estimated as limma::camera does it, with
# limma::interGeneCorrelation on the data and design of that fit. camera needs complete data, so a missing value is
# replaced by its fitted value (a zero residual), which keeps every member in the estimate; limma's default of 0.01 when
# the estimate fails. (A simulation on real tables found within-module correlations of
# 0.14-0.34, so a fixed small value would inflate set calls.)
# The set's class then follows the same rules as a single feature's, from the direction (mean t) and FDR of each fit.
.mmp_set_cor <- 0.01;
.mmp_set_min <- 5L;
# "yes" when a per-copy change significant at plvl is also significant against a minimum change of lfc (limma::treat)
.mmp_treat <- function(fit, lfc, plvl){
  f <- attr(fit, "fit"); cf <- if("effect" %in% colnames(f$coefficients)) "effect" else 2;
  p <- limma::treat(f, lfc = lfc)$p.value[rownames(fit), cf];
  q <- stats::p.adjust(p, "fdr");
  ifelse(fit$FDR < plvl, ifelse(!is.na(q) & q < plvl, "yes", "no"), "");
}
.mmp_set_cor_est <- function(yd, ids){
  if(is.null(yd$y) || is.null(yd$design)) return(.mmp_set_cor);
  ids <- intersect(ids, rownames(yd$y));
  if(length(ids) < 2) return(.mmp_set_cor);
  y <- yd$y[ids, , drop = FALSE];
  v <- tryCatch(limma::interGeneCorrelation(y, yd$design)$correlation, error = function(e) NA_real_);
  if(is.finite(v)) max(0, v) else .mmp_set_cor;                  # camera's own floor
}

.mmp_expr_sets <- function(tstat, type, plvl, curve = FALSE, resid = list()){
  cols <- .mmp_set_collections(type, rownames(tstat));
  if(!length(cols)) return(NULL);
  resid <- lapply(resid, function(yd){                       # missing values replaced by fitted values, for camera's estimate
    if(is.null(yd$y) || is.null(yd$design) || !anyNA(yd$y)) return(yd);
    f <- suppressWarnings(limma::lmFit(yd$y, yd$design)); fv <- f$coefficients %*% t(yd$design);
    yd$y[is.na(yd$y)] <- fv[is.na(yd$y)]; yd$y[!is.finite(yd$y)] <- 0; yd;
  });
  out <- list();
  for(cn in names(cols)){
    idx <- lapply(cols[[cn]]$sets, function(k) which(rownames(tstat) %in% k));
    idx <- idx[lengths(idx) >= .mmp_set_min];
    idx <- idx[!duplicated(lapply(idx, sort))];             # complexes listed under several names are kept once
    if(!length(idx)) next;
    cam <- function(col){
      v <- tstat[[col]]; ok <- is.finite(v);
      ix <- lapply(idx, function(i) which(which(ok) %in% i));
      ix <- ix[lengths(ix) >= .mmp_set_min];                 # at least 5 members with a statistic in this fit
      cr <- vapply(ix, function(i) .mmp_set_cor_est(resid[[col]], rownames(tstat)[which(ok)[i]]), 0);
      r <- tryCatch(limma::cameraPR(v[ok], ix, inter.gene.cor = cr, sort = FALSE), error = function(e) NULL);
      if(is.null(r) || !length(ix)) return(data.frame(id = character(), dir = numeric(), p = numeric()));   # that fit failed: its FDR is NA
      data.frame(id = names(ix), dir = ifelse(r$Direction == "Up", 1, -1), p = r$PValue, stringsAsFactors = FALSE);
    }
    rr <- cam("ratio"); gg <- cam("gene"); ee <- cam("expr");
    ids <- names(idx);
    q <- function(x){ v <- x$p[match(ids, x$id)]; stats::p.adjust(v, "fdr") };
    d <- function(x) x$dir[match(ids, x$id)];
    med <- function(col) vapply(idx, function(i) stats::median(tstat[[col]][i], na.rm = TRUE), 0);
    if(curve){   # unsigned statistics: only "stronger change than the other features" counts
      up <- function(x){ x$p <- ifelse(x$dir > 0, x$p / 2, 1); x }; rr <- up(rr); gg <- up(gg); ee <- up(ee);   # one-sided from the two-sided P
    }
    rq <- q(rr); gq <- q(gg); eq <- q(ee);
    cls <- if(curve) .mmp_expr_class_curve(gq, rq, eq, plvl) else .mmp_expr_class(d(gg), gq, d(rr), rq, d(ee), eq, plvl);
    nm <- unname(cols[[cn]]$names[ids]);   # unname: set ids without a name would give NA row names
    out[[cn]] <- data.frame(Collection = cn, Set = ids, Name = ifelse(is.na(nm), "", nm), Features = lengths(idx),
                            Per_copy_log2FC = round(med("ratio.fc"), 3), Per_copy_FDR = signif(rq, 3),
                            Gene_log2FC = round(med("gene.fc"), 3), Gene_FDR = signif(gq, 3),
                            Expression_log2FC = round(med("expr.fc"), 3), Expression_FDR = signif(eq, 3),
                            Class = cls, stringsAsFactors = FALSE);
  }
  if(!length(out)) return(NULL);
  res <- do.call(rbind, out);
  res <- res[order(res$Collection, pmin(res$Per_copy_FDR, res$Gene_FDR, res$Expression_FDR, na.rm = TRUE)), , drop = FALSE];
  rownames(res) <- NULL;
  res;
}

#' Modules and pathways (or the sets of other ids) of the last comparison, as text for the page
#' @param collection one collection, or "all"; @param cls a class, "changed" or "all"
MMPExprSetTable <- function(mbSetObj = NA, collection = "all", cls = "changed", n = 500L){
  x <- .mmp_expr_result(.get.mbSetObj(mbSetObj));
  d <- x$sets;
  empty <- data.frame(collection = character(), set = character(), name = character(), n = character(), ratio = character(),
                      ratio.fdr = character(), gene = character(), gene.fdr = character(), expr = character(), expr.fdr = character(),
                      class = character(), stringsAsFactors = FALSE);
  if(is.null(d)) return(empty);
  if(collection != "all") d <- d[d$Collection == collection, , drop = FALSE];
  if(cls == "changed") d <- d[d$Class != "No change", , drop = FALSE] else if(cls != "all") d <- d[d$Class == cls, , drop = FALSE];
  if(!nrow(d)) return(empty);
  d <- utils::head(d, n);
  f <- function(v) ifelse(is.na(v), "", formatC(v, format = "f", digits = 2));
  p <- function(v) ifelse(is.na(v), "", format(signif(v, 2), trim = TRUE));
  data.frame(collection = d$Collection, set = d$Set, name = d$Name, n = as.character(d$Features), ratio = f(d$Per_copy_log2FC),
             ratio.fdr = p(d$Per_copy_FDR), gene = f(d$Gene_log2FC), gene.fdr = p(d$Gene_FDR), expr = f(d$Expression_log2FC),
             expr.fdr = p(d$Expression_FDR), class = d$Class, stringsAsFactors = FALSE);
}

#' Collections available for the last comparison, and the number of sets in each class (for the page menus)
MMPExprSetCollections <- function(mbSetObj = NA){
  x <- .mmp_expr_result(.get.mbSetObj(mbSetObj));
  if(is.null(x$sets)) return(character());
  unique(x$sets$Collection);
}
MMPExprSetClassTable <- function(mbSetObj = NA, collection = "all"){
  x <- .mmp_expr_result(.get.mbSetObj(mbSetObj));
  d <- x$sets; if(is.null(d)) return(data.frame(class = character(), n = character(), stringsAsFactors = FALSE));
  if(collection != "all") d <- d[d$Collection == collection, , drop = FALSE];
  n <- table(factor(d$Class, levels = setdiff(names(.mmp_expr_classes), "Not tested")));
  n <- n[n > 0];
  data.frame(class = names(n), n = as.character(as.integer(n)), stringsAsFactors = FALSE);
}

#' Number of KOs in each class, with what the class means
MMPExprClassTable <- function(mbSetObj = NA){
  x <- .mmp_expr_result(.get.mbSetObj(mbSetObj));
  lv <- names(.mmp_expr_classes);
  if(identical(x$shape, "curve")) lv <- c(.mmp_curve_classes, setdiff(lv, .mmp_curve_classes));   # curve classes first, in their order
  n <- table(factor(x$res$Class, levels = lv));
  d <- data.frame(class = names(n), n = as.character(as.integer(n)), meaning = unname(.mmp_expr_classes[names(n)]), stringsAsFactors = FALSE);
  d[d$n != "0" | d$class == "No change", , drop = FALSE];   # only the classes that occur
}

.mmp_expr_result <- function(mbSetObj){
  x <- mbSetObj$analSet$mmp.expr;
  if(is.null(x)) stop("Run the comparison first.", call. = FALSE);
  x;
}

#' The result table, as text, for the page
MMPExprTable <- function(mbSetObj = NA, n = 1000L){
  x <- .mmp_expr_result(.get.mbSetObj(mbSetObj));
  d <- utils::head(x$res, n);
  f <- if(identical(x$design, "trend")) function(v) vapply(v, function(z) if(is.na(z)) "" else format(signif(z, 2), trim = TRUE), "")
       else function(v) formatC(v, format = "f", digits = 2);
  p <- function(v) format(signif(v, 3), trim = TRUE);
  na <- function(v) ifelse(is.na(v) | v == "NA", "", v);
  data.frame(ko = d$KO, name = d$Name, ratio_comp = na(f(d$ratio.comp)), ratio_ref = na(f(d$ratio.ref)), expr = na(f(d$expr.diff)), gene = na(f(d$gene.diff)),
             log2fc = na(f(d$Log2FC)), p = na(vapply(d$P_value, p, "")), fdr = na(vapply(d$FDR, p, "")),
             n = ifelse(is.na(d$n.comp), "", ifelse(is.na(d$n.ref), as.character(d$n.comp), paste0(d$n.comp, " / ", d$n.ref))),
             nogene = as.character(d$expr.without.gene), sig = ifelse(!is.na(d$FDR) & d$FDR < x$plvl, "yes", "no"),
             class = d$Class, prev = ifelse(is.na(d$Prevalence), "", d$Prevalence), robust = ifelse(is.na(d$Robust), "", d$Robust),
             shape = if(is.null(d$Shape)) "" else ifelse(is.na(d$Shape), "", d$Shape),
             model = if(is.null(d$Model)) "" else ifelse(is.na(d$Model), "", d$Model),
             threshold = if(is.null(d$Threshold)) "" else ifelse(is.na(d$Threshold), "", as.character(d$Threshold)),
             stringsAsFactors = FALSE);
}

.mmp_omics_noun <- function(omics) if(omics == "metaproteome") "protein" else "transcript";

.mmp_device <- function(imgName, format, dpi, w, h){
  Cairo::Cairo(file = paste0(imgName, ".", format), width = w, height = h, type = format, bg = "white", unit = "in", dpi = dpi);
}

#' Change in expression against change in gene abundance, one point per KO
#'
#' On the diagonal expression follows the gene; the distance from it is the change in expression relative to gene abundance.
MMPPlotExpr <- function(mbSetObj = NA, imgName, format = "png", dpi = 72, labels = 10L){
  x <- .mmp_expr_result(.get.mbSetObj(mbSetObj));
  d <- x$res[x$res$Class != "Not tested" & is.finite(x$res$gene.diff) & is.finite(x$res$expr.diff), , drop = FALSE];
  trend <- identical(x$design, "trend");
  curve <- trend && identical(x$shape, "curve");
  lv <- if(curve) .mmp_curve_classes else setdiff(names(.mmp_expr_classes), c("Not tested", .mmp_curve_classes[1:3]));
  # one hue per mechanism: carriers green, use per copy vermillion (dark = more, light = fewer); combinations their own
  pal <- if(curve) c("#1B7837", "#D55E00", "#CC79A7", "#7F7F7F", "grey85")
         else c("#1B7837", "#A6DBA0", "#D55E00", "#F4A582", "#CC79A7", "#6A3D9A", "#56B4E9", "#7F7F7F", "grey85");
  d$call <- factor(d$Class, levels = lv);
  d <- d[order(d$call == "No change", decreasing = TRUE), ];
  ch <- d[d$call != "No change", , drop = FALSE];
  top <- utils::head(ch[order(ch$P_value), , drop = FALSE], labels);
  noun <- .mmp_omics_noun(x$omics);
  plt <- ggplot2::ggplot(d, ggplot2::aes(x = gene.diff, y = expr.diff, colour = call)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey85") + ggplot2::geom_vline(xintercept = 0, colour = "grey85") +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
    ggplot2::geom_point(size = 2, alpha = 0.75) +
    ggplot2::scale_colour_manual(values = stats::setNames(pal, lv), drop = TRUE) +
    (if(trend) ggplot2::labs(x = paste0("Gene abundance, log2 change per ", x$unit), y = paste0(if(noun == "protein") "Protein" else "Transcript",
                  " abundance, log2 change per ", x$unit), colour = paste0("Class along ", x$var, if(curve) " (curved trend" else " (straight trend",
                  ", FDR < ", x$plvl, ")"))
     else ggplot2::labs(x = paste0("Gene abundance, log2 difference (", x$comp, " - ", x$ref, ")"),
                  y = paste0(if(noun == "protein") "Protein" else "Transcript", " abundance, log2 difference (", x$comp, " - ", x$ref, ")"),
                  colour = paste0("Class in ", x$comp, " vs ", x$ref, " (FDR < ", x$plvl, ")"))) +
    ggplot2::theme_bw(base_size = 12) + ggplot2::theme(legend.position = "bottom") +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 3, title.position = "top", override.aes = list(size = 3)));
  if(nrow(top)) plt <- plt + ggrepel::geom_text_repel(data = top, ggplot2::aes(label = KO), colour = "grey15", size = 3.4, show.legend = FALSE, max.overlaps = Inf);
  .mmp_device(imgName, format, dpi, 8.5, 8.8);
  on.exit(grDevices::dev.off(), add = TRUE);
  print(plt);
  "OK";
}

#' Gene abundance, expression and their ratio for one KO, by group
MMPPlotExprKO <- function(mbSetObj = NA, ko, imgName, format = "png", dpi = 72){
  x <- .mmp_expr_result(.get.mbSetObj(mbSetObj));
  if(!ko %in% rownames(x$r$ratio)) stop("KO not found: ", ko, call. = FALSE);
  y <- if(.mmp_omics_noun(x$omics) == "protein") "Protein" else "Transcript";
  pan <- c("Gene", y, paste(y, "relative to gene"));
  if(identical(x$design, "trend")){
    smp <- colnames(x$r$ratio); g <- x$group[smp];
    d <- data.frame(g = rep(g, 3), panel = factor(rep(pan, each = length(g)), levels = pan),
                    value = c(x$r$gene[ko, smp], x$r$expr[ko, smp], x$r$ratio[ko, smp]));
    d <- d[is.finite(d$g) & !is.na(d$value), , drop = FALSE];
    fm <- if(identical(x$shape, "curve")) y ~ splines::ns(x, df = 3) else y ~ x;
    plt <- ggplot2::ggplot(d, ggplot2::aes(x = g, y = value)) + ggplot2::geom_point(colour = "#0072B2", alpha = 0.7) +
      ggplot2::geom_smooth(method = "lm", formula = fm, colour = "#D55E00", se = TRUE) +
      ggplot2::facet_wrap(~ panel, scales = "free_y") +
      ggplot2::labs(x = if(isTRUE(x$date)) paste("Months since the first sample (", x$var, ")") else x$var, y = "log2",
                    title = trimws(paste(ko, .mmp_ko_names(ko, .get.mbSetObj(mbSetObj))))) + ggplot2::theme_bw(base_size = 12);
    .mmp_device(imgName, format, dpi, 9, 4.2);
    on.exit(grDevices::dev.off(), add = TRUE);
    print(plt);
    return("OK");
  }
  d <- data.frame(group = rep(x$group, 3), panel = factor(rep(pan, each = length(x$group)), levels = pan),
                  value = c(x$r$gene[ko, ], x$r$expr[ko, ], x$r$ratio[ko, ]));
  d <- d[d$group %in% c(x$comp, x$ref) & !is.na(d$value), , drop = FALSE];
  d$group <- factor(d$group, levels = c(x$ref, x$comp));
  plt <- ggplot2::ggplot(d, ggplot2::aes(x = group, y = value, colour = group)) +
    ggplot2::geom_boxplot(outlier.shape = NA, fill = NA) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.12, height = 0, seed = 1), alpha = 0.7) +
    ggplot2::facet_wrap(~ panel, scales = "free_y") +
    ggplot2::scale_colour_manual(values = stats::setNames(c("#0072B2", "#D55E00"), c(x$ref, x$comp)), guide = "none") +
    ggplot2::labs(x = NULL, y = "log2", title = trimws(paste(ko, .mmp_ko_names(ko)))) + ggplot2::theme_bw(base_size = 12);
  .mmp_device(imgName, format, dpi, 9, 4.2);
  on.exit(grDevices::dev.off(), add = TRUE);
  print(plt);
  "OK";
}

#' Share of the uploaded values that are not detected, in percent (metaproteome)
MMPUndetectedPercent <- function(mbSetObj = NA){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  m <- mbSetObj$dataSet$data.orig;
  round(100 * mean(is.na(.mmp_protein_log2(m, .is.normalized.input(mbSetObj)))), 1);
}

######################### species: who drives a change, and how many species do it #########################
# With species-stratified tables (rows "K00001|g__Genus.s__species", as HUMAnN writes them) for both the expression
# and the metagenome layer.
# Who drives it: each species stratum of a feature is a feature of its own, with the three tests of the community page
# (gene abundance = carriers of that species, transcript per gene copy within the species, total transcript), the same
# limma design and the same classes. This is the species-stratified RNA/DNA ratio of Lloyd-Price et al. (2019) and of
# MTXmodel (Zhang et al. 2021), which tests stratified features with the "strict" rule: a sample counts only when the
# species has both DNA and transcript of the feature. Shares are of the community tables' totals and the per-sample
# centring is the community one, so species and community log2FC are on one scale.
# How many species do it: per feature and sample, the effective number of contributing species (Hill 1973, order 2:
# 1 / sum p^2 over species shares), from the metagenome (potential) and from the transcripts (realized). As in
# Franzosa et al. (2018): the unclassified stratum is left out and the shares renormalised, and a feature more than 25%
# unclassified in more than 25% of samples is not summarised. Each is compared between groups with limma on log2.

.mmp_unclassified <- "^unclassified$|^unknown$|^NA$";
.mmp_strat_need <- function(mbSetObj){
  .mmp_expr_need(mbSetObj);
  if(is.null(mbSetObj$dataSet$mmp.strat.expr) || is.null(mbSetObj$dataSet$mmp.strat.gene)){
    stop("This analysis needs species-stratified tables (rows such as K00001|g__Bacteroides.s__Bacteroides_ovatus) for both the expression and the metagenome layer.", call. = FALSE);
  }
}
# The strata of both layers on common keys and samples (a stratum missing in one layer is zero there)
.mmp_strat_pair <- function(mbSetObj, smp){
  se <- mbSetObj$dataSet$mmp.strat.expr; sg <- mbSetObj$dataSet$mmp.strat.gene;
  smp <- Reduce(intersect, list(smp, colnames(se), colnames(sg)));
  if(length(smp) < 6) stop("Fewer than 6 samples are in both species-stratified tables and the metadata.", call. = FALSE);
  keys <- union(rownames(se), rownames(sg));
  fill <- function(m){ out <- matrix(0, length(keys), length(smp), dimnames = list(keys, smp)); k <- intersect(keys, rownames(m)); out[k, ] <- m[k, smp, drop = FALSE]; out };
  list(expr = fill(se), gene = fill(sg), smp = smp, feature = sub("\\|.*$", "", keys), taxon = sub("^[^|]*\\|", "", keys));
}

#' Which layers have species-stratified rows: text for the page ("" when none)
MMPExprStratStatus <- function(mbSetObj = NA){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  d <- function(m) if(is.null(m)) "" else paste0(length(unique(attr(m, "feature"))), " features in ",
                                                 sum(!grepl(.mmp_unclassified, unique(attr(m, "taxon")), ignore.case = TRUE)), " species, ", ncol(m), " samples");
  c(expr = d(mbSetObj$dataSet$mmp.strat.expr), gene = d(mbSetObj$dataSet$mmp.strat.gene));
}

#' Who drives it: per-species gene abundance, transcript per gene copy and total transcript, between two groups
MMPExprSpecies <- function(mbSetObj = NA, var, comp, ref, covars = character(), block = "NA", min.n = 3L, plvl = 0.05){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  .mmp_strat_need(mbSetObj);
  if(identical(comp, ref)) stop("Choose two different groups.", call. = FALSE);
  covars <- setdiff(covars[nzchar(covars)], "NA");
  min.n <- max(3L, as.integer(min.n));
  md <- .mmp_meta_with(mbSetObj, .mmp_expr_meta(mbSetObj), var);
  normalized <- .is.normalized.input(mbSetObj);
  if(normalized) stop("The species analysis needs expression on its original scale (counts, RPK, CPM), not log-transformed.", call. = FALSE);
  # community shares and centring, so species values are on the community scale
  cr <- .mmp_expr_ratio(mbSetObj$dataSet$data.orig[, rownames(md), drop = FALSE], mbSetObj$dataSet$mmp.gene[, rownames(md), drop = FALSE],
                        mbSetObj$micOmics, FALSE);
  sp <- .mmp_strat_pair(mbSetObj, rownames(md));
  md <- md[sp$smp, , drop = FALSE];
  r <- .mmp_expr_ratio(sp$expr, sp$gene, mbSetObj$micOmics, FALSE, g.tot = cr$totals$gene, e.tot = cr$totals$expr, offset = cr$offset, strict = TRUE);
  num <- names(mbSetObj$dataSet$meta_info$cont.inx)[mbSetObj$dataSet$meta_info$cont.inx];
  num <- if(is.null(num)) character() else num;
  vary <- apply(r$ratio, 1, function(x) isTRUE(stats::var(x, na.rm = TRUE) > 0));
  if(sum(vary) < 2) stop("Fewer than two species strata have a ratio that varies between samples.", call. = FALSE);
  fit <- .mmp_limma(r$ratio[vary, , drop = FALSE], md, var, comp, ref, TRUE, covars, num, block, min.n);
  keys <- rownames(fit);
  part <- function(m){
    f <- tryCatch(.mmp_limma(m[keys, , drop = FALSE], md, var, comp, ref, TRUE, covars, num, block, min.n), error = function(e) NULL);
    out <- data.frame(Log2FC = rep(NA_real_, length(keys)), FDR = NA_real_, row.names = keys);
    if(!is.null(f)) out[rownames(f), ] <- data.frame(f$Log2FC, f$FDR);
    out;
  }
  gfit <- part(r$gene); efit <- part(r$expr);
  cls <- .mmp_expr_class(gfit$Log2FC, gfit$FDR, fit$Log2FC, fit$FDR, efit$Log2FC, efit$FDR, plvl);
  feat <- sub("\\|.*$", "", keys); tax <- sub("^[^|]*\\|", "", keys);
  # share of the feature's transcripts and genes in each stratum (all samples), to rank species within a feature
  share <- function(m){ s <- rowSums(m); f <- sub("\\|.*$", "", names(s)); tot <- tapply(s, f, sum); stats::setNames(as.vector(s / tot[f]), names(s)) };
  e.sh <- share(sp$expr); g.sh <- share(sp$gene);
  res <- data.frame(Feature = feat, Name = .mmp_ko_names(feat, mbSetObj), Species = .mmp_taxon_label(tax), Taxon = tax,
                    Transcript_share = round(100 * e.sh[keys], 1), Gene_share = round(100 * g.sh[keys], 1),
                    Class = cls, Gene_log2FC = round(gfit$Log2FC, 3), Gene_FDR = signif(gfit$FDR, 3),
                    Per_copy_log2FC = round(fit$Log2FC, 3), Per_copy_FDR = signif(fit$FDR, 3),
                    Transcript_log2FC = round(efit$Log2FC, 3), Transcript_FDR = signif(efit$FDR, 3),
                    n.comp = fit$n.comp, n.ref = fit$n.ref, stringsAsFactors = FALSE);
  res <- res[order(fit$P_value), , drop = FALSE]; rownames(res) <- NULL;
  # strata left out by the strict rule: transcripts of the feature in the species without its gene in that sample
  no.dna <- rowSums(sp$expr > 0 & sp$gene <= 0);
  red <- .mmp_species_redundancy(sp, md, var, comp, ref, covars, num, block, min.n, plvl, mbSetObj);
  out <- res; out$Taxon <- NULL;
  names(out) <- c("Feature", "Name", "Species", "Share of the feature's transcripts (%)", "Share of the feature's genes (%)", "Class",
                  "Gene abundance log2FC", "Gene abundance FDR", "Per-copy log2FC (transcript/gene)", "Per-copy FDR",
                  "Transcript log2FC", "Transcript FDR", paste0("Samples with a ratio (", comp, ")"), paste0("Samples with a ratio (", ref, ")"));
  utils::write.csv(out, "expression_species.csv", row.names = FALSE);
  if(!is.null(red)) utils::write.csv(red$table, "expression_species_redundancy.csv", row.names = FALSE) else unlink("expression_species_redundancy.csv");
  uncl <- grepl(.mmp_unclassified, sp$taxon, ignore.case = TRUE);
  pct.uncl <- function(m) round(100 * sum(m[uncl, ]) / max(sum(m), 1e-12), 1);
  cp <- .mmp_coupling(gfit$Log2FC, fit$Log2FC, r$expr[keys, , drop = FALSE], r$gene[keys, , drop = FALSE]);
  opp <- sum(res$Gene_FDR < plvl & res$Gene_log2FC < 0 & res$Per_copy_FDR < plvl & res$Per_copy_log2FC > 0, na.rm = TRUE) +
         sum(res$Gene_FDR < plvl & res$Gene_log2FC > 0 & res$Per_copy_FDR < plvl & res$Per_copy_log2FC < 0, na.rm = TRUE);
  mbSetObj$analSet$mmp.species <- list(res = res, red = red, var = var, comp = comp, ref = ref, group = md[[var]], plvl = plvl,
                                       sp = sp, r = r, omics = mbSetObj$micOmics, block.mode = attr(fit, "block.mode"));
  .set.mbSetObj(mbSetObj);
  sig <- res$Class != "No change";
  c(strata = nrow(sp$expr), features = length(unique(sp$feature)), species = length(unique(sp$taxon[!uncl])), tested = nrow(res),
    rare = r$n.rare, changed = sum(sig), carriers = sum(res$Class %in% c("More carriers", "Fewer carriers")),
    percopy = sum(res$Class %in% c("More use per copy", "Less use per copy")),
    both = sum(res$Class %in% c("Carriers and use per copy", "Opposing", "Buffered")),
    indet = sum(res$Class == "Indeterminate"),
    no.dna = sum(no.dna > 0), uncl.expr = pct.uncl(sp$expr), uncl.gene = pct.uncl(sp$gene),
    red.tested = if(is.null(red)) 0 else nrow(red$table), red.excluded = if(is.null(red)) 0 else red$excluded,
    red.pot = if(is.null(red)) 0 else sum(red$table$Potential_FDR < plvl, na.rm = TRUE),
    red.real = if(is.null(red)) 0 else sum(red$table$Realized_FDR < plvl, na.rm = TRUE),
    blocking = .mmp_block_label[[attr(fit, "block.mode")]],
    coupling = cp[["cor"]], slope = cp[["slope"]], mirrored = opp);
}

# "g__Bacteroides.s__Bacteroides_ovatus" -> "Bacteroides ovatus"; other labels as given
.mmp_taxon_label <- function(tax){
  out <- ifelse(grepl("s__", tax), sub("^.*s__", "", tax), sub("^.*g__", "", tax));
  gsub("_", " ", out);
}

# Effective number of contributing species (Hill number of order 2) per feature and sample
.mmp_hill2 <- function(m, feature){
  idx <- split(seq_len(nrow(m)), feature);
  out <- t(vapply(idx, function(i){
    v <- m[i, , drop = FALSE]; tot <- colSums(v);
    p <- sweep(v, 2, ifelse(tot > 0, tot, NA), "/");
    1 / colSums(p^2);
  }, numeric(ncol(m))));
  if(ncol(m) == 1) out <- t(out);
  dimnames(out) <- list(names(idx), colnames(m));
  out;
}

.mmp_species_redundancy <- function(sp, md, var, comp, ref, covars, num, block, min.n, plvl, mbSetObj){
  uncl <- grepl(.mmp_unclassified, sp$taxon, ignore.case = TRUE);
  # Franzosa et al. 2018: leave out a feature more than 25% unclassified (metagenome) in more than 25% of samples
  tot <- rowsum(sp$gene, sp$feature); un <- rowsum(sp$gene * uncl, sp$feature);
  frac <- un / ifelse(tot > 0, tot, NA);
  bad <- rowMeans(frac > 0.25, na.rm = TRUE) > 0.25;
  bad[is.na(bad)] <- TRUE;
  keep <- !uncl & !sp$feature %in% rownames(tot)[bad];
  if(sum(keep) < 2) return(NULL);
  f <- sp$feature[keep];
  hp <- .mmp_hill2(sp$gene[keep, , drop = FALSE], f); hr <- .mmp_hill2(sp$expr[keep, , drop = FALSE], f);
  n.sp <- tapply(rowSums(sp$gene[keep, , drop = FALSE]) > 0, f, sum);   # species with gene copies of the feature
  ok <- rownames(hp)[n.sp[rownames(hp)] >= 2];      # a single carrier has nothing to compare
  if(length(ok) < 2) return(NULL);
  test <- function(h){
    y <- log2(h[ok, , drop = FALSE]); y[!is.finite(y)] <- NA;
    vary <- apply(y, 1, function(x) isTRUE(stats::var(x, na.rm = TRUE) > 0));
    out <- data.frame(Log2FC = rep(NA_real_, length(ok)), FDR = NA_real_, row.names = ok);
    f <- tryCatch(.mmp_limma(y[vary, , drop = FALSE], md, var, comp, ref, TRUE, covars, num, block, min.n), error = function(e) NULL);
    if(!is.null(f)) out[rownames(f), ] <- data.frame(f$Log2FC, f$FDR);
    out;
  };
  tp <- test(hp); tr <- test(hr);
  g <- md[[var]];
  mean.in <- function(h, grp) rowMeans(h[ok, which(g == grp), drop = FALSE], na.rm = TRUE);
  tab <- data.frame(Feature = ok, Name = .mmp_ko_names(ok, mbSetObj), Species_with_gene = as.integer(n.sp[ok]),
                    Potential_comp = round(mean.in(hp, comp), 2), Potential_ref = round(mean.in(hp, ref), 2),
                    Potential_log2FC = round(tp$Log2FC, 3), Potential_FDR = signif(tp$FDR, 3),
                    Realized_comp = round(mean.in(hr, comp), 2), Realized_ref = round(mean.in(hr, ref), 2),
                    Realized_log2FC = round(tr$Log2FC, 3), Realized_FDR = signif(tr$FDR, 3),
                    Realized_of_potential = round(rowMeans(hr[ok, , drop = FALSE] / hp[ok, , drop = FALSE], na.rm = TRUE), 2),
                    stringsAsFactors = FALSE);
  tab <- tab[order(pmin(tab$Potential_FDR, tab$Realized_FDR), na.last = TRUE), , drop = FALSE]; rownames(tab) <- NULL;
  list(table = tab, excluded = sum(bad), hill = list(potential = hp[ok, , drop = FALSE], realized = hr[ok, , drop = FALSE]));
}

#' The species table, as text, for the page
MMPExprSpeciesTable <- function(mbSetObj = NA, n = 1000L, feature = ""){
  x <- .get.mbSetObj(mbSetObj)$analSet$mmp.species;
  if(is.null(x)) stop("Run the species analysis first.", call. = FALSE);
  d <- x$res; if(nzchar(feature)) d <- d[d$Feature == feature, , drop = FALSE];
  d <- utils::head(d, n);
  f <- function(v) ifelse(is.na(v), "", formatC(v, format = "f", digits = 2));
  p <- function(v) ifelse(is.na(v), "", format(signif(v, 3), trim = TRUE));
  data.frame(ko = d$Feature, name = d$Name, species = d$Species, eshare = as.character(d$Transcript_share), gshare = as.character(d$Gene_share),
             class = d$Class, gfc = f(d$Gene_log2FC), gfdr = p(d$Gene_FDR), fc = f(d$Per_copy_log2FC), fdr = p(d$Per_copy_FDR),
             efc = f(d$Transcript_log2FC), efdr = p(d$Transcript_FDR), n = paste0(d$n.comp, " / ", d$n.ref), stringsAsFactors = FALSE);
}

#' The redundancy table, as text, for the page
MMPExprRedundancyTable <- function(mbSetObj = NA, n = 1000L){
  x <- .get.mbSetObj(mbSetObj)$analSet$mmp.species;
  if(is.null(x) || is.null(x$red)) return(data.frame(ko = character(), name = character(), nsp = character(), pot = character(), potfdr = character(),
                                                     real = character(), realfdr = character(), ratio = character(), stringsAsFactors = FALSE));
  d <- utils::head(x$red$table, n);
  p <- function(v) ifelse(is.na(v), "", format(signif(v, 3), trim = TRUE));
  data.frame(ko = d$Feature, name = d$Name, nsp = as.character(d$Species_with_gene),
             pot = paste0(d$Potential_comp, " / ", d$Potential_ref), potfdr = p(d$Potential_FDR),
             real = paste0(d$Realized_comp, " / ", d$Realized_ref), realfdr = p(d$Realized_FDR),
             ratio = ifelse(is.finite(d$Realized_of_potential), as.character(d$Realized_of_potential), ""), stringsAsFactors = FALSE);
}

#' One feature: mean share of its genes and transcripts by species in each group (top species, the rest pooled)
MMPPlotSpeciesFeature <- function(mbSetObj = NA, feature, imgName, format = "png", dpi = 72, top = 8L){
  x <- .get.mbSetObj(mbSetObj)$analSet$mmp.species;
  if(is.null(x)) stop("Run the species analysis first.", call. = FALSE);
  sp <- x$sp; i <- which(sp$feature == feature);
  if(!length(i)) stop(feature, " has no species-stratified rows.", call. = FALSE);
  g <- x$group; lab <- .mmp_taxon_label(sp$taxon[i]);
  one <- function(m, layer){
    v <- m[i, , drop = FALSE]; p <- sweep(v, 2, ifelse(colSums(v) > 0, colSums(v), NA), "/");
    do.call(rbind, lapply(c(x$ref, x$comp), function(grp) data.frame(layer = layer, group = grp, species = lab,
                                                                     share = rowMeans(p[, which(g == grp), drop = FALSE], na.rm = TRUE))));
  };
  d <- rbind(one(sp$gene, "Genes (metagenome)"), one(sp$expr, if(identical(x$omics, "metaproteome")) "Protein" else "Transcripts"));
  d$share[is.na(d$share)] <- 0;
  rank <- names(sort(tapply(d$share, d$species, sum), decreasing = TRUE));
  top.sp <- setdiff(rank, "unclassified")[seq_len(min(top, sum(rank != "unclassified")))];
  d$species <- ifelse(d$species %in% top.sp | d$species == "unclassified", d$species, "Other species");
  d <- stats::aggregate(share ~ layer + group + species, d, sum);
  d$species <- factor(d$species, levels = c(top.sp, "Other species", "unclassified"));
  d$group <- factor(d$group, levels = c(x$ref, x$comp));
  pal <- c(grDevices::hcl.colors(length(top.sp), "Dark 3"), "grey70", "grey88");
  ttl <- paste(feature, .mmp_ko_names(feature, NULL));
  plt <- ggplot2::ggplot(d, ggplot2::aes(x = group, y = 100 * share, fill = species)) + ggplot2::geom_col(width = 0.7) +
    ggplot2::facet_wrap(~ layer) + ggplot2::scale_fill_manual(values = stats::setNames(pal, levels(d$species)), drop = FALSE) +
    ggplot2::labs(x = NULL, y = "Mean share of the feature (%)", fill = "Species", title = ttl) + ggplot2::theme_bw(base_size = 11);
  .mmp_device(imgName, format, dpi, 8, 4.5); print(plt); grDevices::dev.off();
  invisible(imgName);
}

######################### function profile: one module or pathway, sample by sample #########################
# A descriptive view of one set from the module and pathway table, opened after its camera test. Per sample: the median
# over the set's members of log2 gene share (carriers), of log2 expression share (total) and of expression per gene copy;
# the number of members whose gene is present; and the number of features detected in that sample, because detection in
# sparse metatranscriptomes follows sequencing depth. A sample in which no member gene is present has no per-copy value
# ("absent"), not a zero. With species-stratified tables, the species' shares of the set's gene copies and of its
# transcripts are shown side by side (Franzosa et al. 2014, PNAS 111:E2329; Lloyd-Price et al. 2019, Nature 569:655),
# unclassified included. No new test is run here: the set's tests are those of the table.

.mmp_set_lookup <- function(mbSetObj, x, set){
  ids <- rownames(x$r$ratio);
  cols <- .mmp_set_collections(.mmp_idtype(mbSetObj), ids);
  for(cn in names(cols)){
    if(set %in% names(cols[[cn]]$sets)){
      m <- intersect(cols[[cn]]$sets[[set]], ids);
      nm <- unname(cols[[cn]]$names[set]);
      return(list(members = m, name = if(is.null(nm) || is.na(nm)) "" else nm, collection = cn));
    }
  }
  stop("Set not found among the tested features: ", set, call. = FALSE);
}

# the stored grouping, by sample (named, or in the column order of the ratio matrix)
.mmp_group_of <- function(x, smp){
  g <- x$group;
  if(is.null(names(g))) names(g) <- colnames(x$r$ratio)[seq_along(g)];
  unname(g[smp]);
}
.mmp_set_persample <- function(mbSetObj, x, members){
  smp <- colnames(x$r$ratio);
  med <- function(m) apply(m[members, smp, drop = FALSE], 2, function(v) if(all(is.na(v))) NA_real_ else stats::median(v, na.rm = TRUE));
  present <- colSums(!is.na(x$r$gene[members, smp, drop = FALSE]));
  raw <- mbSetObj$dataSet$data.orig[, smp, drop = FALSE];
  detected <- if(isTRUE(.is.normalized.input(mbSetObj))) colSums(!is.na(raw)) else colSums(!is.na(raw) & raw > 0);   # log-scale uploads: detected = not missing
  data.frame(sample = smp, group = .mmp_group_of(x, smp), gene = med(x$r$gene), expr = med(x$r$expr),
             ratio = ifelse(present > 0, med(x$r$ratio), NA_real_), present = present, detected = detected, stringsAsFactors = FALSE);
}

.mmp_set_species <- function(mbSetObj, x, members, smp){
  if(is.null(mbSetObj$dataSet$mmp.strat.expr) || is.null(mbSetObj$dataSet$mmp.strat.gene)) return(NULL);
  sp <- tryCatch(.mmp_strat_pair(mbSetObj, smp), error = function(e) NULL);
  if(is.null(sp)) return(NULL);
  i <- which(sp$feature %in% members); if(!length(i)) return(NULL);
  lab <- .mmp_taxon_label(sp$taxon[i]);
  sh <- function(m){ v <- rowsum(m[i, , drop = FALSE], lab); sweep(v, 2, ifelse(colSums(v) > 0, colSums(v), NA), "/") };
  list(gene = sh(sp$gene), expr = sh(sp$expr), smp = sp$smp);
}

#' Function profile of one set: text for the page
MMPExprSetProfile <- function(mbSetObj = NA, set){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  x <- .mmp_expr_result(mbSetObj);
  s <- .mmp_set_lookup(mbSetObj, x, set);
  d <- .mmp_set_persample(mbSetObj, x, s$members);
  ok <- is.finite(d$ratio);
  dc <- if(sum(ok) >= 10) round(suppressWarnings(stats::cor(d$ratio[ok], d$detected[ok], method = "spearman")), 2) else NA;
  out <- c(set = set, name = s$name, collection = s$collection, members = length(s$members), samples = nrow(d),
           absent = sum(d$present == 0), depth.cor = dc, carrier = "", user = "", uncl.gene = "", uncl.expr = "");
  spx <- .mmp_set_species(mbSetObj, x, s$members, d$sample);
  if(!is.null(spx)){
    m <- function(p){ r <- rowMeans(p, na.rm = TRUE); r <- r[!grepl(.mmp_unclassified, names(r), ignore.case = TRUE)]; if(length(r)) names(r)[which.max(r)] else "" };
    u <- function(p){ k <- grepl(.mmp_unclassified, rownames(p), ignore.case = TRUE); if(any(k)) round(100 * mean(colSums(p[k, , drop = FALSE]), na.rm = TRUE), 1) else 0 };
    out[c("carrier", "user", "uncl.gene", "uncl.expr")] <- c(m(spx$gene), m(spx$expr), u(spx$gene), u(spx$expr));
  }
  out;
}

#' Function profile of one set: the figure
MMPPlotSetProfile <- function(mbSetObj = NA, set, imgName, format = "png", dpi = 72, top = 8L){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  x <- .mmp_expr_result(mbSetObj);
  s <- .mmp_set_lookup(mbSetObj, x, set);
  d <- .mmp_set_persample(mbSetObj, x, s$members);
  noun <- if(.mmp_omics_noun(x$omics) == "protein") "Protein" else "Transcript";
  trend <- identical(x$design, "trend");
  if(!trend){
    d <- d[d$group %in% c(x$comp, x$ref), , drop = FALSE];
    d$group <- factor(d$group, levels = c(x$ref, x$comp));
  }
  pal <- stats::setNames(c("#0072B2", "#D55E00"), c(x$ref, x$comp));
  pan <- c("Carriers: gene share", paste0(noun, " share (total)"), paste0(noun, " per gene copy"));
  long <- data.frame(sample = rep(d$sample, 3), group = rep(d$group, 3), panel = factor(rep(pan, each = nrow(d)), levels = pan),
                     value = c(d$gene, d$expr, d$ratio));
  long <- long[!is.na(long$value), , drop = FALSE];
  if(trend){
    p1 <- ggplot2::ggplot(long, ggplot2::aes(x = group, y = value)) + ggplot2::geom_point(colour = "#0072B2", alpha = 0.6) +
      ggplot2::geom_smooth(method = "lm", formula = y ~ x, colour = "#D55E00") + ggplot2::labs(x = x$var);
  }else{
    p1 <- ggplot2::ggplot(long, ggplot2::aes(x = group, y = value, colour = group)) + ggplot2::geom_boxplot(outlier.shape = NA, fill = NA) +
      ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.12, height = 0, seed = 1), alpha = 0.6) +
      ggplot2::scale_colour_manual(values = pal, guide = "none") + ggplot2::labs(x = NULL);
  }
  absent <- sum(d$present == 0);
  p1 <- p1 + ggplot2::facet_wrap(~ panel, scales = "free_y") + ggplot2::theme_bw(base_size = 11) +
    ggplot2::labs(y = "log2, median over members",
                  title = trimws(paste(set, s$name)),
                  subtitle = paste0(length(s$members), " members tested; ", nrow(d), " samples",
                                    if(absent) paste0("; ", absent, " without any member gene (no per-copy value)") else ""));
  dd <- d[is.finite(d$ratio), , drop = FALSE];
  p2 <- ggplot2::ggplot(dd, ggplot2::aes(x = detected, y = ratio)) +
    (if(trend) ggplot2::geom_point(colour = "#0072B2", alpha = 0.6) else ggplot2::geom_point(ggplot2::aes(colour = group), alpha = 0.6)) +
    (if(!trend) ggplot2::scale_colour_manual(values = pal, name = NULL) else NULL) +
    ggplot2::geom_smooth(method = "loess", formula = y ~ x, colour = "grey30", se = FALSE, linewidth = 0.6) +
    ggplot2::labs(x = paste0("Features detected in the sample (", tolower(noun), "s)"), y = paste0(noun, " per gene copy"),
                  title = "Does it follow depth?") + ggplot2::theme_bw(base_size = 11) + ggplot2::theme(legend.position = "bottom");
  p3 <- ggplot2::ggplot(d, ggplot2::aes(x = group, y = present)) +
    (if(trend) ggplot2::geom_point(colour = "#0072B2", alpha = 0.6) else ggplot2::geom_boxplot(ggplot2::aes(colour = group), outlier.shape = NA, fill = NA)) +
    (if(!trend) ggplot2::geom_point(ggplot2::aes(colour = group), position = ggplot2::position_jitter(width = 0.12, height = 0.1, seed = 1), alpha = 0.6) else NULL) +
    (if(!trend) ggplot2::scale_colour_manual(values = pal, guide = "none") else NULL) +
    ggplot2::labs(x = if(trend) x$var else NULL, y = "Members with the gene present", title = "How complete is it?") +
    ggplot2::theme_bw(base_size = 11);
  grobs <- list(ggplot2::ggplotGrob(p1), gridExtra::arrangeGrob(ggplot2::ggplotGrob(p2), ggplot2::ggplotGrob(p3), ncol = 2));
  heights <- c(4.2, 3.6);
  spx <- if(trend) NULL else .mmp_set_species(mbSetObj, x, s$members, d$sample);
  if(!is.null(spx)){
    g <- .mmp_group_of(x, spx$smp);
    one <- function(p, layer) do.call(rbind, lapply(c(x$ref, x$comp), function(grp){
      k <- which(g == grp); if(!length(k)) return(NULL);
      data.frame(layer = layer, group = grp, species = rownames(p), share = rowMeans(p[, k, drop = FALSE], na.rm = TRUE)) }));
    sd <- rbind(one(spx$gene, "Gene copies (carriers)"), one(spx$expr, paste0(noun, "s (users)")));
    sd$share[!is.finite(sd$share)] <- 0;
    rank <- names(sort(tapply(sd$share, sd$species, sum), decreasing = TRUE));
    unc <- grepl(.mmp_unclassified, rank, ignore.case = TRUE);
    top.sp <- utils::head(rank[!unc], top);
    sd$species <- ifelse(sd$species %in% top.sp, sd$species, ifelse(grepl(.mmp_unclassified, sd$species, ignore.case = TRUE), "unclassified", "Other species"));
    sd <- stats::aggregate(share ~ layer + group + species, sd, sum);
    sd$species <- factor(sd$species, levels = c(top.sp, "Other species", "unclassified"));
    sd$group <- factor(sd$group, levels = c(x$ref, x$comp));
    spal <- c(grDevices::hcl.colors(length(top.sp), "Dark 3"), "grey70", "grey88");
    p4 <- ggplot2::ggplot(sd, ggplot2::aes(x = group, y = 100 * share, fill = species)) + ggplot2::geom_col(width = 0.7) +
      ggplot2::facet_wrap(~ layer) + ggplot2::scale_fill_manual(values = stats::setNames(spal, levels(sd$species)), drop = FALSE) +
      ggplot2::labs(x = NULL, y = "Mean share of the set (%)", fill = "Species", title = "Who carries it, and who uses it?") +
      ggplot2::theme_bw(base_size = 11);
    grobs <- c(grobs, list(ggplot2::ggplotGrob(p4)));
    heights <- c(heights, 3.8);
  }
  .mmp_device(imgName, format, dpi, 9.5, sum(heights));
  on.exit(grDevices::dev.off(), add = TRUE);
  gridExtra::grid.arrange(grobs = grobs, ncol = 1, heights = heights);
  "OK";
}
