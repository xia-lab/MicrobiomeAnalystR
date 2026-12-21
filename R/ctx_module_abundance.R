#'Species-Resolved Function Profiling, Module 7 "Module abundance": Stacked bar
#'@description PLAN_3.0_species-resolved-shotgun-modules.md line 148 ("stacked bars of modules by
#'type (KEGG, GMM, GBM)"). The page Secure/analysis/moduleabundance/stacked_bar.xhtml is a copy of
#'composition/taxa_abundance.xhtml and draws with the same Marker Data Profiling functions
#'(PlotTaxaAundanceBar, PlotTaxaAbundanceBarSamGrp, PlotSampleTaxaAundanceBar, PlotTaxaAbundanceArea
#'in mdp_utils.R). Those read mbSet$dataSet$filt.data and the tax/sample tables of proc.phyobj.
#'ModuleAbundanceDo gives them the filtered module table of one module type, with "Module" as the
#'only rank, runs the call, and puts the session's mbSet back whatever happens.

# Module type of each feature ID. Meteor2: KEGG modules M00001, gut metabolic modules (GMM) MF0001,
# gut-brain modules (GBM) MGB001. Any other ID (HUMAnN MetaCyc pathways) is one type.
.ma.types <- function(ids) {
  ifelse(grepl("^MGB[0-9]", ids), "GBM",
         ifelse(grepl("^MF[0-9]", ids), "GMM",
                ifelse(grepl("^M[0-9]", ids), "KEGG", "Pathway")));
}

.ma.filt <- function() {
  filt <- mbSet$dataSet$filt.data;
  if (is.null(filt)) stop("The module table has not been filtered yet. Please run Data Filtering first.", call. = FALSE);
  as.matrix(as.data.frame(as(filt, "matrix"), check.names = FALSE));
}

# Module labels (Khoi review 2026-12-12): "ID | name" from the Meteor2 module definitions bundled with
# the app (resources/data/meteor2_modules_definition.tsv: id, type, name). On plots a label is cut at
# 40 characters (39 + "\u2026", same limit as the Module 8 pages); tables and downloads keep the full label.
# IDs not in that file (e.g. HUMAnN pathways) keep their ID, also cut at 40 on plots.
.ma.names <- function(ids, full = FALSE) {
  out <- ids;
  f <- paste0(rpath, "data/meteor2_modules_definition.tsv");
  d <- if (file.exists(f)) tryCatch(read.delim(f, colClasses = "character", check.names = FALSE, quote = ""), error = function(e) NULL) else NULL;
  if (!is.null(d) && all(c("id", "name") %in% colnames(d))) {
    nm <- trimws(d$name[match(ids, d$id)]);
    ok <- !is.na(nm) & nzchar(nm);
    out[ok] <- paste0(ids[ok], " | ", nm[ok]);
  }
  if (full) out else .sr.cut.label(out);
}

#'Module types present in the filtered table, in a fixed order
GetModuleAbundanceTypes <- function() {
  t <- unique(.ma.types(rownames(.ma.filt())));
  c("KEGG", "GMM", "GBM", "Pathway")[c("KEGG", "GMM", "GBM", "Pathway") %in% t];
}

#'Runs one Stacked bar call on the modules of one type
#'@param mtype "KEGG", "GMM", "GBM" or "Pathway"
#'@param call the PlotTaxa... call; it is evaluated only after the module dataset is in place
#'@param pct "Merge the lowest pct % by mean abundance into Others" (Khoi review 2026-12-12)
ModuleAbundanceDo <- function(mtype, call, pct = 10) {
  if (!exists("PlotTaxaAundanceBar", mode = "function")) .load.scripts.on.demand("mdp_utils.Rc");
  suppressMessages(library(phyloseq));
  saved <- mbSet;
  filt <- .ma.filt();
  keep <- .ma.types(rownames(filt)) == mtype;
  if (sum(keep) < 2) stop(paste0("Fewer than two ", mtype, " modules remain after filtering."), call. = FALSE);
  filt <- filt[keep, , drop = FALSE];
  smpl <- saved$dataSet$sample_data;
  if (inherits(smpl, "sample_data")) smpl <- as(smpl, "data.frame");
  filt <- filt[, colnames(filt) %in% rownames(smpl), drop = FALSE];
  tax <- matrix(.ma.names(rownames(filt)), ncol = 1, dimnames = list(rownames(filt), "Module"));
  ms <- saved;
  ms$module.type <- "mdp";
  ms$dataSet$filt.data <- filt;
  ms$dataSet$proc.phyobj <- phyloseq(otu_table(filt, taxa_are_rows = TRUE), tax_table(tax),
                                     sample_data(smpl[colnames(filt), , drop = FALSE]));
  on.exit({
    now <- mbSet;
    if (!is.null(now$imgSet)) saved$imgSet <- now$imgSet;   # keep the image record (report)
    assign("mbSet", saved, envir = .GlobalEnv);
  }, add = TRUE);
  assign("mbSet", ms, envir = .GlobalEnv);
  # Merge rule, top-N, the two fixed copies of Jeff's views and the plot size: .sr.run (below)
  res <- .sr.run(substitute(call), pct, parent.frame());
  # the Abundance Table download keeps the full module labels
  if (isTRUE(res == 1)) .sr.full.names("taxa_abund.csv", rownames(filt));
  res;
}

## ---------------------------------------------------------------- rules shared by our stacked bars and pie
## Khoi review 2026-12-12, for Composition (species), Pie chart, Module stacked bar and Contributors.
## Jeff's plot functions are not changed; the call is rewritten before it runs:
##  - "Merge the lowest X % by mean abundance into Others" replaces "Merging small taxa with counts < n"
##    (Total/Median menu removed). Jeff's own "merge" mode runs with a cut-off that falls between the
##    last merged and the first kept feature (ranking by total over the samples shown = by mean).
##  - "Number of top taxa = n": same, with the cut-off under the n-th feature, so exactly n features are
##    drawn plus Others (Jeff's "top" mode draws n-1 and leaves the n-th out of Others).
##  - plot size = the size Jeff's function gives its PNG (his w/h formula), legend on the right, Jeff's
##    fonts (Resistome overview look, CentenarianResults.html).

.sr.cut.label <- function(x, n = 40) {
  x <- as.character(x);
  long <- !is.na(x) & nchar(x) > n;
  # "\u2026" needs a UTF-8 R session (Rserve normally runs in one); otherwise three dots
  dots <- if (isTRUE(l10n_info()[["UTF-8"]])) "\u2026" else "...";
  x[long] <- paste0(substr(x[long], 1, n - 1), dots);
  x;
}

# total abundance of each name at taxalvl (same grouping as Jeff's functions), over the given samples
.sr.totals <- function(taxalvl, appendnm = "F", samples = NULL) {
  ms <- mbSet;
  d <- ms$dataSet$filt.data;
  if (inherits(d, "otu_table")) {
    m <- as(d, "matrix");
    if (!taxa_are_rows(d)) m <- t(m);
  } else {
    m <- as.matrix(d);
  }
  tax <- tax_table(ms$dataSet$proc.phyobj, errorIfNULL = FALSE);
  if (!is.null(tax)) m <- m[rownames(m) %in% rownames(tax), , drop = FALSE];
  if (!is.null(samples)) m <- m[, colnames(m) %in% samples, drop = FALSE];
  if (taxalvl == "OTU" || is.null(tax)) {
    nm <- rownames(m);
  } else {
    tt <- as(tax, "matrix");
    nm <- as.character(tt[rownames(m), taxalvl]);
    nm[is.na(nm) | nm == ""] <- "NA";
    if (identical(appendnm, "T")) {
      i <- which(colnames(tt) == taxalvl) - 1;
      if (length(i) == 1 && i > 0) {
        hi <- as.character(tt[rownames(m), i]);
        hi[is.na(hi) | hi == ""] <- "Not_Assigned";
        nm <- ifelse(hi == "Not_Assigned", nm, paste0(hi, "_", nm));
      }
    }
  }
  tapply(rowSums(m), nm, sum);
}

# cut-off for Jeff's "merge" mode: the lowest pct % of the features (or all but the top n) fall under it
.sr.cut <- function(tot, pct = NULL, top = NULL) {
  tot <- sort(tot[tot > 0]);
  n <- length(tot);
  if (n == 0) return(0);
  k <- if (!is.null(top)) n - as.integer(top) else floor(n * as.numeric(pct) / 100);
  if (k <= 0) return(tot[[1]] / 2);
  v <- tot[[min(k, n)]];
  above <- tot[tot > v];
  if (!length(above)) return(v * 2 + 1);
  (v + min(above)) / 2;
}

# rewrites Jeff's call (argument names from his function) to the merge rule / exact top n
.sr.rewrite <- function(cl, pct, env) {
  fn <- as.character(cl[[1]]);
  f <- get(fn, mode = "function");
  cl <- match.call(f, cl);
  a <- function(k) if (is.null(cl[[k]])) NULL else eval(cl[[k]], env);
  pie <- grepl("PieGraph$", fn);
  optk <- if (pie) "pietoptaxaopt" else "abunTopTaxaOpt";
  opt <- a(optk);
  app <- if (is.null(cl[["appendnm"]])) "F" else a("appendnm");
  samples <- NULL;
  if (fn == "PlotSampleTaxaAundanceBar") samples <- a("samplnm");
  if (fn == "PlotSamplePieGraph") samples <- a("smplnm");
  if (fn == "PlotGroupPieGraph") {
    sm <- as(sample_data(mbSet$dataSet$proc.phyobj), "data.frame");
    samples <- rownames(sm)[as.character(sm[[a("metadata")]]) == as.character(a("clslevel"))];
  }
  if (identical(opt, "bottom")) {
    cut <- .sr.cut(.sr.totals(a("taxalvl"), app, samples), pct = pct);
  } else if (identical(opt, "top") && !pie) {
    cut <- .sr.cut(.sr.totals(a("taxalvl"), app, samples), top = a("toptaxa"));
  } else {
    return(cl);                                  # pie "top n" already works in Jeff's code
  }
  cl[["feat_cnt"]] <- cut;
  cl[[optk]] <- "bottom";
  if ("calcmeth" %in% names(formals(f))) cl[["calcmeth"]] <- "sum";
  cl;
}

# runs one call with the rules above; bar.scale < 1 makes the bars thinner (Contributors: 0.7)
.sr.run <- function(cl, pct, env, bar.scale = 1, layout = TRUE, fixed.w = NULL) {
  if (!exists("PlotTaxaAundanceBar", mode = "function")) .load.scripts.on.demand("mdp_utils.Rc");
  fn <- if (is.call(cl)) as.character(cl[[1]]) else "";
  if (!fn %in% c("PlotTaxaAundanceBar", "PlotTaxaAbundanceBarSamGrp", "PlotSampleTaxaAundanceBar",
                 "PlotTaxaAbundanceArea", "PlotOverallPieGraph", "PlotGroupPieGraph", "PlotSamplePieGraph")) {
    return(eval(cl, env));
  }
  # plot labels cut at 40 characters (Khoi review 2026-12-13); tables/downloads get the full names back
  st <- .sr.short.begin();
  on.exit(.sr.short.end(st), add = TRUE);
  cl <- .sr.rewrite(cl, pct, env);
  # two of Jeff's views fail with these options; our copies (end of this file) run instead
  if (fn == "PlotSampleTaxaAundanceBar") cl[[1]] <- as.name(".ma.sample.bar");
  if (fn == "PlotTaxaAbundanceArea") cl[[1]] <- as.name(".ma.area");
  res <- eval(cl, env);
  if (layout && isTRUE(res == 1) && !grepl("PieGraph$", fn)) {
    img <- tryCatch(eval(cl[["barplotName"]], env), error = function(e) "");
    if (length(img) == 1 && nzchar(img))
      .sr.layout(img, bar.scale, fit = fn %in% c("PlotTaxaAundanceBar", "PlotTaxaAbundanceArea"), fixed.w = fixed.w);
  }
  res;
}

#'Composition (species) stacked bar / area / pie with the rules above (srPlots bean)
#'@param pct "Merge the lowest pct % by mean abundance into Others"
#'@param call Jeff's call, as RDataUtils builds it
SrPlotDo <- function(pct, call) {
  if (!exists("PlotTaxaAundanceBar", mode = "function")) .load.scripts.on.demand("mdp_utils.Rc");
  suppressMessages(library(phyloseq));
  .sr.run(substitute(call), pct, parent.frame());
}

.sr.png.size <- function(png) {
  if (!file.exists(png)) return(NULL);
  b <- readBin(png, "raw", 24L);
  if (length(b) < 24L) return(NULL);
  u <- function(r) sum(as.integer(r) * 256^(3:0));
  c(w = u(b[17:20]), h = u(b[21:24]));
}

# plotly layout: width/height of Jeff's PNG (his formula), legend on the right, his fonts
# Khoi feedback #2/#4/#5/#7 (2026-12-14), views with one bar per sample (fit = TRUE): the plot keeps the
# size of the kingdom-level plot (Jeff's height for < 10 features, 630) whatever the number of features
# (the legend on the right scrolls), width = Jeff's rule on that height (830, or 630 + 7 px per sample
# above 50 samples); above 100 samples each bar is half as thick (3.5 px per sample) and the sample
# names are hidden. The PNG download keeps Jeff's size.
.sr.fit.samples <- function(x) {
  keys <- unlist(lapply(x$x$data, function(t) {
    if (is.null(t$x)) return(NULL);
    ax <- if (is.null(t$xaxis)) "x" else t$xaxis;
    v <- unlist(t$x);
    # Khoi round 5 #2/#4: Jeff's stacked bars arrive as filled scatter polygons (x = i - 0.12, i, i + 0.12),
    # which counted every sample three times; numeric positions are rounded to the sample index.
    if (is.numeric(v)) v <- round(v);
    paste(ax, v, sep = "\r");
  }));
  length(unique(keys));
}
.sr.layout <- function(img, bar.scale = 1, size = TRUE, fit = FALSE, fixed.w = NULL, dpi = if (exists("default.dpi")) default.dpi else 72) {
  json <- paste0(img, ".json");
  if (!file.exists(json) || !requireNamespace("jsonlite", quietly = TRUE)) return(invisible(FALSE));
  x <- tryCatch(jsonlite::fromJSON(json, simplifyVector = FALSE), error = function(e) NULL);
  if (is.null(x) || is.null(x$x$layout)) return(invisible(FALSE));
  px <- .sr.png.size(paste0(img, ".png"));
  L <- x$x$layout;
  if (size && !is.null(px)) {
    L$width <- round(px[["w"]] * 72 / dpi);
    L$height <- round(px[["h"]] * 72 / dpi);
  }
  if (size && fit) {
    n <- .sr.fit.samples(x);
    L$height <- 630;
    # Khoi round 5 #2/#4 (2026-12-15): above 100 samples the x-axis is 70% shorter than before
    # (QinN 237 samples: 3118 px -> ~940 px wide).
    L$width <- if (n > 100) round(630 + 1.3 * n) else if (n > 50) 630 + 7 * n else 830;
    # room for the y-axis title (it was cut in half)
    if (!is.null(L$margin$l)) L$margin$l <- max(L$margin$l, 70);
    if (!is.null(fixed.w)) L$width <- fixed.w;   # one width for any data (Contributors, Khoi round 3 #3)
    if (n > 100) {
      for (k in grep("^xaxis", names(L), value = TRUE)) L[[k]]$showticklabels <- FALSE;
    }
  }
  if (size && !is.null(L$legend)) {
    L$legend$orientation <- "v";
    L$legend$x <- 1.02; L$legend$xanchor <- "left";
    L$legend$y <- 1; L$legend$yanchor <- "top";
  }
  x$x$layout <- L;
  if (bar.scale != 1) {
    x$x$data <- lapply(x$x$data, function(t) {
      if (identical(t$type, "bar")) {
        w <- if (is.null(t$width)) 0.9 else unlist(t$width);
        t$width <- if (length(w) > 1) as.list(w * bar.scale) else w * bar.scale;
      }
      t;
    });
  }
  writeLines(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", digits = NA), json);
  invisible(TRUE);
}

# Khoi review 2026-12-13: names longer than 40 characters (e.g. Meteor2 species such as
# "Alphaproteobacteria RF32 CAG-239 CALXWF01 sp944391355") are cut on the plots. The taxonomy table of
# the session is swapped for one with cut names while Jeff's function runs and put back afterwards;
# two different names that would become the same get the ID of their first feature added.
.sr.short.begin <- function() {
  ms <- mbSet;
  tax <- tryCatch(tax_table(ms$dataSet$proc.phyobj, errorIfNULL = FALSE), error = function(e) NULL);
  if (is.null(tax)) return(NULL);
  tt <- as(tax, "matrix");
  map <- character(0);
  for (j in seq_len(ncol(tt))) {
    v <- as.character(tt[, j]);
    u <- unique(v[!is.na(v)]);
    if (!length(u)) next;
    sh <- .sr.cut.label(u);
    d <- sh %in% sh[duplicated(sh)] & sh != u;
    if (any(d)) sh[d] <- paste0(sh[d], " [", rownames(tt)[match(u[d], v)], "]");
    ch <- sh != u;
    if (!any(ch)) next;
    map[sh[ch]] <- u[ch];
    tt[, j] <- sh[match(v, u)];
  }
  if (!length(map)) return(NULL);
  tax_table(ms$dataSet$proc.phyobj) <- tax_table(tt);
  assign("mbSet", ms, envir = .GlobalEnv);
  list(full = tax, map = map);
}

.sr.short.end <- function(st) {
  if (is.null(st)) return(invisible(FALSE));
  ms <- mbSet;
  tax_table(ms$dataSet$proc.phyobj) <- st$full;
  if (!is.null(ms$dataSet$taxa_table)) ms$dataSet$taxa_table <- st$full;   # set by Jeff's pie functions
  assign("mbSet", ms, envir = .GlobalEnv);
  # Jeff's pie functions write names with "." replaced by " "
  map <- st$map; map2 <- map; names(map2) <- gsub("\\.", " ", names(map));
  map <- c(map, map2[!names(map2) %in% names(map)]);
  for (f in c("taxa_abund.csv", "piechart_abundances.csv")) {
    if (!file.exists(f)) next;
    d <- tryCatch(data.table::fread(f, header = TRUE, check.names = FALSE, colClasses = "character"), error = function(e) NULL);
    if (is.null(d) || ncol(d) < 1) next;
    v <- d[[1]]; i <- match(v, names(map));
    if (!any(!is.na(i))) next;
    v[!is.na(i)] <- unname(map[i[!is.na(i)]]);
    d[[1]] <- v;
    data.table::fwrite(d, f);
  }
  invisible(TRUE);
}

# puts the full labels back in a table written by Jeff's function (first column)
.sr.full.names <- function(file, ids) {
  if (!file.exists(file)) return(invisible(FALSE));
  d <- tryCatch(data.table::fread(file, header = TRUE, check.names = FALSE, colClasses = "character"),
                error = function(e) NULL);
  if (is.null(d) || ncol(d) < 1) return(invisible(FALSE));
  short <- .ma.names(ids); full <- .ma.names(ids, full = TRUE);
  v <- d[[1]];
  i <- match(v, short);
  v[!is.na(i)] <- full[i[!is.na(i)]];
  d[[1]] <- v;
  data.table::fwrite(d, file);
  invisible(TRUE);
}

## ---------------------------------------------------------------- copies of two MDP functions (mdp_utils.R)
## Copy of Jeff's PlotSampleTaxaAundanceBar, word for word except one line: the "Number of top taxa"
## option failed with "object 'top_data' not found". Used only by ModuleAbundanceDo.
.ma.sample.bar<-function(mbSetObj, barplotName, taxalvl, samplnm,
                                    imgOpt, feat_cnt, toptaxa, abunTopTaxaOpt, 
                                    appendnm, format="png", dpi=default.dpi){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  
  if(mbSetObj$module.type == "meta"){
    merged <- ov_qs_read("merged.data.qs");
    data <- subsetPhyloseqByDataset(mbSetObj, merged);
  }else{
    #using filtered data
    data <- mbSetObj$dataSet$filt.data;
  }
  if("matrix" %in% class(mbSetObj$dataSet$filt.data)){
    data<-otu_table(data, taxa_are_rows =TRUE);
  }
  
  sample_table <- sample_data(mbSetObj$dataSet$proc.phyobj, errorIfNULL=TRUE);
  data1 <- merge_phyloseq(data, tax_table(mbSetObj$dataSet$proc.phyobj), sample_table);
  
  yLbl <- "Actual Abundance";
  
  data <- as.matrix(otu_table(data1));
  data <- data[,samplnm,drop=FALSE];
  data <- t(data);
  data_tax <- tax_table(data1);
  
  #reshaping data
  if(taxalvl=="OTU"){
    taxa_nm <- as.matrix(colnames(data));
    rownames(taxa_nm) <- colnames(data);
    rownames(taxa_nm) <- sub("^X", "", rownames(taxa_nm))
  }else{
    
    taxa_nm <- as.character(data_tax[,taxalvl]);
    
    y <- which(is.na(taxa_nm)==TRUE);
    #converting NA values to unassigned
    taxa_nm[y] <- "Not_Assigned";
    
    if(appendnm=="T"){
      all_nm <- colnames(tax_table(data1));
      hg_nmindx <- which(all_nm==taxalvl)-1;
      
      if(hg_nmindx!=0){
        nma <- as.character(tax_table(data1)[,hg_nmindx]);
        y1 <- which(is.na(nma)==TRUE);
        nma[y1] <- "Not_Assigned";
        nm <- paste0(nma,"_",taxa_nm);
        ind <- which(nm=="Not_Assigned_Not_Assigned");
        nm[ind] <- "Not_Assigned";
        nm <- gsub("_Not_Assigned", "",nm, perl = TRUE);
        taxa_nm <- nm;
      }
    }
  }
  
  taxa_nm <- as.matrix(taxa_nm);
  
  if(appendnm=="T"){
    y <- which(grepl("Not_Assigned", taxa_nm))
  }else{
    y <- which(is.na(taxa_nm)==TRUE);
  }
  
  #converting NA values to unassigned; before order it to last position using ZZZ as its name
  taxa_nm[y] <- "ZZZ";
  colnames(data) <- taxa_nm[,1];
  nms <- colnames(data);
  data <- data %*% sapply(unique(nms),"==",nms);
  data <- data.frame(data,check.names=FALSE);
  data <- data[ , order(names(data))];
  indx <- which(colnames(data)=="ZZZ");
  colnames(data)[indx] <- "NA";
  
  if(abunTopTaxaOpt == "bottom"){
    ind <- which(colSums(data)>feat_cnt);
    ind1 <- which(colSums(data)<feat_cnt);
    
    if(length(ind)==0){
      AddErrMsg("All features have lower read count than given minimum count filter. Please lower the cut off for minimum count.");
      return(0);
    }
    
    if(length(ind1)>0){
      colnames(data)[ind1] <- "Others";
      data <- as.data.frame(t(rowsum(t(data),group = colnames(data))),check.names=FALSE);
    }
    
    if(imgOpt=="barnorm"){
      data <- as.data.frame(apply(data,1, function(x) x/sum(x)),check.names=FALSE);
      data <- as.data.frame(t(data),check.names=FALSE);
      yLbl <- "Relative Abundance";
    }
    
    feat_no<-ncol(data);
    fast.write(t(data), file="taxa_abund.csv");
    data$step <- factor(rownames(data));
    data <- reshape2::melt(data,id='step');
    data$step <- as.numeric(data$step);
    data <- data[order(data[,2]),];
    data <- data[,-1];
  } else {
    if(imgOpt=="barnorm"){
      data <- as.data.frame(apply(data,1, function(x) x/sum(x)),check.names=FALSE);
      data <- as.data.frame(t(data),check.names=FALSE);
      yLbl <- "Relative Abundance";
    }
    
    fast.write(t(data), file="taxa_abund.csv");
    data$step <- factor(rownames(data));
    data <- reshape2::melt(data,id='step');
    data$step <- as.numeric(data$step);
    data <- data[order(data[,2]),];
    data <- data[,-1];
    
    data <- data[which(data$value != 0), ]
    data$variable <- as.character(data$variable);
    data <- data[order(data$value, decreasing = TRUE), ];
    
    contain_notassign <- any(grepl('^NA$', data$variable));
    if(nrow(data) <= toptaxa){
      data <- data;
    } else {
      if (! contain_notassign){
        top_data <- head(data, n = toptaxa);   # fix: Jeff's version assigns data here and then reads an undefined top_data
        bottom_data <- tail(data, n = nrow(data) - toptaxa);
        other_data <- data.frame("variable" = "Others", 
                                 "value" = sum(bottom_data$value),check.names=FALSE);
        data <- rbind.data.frame(top_data, other_data);
      } else {
        if(nrow(data) == toptaxa + 1){
          data <- data;
        } else {
          not_assigned_data <- data[which(data$variable == "NA"), ];
          data <- data[which(data$variable != "NA"), ];
          top_data <- head(data, n = toptaxa);
          bottom_data <- tail(data, n = nrow(data) - toptaxa);
          other_data <- data.frame("variable" = "Others", 
                                   "value" = sum(bottom_data$value),check.names=FALSE);
          data <- rbind.data.frame(top_data, other_data, not_assigned_data);
        }
      }
    }
    feat_no<-nrow(data);
  }
  
  w<-600;
  
  if(feat_no < 3){
    w<-w;
  } else if (feat_no <5){
    w<-w+100;
  } else if (feat_no < 10){
    w<-w+200;
  } else if (feat_no < 20){
    w<-w+400;
  } else if (feat_no > 20){
    w<-w+500;
  }
  
  a <- feat_no;
  
  if(length(a)<50){
    h<-feat_no*50;
  }else{
    h<-feat_no*25;
  }
  
  #sorting by descending
  rdaName = paste(barplotName, ".rda", sep="");
  jsonName = paste(barplotName, ".json", sep="")
  barplotName = paste(barplotName, ".",format, sep="");
  mbSetObj$imgSet$stack<-barplotName;
  mbSetObj$imgSet$stackRda <-rdaName;
  mbSetObj$imgSet$stackType <- "sample";
  
  Cairo::Cairo(file=barplotName, unit="in", dpi=dpi, width=w/72, height=h/72, type=format, bg="white");
box <- ggplot(data, aes(x = reorder(variable, value), y = value)) +
  geom_bar(stat = "identity", width = 0.6, fill = "steelblue") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 0, vjust = 0.5)) +
  labs(y = yLbl, x = "") +                 # <- remove labs(fill = ...)
  coord_flip() +
  theme(panel.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none")
  print(box);
  dev.off();

  save(box,file=rdaName);
      box <- box + theme(plot.margin = ggplot2::margin(5.5, 5.5, 5.5, 5.5, unit = "pt"))

    p <- ggplotly_modified(box, tempfile_path = paste0(getwd(), "/temp_file4plotly"));

jsonlist <- RJSONIO::toJSON(p, pretty = T,force = TRUE,.na = "null");
sink(jsonName);
cat(jsonlist);
sink();

  mbSetObj$analSet$stack<-data;
  mbSetObj$analSet$stack.taxalvl<-taxalvl;
  mbSetObj$analSet$plot<-"Stacked Bar";
  return(.set.mbSetObj(mbSetObj));
}

## Copy of Jeff's PlotTaxaAbundanceArea, word for word except the facet line: "Group sums" failed with
## "breaks and labels are different lengths". Used only by ModuleAbundanceDo.
.ma.area<-function(mbSetObj, barplotName, viewOpt, taxalvl, metadata,
                                feat_cnt, colpalopt, calcmeth, toptaxa, abunTopTaxaOpt, 
                                appendnm=FALSE, format="png", dpi=default.dpi){

  mbSetObj <- .get.mbSetObj(mbSetObj);
  suppressMessages(library(viridis));
  
  if(mbSetObj$module.type == "meta"){
    if(viewOpt=="smpl_grp"){
      AddErrMsg("Taxa area can not be plotted for merged samples.");
      return(0);
    }
    data1 <- ov_qs_read("merged.data.raw.qs");
    data1 <- subsetPhyloseqByDataset(mbSetObj, data1);

    sample_table <- sample_data(data1);
    data <- as.data.frame(t(otu_table(data1)),check.names=FALSE);
  }else{
    #using filtered data
    data <- mbSetObj$dataSet$filt.data;
    if("matrix" %in% class(mbSetObj$dataSet$filt.data)){
      data <- otu_table(data,taxa_are_rows =TRUE);
    }
    sample_table <- sample_data(mbSetObj$dataSet$proc.phyobj, errorIfNULL=TRUE);
    data1 <- merge_phyloseq(data, tax_table(mbSetObj$dataSet$proc.phyobj), sample_table);
  }
  
  if(viewOpt=="smpl_grp"){
    data <- as.data.frame(t(otu_table(data1)),check.names=FALSE);
    data <- cbind(data,variable=data1@sam_data[[metadata]]);
    data <- aggregate(. ~variable,data,sum);
    gp_nm <- rownames(data)<-data[,1];
    data <- data[,-1];
    data <- data[order(rownames(data)),];
    clsLbl <- sort(unique(factor(data1@sam_data[[metadata]])));
    colvec <- NULL;
  }else {
    data <- data.frame(otu_table(data1),check.names=FALSE);
    
    # reorder data based on groups
    sam <- sample_data(data1);
    smpl_nm <- row.names(sam);
    
    if(metadata == "none"){
      sam$newnewnew <- rep("one", nrow(sam));
      metadata <- "newnewnew";
    }
    clsLbl <- factor(sam[[metadata]]);
    if(all(c(length(levels(clsLbl)) > 9, min(table(clsLbl)) < 3))){
      AddErrMsg("Too many facets to be displayed - please select a more meaningful facet option with at least 3 samples per group.");
      return(0);
    }
    ord.inx <- order(clsLbl);
    smpl_nm <- smpl_nm[ord.inx];
    clsLbl <- clsLbl[ord.inx];
    colvec <- as.numeric(clsLbl)+1;
    data <- t(data[,ord.inx]);
  }
  
  data_tax <- tax_table(data1);
  
  #reshaping data
  if(taxalvl=="OTU"){
    taxa_nm <- as.matrix(colnames(data));
    rownames(taxa_nm) <- colnames(data);
    rownames(taxa_nm) <- sub("^X", "", rownames(taxa_nm))
  }else{
    
    taxa_nm <- as.character(data_tax[,taxalvl]);
    
    y <- which(is.na(taxa_nm)==TRUE);
    #converting NA values to unassigned
    taxa_nm[y] <- "Not_Assigned";
    
    if(appendnm=="T"){
      all_nm <- colnames(tax_table(data1));
      hg_nmindx <- which(all_nm==taxalvl)-1;
      
      if(hg_nmindx!=0){
        nma <- as.character(tax_table(data1)[,hg_nmindx]);
        y1 <- which(is.na(nma)==TRUE);
        nma[y1] <- "Not_Assigned";
        nm <- paste0(nma,"_",taxa_nm);
        ind <- which(nm=="Not_Assigned_Not_Assigned");
        nm[ind] <- "Not_Assigned";
        nm <- gsub("_Not_Assigned", "",nm, perl = TRUE);
        taxa_nm <- nm;
      }
    }
  }
  
  taxa_nm <- as.matrix(taxa_nm);
  
  if(appendnm=="T"){
    y <- which(grepl("Not_Assigned", taxa_nm))
  }else{
    y <- which(is.na(taxa_nm)==TRUE);
  }
  
  #converting NA values to unassigned; before order it to last position using ZZZ as its name
  taxa_nm[y] <- "ZZZ";
  colnames(data) <- taxa_nm[,1];
  nms <- colnames(data);
  data <- as.matrix(data);
  data <- data %*% sapply(unique(nms),"==",nms);
  data <- data.frame(data,check.names=FALSE);
  data <- data[ ,order(names(data))];
  indx <- which(colnames(data)=="ZZZ");
  colnames(data)[indx] <- "NA";
  
  if(abunTopTaxaOpt == "top"){
    if(calcmeth=="sum"){
      feat_cnt <- sort(sapply(data, sum), decreasing = TRUE)[toptaxa];
    }else {
      feat_cnt <- sort(sapply(data, median), decreasing = TRUE)[toptaxa];
    }
  }  
  
  if(calcmeth=="sum"){
    ind<-which(colSums(data)>feat_cnt);
    ind1<-which(colSums(data)<feat_cnt);
  } else {
    dt<-apply(data,2,median);
    ind<-which(dt>feat_cnt);
    ind1<-which(dt<feat_cnt);
  }
  
  if(length(ind)==0){
    AddErrMsg("All features have lower read count than given minimum count filter. Please lower the cut off for minimum count.");
    return(0);
  }
  
  if(length(ind1)>0){
    colnames(data)[ind1] <- "Others";
    data<- as.data.frame(do.call(cbind, by(t(data),INDICES=names(data),FUN=colSums)),check.names=FALSE);
  }

  feat_no<-ncol(data);
  #adjust height according to number of legends
  h<-540;
  if(feat_no < 10){
    h<-h;
  } else if (feat_no < 20){
    h<-h+100;
  } else if (feat_no < 50){
    h<-h+200;
  } else if (feat_no < 100){
    h<-h+400;
  } else if (feat_no > 100){
    h<-h+500;
  }
  
  # width calculation
  #a <- nsamples(data1);
  a <- nrow(sample_table);
  min.w <- 540;
  if(length(a)<50){
    w <- a*35;
  }else{
    w <- a*25;
  }
  if(w < min.w){
    w <- min.w;
  }
  print(c(w,h))
  fast.write(t(data), file="taxa_abund.csv");
  data$facetOpt <- as.character(clsLbl);
  data$step <- factor(rownames(data), levels = rownames(data));
  data <- reshape2::melt(data,id=c('step', 'facetOpt'));
  data$step <- as.numeric(data$step);
  # data$sample <- data$step;
  data <- data[order(data[,3]),];
  data <- data[,-1];

  if(viewOpt=="smpl_grp"){
    data$step <- rep(1:length(gp_nm),feat_no);
    lbl <- gp_nm;
  }else {
    data$step <- rep(1:a,feat_no);
    lbl <- smpl_nm;
  }
  
  tmp_df <- aggregate(data$value, by=list(data$variable), FUN=mean)
  var_level <- tmp_df[order(tmp_df$x, decreasing = TRUE), ][[1]]
  data$variable <- factor(data$variable,
                          levels = var_level) # change the factor level of taxa
  levels(data$variable) <- sub("^X", "", levels(data$variable)) 
  
  
  data$facetOpt <- factor(data$facetOpt,levels=(unique(data$facetOpt)) )
  
  #color schema
  color_var <- levels(factor(data$variable));
  x <- length(color_var);
  if(colpalopt=="grad"){
    indx <- which(color_var=="NA");
    #color schema for ggplot
    x.colors <- hcl(h=seq(15,375,length=(x+1)),l=65,c=100)[1:x];
    x.colors[indx] <- "#666666";
  }else if (colpalopt=="cont21"){
    x.colors <- rep(custom_col21,length.out=x);
  }else if (colpalopt=="cont28"){
    x.colors <- rep(custom_final28,length.out=x);
  }else {
    x.colors <- rep(custom_col42,length.out=x);
  }
  
  jsonName = paste(barplotName, ".json", sep="");
  rdaName = paste(barplotName, ".rda", sep="");
  barplotName = paste(barplotName, ".",format, sep="");
  mbSetObj$imgSet$stack <- barplotName;
  mbSetObj$imgSet$stackRda <-rdaName;
  mbSetObj$imgSet$stackType <- "area";
 
  Cairo::Cairo(file=barplotName, unit="in", dpi=dpi, width=min(w,1000)/72, height=h/72, type=format, bg="white");
  
  box <- ggplot(data,aes(x=step,y=value)) + theme_bw() +
    theme(axis.text.x = element_text(angle = 90, hjust =1,vjust=0.5)) +
    geom_area(aes(fill=variable), position='fill') +
    scale_x_continuous(breaks=seq(1,length(unique(data$step)),1),labels=lbl) +
    labs(y="Relative abundance",x="",fill=taxalvl) +
    theme(legend.position="bottom",legend.box = "vertical") +
    theme(axis.text.x = element_text(colour="black"),axis.title.x=element_blank());
  # fix: Group sums has one point per group, so one facet per group drew nothing and broke the
  # x labels ("breaks and labels are different lengths"); groups now share one x axis.
  if(viewOpt != "smpl_grp") box <- box + facet_grid(~ facetOpt, space = "free", scales = "free");
  
  if(colpalopt=="set3"){
    cols.needed <- length(unique(data$variable))
    if(cols.needed > 12){
      col.func <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(12, "Set3"))
      box <- box + scale_fill_manual(values=col.func(cols.needed),
                                     guide = guide_legend(direction = "horizontal",
                                                          ncol = 5))
    } else {
      box <- box + scale_fill_brewer(palette = "Set3",
                                     guide = guide_legend(direction = "horizontal",
                                                          ncol = 5))
    }
  }else if(colpalopt=="viridis"){
    box <- box + viridis::scale_fill_viridis(discrete=TRUE)
  }else if(colpalopt %in% c("magma","plasma","inferno")){
    box <- box + viridis::scale_fill_viridis(option=colpalopt, discrete=TRUE)
  }else{
    box <- box + scale_fill_manual(values=c(x.colors))
  }
  
  if(metadata == "newnewnew"){
    box <- box + theme(strip.text.x = element_blank())
  }
  if(mbSetObj$module.type == "meta"){
    #box <- box + facet_grid(. ~ dataset  , scales = "free", space = "free");
  }
  
  print(box);
  dev.off();
  # for plotly
    box <- box + theme(plot.margin = ggplot2::margin(5.5, 5.5, 5.5, 5.5, unit = "pt"))

  save(box,file=rdaName);
    p <- ggplotly_modified(box, tempfile_path = paste0(getwd(), "/temp_file4plotly"));

 narm <- p[["x"]][["data"]]
   for(i in 1:length(narm)){
      narm[[i]]$y[is.na(narm[[i]]$y)]=0;
   }
   p[["x"]][["data"]] <- narm

jsonlist <- RJSONIO::toJSON(p, pretty = T,force = TRUE,.na = "null");
sink(jsonName);
cat(jsonlist);
sink();
  mbSetObj$analSet$stack<-data;
  mbSetObj$analSet$stack.taxalvl<-taxalvl;
  mbSetObj$analSet$plot<-"Stacked Area";
  
  return(.set.mbSetObj(mbSetObj));
  
}
