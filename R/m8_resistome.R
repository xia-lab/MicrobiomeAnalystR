##################################################
## R script for MicrobiomeAnalyst
## Module 8: Resistome & CAZyme Profiling (Species-Resolved Function Profiling)
## Description: Host attribution (PLAN_3.0_species-resolved-shotgun-modules.md, lines 159-185)
##
## Host attribution names the species that carry each resistance gene (MUSTARD gene family,
## ResFinder gene, ResFinderFG functional family) or CAZyme class (dbCAN families collapsed to
## GH, GT, PL, CE, AA, CBM; other families = "Other", Khoi 2026-12-12). Inputs (Meteor2 path):
##   - output_<db>_carriers.tsv : msp_name, annotation, one 0/1 column per sample
##                                (1 = the species carries a detected gene with that annotation)
##   - the uploaded Meteor2 taxonomic abundance table (msp|kingdom|...|species x samples),
##     as uploaded, before filtering and normalization, so the result is on the same scale
##     as Meteor2's own output_<db>_as_msp_sum.tsv
##   - the sample metadata already in the session (mbSet$dataSet$sample_data)
##
## Attributed abundance (guide line 179): in each sample, a species' abundance counts for an
## annotation when the carrier table marks the species as carrying it in that sample.
##
## Only these functions are new; the network JSON is written by Jeff's my.sparcc.net
## (utils_sparcc.R) so the existing Network viewer (cornet.xhtml, correlation.net.1.03.js)
## draws it unchanged, and the heatmap JSON follows PlotHeatmap (general_graphics.R).
## Nothing here changes the session's mbSet.
###################################################

.m8_host_store <- function() {
  if (!exists(".hostAttr", envir = .GlobalEnv, inherits = FALSE)) assign(".hostAttr", list(), envir = .GlobalEnv);
  get(".hostAttr", envir = .GlobalEnv);
}

.m8_host_meta <- function(meta.nm) {
  smpl <- mbSet$dataSet$sample_data;
  smpl <- data.frame(smpl, check.names = FALSE);
  if (is.null(meta.nm) || is.na(meta.nm) || !meta.nm %in% colnames(smpl)) {
    disc <- which(GetDiscreteInx(smpl));
    disc <- disc[!names(disc) %in% "sample_id"];
    if (!length(disc)) stop("The sample metadata has no group column.", call. = FALSE);
    meta.nm <- names(disc)[1];
  }
  list(smpl = smpl, meta.nm = meta.nm);
}

# Species labels: species name from the lineage, made unique with the MSP id when shared.
.m8_host_labels <- function(ids, species) {
  s <- species[ids];
  s[is.na(s) | s == ""] <- ids[is.na(s) | s == ""];
  dup <- duplicated(s) | duplicated(s, fromLast = TRUE);
  s[dup] <- paste0(s[dup], " [", ids[dup], "]");
  s;
}

# dbCAN family -> CAZy class by prefix (same rule as the Module 8 prototype, m8_compute.R cazy.class)
.m8_host_cazy_class <- function(x) {
  p <- sub("^(CBM|GH|GT|PL|CE|AA).*$", "\\1", x); p[!p %in% c("GH","GT","PL","CE","AA","CBM")] <- "Other"; p
}

# Feature kind per database: singular, plural, network node label
.host.kind <- list(
  mustard     = c("gene family", "gene families", "MUSTARD gene family"),
  resfinder   = c("gene", "genes", "ResFinder gene"),
  resfinderfg = c("functional family", "functional families", "ResFinderFG functional family"),
  dbcan       = c("CAZy class", "CAZy classes", "dbCAN CAZy class"));

#'Compute host attribution for one database
#'@param db "mustard", "resfinder", "resfinderfg" or "dbcan" (CAZy classes)
#'@param in.dir folder holding output_<db>_carriers.tsv
#'@param raw.file the uploaded Meteor2 taxonomic abundance table
#'@param meta.nm experimental factor used for the group means and test
#'@param grps groups to keep ("" = all groups; Analysis mode "Comparison of interest")
#'@return c(number of annotations, carrier species, species-annotation pairs)
M8ComputeHostAttribution <- function(db, in.dir, raw.file, meta.nm = "NA", grps = "") {
  if (!db %in% names(.host.kind)) stop("Unknown database.", call. = FALSE);
  car.file <- file.path(in.dir, paste0("output_", db, "_carriers.tsv"));
  if (!file.exists(car.file)) stop(paste0("The carrier table output_", db, "_carriers.tsv is not loaded."), call. = FALSE);
  ct <- data.table::fread(car.file, header = TRUE, check.names = FALSE, data.table = FALSE);
  if (!all(c("msp_name", "annotation") %in% colnames(ct)[1:2])) stop("The carrier table must start with msp_name and annotation.", call. = FALSE);
  # dbCAN: a species carries a class when it carries any family of that class (rowsum below)
  if (db == "dbcan") ct$annotation <- .m8_host_cazy_class(trimws(ct$annotation));

  # species abundance as uploaded; lineage from the Meteor2 MSP id (msp|kingdom|...|species)
  tab <- .readDataTable(raw.file);
  ids <- trimws(as.character(tab[[1]]));
  parts <- strsplit(ids, "|", fixed = TRUE);
  if (!all(lengths(parts) == 8L)) stop("Host attribution needs the Meteor2 MSP table with lineage (msp|kingdom|...|species).", call. = FALSE);
  msp.id <- vapply(parts, `[`, "", 1);
  lineage <- do.call(rbind, lapply(parts, function(p) trimws(p[2:8])));
  dimnames(lineage) <- list(msp.id, c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"));

  m <- .m8_host_meta(meta.nm);
  smpl <- m$smpl;
  keep <- rownames(smpl);
  if (length(grps) && !all(grps == "")) keep <- keep[as.character(smpl[keep, m$meta.nm]) %in% grps];
  keep <- keep[keep %in% colnames(tab) & keep %in% colnames(ct)];
  if (length(keep) < 2) stop("The carrier table, the taxonomic table and the metadata share fewer than two samples.", call. = FALSE);

  msp <- sapply(keep, function(s) suppressWarnings(as.numeric(tab[[s]])));
  msp <- matrix(msp, nrow = length(ids), dimnames = list(msp.id, keep));
  msp[is.na(msp)] <- 0;

  # carrier rows whose species is absent from the taxonomic table are not detected: they count as 0
  ct <- ct[ct$msp_name %in% rownames(msp), , drop = FALSE];
  X <- as.matrix(ct[, keep, drop = FALSE]); X[X > 1] <- 1;
  key <- paste(ct$msp_name, trimws(ct$annotation), sep = "\t");
  X <- rowsum(X, key); X[X > 1] <- 1;
  pr <- do.call(rbind, strsplit(rownames(X), "\t", fixed = TRUE)); colnames(pr) <- c("msp", "ann");
  A <- X * msp[pr[, "msp"], keep, drop = FALSE];
  rownames(A) <- rownames(X);
  ok <- rowSums(A) > 0; A <- A[ok, , drop = FALSE]; pr <- pr[ok, , drop = FALSE];
  if (!nrow(A)) stop("No carrier species were detected in these samples.", call. = FALSE);

  species <- setNames(lineage[, "Species"], msp.id);
  lab <- .m8_host_labels(unique(pr[, "msp"]), species); names(lab) <- unique(pr[, "msp"]);
  pairs <- data.frame(msp = pr[, "msp"], species = unname(lab[pr[, "msp"]]), ann = pr[, "ann"],
                      mean = rowMeans(A), stringsAsFactors = FALSE);
  g <- as.character(smpl[keep, m$meta.nm]);
  grp <- factor(g, levels = unique(as.character(smpl[, m$meta.nm]))[unique(as.character(smpl[, m$meta.nm])) %in% g]);

  # long table (guide line 185): class or family, species, sample, abundance
  long <- data.frame(annotation = rep(pairs$ann, ncol(A)), species = rep(pairs$species, ncol(A)),
                     msp = rep(pairs$msp, ncol(A)), sample = rep(colnames(A), each = nrow(A)),
                     abundance = as.vector(A), check.names = FALSE);
  fast.write(long[long$abundance > 0, ], file = paste0("host_attribution_", db, ".csv"), row.names = FALSE);

  # species x annotation matrix (mean attributed abundance over the samples)
  mat <- tapply(pairs$mean, list(pairs$species, pairs$ann), sum); mat[is.na(mat)] <- 0;
  fast.write(mat, file = paste0("host_matrix_", db, ".csv"));

  # top hosts per annotation: top 3 species, carrier species, mean per group, Kruskal-Wallis
  lvls <- levels(grp);
  tops <- lapply(split(seq_len(nrow(pairs)), pairs$ann), function(ix) {
    ix <- ix[order(-pairs$mean[ix])];
    tot <- colSums(A[ix, , drop = FALSE]);
    p <- tryCatch(kruskal.test(tot ~ grp)$p.value, error = function(e) NA);
    gm <- tapply(tot, grp, mean);
    c(pairs$ann[ix[1]], paste(head(pairs$species[ix], 3), collapse = "; "), length(ix),
      signif(gm[lvls], 3), signif(p, 3));
  });
  tops <- do.call(rbind, tops);
  # FDR as in Jeff's univariate results (general_anal.R: p.adjust(..., method = "fdr"))
  tops <- cbind(tops, signif(p.adjust(suppressWarnings(as.numeric(tops[, ncol(tops)])), method = "fdr"), 3));
  colnames(tops) <- c("Name", "Top 3 host species", "Carrier species", paste("Mean", lvls), "P-value (Kruskal-Wallis)", "FDR");
  tops <- tops[order(-rowSums(matrix(as.numeric(tops[, 3 + seq_along(lvls)]), nrow = nrow(tops)))), , drop = FALSE];
  fast.write(tops, file = paste0("host_tops_", db, ".csv"), row.names = FALSE);

  store <- .m8_host_store();
  store[[db]] <- list(A = A, pairs = pairs, msp = msp, lineage = lineage, lab = lab, grp = grp, meta.nm = m$meta.nm);
  assign(".hostAttr", store, envir = .GlobalEnv);
  return(c(length(unique(pairs$ann)), length(unique(pairs$msp)), nrow(pairs)));
}

#'Bipartite network of species and resistance annotations (guide line 179)
#'@description Edges join each annotation to its top host species. The JSON is written by
#'my.sparcc.net (utils_sparcc.R), the function behind the Correlation Network page.
#'@param top number of host species per annotation (5)
#'@param colorOpt node colour rank ("Phylum", ...)
M8PlotHostNetwork <- function(db, corr.net.name, top = 5, colorOpt = "Phylum", abundOpt = "mean") {
  h <- .m8_host_store()[[db]];
  if (is.null(h)) stop("Run M8ComputeHostAttribution first.", call. = FALSE);
  if (!exists("my.sparcc.net", mode = "function")) .load.scripts.on.demand("utils_sparcc.Rc");
  if (!exists("PerformLayOut", mode = "function") || !exists("generateColorArr", mode = "function")) .load.scripts.on.demand("mdp_utils.Rc");
  pairs <- h$pairs; A <- h$A;
  ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus");
  if (!colorOpt %in% ranks) colorOpt <- "Phylum";

  sel <- unlist(lapply(split(seq_len(nrow(pairs)), pairs$ann), function(ix) head(ix[order(-pairs$mean[ix])], top)));
  e <- pairs[sel, ];
  net.cor <- data.frame(Taxon1 = e$species, Taxon2 = e$ann, Correlation = signif(e$mean / max(e$mean), 3), stringsAsFactors = FALSE);
  # node abundance (size), also the double-click boxplot values, per sample:
  # species = its abundance; feature = its total attributed abundance (sum over its carrier species)
  sp <- unique(e$msp);
  ab.sp <- t(h$msp[sp, , drop = FALSE]); colnames(ab.sp) <- unname(h$lab[sp]);
  ab.an <- sapply(unique(e$ann), function(a) colSums(A[pairs$ann == a, , drop = FALSE]));
  ab.an <- matrix(ab.an, ncol = length(unique(e$ann)), dimnames = list(colnames(A), unique(e$ann)));
  bd <- data.frame(ab.sp, ab.an, check.names = FALSE); bd$class <- h$grp;
  tt <- h$lineage[sp, ranks, drop = FALSE];
  tt <- cbind(tt, Species = unname(h$lab[sp]));
  kind <- .host.kind[[db]][3];
  an.tt <- matrix(kind, nrow = length(unique(e$ann)), ncol = 7, dimnames = list(NULL, c(ranks, "Species")));
  an.tt[, "Species"] <- unique(e$ann);
  ftt <- rbind(tt, an.tt); rownames(ftt) <- NULL;

  # my.sparcc.net reads and writes the global mbSet: give it the host object, then put the
  # session's mbSet back whatever happens.
  saved <- mbSet;
  on.exit(assign("mbSet", saved, envir = .GlobalEnv), add = TRUE);
  assign("mbSet", list(analSet = list(abund.opt = abundOpt, network_cor = net.cor, boxdatacor = bd,
                                      filt.taxa.table = ftt, corr_color_opt = colorOpt),
                       dataSet = list(), module.type = "sdp"), envir = .GlobalEnv);
  set.seed(123);
  res <- my.sparcc.net(NA, corr.net.name, "static", "kk", 2.5);
  # Double-click boxplot (PlotBoxDataCorr, mdp_utils.R) reads analSet$boxdatacor and
  # analSet$var.typecor of the session's mbSet: keep the per-sample values and the
  # metadata column there once the session's mbSet is back.
  saved$analSet$boxdatacor <- bd;
  saved$analSet$var.typecor <- h$meta.nm;
  if (!identical(res, 1) && !identical(res, 1L)) stop(current.msg, call. = FALSE);
  nodes <- length(unique(c(e$species, e$ann)));
  return(paste0(length(unique(pairs$ann)), " ", .host.kind[[db]][2],
                " are carried by ", length(unique(pairs$msp)), " species (", nrow(pairs), " species-", c(mustard = "gene", resfinder = "gene", resfinderfg = "family", dbcan = "class")[[db]],
                " pairs). The network shows the top ", top, " host species of each ", .host.kind[[db]][1], "."));
}

#'Species x annotation heatmap (Heatmap viewer)
#'@description Rows are the top 50 species-annotation pairs by mean attributed abundance;
#'columns are samples. Drawing follows PlotHeatmap (general_graphics.R) with the same settings.
M8PlotHostHeatmap <- function(db, plotNm, scaleOpt = "row", smplDist = "euclidean", clstDist = "ward.D",
                            palette = "bwm", metadata = "NA", doclust = "F", showColnm = "T", showRownm = "T",
                            unitCol = 10, unitRow = 10, fzCol = 10, fzRow = 10, annoPer = 2, fzAnno = 8,
                            ifgrp = "F", grpSel = "NA", ntop = 50, view = "pairs") {
  h <- .m8_host_store()[[db]];
  if (is.null(h)) stop("Run M8ComputeHostAttribution first.", call. = FALSE);
  suppressMessages(library(iheatmapr));
  suppressMessages(library(viridis));
  set.seed(2805614);
  is.mat <- identical(view, "matrix");
  if (is.mat) {
    # Species x feature matrix (guide line 179): mean attributed abundance; top species by total
    mat <- tapply(h$pairs$mean, list(h$pairs$species, h$pairs$ann), sum); mat[is.na(mat)] <- 0;
    mat <- mat[head(order(-rowSums(mat)), ntop), , drop = FALSE];
    data1 <- mat[apply(mat, 1, sd) > 0, apply(mat, 2, sd) > 0, drop = FALSE];
    if (nrow(data1) < 2 || ncol(data1) < 2) stop("Too few species or features for the matrix view.", call. = FALSE);
  } else {
  top <- head(order(-h$pairs$mean), ntop);
  data1 <- h$A[top, , drop = FALSE];
  rownames(data1) <- paste(h$pairs$species[top], h$pairs$ann[top], sep = " | ");
  data1 <- data1[apply(data1, 1, sd) > 0, , drop = FALSE];

  m <- .m8_host_meta(metadata);
  annotation <- m$smpl[colnames(data1), , drop = FALSE];
  ind <- which(!colnames(annotation) %in% c(m$meta.nm, "sample_id"));
  if (length(ind) > 0) {
    annotation <- annotation[order(annotation[, m$meta.nm], annotation[, ind[1]]), ];
  } else {
    annotation <- annotation[order(annotation[, m$meta.nm]), , drop = FALSE];
  }
  good.inx <- GetDiscreteInx(annotation);
  annotation <- annotation[, good.inx, drop = FALSE];
  data1 <- data1[, rownames(annotation), drop = FALSE];
  }
  # Long labels on the heatmap cut at 40 characters with "..." (Khoi 2026-12-13), as on the Stacked bars;
  # the downloaded tables keep the full names.
  rownames(data1) <- .m8_res_labels(rownames(data1));
  if (is.mat) colnames(data1) <- .m8_res_labels(colnames(data1));

  .m8_host_heatmap_draw(data1, if (is.mat) NULL else annotation, is.mat, plotNm, scaleOpt, smplDist, clstDist, palette,
                     doclust, showColnm, showRownm, unitCol, unitRow, fzCol, fzRow, annoPer, fzAnno, ifgrp, grpSel, rowFzAdd = 2);
}

# Drawing part of PlotHeatmap (general_graphics.R), shared by the Host attribution and CAZyme profile heatmaps.
# annotation: sample metadata in column order (NULL when the columns are not samples).
.m8_host_heatmap_draw <- function(data1, annotation, is.mat, plotNm, scaleOpt, smplDist, clstDist, palette, doclust,
                               showColnm, showRownm, unitCol, unitRow, fzCol, fzRow, annoPer, fzAnno, ifgrp, grpSel,
                               rowFzAdd = 0) {
  suppressMessages(library(iheatmapr));
  suppressMessages(library(viridis));
  if (palette == "gbr") {
    colors <- grDevices::colorRampPalette(c("green", "black", "red"), space = "rgb")(256)
  } else if (palette == "heat") {
    colors <- grDevices::heat.colors(256)
  } else if (palette == "topo") {
    colors <- grDevices::topo.colors(256)
  } else if (palette == "gray") {
    colors <- grDevices::colorRampPalette(c("grey90", "grey10"), space = "rgb")(256)
  } else if (palette == "byr") {
    colors <- rev(grDevices::colorRampPalette(RColorBrewer::brewer.pal(10, "RdYlBu"))(256))
  } else if (palette == "viridis") {
    colors <- rev(viridis::viridis(10))
  } else if (palette == "plasma") {
    colors <- rev(viridis::plasma(10))
  } else if (palette == "npj") {
    colors <- c("#00A087FF", "white", "#E64B35FF")
  } else if (palette == "aaas") {
    colors <- c("#4DBBD5FF", "white", "#E64B35FF")
  } else if (palette == "d3") {
    colors <- c("#2CA02CFF", "white", "#FF7F0EFF")
  } else {
    colors <- c("#0571b0", "#92c5de", "white", "#f4a582", "#ca0020")
  }
  plotjs <- paste0(plotNm, ".json");

  data1sc <- as.matrix(apply(data1, 2, as.numeric));
  rownames(data1sc) <- rownames(data1);
  if (!is.mat && ifgrp == "T" && grpSel %in% colnames(annotation)) {
    annotation <- annotation[, grpSel, drop = F];
    lvs <- levels(factor(annotation[[grpSel]]));
    my.mns <- matrix(ncol = length(lvs), nrow = nrow(data1sc));
    hc.cls <- annotation[[grpSel]][match(colnames(data1sc), rownames(annotation))];
    for (i in 1:length(lvs)) {
      my.mns[, i] <- rowMeans(data1sc[, hc.cls == lvs[i], drop = FALSE]);
    }
    colnames(my.mns) <- lvs;
    rownames(my.mns) <- rownames(data1sc);
    data1sc <- my.mns;
    annotation <- unique(annotation);
    rownames(annotation) <- annotation[[grpSel]];
  }
  data1sc <- scale_mat(data1sc, scaleOpt);
  data1sc <- round(data1sc, 5);

  w <- min(1500, ncol(data1sc) * unitCol + 50);
  h <- min(1800, nrow(data1sc) * unitRow + 50);
  if (ncol(data1sc) < 100) w <- w + (100 - ncol(data1sc)) * 6;
  if (nrow(data1sc) < 100) h <- h + (100 - nrow(data1sc)) * 5;
  if (h < 750) {
    nr <- 3; ys <- 0.85;
  } else if (h < 1500) {
    nr <- 6; ys <- 0.95;
  } else {
    nr <- 11; ys <- 0.95;
  }
  sz <- max(as.numeric(annoPer) / 100, 0.015);
  bf <- min(0.01, (sz / 3));
  row_dist <- dist(data1sc, method = smplDist);
  dend_row <- hclust(row_dist, method = clstDist);

  p <- iheatmap(data1sc,
    name = "Abundance", x_categorical = TRUE,
    layout = list(font = list(size = fzAnno)),
    colors = colors,
    colorbar_grid = setup_colorbar_grid(nrows = nr, x_start = 1.1, y_start = ys, x_spacing = 0.15)
  );
  # matrix view: columns are features, so there is no sample annotation bar
  if (!is.mat) p <- p %>% add_col_annotation(annotation, side = "top", size = sz, buffer = bf, inner_buffer = bf / 3);
  p <- p %>% add_row_dendro(dend_row, side = "right");
  if (showColnm == "T") p <- p %>% add_col_labels(size = 0.2, font = list(size = fzCol));
  # Host attribution: species | feature row labels drawn 2 sizes larger than the Font size menu (Khoi 2026-12-11).
  if (showRownm == "T") p <- p %>% add_row_labels(size = 0.2, font = list(size = fzRow + rowFzAdd), side = "left");
  if (doclust == "T" && ifgrp != "T") {
    dend_col <- hclust(dist(t(data1sc), method = smplDist), method = clstDist);
    p <- p %>% add_col_dendro(dend_col);
  }
  options(device = "pdf");
  as_list <- to_plotly_list(p);
  as_list[["layout"]][["width"]] <- w;
  as_list[["layout"]][["height"]] <- h;
  as_json <- attr(as_list, "TOJSON_FUNC")(as_list);
  as_json <- paste0("{ \"x\":", as_json, ",\"evals\": [],\"jsHooks\": []}");
  write(as_json, plotjs);
  return(1);
}

##################################################
## Resistome overview (PLAN_3.0_species-resolved-shotgun-modules.md lines 174-175, 181; Khoi go 2026-12-12)
## Two pages under /Secure/analysis/module8/: Stacked bar (copy of composition/taxa_abundance.xhtml)
## and Total resistance load (copy of composition/alpha_diversity.xhtml).
## Input: the Meteor2 gene-level summary output_<db>_as_genes_sum.tsv (annotation x samples).
## M8ResistomeDo gives Jeff's stacked bar functions (mdp_utils.R, unchanged) that table, with the
## database's feature unit as the only rank, runs the call and puts the session's mbSet back.
## Agreed changes (Khoi 2026-12-12): small genes = the lowest X% by mean abundance go to Others
## (no counts in shotgun data; same rule as Module 7), labels on the plot cut at 40 characters,
## interactive plot sized with Jeff's own height/width rule (as on the reviewed Resistome page).
###################################################

.res.units <- c(mustard = "Gene family", resfinder = "Gene variant", resfinderfg = "Functional family",
                dbcan_class = "CAZy class", dbcan = "CAZyme family");   # dbCAN: CAZyme profile (Khoi go 2026-12-13)

.m8_res_smpl <- function() {
  smpl <- mbSet$dataSet$sample_data;
  if (inherits(smpl, "sample_data")) smpl <- as(smpl, "data.frame");
  data.frame(smpl, check.names = FALSE);
}

# Gene-level table of one database, cut to the samples in the session's metadata.
.m8_res_table <- function(db, in.dir) {
  if (!db %in% names(.res.units)) stop("Unknown database.", call. = FALSE);
  src <- if (db == "dbcan_class") "dbcan" else db;
  f <- file.path(in.dir, paste0("output_", src, "_as_genes_sum.tsv"));
  if (!file.exists(f)) stop(paste0("The gene-level summary output_", src, "_as_genes_sum.tsv is not loaded."), call. = FALSE);
  d <- data.table::fread(f, header = TRUE, check.names = FALSE, data.table = FALSE);
  m <- as.matrix(d[, -1, drop = FALSE]); storage.mode(m) <- "double";
  m[is.na(m)] <- 0;
  ids <- trimws(as.character(d[[1]]));
  # CAZy classes: families summed by prefix (GH, GT, PL, CE, AA, CBM; SLH -> "Other"), as on the Host page
  if (db == "dbcan_class") ids <- .m8_host_cazy_class(ids);
  m <- rowsum(m, ids);
  smpl <- .m8_res_smpl();
  keep <- colnames(m)[colnames(m) %in% rownames(smpl)];
  if (length(keep) < 2) stop("The gene-level summary and the metadata share fewer than two samples.", call. = FALSE);
  m <- m[, keep, drop = FALSE];
  m <- m[rowSums(m) > 0, , drop = FALSE];
  if (nrow(m) < 1) stop("No gene of this database is detected in these samples.", call. = FALSE);
  list(m = m, smpl = smpl[keep, , drop = FALSE]);
}

# Plot labels: at most 40 characters, cut with "..." (same limit as Module 7); kept unique.
.m8_res_labels <- function(ids, max = 40) {
  s <- ifelse(nchar(ids) > max, paste0(substr(ids, 1, max - 1), "…"), ids);
  dup <- s %in% s[duplicated(s)];
  s[dup] <- paste0(s[dup], " [", seq_len(sum(dup)), "]");
  s;
}

# Abundance cut-off for "Merging small genes": genes whose mean abundance is in the lowest pct %
# fall below it. Jeff's functions compare totals (sum over the samples), which rank the same as means.
.m8_res_cutoff <- function(tot, pct) {
  s <- sort(tot);
  k <- floor(length(s) * pct / 100);
  if (k < 1) return(0);
  if (k >= length(s)) k <- length(s) - 1;
  (s[[k]] + s[[k + 1]]) / 2;
}

# Size of the interactive plot: PlotTaxaAundanceBar's own rule for its image (mdp_utils.R).
.m8_res_size <- function(json, nsmpl) {
  if (!file.exists(json)) return(invisible(FALSE));
  j <- tryCatch(jsonlite::fromJSON(json, simplifyVector = FALSE), error = function(e) NULL);
  if (is.null(j) || is.null(j$x$layout)) return(invisible(FALSE));
  feat_no <- length(unique(unlist(lapply(j$x$data, function(t) t$name))));
  h <- 630;
  if (feat_no >= 10 && feat_no < 20) h <- h + 100 else if (feat_no >= 20 && feat_no < 50) h <- h + 200 else if (feat_no >= 50 && feat_no < 100) h <- h + 300 else if (feat_no >= 100) h <- h + 300 + 3 * (feat_no - 100);
  w <- h + 200; if (nsmpl > 50) w <- h + nsmpl * 7;
  j$x$layout$width <- w; j$x$layout$height <- h;
  writeLines(jsonlite::toJSON(j, auto_unbox = TRUE, null = "null", digits = NA), json);
  invisible(TRUE);
}

#'Runs one Resistome Stacked bar call on the gene-level table of one database
#'@param db "mustard", "resfinder" or "resfinderfg"
#'@param in.dir folder holding output_<db>_as_genes_sum.tsv
#'@param pct "Merging small genes": percent of genes (lowest mean abundance) put in Others
#'@param call the PlotTaxa... call (Jeff's arguments); its count cut-off is the variable .res.cnt
M8ResistomeDo <- function(db, in.dir, pct, call) {
  if (!exists("PlotTaxaAundanceBar", mode = "function")) .load.scripts.on.demand("mdp_utils.Rc");
  suppressMessages(library(phyloseq));
  saved <- mbSet;
  t <- .m8_res_table(db, in.dir);
  m <- t$m; smpl <- t$smpl;
  cl <- substitute(call);
  fn <- if (is.call(cl)) as.character(cl[[1]]) else "";
  tot <- rowSums(m);
  if (identical(fn, "PlotSampleTaxaAundanceBar")) {
    s <- as.character(eval(cl[[5]], parent.frame()));
    if (s %in% colnames(m)) tot <- m[, s];
  }
  assign(".res.cnt", .m8_res_cutoff(tot, pct), envir = .GlobalEnv);
  # "Show the top n" (Khoi review 2026-12-13): same rule as Module 7 (.sr_cut in sr_plots.R):
  # the cut-off falls under the n-th gene, so exactly n genes are drawn plus Others; with n >= the
  # number of genes every gene is shown (genes absent from the selected sample go to Others). Jeff's "merge" mode then runs with that cut-off.
  args <- as.list(cl);
  oi <- which(vapply(args, function(a) is.character(a) && length(a) == 1 && a %in% c("top", "bottom"), TRUE));
  if (length(oi) == 1 && args[[oi]] == "top") {
    if (!exists(".sr_cut", mode = "function")) .load.scripts.on.demand("sr_plots.Rc");
    n <- suppressWarnings(as.numeric(eval(args[[oi - 1]], parent.frame())));
    if (!is.na(n)) {
      cl[[oi]] <- "bottom";
      assign(".res.cnt", .sr_cut(tot, top = n), envir = .GlobalEnv);
    }
  }
  tax <- matrix(.m8_res_labels(rownames(m)), ncol = 1, dimnames = list(rownames(m), .res.units[[db]]));
  ms <- saved;
  ms$module.type <- "mdp";
  ms$dataSet$filt.data <- m;
  ms$dataSet$proc.phyobj <- phyloseq(otu_table(m, taxa_are_rows = TRUE), tax_table(tax), sample_data(smpl));
  on.exit({
    now <- mbSet;
    if (!is.null(now$imgSet)) saved$imgSet <- now$imgSet;
    assign("mbSet", saved, envir = .GlobalEnv);
  }, add = TRUE);
  assign("mbSet", ms, envir = .GlobalEnv);
  img <- tryCatch(as.character(eval(cl[[3]], parent.frame())), error = function(e) "");
  # Two of Jeff's views fail on single-rank tables; the shared copies (sr_plots.R) run
  # instead, as on the Module abundance Stacked bar. Jeff's pages keep his functions.
  if (fn %in% c("PlotSampleTaxaAundanceBar", "PlotTaxaAbundanceArea")) {
    if (!exists(".sr_sample_bar", mode = "function")) .load.scripts.on.demand("sr_plots.Rc");
    cl[[1]] <- as.name(if (fn == "PlotSampleTaxaAundanceBar") ".sr_sample_bar" else ".sr_area");
  }
  res <- eval(cl, parent.frame());
  if (isTRUE(res == 1) && fn != "PlotSampleTaxaAundanceBar" && length(img) == 1 && nzchar(img)) .m8_res_size(paste0(img, ".json"), ncol(m));
  res;
}

#'Total resistance load (copy of the Alpha diversity page): per sample, the sum of the gene-level table
#'@description Sample plot as PlotAlphaData (points per sample, ordered by the factor); group plot =
#'PlotAlphaBoxData's code with the y label "Total resistance load:"; statistics = Jeff's
#'PerformAlphaDiversityComp (tt = Welch T-test/ANOVA, nonpar = Mann-Whitney/Kruskal-Wallis).
#'@return the statistics line shown above the plots
M8PlotResistomeLoad <- function(db, in.dir, sampleName, boxName, metadata, colors = "default", opt = "tt",
                              pairwise = "true", format = "png", dpi = default.dpi) {
  suppressMessages({library(ggplot2); library(viridis)});
  t <- .m8_res_table(db, in.dir);
  smpl <- t$smpl;
  if (is.null(metadata) || !metadata %in% colnames(smpl)) stop("Please specify sample variable.", call. = FALSE);
  lab <- paste0("Total load (", c(mustard = "MUSTARD", resfinder = "ResFinder", resfinderfg = "ResFinderFG")[[db]], ")");
  df <- data.frame(samples = colnames(t$m), smpl[colnames(t$m), metadata, drop = FALSE], variable = lab,
                   value = colSums(t$m), se = 0, check.names = FALSE, row.names = colnames(t$m));
  df[[metadata]] <- factor(df[[metadata]]);
  ord <- rownames(df)[order(df[[metadata]])];
  df$samples <- factor(df$samples, levels = ord);
  n <- length(ord);
  width <- if (n < 25) 600 else if (n <= 50) 750 else 900;

  box <- ggplot(df, aes_string(x = "samples", y = "value", color = metadata)) + facet_wrap(~variable, nrow = 1) +
    scale_x_discrete(limits = ord) + labs(x = "Samples", y = "Total resistance load") +
    theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) + geom_point(size = 3, alpha = 0.7);
  if (colors == "viridis") {
    box <- box + viridis::scale_color_viridis(discrete = TRUE);
  } else if (colors %in% c("magma", "plasma", "inferno")) {
    box <- box + viridis::scale_color_viridis(option = colors, discrete = TRUE);
  }
  ylim <- layer_scales(box)$y$range$range;
  Cairo::Cairo(file = paste0(sampleName, ".", format), unit = "in", dpi = dpi, width = width/72, height = 6.3, type = format, bg = "white");
  print(box); dev.off();

  # PlotAlphaBoxData (mdp_utils.R), y label changed
  set.seed(1313397);
  CLASS <- df[, metadata]; vals <- df[, "value"];
  g <- length(levels(CLASS));
  bw <- if (g <= 2) 400 else if (g < 6) 600 else 700;
  if (colors %in% c("magma", "plasma", "inferno", "viridis")) {
    box1 <- ggplot(df, aes(CLASS, vals, fill = CLASS));
  } else {
    box1 <- ggplot(df, aes(CLASS, vals, color = CLASS));
  }
  box1 <- box1 + stat_boxplot(geom = "errorbar", width = 0.2) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, position = position_dodge(width = 0), width = 0.3) +
    geom_jitter(width = 0.1) +
    stat_summary(fun = mean, geom = "point", shape = 18, size = 4, color = "black") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, size = 11),
          axis.text.y = element_text(size = 11), legend.text = element_text(size = 11)) +
    labs(title = "", y = paste("Total resistance load:", lab, sep = " "), x = "", fill = metadata, color = metadata) +
    theme(axis.title.y = element_text(size = 14)) + coord_cartesian(ylim = c(ylim[1], ylim[2]));
  if (colors == "viridis") {
    box1 <- box1 + viridis::scale_fill_viridis(discrete = TRUE);
  } else if (colors %in% c("magma", "plasma", "inferno")) {
    box1 <- box1 + viridis::scale_fill_viridis(option = colors, discrete = TRUE);
  }
  Cairo::Cairo(file = paste0(boxName, ".", format), unit = "in", dpi = dpi, width = bw/72, height = 5.6, type = format, bg = "white");
  print(box1); dev.off();

  out <- df[, c("samples", metadata, "variable", "value")];
  fast.write(out, file = "resistome_load.csv", row.names = FALSE);

  # Jeff's test on a temporary mbSet; the session's mbSet is put back
  saved <- mbSet;
  on.exit(assign("mbSet", saved, envir = .GlobalEnv), add = TRUE);
  tmp <- saved; tmp$analSet$alpha <- df;
  assign("mbSet", tmp, envir = .GlobalEnv);
  if (!exists("PerformAlphaDiversityComp", mode = "function")) .load.scripts.on.demand("mdp_utils.Rc");
  info <- PerformAlphaDiversityComp(NA, opt, metadata, pairwise);
  pr <- mbSet$analSet$alpha.stat.pair;
  if (pairwise != "false" && !is.null(pr)) {
    pv <- if (!is.null(pr$pval)) pr$pval else pr$p.value;   # two groups: Jeff's table names it p.value
    fast.write(data.frame(Pair = rownames(pr), Statistic = pr$statistic, "P-value" = pv, FDR = pr$p.adj, check.names = FALSE),
               file = "resistome_load_pairwise.csv", row.names = FALSE);
  } else if (file.exists("resistome_load_pairwise.csv")) {
    file.remove("resistome_load_pairwise.csv");
  }
  if (!.on.public.web) info <- mbSet$analSet$alpha.stat.info;
  as.character(info);
}

##################################################
## CAZyme profile (PLAN_3.0_species-resolved-shotgun-modules.md line 178; Khoi go 2026-12-13)
## Heatmap = copy of clustering/heatmap.xhtml drawn with PlotHeatmap's settings (iheatmapr, shared
## .m8_host_heatmap_draw); Stacked bar = the Resistome Stacked bar (M8ResistomeDo) on the dbCAN table.
## Input: output_dbcan_as_genes_sum.tsv; level "dbcan_class" (CAZy classes) or "dbcan" (CAZyme families).
###################################################

#'CAZyme heatmap: all classes or families x samples, samples annotated with the metadata
M8PlotCazymeHeatmap <- function(level, in.dir, plotNm, scaleOpt = "row", smplDist = "euclidean", clstDist = "ward.D",
                              palette = "bwm", metadata = "NA", doclust = "F", showColnm = "T", showRownm = "T",
                              unitCol = 10, unitRow = 10, fzCol = 10, fzRow = 10, annoPer = 2, fzAnno = 8,
                              ifgrp = "F", grpSel = "NA") {
  set.seed(2805614);
  t <- .m8_res_table(level, in.dir);
  data1 <- t$m[apply(t$m, 1, sd) > 0, , drop = FALSE];
  if (nrow(data1) < 2) stop("Too few CAZymes vary across the samples to draw a heatmap.", call. = FALSE);
  m <- .m8_host_meta(metadata);
  annotation <- m$smpl[colnames(data1), , drop = FALSE];
  ind <- which(!colnames(annotation) %in% c(m$meta.nm, "sample_id"));
  if (length(ind) > 0) {
    annotation <- annotation[order(annotation[, m$meta.nm], annotation[, ind[1]]), ];
  } else {
    annotation <- annotation[order(annotation[, m$meta.nm]), , drop = FALSE];
  }
  annotation <- annotation[, GetDiscreteInx(annotation), drop = FALSE];
  data1 <- data1[, rownames(annotation), drop = FALSE];
  fast.write(data1, file = paste0("cazyme_heatmap_", level, ".csv"));   # full names in the download
  rownames(data1) <- .m8_res_labels(rownames(data1));
  .m8_host_heatmap_draw(data1, annotation, FALSE, plotNm, scaleOpt, smplDist, clstDist, palette,
                     doclust, showColnm, showRownm, unitCol, unitRow, fzCol, fzRow, annoPer, fzAnno, ifgrp, grpSel);
}

##################################################
## Differential features (PLAN_3.0_species-resolved-shotgun-modules.md line 176; Khoi go 2026-12-14)
## Jeff's single-factor page (comparisons/UnivariateTests.xhtml) with his Java and R calls unchanged.
## They run on a session copy of the selected feature table: M8DiffSwap("in") puts the copy in place
## of mbSet, M8DiffSwap("out") keeps its results for the next call and puts the session's mbSet back.
###################################################
.m8.diff <- new.env();

#'Forget the feature-table copies (new data loaded)
M8DiffReset <- function() {
  if (exists("saved", envir = .m8.diff, inherits = FALSE)) M8DiffSwap("out");
  rm(list = ls(.m8.diff, all.names = TRUE), envir = .m8.diff);
  return(1);
}

# mbSet copy whose processed tables are the feature set (rows = features, columns = samples)
.m8_diff_mbset <- function(db, in.dir, base) {
  m <- .m8_res_table(db, in.dir)$m;
  smpl <- tryCatch(sample_data(base$dataSet$proc.phyobj), error = function(e) NULL);
  if (is.null(smpl)) smpl <- sample_data(base$dataSet$sample_data);
  keep <- intersect(sample_names(smpl), colnames(m));
  m <- m[, keep, drop = FALSE];
  m <- m[rowSums(m) > 0, , drop = FALSE];
  phy <- phyloseq(otu_table(m, taxa_are_rows = TRUE), smpl[keep, ]);
  mb <- base;
  mb$dataSet$proc.phyobj <- phy;
  mb$dataSet$norm.phyobj <- phy;
  mb$dataSet$filt.data <- m;
  # fresh results; set so Jeff's "reuse the edgeR log2FC" check in PerformUnivarTest reads FALSE
  # (with these left NULL, as in a new mbSet, the check stops with "argument is of length zero")
  mb$analSet <- list(rnaseq = list(), var.type = NA, rnaseq.taxalvl = NA);
  mb$imgSet <- list();
  mb;
}

M8DiffSwap <- function(dir, db = "", in.dir = "") {
  if (dir == "in") {
    if (exists("saved", envir = .m8.diff, inherits = FALSE)) M8DiffSwap("out");
    key <- paste0("mb_", db);
    if (!exists(key, envir = .m8.diff, inherits = FALSE)) assign(key, .m8_diff_mbset(db, in.dir, mbSet), envir = .m8.diff);
    assign("saved", mbSet, envir = .m8.diff);
    assign("db", db, envir = .m8.diff);
    assign("mbSet", get(key, envir = .m8.diff), envir = .GlobalEnv);
  } else if (exists("saved", envir = .m8.diff, inherits = FALSE)) {
    assign(paste0("mb_", get("db", envir = .m8.diff)), mbSet, envir = .m8.diff);
    assign("mbSet", get("saved", envir = .m8.diff), envir = .GlobalEnv);
    rm("saved", envir = .m8.diff);
  }
  return(1);
}

#'One call of Jeff's on the feature-table copy (image downloads re-run this whole command)
M8DiffDo <- function(db, in.dir, call) {
  M8DiffSwap("in", db, in.dir);
  on.exit(M8DiffSwap("out"), add = TRUE);
  call;   # evaluated here, after the swap
}

#'Total resistance load, Pairwise table View (Khoi 2026-12-14): Jeff's PlotBoxData (Feature View
#'dialog) on the load of the two groups in the row; the session's mbSet is put back.
M8PlotResistomePairBox <- function(db, in.dir, metadata, pair, boxName, plotType = "violin", format = "png", dpi = default.dpi) {
  t <- .m8_res_table(db, in.dir);
  smpl <- t$smpl;
  if (is.null(metadata) || !metadata %in% colnames(smpl)) stop("Please specify sample variable.", call. = FALSE);
  g <- trimws(strsplit(pair, " vs\\.? ")[[1]]);
  cls <- as.character(smpl[colnames(t$m), metadata]);
  keep <- cls %in% g;
  feat <- "Total resistance load";
  bd <- data.frame(colSums(t$m)[keep], check.names = FALSE);
  colnames(bd) <- feat;
  lv <- levels(factor(smpl[[metadata]]));
  bd$class <- factor(cls[keep], levels = lv[lv %in% g]);
  saved <- mbSet;
  on.exit(assign("mbSet", saved, envir = .GlobalEnv), add = TRUE);
  tmp <- saved;
  tmp$analSet$boxdata <- bd;
  tmp$analSet$var.type <- metadata;
  assign("mbSet", tmp, envir = .GlobalEnv);
  PlotBoxData(NA, boxName, feat, plotType, format, dpi);
  return(1);
}
