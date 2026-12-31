##################################################
## R script for MicrobiomeAnalyst
## Module 7: Species-Resolved Function Profiling, "Functional attribution"
## Description: PLAN_3.0_species-resolved-shotgun-modules.md, lines 140-155
##   Contributors (line 149), Contribution shift (150), Functional redundancy (151),
##   Completeness map (152).
##
## Contribution of species s to module m in sample j (guide line 142): the abundance of s in j
## when its completeness of m in j is at or above the threshold, else 0. The numbers come from
## m7_function.R (M7ComputeContribution, M7ComputeContributionShift,
## M7ComputeRedundancy and their HUMAnN versions; Khoi 2026-12-11: "you can use the
## math"). The pages are copies of Jeff's pages and draw with Jeff's own R functions:
##   - Contributors   = composition/taxa_abundance.xhtml (PlotTaxaAundanceBar ... in mdp_utils.R)
##   - Completeness map = clustering/heatmap.xhtml (PlotHeatmap logic, general_graphics.R),
##                        rows = species | module pairs, columns = samples (like Host attribution)
##   - Redundancy (guide method) = comparisons/UnivariateTests.xhtml (PerformUnivarTest ...)
##
## Inputs:
##   - Meteor2: the uploaded taxonomic table (msp|kingdom|...|species x samples) as uploaded,
##     the uploaded module completeness table (msp_name, mod_id, one column per sample),
##     the completeness threshold of the Data Filtering page.
##   - HUMAnN: the uploaded species-stratified pathway table (ID: name|g__X.s__Y) as uploaded,
##     and the MetaPhlAn table for the lineage of each species.
##   - Modules / pathways: those left by the Data Filtering page (mbSet$dataSet$filt.data).
##   - Groups: the session's sample metadata (mbSet$dataSet$sample_data).
## The session's mbSet is never changed, except while a redundancy page is open
## (M7AttrRedundancyEnter / M7AttrRedundancyLeave), and it is always put back.
###################################################

.m7_attr_get <- function() {
  if (!exists(".attrData", envir = .GlobalEnv, inherits = FALSE)) stop("Open Functional attribution from the Analysis Overview first.", call. = FALSE);
  get(".attrData", envir = .GlobalEnv);
}

# the session's mbSet as it is outside the redundancy page
.m7_attr_fun_mbset <- function() {
  if (exists(".attrSaved", envir = .GlobalEnv, inherits = FALSE)) return(get(".attrSaved", envir = .GlobalEnv));
  mbSet;
}

.m7_attr_samples <- function() {
  smpl <- .m7_attr_fun_mbset()$dataSet$sample_data;
  smpl <- data.frame(smpl, check.names = FALSE);
  smpl;
}

.m7_attr_filt_features <- function() {
  filt <- .m7_attr_fun_mbset()$dataSet$filt.data;
  if (is.null(filt)) stop("The function table has not been filtered yet. Please run Data Filtering first.", call. = FALSE);
  filt <- as.matrix(as.data.frame(as(filt, "matrix"), check.names = FALSE));
  filt;
}

.m7_attr_meta <- function(meta.nm) {
  smpl <- .m7_attr_samples();
  if (is.null(meta.nm) || is.na(meta.nm) || !meta.nm %in% colnames(smpl)) {
    disc <- which(GetDiscreteInx(smpl));
    disc <- disc[!names(disc) %in% "sample_id"];
    if (!length(disc)) stop("The sample metadata has no group column.", call. = FALSE);
    meta.nm <- names(disc)[1];
  }
  list(smpl = smpl, meta.nm = meta.nm);
}

.m7_attr_read <- function(f, ...) {
  data.table::fread(f, ..., header = TRUE, check.names = FALSE, data.table = FALSE, showProgress = FALSE);
}

.attr.ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species");

# Species labels: species name, made unique with the ID when two IDs share a name.
.m7_attr_labels <- function(ids, species) {
  s <- species[ids];
  s[is.na(s) | s == ""] <- ids[is.na(s) | s == ""];
  dup <- duplicated(s) | duplicated(s, fromLast = TRUE);
  s[dup] <- paste0(s[dup], " [", ids[dup], "]");
  setNames(s, ids);
}

.m7_attr_safe <- function(x) gsub("[^A-Za-z0-9_.-]", "_", x);

# Meteor2 module names (Khoi 2026-12-12): "M00001: Glycolysis (Embden-Meyerhof pathway), ...".
# resources/data/meteor2_modules_definition.tsv = id, type, name of Meteor2's output_modules_definition.tsv
## Module name only (blank when the ID is not in meteor2_modules_definition.tsv)
.m7_attr_module_name_only <- function(ids) {
  full <- .m7_attr_module_names(ids);
  out <- ifelse(full == ids, "", sub("^[^:]*: ", "", full));
  unname(out);
}

.m7_attr_module_names <- function(ids) {
  out <- setNames(ids, ids);
  if(!exists("rpath")) return(out);   # set by the server at start-up; without it, ids stand in for names
  f <- paste0(rpath, "data/meteor2_modules_definition.tsv");
  if (!file.exists(f)) return(out);
  d <- tryCatch(.m7_attr_read(f, colClasses = "character"), error = function(e) NULL);
  if (is.null(d) || !all(c("id", "name") %in% colnames(d))) return(out);
  nm <- d$name[match(ids, d$id)];
  ok <- !is.na(nm) & nzchar(nm);
  out[ok] <- paste0(ids[ok], ": ", nm[ok]);
  out;
}

#'Prepare the Functional attribution data of the session
#'@param pipeline "meteor2" or "humann"
#'@param tax.file uploaded taxonomic table (Meteor2 MSP table or MetaPhlAn table)
#'@param comp.file Meteor2 module completeness table ("" for HUMAnN)
#'@param strat.file HUMAnN species-stratified pathway table ("" for Meteor2)
#'@param threshold completeness threshold (Meteor2; Data Filtering page)
#'@return c(features with carriers, carrier species, species-feature pairs)
M7AttrPrepare <- function(pipeline, tax.file, comp.file = "", strat.file = "", threshold = 0.9) {
  if (!exists("M7ComputeContribution", mode = "function")) .load.scripts.on.demand("m7_function.Rc");
  if (!exists("M7ComputeContribution", mode = "function")) stop("The Module 7 R code (m7_function.R) could not be loaded.", call. = FALSE);
  smpl <- .m7_attr_samples();
  samples <- rownames(smpl);
  filt <- .m7_attr_filt_features();
  features <- rownames(filt);
  tax.tab <- .readDataTable(tax.file);
  ids <- trimws(as.character(tax.tab[[1]]));
  miss <- setdiff(samples, colnames(tax.tab));
  if (length(miss)) stop(paste0("The taxonomic table has no column for sample(s) ", paste(head(miss, 8), collapse = ", "), "."), call. = FALSE);
  abund <- matrix(unlist(lapply(samples, function(s) suppressWarnings(as.numeric(tax.tab[[s]])))),
                  nrow = length(ids), dimnames = list(ids, samples));
  abund[is.na(abund)] <- 0;

  if (pipeline == "meteor2") {
    parts <- strsplit(ids, "|", fixed = TRUE);
    if (!all(lengths(parts) == 8L)) stop("Functional attribution needs the Meteor2 MSP table with lineage (msp|kingdom|...|species).", call. = FALSE);
    msp <- vapply(parts, `[`, "", 1);
    lineage <- do.call(rbind, lapply(parts, function(p) trimws(p[2:8])));
    lineage[lineage == ""] <- NA;
    dimnames(lineage) <- list(msp, .attr.ranks);
    rownames(abund) <- msp;
    if (anyDuplicated(msp)) stop("The taxonomic table has duplicated MSP IDs.", call. = FALSE);

    # completeness (wide: msp_name, mod_id, one column per sample) -> long, filtered features only
    comp <- .m7_attr_read(comp.file, colClasses = list(character = 1:2));
    if (!all(samples %in% colnames(comp))) stop("The completeness table does not contain every active sample.", call. = FALSE);
    all.mods <- unique(as.character(comp[[2]]));
    comp <- comp[as.character(comp[[2]]) %in% features & as.character(comp[[1]]) %in% msp, c(colnames(comp)[1:2], samples), drop = FALSE];
    colnames(comp)[1:2] <- c("msp_name", "mod_id");
    long <- data.table::melt(data.table::as.data.table(comp), id.vars = c("msp_name", "mod_id"),
                             variable.name = "sample", value.name = "completeness", variable.factor = FALSE);
    long <- as.data.frame(long[!is.na(long$completeness), ]);
    long$completeness <- as.numeric(long$completeness);

    taxonomy <- data.frame(msp_name = msp, lineage, check.names = FALSE, stringsAsFactors = FALSE);
    colnames(taxonomy) <- c("msp_name", tolower(.attr.ranks));
    mods <- matrix(0, nrow = length(features), ncol = length(samples), dimnames = list(features, samples));
    ctx <- structure(list(species = abund, completeness = long, taxonomy = taxonomy, modules = mods,
                          metadata = smpl, module7.available = TRUE, report = NULL, module.info = NULL),
                     class = c("ctx_data", "list"));
    contr <- M7ComputeContribution(ctx, threshold = threshold, modules = features);
    x <- contr$contributions;
    pos <- x[x$contribution > 0, , drop = FALSE];
    out <- list(pipeline = pipeline, threshold = threshold, samples = samples, ctx = ctx, comp.file = comp.file,
                contr = contr, all.modules = all.mods,
                long = data.frame(feature = pos$mod_id, id = pos$msp_name, sample = pos$sample,
                                  contribution = pos$contribution, completeness = pos$completeness,
                                  stringsAsFactors = FALSE),
                lineage = lineage, abund = abund, feature.names = .m7_attr_module_names(features));
  } else {
    # MetaPhlAn lineage: species rows k__...|s__...
    keep.sp <- grepl("\\|s__[^|]*$", ids) & !grepl("\\|t__", ids);
    p <- strsplit(ids[keep.sp], "|", fixed = TRUE);
    keep <- keep.sp;
    p <- p[lengths(p) == 7L];
    lin <- do.call(rbind, lapply(p, function(q) sub("^[a-z]__", "", q)));
    lin <- gsub("_", " ", lin);
    if (is.null(lin)) lin <- matrix(character(0), ncol = 7);
    dimnames(lin) <- list(lin[, 7], .attr.ranks);
    lin <- lin[!duplicated(rownames(lin)), , drop = FALSE];

    st <- .readDataTable(strat.file);
    sid <- trimws(as.character(st[[1]]));
    strat <- grepl("|", sid, fixed = TRUE);
    st <- st[strat, , drop = FALSE]; sid <- sid[strat];
    miss <- setdiff(samples, colnames(st));
    if (length(miss)) stop(paste0("The stratified pathway table has no column for sample(s) ", paste(head(miss, 8), collapse = ", "), "."), call. = FALSE);
    left <- sub("\\|.*$", "", sid);
    fid <- trimws(sub(":.*$", "", left));
    fname <- ifelse(grepl(":", left, fixed = TRUE), trimws(sub("^[^:]*:", "", left)), "");
    stratum <- sub("^[^|]*\\|", "", sid);
    keep <- fid %in% features;
    if (!any(keep)) stop("None of the filtered pathways has species-stratified rows.", call. = FALSE);
    st <- st[keep, , drop = FALSE]; fid <- fid[keep]; fname <- fname[keep]; stratum <- stratum[keep];
    ab <- matrix(unlist(lapply(samples, function(s) suppressWarnings(as.numeric(st[[s]])))),
                 nrow = nrow(st), dimnames = list(NULL, samples));
    ab[is.na(ab)] <- 0;
    sp <- ifelse(grepl("s__", stratum, fixed = TRUE), gsub("_", " ", sub("^.*s__", "", stratum)),
                 ifelse(grepl("g__", stratum, fixed = TRUE), paste(gsub("_", " ", sub("^g__([^.]*).*$", "\\1", stratum)), "sp."), "Unclassified"));
    taxon <- ifelse(sp == "Unclassified", NA_character_, sp);
    # humann_processed object read by M7ComputeHumannContributionShift / M7ComputeHumannRedundancy
    hx <- structure(list(features = data.frame(feature_id = fid, stratified = TRUE, taxon = taxon, stringsAsFactors = FALSE),
                         abundance = ab, samples = samples, metadata = smpl),
                    class = c("humann_processed", "list"));
    ids2 <- unique(sp);
    lineage <- matrix(NA_character_, nrow = length(ids2), ncol = 7, dimnames = list(ids2, .attr.ranks));
    hit <- ids2[ids2 %in% rownames(lin)];
    lineage[hit, ] <- lin[hit, ];
    gen <- ids2[!ids2 %in% rownames(lin) & ids2 != "Unclassified"];
    if (length(gen)) {
      g <- sub(" .*$", "", gen);
      gl <- lin[match(g, lin[, "Genus"]), , drop = FALSE];
      lineage[gen, 1:6] <- gl[, 1:6];
      lineage[gen, "Genus"] <- g;
      lineage[gen, "Species"] <- gen;
    }
    if ("Unclassified" %in% ids2) lineage["Unclassified", "Species"] <- "Unclassified";
    key <- paste(fid, sp, sep = "\r");
    agg <- rowsum(ab, key);
    kp <- do.call(rbind, strsplit(rownames(agg), "\r", fixed = TRUE));
    lg <- data.frame(feature = rep(kp[, 1], ncol(agg)), id = rep(kp[, 2], ncol(agg)),
                     sample = rep(colnames(agg), each = nrow(agg)), contribution = as.vector(agg),
                     completeness = NA_real_, stringsAsFactors = FALSE);
    fn <- tapply(fname, fid, function(v) v[nzchar(v)][1]);
    fnames <- setNames(ifelse(is.na(fn[features]), features, paste0(features, ": ", fn[features])), features);
    # MetaPhlAn species abundance (rows = species names), used by the microeco method
    sel <- which(keep.sp)[lengths(strsplit(ids[keep.sp], "|", fixed = TRUE)) == 7L];
    sp.ab <- abund[sel, , drop = FALSE];
    sp.ab <- rowsum(sp.ab, gsub("_", " ", sub("^.*s__", "", ids[sel])));
    out <- list(pipeline = pipeline, threshold = NA, samples = samples, hx = hx,
                long = lg[lg$contribution > 0, , drop = FALSE], lineage = lineage, abund = sp.ab,
                sp.lineage = lin, feature.names = fnames);
  }
  out$labels <- .m7_attr_labels(rownames(out$lineage), setNames(out$lineage[, "Species"], rownames(out$lineage)));
  feat.tot <- tapply(out$long$contribution, out$long$feature, sum);
  out$features <- names(sort(feat.tot[names(feat.tot) %in% features], decreasing = TRUE));
  if (!length(out$features)) stop("No filtered module has carrier species.", call. = FALSE);
  out$filt.ids <- sort(features);
  out$files <- c(tax.file, comp.file, strat.file);
  assign(".attrData", out, envir = .GlobalEnv);

  # download: contributions (long: module, species, sample, contribution), guide line 155
  dl <- out$long;
  dl$species <- unname(out$labels[dl$id]);
  dl <- dl[, c("feature", "species", "id", "sample", "contribution", "completeness")];
  colnames(dl) <- c(ifelse(pipeline == "meteor2", "module", "pathway"), "species", ifelse(pipeline == "meteor2", "msp", "taxon"),
                    "sample", "contribution", "completeness");
  if (pipeline != "meteor2") dl$completeness <- NULL;
  fast.write(dl, file = "attr_contributions.csv", row.names = FALSE);
  return(c(length(out$features), length(unique(out$long$id)), nrow(unique(out$long[, c("feature", "id")]))));
}

#'TRUE when .attrData was prepared from the same inputs, threshold, samples and filtered features
M7AttrIsCurrent <- function(pipeline, tax.file, comp.file = "", strat.file = "", threshold = 0.9) {
  if (!exists(".attrData", envir = .GlobalEnv, inherits = FALSE)) return(FALSE);
  a <- get(".attrData", envir = .GlobalEnv);
  f <- tryCatch(.m7_attr_filt_features(), error = function(e) NULL);
  if (is.null(f)) return(FALSE);
  same.thr <- pipeline != "meteor2" || isTRUE(all.equal(a$threshold, threshold));
  identical(a$pipeline, pipeline) && same.thr && identical(a$files, c(tax.file, comp.file, strat.file)) &&
    identical(a$samples, rownames(.m7_attr_samples())) && identical(a$filt.ids, sort(rownames(f)));
}

#'Modules (pathways) with at least one carrier, by decreasing total contribution
M7GetAttrFeatures <- function() .m7_attr_get()$features;

#'Display labels of M7GetAttrFeatures() (HUMAnN: "ID: name")
M7GetAttrFeatureLabels <- function() { a <- .m7_attr_get(); unname(a$feature.names[a$features]); }

#'Taxonomy levels of the carrier species with more than one name (as GetMetaTaxaInfo)
M7GetAttrRanks <- function() {
  a <- .m7_attr_get();
  lin <- a$lineage[rownames(a$lineage) %in% a$long$id, , drop = FALSE];
  ok <- apply(lin, 2, function(v) length(unique(v[!is.na(v)])) > 1);
  r <- .attr.ranks[ok & .attr.ranks != "Kingdom"];
  if (!"Species" %in% r) r <- c(r, "Species");
  r;
}

# carrier species x samples contribution matrix of one feature
.m7_attr_contrib_matrix <- function(a, feature) {
  x <- a$long[a$long$feature == feature, , drop = FALSE];
  if (!nrow(x)) stop(paste0(feature, " has no carrier species at this threshold."), call. = FALSE);
  ids <- unique(x$id);
  m <- matrix(0, nrow = length(ids), ncol = length(a$samples), dimnames = list(ids, a$samples));
  m[cbind(match(x$id, ids), match(x$sample, a$samples))] <- x$contribution;
  m;
}

#'Runs one Stacked bar call (Contributors) on the carrier contributions of one module
#'@description Like M7ModuleAbundanceDo (m7_module_abundance.R): the MDP functions read
#'mbSet$dataSet$filt.data and the tax/sample tables of proc.phyobj; here the "taxa" are the
#'carrier species of the module, with their lineage, and the abundance is their contribution.
M7AttrContribDo <- function(feature, call) {
  if (!exists("PlotTaxaAundanceBar", mode = "function")) .load.scripts.on.demand("mdp_utils.Rc");
  suppressMessages(library(phyloseq));
  a <- .m7_attr_get();
  saved <- mbSet;
  m <- .m7_attr_contrib_matrix(a, feature);
  smpl <- saved$dataSet$sample_data;
  if (inherits(smpl, "sample_data")) smpl <- as(smpl, "data.frame");
  m <- m[, colnames(m) %in% rownames(smpl), drop = FALSE];
  lin <- a$lineage[rownames(m), , drop = FALSE];
  lin[, "Species"] <- unname(a$labels[rownames(m)]);
  ms <- saved;
  ms$module.type <- "mdp";
  ms$dataSet$filt.data <- m;
  ms$dataSet$proc.phyobj <- phyloseq(otu_table(m, taxa_are_rows = TRUE), tax_table(lin),
                                     sample_data(smpl[colnames(m), , drop = FALSE]));
  on.exit({
    now <- mbSet;
    if (!is.null(now$imgSet)) saved$imgSet <- now$imgSet;   # keep the image record (report)
    assign("mbSet", saved, envir = .GlobalEnv);
  }, add = TRUE);
  assign("mbSet", ms, envir = .GlobalEnv);
  # Khoi review 2026-12-12: always the top n species (exact n + Others), Jeff's plot size, legend on the
  # right, bars 70% as thick; the Sample wise view keeps Khoi's upright layout (M7AttrSampleTaxaBar, below).
  if (!exists(".sr_run", mode = "function")) .load.scripts.on.demand("sr_plots.Rc");
  cl <- substitute(call);
  if (is.call(cl) && identical(cl[[1]], as.name("PlotSampleTaxaAundanceBar"))) {
    st <- .sr_short_begin();                       # species names cut at 40 on the plot
    on.exit(.sr_short_end(st), add = TRUE, after = FALSE);   # before mbSet is put back
    cl <- .sr_rewrite(cl, 10, parent.frame());
    cl[[1]] <- as.name("M7AttrSampleTaxaBar");
    res <- eval(cl, parent.frame());
    img <- tryCatch(eval(cl[["barplotName"]], parent.frame()), error = function(e) "");
    if (isTRUE(res == 1) && length(img) == 1 && nzchar(img)) .sr_layout(img, bar.scale = 0.7, size = FALSE);
    return(res);
  }
  # Khoi round 3 #3 (2026-12-14): the same plot size for any data, 30% narrower than the QinN plot
  # (1460 px -> 1020 px wide, 630 px high); sample names hidden above 100 samples.
  .sr_run(cl, 10, parent.frame(), bar.scale = 0.7, fixed.w = 1020);
}

#'Carrier table of one module (guide line 149: mean completeness and prevalence)
#'@return file name of the table (CSV)
M7AttrCarrierTable <- function(feature) {
  a <- .m7_attr_get();
  m <- .m7_attr_contrib_matrix(a, feature);
  tot <- sum(m);
  mean.contr <- rowMeans(m);
  if (a$pipeline == "meteor2") {
    ct <- a$contr$carrier.table;
    ct <- ct[ct$mod_id == feature, , drop = FALSE];
    ct <- ct[match(rownames(m), ct$msp_name), , drop = FALSE];
    tab <- data.frame("Species" = unname(a$labels[rownames(m)]), "MSP" = rownames(m),
                      "Genus" = a$lineage[rownames(m), "Genus"],
                      "Mean completeness" = signif(ct$mean_completeness, 3),
                      "Prevalence (% samples at threshold)" = round(100 * ct$prevalence, 1),
                      "Mean contribution" = signif(mean.contr, 4),
                      "Share of module (%)" = round(100 * rowSums(m) / tot, 2), check.names = FALSE);
  } else {
    tab <- data.frame("Species" = unname(a$labels[rownames(m)]),
                      "Genus" = a$lineage[rownames(m), "Genus"],
                      "Prevalence (% samples)" = round(100 * rowMeans(m > 0), 1),
                      "Mean contribution" = signif(mean.contr, 4),
                      "Share of pathway (%)" = round(100 * rowSums(m) / tot, 2), check.names = FALSE);
  }
  tab$Genus[is.na(tab$Genus)] <- "";
  tab <- tab[order(-mean.contr), , drop = FALSE];
  fl <- paste0("attr_carriers_", .m7_attr_safe(feature), ".csv");
  fast.write(tab, file = fl, row.names = FALSE);
  return(fl);
}

#'One-line answer for the Contributors page
M7AttrContribSummary <- function(feature) {
  a <- .m7_attr_get();
  m <- .m7_attr_contrib_matrix(a, feature);
  sh <- sort(rowSums(m) / sum(m), decreasing = TRUE);
  top <- head(sh, 3);
  unit <- ifelse(a$pipeline == "meteor2", "module", "pathway");
  paste0(a$feature.names[[feature]], " is carried by ", nrow(m), " species",
         ifelse(a$pipeline == "meteor2", paste0(" (completeness at or above ", format(a$threshold), ")"), ""),
         ". Top carriers: ", paste0(a$labels[names(top)], " (", round(100 * top), "%)", collapse = ", "),
         " of the total ", unit, " abundance.");
}

#'Completeness map (guide line 152): species | module x samples heatmap of completeness
#'@description Copy of M8PlotHostHeatmap (m8_resistome.R), itself Jeff's PlotHeatmap
#'(general_graphics.R) drawing with the same settings and the same JSON for the Heatmap viewer.
#'Rows: 50 species | module pairs: the top 5 carriers (by total contribution) of each of the
#'10 most abundant modules (pairs whose completeness is the same in every sample are left out,
#'as the viewer cannot scale them). Columns: samples. Values: completeness
#'(0 when the species was not scored in a sample). Meteor2 only.
M7PlotCompletenessMap <- function(plotNm, scaleOpt = "row", smplDist = "euclidean", clstDist = "ward.D",
                                palette = "bwm", metadata = "NA", doclust = "F", showColnm = "T", showRownm = "T",
                                unitCol = 10, unitRow = 10, fzCol = 10, fzRow = 10, annoPer = 2, fzAnno = 8,
                                ifgrp = "F", grpSel = "NA", ntop = 50) {
  a <- .m7_attr_get();
  if (a$pipeline != "meteor2") stop("The completeness map needs the Meteor2 module completeness output.", call. = FALSE);
  suppressMessages(library(iheatmapr));
  suppressMessages(library(viridis));
  set.seed(2805614);
  data1 <- .m7_attr_completeness_pairs(a, ntop);

  m <- .m7_attr_meta(metadata);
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
  if (ifgrp == "T" && grpSel %in% colnames(annotation)) {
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
  # Khoi review 2026-12-13: Jeff's size formula, capped at 1000 x 1000 px
  w <- min(w, 1000); h <- min(h, 1000);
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
    name = "Completeness", x_categorical = TRUE,
    layout = list(font = list(size = fzAnno)),
    colors = colors,
    colorbar_grid = setup_colorbar_grid(nrows = nr, x_start = 1.1, y_start = ys, x_spacing = 0.15)
  ) %>%
    add_col_annotation(annotation, side = "top", size = sz, buffer = bf, inner_buffer = bf / 3) %>%
    add_row_dendro(dend_row, side = "right");
  if (showColnm == "T") p <- p %>% add_col_labels(size = 0.2, font = list(size = fzCol));
  # as the Host attribution heatmap (Khoi 2026-12-11): species | module labels 2 sizes larger
  if (showRownm == "T") p <- p %>% add_row_labels(size = 0.2, font = list(size = fzRow + 2), side = "left");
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

# top species | module pairs of the completeness table (rows) x samples
.m7_attr_completeness_pairs <- function(a, ntop = 50, per.module = 5) {
  x <- a$ctx$completeness;
  x <- x[x$mod_id %in% a$features, , drop = FALSE];
  key <- paste(x$msp_name, x$mod_id, sep = "\t");
  keys <- unique(key);
  M <- matrix(0, nrow = length(keys), ncol = length(a$samples), dimnames = list(keys, a$samples));
  M[cbind(match(key, keys), match(x$sample, a$samples))] <- x$completeness;
  s <- apply(M, 1, sd);
  M <- M[s > 0, , drop = FALSE];
  # rows: the top 5 carriers (by total contribution) of each of the most abundant modules,
  # until ntop rows (one species alone carries the top 50 pairs otherwise)
  lk <- paste(a$long$id, a$long$feature, sep = "\t");
  tot <- tapply(a$long$contribution, lk, sum);
  score <- tot[rownames(M)]; score[is.na(score)] <- 0;
  mod <- sub("^.*\t", "", rownames(M));
  pick <- character(0);
  for (f in a$features) {
    ix <- which(mod == f & score > 0);
    pick <- c(pick, rownames(M)[head(ix[order(-score[ix])], per.module)]);
    if (length(pick) >= ntop) break;
  }
  M <- M[head(pick, ntop), , drop = FALSE];
  pr <- do.call(rbind, strsplit(rownames(M), "\t", fixed = TRUE));
  # species names cut at 40 characters on the map (Khoi review 2026-12-13); kept unique with the MSP ID
  if (!exists(".sr_cut_label", mode = "function")) .load.scripts.on.demand("sr_plots.Rc");
  sp <- .sr_cut_label(unname(a$labels[pr[, 1]]));
  rn <- paste(sp, pr[, 2], sep = " | ");
  d <- rn %in% rn[duplicated(rn)];
  if (any(d)) rn[d] <- paste(paste0(sp[d], " [", pr[d, 1], "]"), pr[d, 2], sep = " | ");
  rownames(M) <- rn;
  M;
}

#'Completeness table download (guide line 155): species, module, mean completeness, share at threshold
M7AttrCompletenessTable <- function() {
  a <- .m7_attr_get();
  if (a$pipeline != "meteor2") stop("The completeness map needs the Meteor2 module completeness output.", call. = FALSE);
  x <- a$ctx$completeness;
  x <- x[x$mod_id %in% a$features, , drop = FALSE];
  n <- length(a$samples);
  agg <- stats::aggregate(cbind(sum = x$completeness, hit = as.numeric(x$completeness >= a$threshold - 1e-12)) ~ msp_name + mod_id, data = x, FUN = sum);
  tab <- data.frame(species = unname(a$labels[agg$msp_name]), msp = agg$msp_name, module = agg$mod_id,
                    mean_completeness = signif(agg$sum / n, 4), share_at_threshold = signif(agg$hit / n, 4),
                    check.names = FALSE);
  tab <- tab[order(tab$module, -tab$share_at_threshold, -tab$mean_completeness), ];
  fast.write(tab, file = "attr_completeness.csv", row.names = FALSE);
  return(nrow(tab));
}

## ---------------------------------------------------------------- Functional redundancy

# module x sample carrier count and Shannon diversity of contributions (m7_function.R math)
.m7_attr_redundancy <- function(a) {
  if (!is.null(a$red)) return(a$red);
  if (a$pipeline == "meteor2") {
    r <- M7ComputeRedundancy(a$ctx, threshold = a$threshold, modules = a$features);
  } else {
    r <- M7ComputeHumannRedundancy(a$hx, features = a$features);
    names(r)[names(r) == "feature_id"] <- "mod_id";
  }
  a$red <- r;
  assign(".attrData", a, envir = .GlobalEnv);
  r;
}

#'Opens the Functional redundancy test page (copy of UnivariateTests.xhtml)
#'@description While the page is open, the session's mbSet holds the redundancy table
#'(modules x samples; carrier count or Shannon diversity) in place of the module table, so
#'Jeff's Single-factor functions (PerformUnivarTest, ..., GenerateCompJson, PlotBoxData) test
#'it unchanged. M7AttrRedundancyLeave puts the session's mbSet back (called by the Java side
#'as soon as another page is opened).
#'@param metric "carrier_count" or "shannon"
M7AttrRedundancyEnter <- function(metric = "carrier_count") {
  suppressMessages(library(phyloseq));
  a <- .m7_attr_get();
  r <- .m7_attr_redundancy(a);
  if (!metric %in% c("carrier_count", "shannon")) metric <- "carrier_count";
  fun <- .m7_attr_fun_mbset();
  smpl <- data.frame(fun$dataSet$sample_data, check.names = FALSE);
  feats <- a$features;
  M <- matrix(0, nrow = length(feats), ncol = nrow(smpl), dimnames = list(feats, rownames(smpl)));
  ok <- r$mod_id %in% feats & r$sample %in% rownames(smpl);
  M[cbind(match(r$mod_id[ok], feats), match(r$sample[ok], rownames(smpl)))] <- r[[metric]][ok];
  M <- M[apply(M, 1, function(v) length(unique(v)) > 1), , drop = FALSE];
  if (nrow(M) < 2) stop("Fewer than two modules vary in redundancy between samples.", call. = FALSE);
  if (!exists(".attrSaved", envir = .GlobalEnv, inherits = FALSE)) assign(".attrSaved", fun, envir = .GlobalEnv);
  ms <- fun;
  ph <- phyloseq(otu_table(M, taxa_are_rows = TRUE), sample_data(smpl));
  ms$dataSet$filt.data <- M;
  ms$dataSet$proc.phyobj <- ph;
  ms$dataSet$norm.phyobj <- ph;
  # PerformUnivarTest reuses edgeR log2FC cached for the same variable and level: "" makes it
  # compute them on the redundancy table (the cached ones belong to the module table)
  ms$analSet$var.type <- "";
  if (!is.list(ms$analSet[["rnaseq", exact = TRUE]])) ms$analSet[["rnaseq"]] <- list();
  if (is.null(ms$analSet[["rnaseq.taxalvl", exact = TRUE]])) ms$analSet[["rnaseq.taxalvl"]] <- "";
  assign("mbSet", ms, envir = .GlobalEnv);
  out <- r;
  colnames(out)[colnames(out) == "mod_id"] <- ifelse(a$pipeline == "meteor2", "module", "pathway");
  fast.write(out, file = "attr_redundancy.csv", row.names = FALSE);
  return(nrow(M));
}

#'Puts the session's mbSet back after the Functional redundancy test page
M7AttrRedundancyLeave <- function() {
  if (exists(".attrSaved", envir = .GlobalEnv, inherits = FALSE)) {
    saved <- get(".attrSaved", envir = .GlobalEnv);
    now <- mbSet;
    if (!is.null(now$imgSet)) saved$imgSet <- now$imgSet;   # keep the image record (report)
    assign("mbSet", saved, envir = .GlobalEnv);
    rm(".attrSaved", envir = .GlobalEnv);
    return(1);
  }
  return(0);
}

## ---------------------------------------------------------------- Contribution shift

#'Contribution shift (guide line 150): per-carrier difference in mean contribution between two
#'groups, ranked, as a waterfall from group A's total to group B's
#'@description M7ComputeContributionShift / M7ComputeHumannContributionShift and
#'M7PlotContributionShift (m7_function.R). Writes attr_shift_<feature>.csv.
#'@return one-line answer
M7AttrShift <- function(feature, meta.nm, grpA, grpB, top = 20, imgName = "attr_shift_0", format = "png", dpi = 72) {
  a <- .m7_attr_get();
  m <- .m7_attr_meta(meta.nm);
  if (identical(grpA, grpB)) stop("Please choose two different groups.", call. = FALSE);
  g <- setNames(as.character(m$smpl[a$samples, m$meta.nm]), a$samples);
  if (!all(c(grpA, grpB) %in% g)) stop("Both groups must be present in the selected metadata column.", call. = FALSE);
  if (a$pipeline == "meteor2") {
    sh <- M7ComputeContributionShift(a$ctx, feature, g, threshold = a$threshold, group.levels = c(grpA, grpB));
    sh$species <- unname(a$labels[sh$msp_name]);
  } else {
    sh <- M7ComputeHumannContributionShift(a$hx, feature, g, group.levels = c(grpA, grpB));
    if (!nrow(sh)) stop(paste0(feature, " has no species-stratified contribution in these groups."), call. = FALSE);
    sh$msp_name <- sh$taxon;
    sh$mod_id <- sh$feature_id;
    sh$species <- sh$taxon;
  }
  if (!nrow(sh)) stop(paste0(feature, " has no carrier species in these groups."), call. = FALSE);
  top <- max(1L, as.integer(top));
  # Khoi review 2026-12-13: species names cut at 40 characters on the plot (full names in the CSV);
  # title = "ID | name" cut at 40 characters, the full name stays in the one-line answer
  if (!exists(".sr_cut_label", mode = "function")) .load.scripts.on.demand("sr_plots.Rc");
  if (!exists(".m7_ma_names", mode = "function")) .load.scripts.on.demand("m7_module_abundance.Rc");
  sh.plot <- sh; sh.plot$species <- .sr_cut_label(sh.plot$species);
  p <- M7PlotContributionShift(sh.plot, top.carriers = top);
  ttl <- if (a$pipeline == "meteor2") .m7_ma_names(feature) else .sr_cut_label(a$feature.names[[feature]]);
  p <- p + ggplot2::labs(title = paste0(ttl, ": contribution shift"),
                         x = paste0("Mean contribution, from ", grpA, " total to ", grpB, " total"),
                         fill = "Higher in");
  # Khoi feedback #1 (2026-12-14): species names one size larger (theme_bw 8.8 -> 10 pt) and a gap
  # between the names and the Y axis title, so they never overlap
  p <- p + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 10),
                          axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 12)));
  h <- max(5, 0.28 * (min(top, nrow(sh)) + 3) + 1.5);
  Cairo::Cairo(file = paste0(imgName, ".", format), unit = "in", dpi = dpi, width = 9, height = h, type = format, bg = "white");
  print(p);
  dev.off();
  out <- data.frame(species = sh$species, id = sh$msp_name, group_a = grpA, group_b = grpB,
                    mean_a = signif(sh$mean_a, 5), mean_b = signif(sh$mean_b, 5), shift = signif(sh$shift, 5),
                    check.names = FALSE);
  if (a$pipeline != "meteor2") out$id <- NULL;
  fast.write(out, file = paste0("attr_shift_", .m7_attr_safe(feature), ".csv"), row.names = FALSE);
  tot.a <- sum(sh$mean_a); tot.b <- sum(sh$mean_b);
  up <- sh[sh$shift > 0, , drop = FALSE]; dn <- sh[sh$shift < 0, , drop = FALSE];
  who <- function(d, n = 2) paste(head(d$species[order(-abs(d$shift))], n), collapse = ", ");
  msg <- paste0("Mean ", a$feature.names[[feature]], " abundance goes from ", signif(tot.a, 3), " in ", grpA, " to ",
                signif(tot.b, 3), " in ", grpB, " (", ifelse(tot.b >= tot.a, "+", ""), signif(100 * (tot.b - tot.a) / max(tot.a, 1e-12), 3), "%). ");
  if (nrow(up)) msg <- paste0(msg, "Largest gains in ", grpB, ": ", who(up), ". ");
  if (nrow(dn)) msg <- paste0(msg, "Largest losses: ", who(dn), ".");
  return(msg);
}

## ---------------------------------------------------------------- Functional redundancy: Khoi's method
## Port of Khoi's report meteor2-functional-redundancy-60samples-v0.16-rerun (Meteor2 only),
## without its PCoA biplot and heatmaps (agreed). Same filters, carrier rule, Top 50 selection,
## permutation tests, carrier explorer and Baseline Redundancy Retention.
##   - MSPs: TSS %, kept when prevalence > 10% and mean >= 0.01%; carrier = completeness >= the
##     threshold and abundance > 0 in that sample.
##   - Modules: rebuilt from the qualifying MSPs, TSS %, kept when prevalence > 10% and mean >= 0.01%.
##   - Top 50: modules ranked by sqrt(rho1^2 + rho2^2), Spearman correlations of carrier counts
##     with the first two axes of a Bray-Curtis PCoA of the carrier counts (the PCoA is not shown).
##   - Tests: Kruskal-Wallis permutation (9,999, seed 90, BH over the 50), pairwise Wilcoxon
##     permutation (exact up to 20,000 assignments, else 9,999; BH over all module-contrast tests).
##   - BRR: per module, reference threshold = quantile (type 7) of carrier counts in the reference
##     group; modules with threshold 0 are excluded; BRR = 100 x (1 - modules below / eligible).

.m7_carrier_palette <- function(levels) {
  setNames(c("#264D59", "#43978D", "#F9E07F", "#F9AD6A", "#D46C4E", "#C2649A")[seq_along(levels)], levels);
}

.m7_carrier_theme <- function() {
  ggplot2::theme_classic(base_size = 12) + ggplot2::theme(
    text = ggplot2::element_text(colour = "#202731"), axis.title = ggplot2::element_text(face = "bold"),
    legend.position = "top", strip.background = ggplot2::element_rect(fill = "#f4f6f8", colour = NA),
    strip.text = ggplot2::element_text(face = "bold"));
}

# Khoi's factor_pairwise_tests (copied)
.m7_carrier_pairwise <- function(top_counts, groups, group_names, group_medians,
                                permutations_n = 9999L, exact_limit = 20000L, seed = 90L) {
  pairs <- combn(group_names, 2L, simplify = FALSE);
  output <- lapply(seq_along(pairs), function(index) {
    pair <- pairs[[index]];
    a <- which(groups == pair[1L]); b <- which(groups == pair[2L]);
    ranks <- apply(top_counts[c(a, b), , drop = FALSE], 2L, rank);
    n <- nrow(ranks); na <- length(a);
    assignments <- choose(n, na);
    if (is.finite(assignments) && assignments <= exact_limit) {
      subsets <- combn(n, na);
      design <- matrix(0, nrow = ncol(subsets), ncol = n);
      design[cbind(rep(seq_len(ncol(subsets)), each = nrow(subsets)), as.vector(subsets))] <- 1;
      centered <- abs(design %*% ranks - na * (n + 1) / 2);
      p <- colMeans(sweep(centered, 2L, centered[1L, ], ">="));
      method <- "Exact permutation"; used <- nrow(design);
    } else {
      set.seed(seed + index);
      subsets <- replicate(permutations_n, sample.int(n, na, replace = FALSE));
      design <- matrix(0, nrow = permutations_n, ncol = n);
      design[cbind(rep(seq_len(permutations_n), each = na), as.vector(subsets))] <- 1;
      centered <- abs(design %*% ranks - na * (n + 1) / 2);
      observed <- abs(colSums(ranks[seq_len(na), , drop = FALSE]) - na * (n + 1) / 2);
      p <- (1 + colSums(sweep(centered, 2L, observed - 1e-10, ">="))) / (1 + permutations_n);
      method <- "Monte Carlo permutation"; used <- permutations_n;
    }
    data.frame(Module = colnames(top_counts), Contrast = paste(pair[2L], "-", pair[1L]),
               Median_difference = unname(group_medians[, pair[2L]] - group_medians[, pair[1L]]),
               p = p, Method = method, Assignments = used, row.names = NULL);
  });
  do.call(rbind, output);
}

# Khoi's filter_meteor2_msp_first + build_meteor2_carrier_matrices (same rules)
.m7_carrier_data <- function(a, prevalence = 0.10, mean.tss = 0.01) {
  cutoff <- a$threshold;
  raw.msp <- a$abund;
  raw.msp <- raw.msp[, colSums(raw.msp) > 0, drop = FALSE];
  sample.ids <- colnames(raw.msp);
  msp.tss <- .m7_tss_percent(raw.msp);
  keep.msp <- rowMeans(msp.tss > 0) > prevalence & rowMeans(msp.tss) >= mean.tss;
  if (!any(keep.msp)) stop("The MSP filters removed every MSP.", call. = FALSE);
  retained.raw <- raw.msp[keep.msp, , drop = FALSE];
  retained.tss <- msp.tss[keep.msp, , drop = FALSE];
  # completeness of the retained MSPs, all modules (read again: the session keeps filtered modules only)
  comp <- .m7_attr_read(a$comp.file, colClasses = list(character = 1:2));
  colnames(comp)[1:2] <- c("msp_name", "mod_id");
  module.ids <- unique(as.character(comp$mod_id));
  comp <- comp[comp$msp_name %in% rownames(retained.raw), c("msp_name", "mod_id", sample.ids), drop = FALSE];
  long <- data.table::melt(data.table::as.data.table(comp), id.vars = c("msp_name", "mod_id"),
                           variable.name = "sample", value.name = "completeness", variable.factor = FALSE);
  long <- as.data.frame(long[!is.na(long$completeness), ]);
  index <- cbind(match(long$msp_name, rownames(retained.raw)), match(long$sample, sample.ids));
  abundance <- retained.raw[index];
  pass <- is.finite(long$completeness) & long$completeness >= cutoff & abundance > 0;
  q <- long[pass, , drop = FALSE];
  q$carrier.abundance <- abundance[pass];
  raw.modules <- matrix(0, nrow = length(module.ids), ncol = length(sample.ids), dimnames = list(module.ids, sample.ids));
  if (nrow(q)) {
    offset <- match(q$mod_id, module.ids) + (match(q$sample, sample.ids) - 1L) * length(module.ids);
    summed <- rowsum(q$carrier.abundance, offset, reorder = FALSE);
    raw.modules[as.integer(rownames(summed))] <- summed[, 1L];
  }
  has.carrier <- rowSums(raw.modules > 0) > 0;
  module.tss <- .m7_tss_percent(raw.modules);
  keep.module <- has.carrier & rowMeans(module.tss > 0) > prevalence & rowMeans(module.tss) >= mean.tss;
  if (!any(keep.module)) stop("The module filters removed every module.", call. = FALSE);
  panel <- module.ids[keep.module];
  q <- q[q$mod_id %in% panel, , drop = FALSE];
  # carrier counts: qualifying MSPs per module and sample
  nm <- length(panel);
  cell <- match(q$mod_id, panel) + (match(q$sample, sample.ids) - 1L) * nm;
  counts <- matrix(tabulate(cell, nbins = nm * length(sample.ids)), nrow = nm, dimnames = list(panel, sample.ids));
  list(msp = retained.tss, records = q, panel = panel, counts = t(counts),
       msp.steps = c(nrow(raw.msp), sum(keep.msp)), module.steps = c(length(module.ids), sum(has.carrier), sum(keep.module)));
}

.m7_carrier_groups <- function(meta.nm, samples) {
  m <- .m7_attr_meta(meta.nm);
  v <- m$smpl[samples, m$meta.nm];
  lab <- trimws(as.character(v));
  if (any(is.na(v) | !nzchar(lab))) stop(paste0("Every sample needs a value of ", m$meta.nm, "."), call. = FALSE);
  lv <- if (is.factor(v)) levels(v)[levels(v) %in% lab] else unique(lab);
  if (setequal(lv, c("Young", "Elderly", "Centenarian"))) lv <- c("Young", "Elderly", "Centenarian");
  sz <- table(factor(lab, levels = lv));
  if (length(lv) < 2 || length(lv) > 6 || min(sz) < 5)
    stop(paste0("This method needs a metadata column with 2 to 6 groups and at least five samples in each group (", m$meta.nm, ": ",
                paste0(names(sz), " ", sz, collapse = ", "), ")."), call. = FALSE);
  list(meta.nm = m$meta.nm, group = factor(lab, levels = lv), levels = lv);
}

#'Carrier counts, Top 50 and permutation tests (Khoi's method)
#'@return one-line answer; writes attr_khoi_top50.csv and attr_khoi_counts.csv
M7CarrierRedundancy <- function(meta.nm, imgName = "attr_khoi_box_0", format = "png", dpi = 72) {
  a <- .m7_attr_get();
  if (a$pipeline != "meteor2") stop("This method needs the Meteor2 module completeness output.", call. = FALSE);
  d <- .m7_carrier_data(a);
  counts <- d$counts;
  samples <- rownames(counts);
  gr <- .m7_carrier_groups(meta.nm, samples);
  group <- gr$group; group_names <- gr$levels;
  n_permutations <- 9999L; seed <- 90L;
  set.seed(seed);
  permutations <- permute::shuffleSet(nrow(counts), nset = n_permutations);
  distance <- vegan::vegdist(counts, method = "bray");
  ord <- vegan::wcmdscale(distance, eig = TRUE);
  axes <- as.data.frame(ord$points[, 1:2, drop = FALSE]); names(axes) <- c("PCo1", "PCo2");
  variable_module <- apply(counts, 2, function(x) length(unique(x)) > 1L);
  module_ids <- colnames(counts)[variable_module];
  axis_test <- function(axis) vapply(module_ids, function(id) {
    t <- stats::cor.test(counts[, id], axes[[axis]], method = "spearman", exact = FALSE);
    c(rho = unname(t$estimate), p = t$p.value);
  }, numeric(2));
  a1 <- axis_test("PCo1"); a2 <- axis_test("PCo2");
  vectors <- data.frame(Module = module_ids, PCo1 = a1["rho", ], PCo2 = a2["rho", ], row.names = NULL);
  vectors$strength <- sqrt(vectors$PCo1^2 + vectors$PCo2^2);
  vectors <- vectors[order(-vectors$strength, vectors$Module), ];
  top_ids <- head(vectors$Module, 50L);
  top_counts <- counts[, top_ids, drop = FALSE];
  rank_group_p <- function(x) {
    ranks <- rank(x, ties.method = "average");
    permuted_ranks <- matrix(ranks[permutations], nrow = nrow(permutations));
    score <- numeric(nrow(permutations)); observed <- 0;
    for (level in group_names) {
      rows <- which(group == level);
      score <- score + rowSums(permuted_ranks[, rows, drop = FALSE])^2 / length(rows);
      observed <- observed + sum(ranks[rows])^2 / length(rows);
    }
    (1 + sum(score >= observed - 1e-10)) / (1 + nrow(permutations));
  };
  tests <- data.frame(Module = top_ids, p = apply(top_counts, 2L, rank_group_p), row.names = NULL);
  tests$q <- p.adjust(tests$p, method = "BH");
  medians <- sapply(group_names, function(l) apply(top_counts[group == l, , drop = FALSE], 2L, median));
  medians <- matrix(medians, ncol = length(group_names), dimnames = list(top_ids, group_names));
  pw <- .m7_carrier_pairwise(top_counts, group, group_names, medians, permutations_n = n_permutations, seed = seed);
  pw$q <- p.adjust(pw$p, method = "BH");
  discovered <- tests$Module[tests$q < .05];

  tab <- data.frame("Rank" = seq_along(top_ids), "Module" = top_ids,
                    "Combined Spearman score" = signif(vectors$strength[match(top_ids, vectors$Module)], 3),
                    "Omnibus p" = signif(tests$p, 3), "Omnibus q (BH)" = signif(tests$q, 3), check.names = FALSE);
  for (l in group_names) tab[[paste("Median carriers", l)]] <- unname(medians[top_ids, l]);
  for (ct in unique(pw$Contrast)) {
    r <- pw[pw$Contrast == ct, ]; r <- r[match(top_ids, r$Module), ];
    tab[[paste0(ct, " q (BH)")]] <- signif(r$q, 3);
  }
  fast.write(tab, file = "attr_khoi_top50.csv", row.names = FALSE);
  full <- pw; full$p <- signif(full$p, 4); full$q <- signif(full$q, 4);
  fast.write(full, file = "attr_khoi_pairwise.csv", row.names = FALSE);
  cnt <- data.frame(sample = samples, group = as.character(group), counts, check.names = FALSE);
  fast.write(cnt, file = "attr_khoi_counts.csv", row.names = FALSE);

  # figure: carrier counts of the discovered modules (up to 12, by q), boxplots by group
  show <- if (length(discovered)) head(tests$Module[order(tests$q, tests$p)][tests$q[order(tests$q, tests$p)] < .05], 12) else head(tests$Module[order(tests$q, tests$p)], 6);
  df <- data.frame(Module = rep(show, each = length(samples)), Group = rep(group, length(show)),
                   Carriers = as.vector(counts[, show, drop = FALSE]));
  df$Module <- factor(df$Module, levels = show);
  pal <- .m7_carrier_palette(group_names);
  p <- ggplot2::ggplot(df, ggplot2::aes(x = Group, y = Carriers, fill = Group)) +
    ggplot2::geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.85) +
    ggplot2::geom_jitter(width = 0.12, size = 1.4, colour = "#202731", alpha = 0.7) +
    ggplot2::facet_wrap(~Module, scales = "free_y", ncol = 4) +
    ggplot2::scale_fill_manual(values = pal) +
    ggplot2::labs(x = NULL, y = "Carrier MSPs (completeness at or above threshold)",
                  title = if (length(discovered)) "Modules whose carrier counts differ between groups (q < 0.05)" else "Top modules by omnibus p (none at q < 0.05)") +
    .m7_carrier_theme() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1), legend.position = "none");
  rows <- ceiling(length(show) / 4);
  Cairo::Cairo(file = paste0(imgName, ".", format), unit = "in", dpi = dpi, width = 10, height = 1.2 + 2.6 * rows, type = format, bg = "white");
  print(p); dev.off();

  a$khoi <- list(d = d, group = group, levels = group_names, meta.nm = gr$meta.nm, tests = tests, top = top_ids);
  assign(".attrData", a, envir = .GlobalEnv);
  return(paste0(length(discovered), " of the Top 50 modules have carrier counts that differ across ", gr$meta.nm,
                " (Kruskal-Wallis permutation test, BH q < 0.05; ", length(d$panel), " modules and ", d$msp.steps[2],
                " MSPs kept by the filters)."));
}

#'Carrier explorer (Khoi's method): carrier species abundance of one module in every sample
M7CarrierExplorer <- function(module, imgName = "attr_khoi_exp_0", format = "png", dpi = 72, top_n = 20L) {
  a <- .m7_attr_get();
  k <- a$khoi;
  if (is.null(k)) stop("Run the carrier count analysis first.", call. = FALSE);
  d <- k$d;
  if (!module %in% d$panel) stop(paste0(module, " is not among the modules kept by the filters."), call. = FALSE);
  samples <- rownames(d$counts);
  q <- d$records[d$records$mod_id == module, , drop = FALSE];
  q$abundance <- d$msp[cbind(match(q$msp_name, rownames(d$msp)), match(q$sample, samples))];
  sp <- trimws(as.character(a$lineage[q$msp_name, "Species"]));
  miss <- is.na(sp) | !nzchar(sp) | tolower(sp) %in% c("na", "n/a", "unknown", "unclassified");
  sp[miss] <- paste0("Unresolved species (", q$msp_name[miss], ")");
  q$species <- sp;
  means <- tapply(q$abundance, q$species, sum) / length(samples);
  ranked <- names(sort(means, decreasing = TRUE));
  top <- head(ranked[!startsWith(ranked, "Unresolved")], top_n);
  q$Species <- ifelse(q$species %in% top, q$species, "Other carriers");
  agg <- stats::aggregate(abundance ~ sample + Species, data = q, FUN = sum);
  agg$Group <- k$group[match(agg$sample, samples)];
  ord <- samples[order(k$group, -d$counts[, module])];
  agg$sample <- factor(agg$sample, levels = ord);
  agg$Species <- factor(agg$Species, levels = c(top, "Other carriers"));
  cols <- c("#4E79A7", "#F28E2B", "#59A14F", "#E15759", "#B07AA1", "#76B7B2", "#EDC948", "#9C755F", "#FF9DA7", "#6F5A9C",
            "#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#A6761D", "#1F78B4", "#33A02C", "#A6CEE3", "#B15928");
  pal <- c(setNames(cols[seq_along(top)], top), "Other carriers" = "#b7b7b7");
  lab <- data.frame(sample = factor(samples, levels = ord), Group = k$group, n = d$counts[, module],
                    y = vapply(samples, function(s) sum(agg$abundance[agg$sample == s]), 0));
  p <- ggplot2::ggplot(agg, ggplot2::aes(x = sample, y = abundance, fill = Species)) +
    ggplot2::geom_col(width = 0.85) +
    ggplot2::facet_grid(. ~ Group, scales = "free_x", space = "free_x") +
    ggplot2::scale_fill_manual(values = pal) +
    ggplot2::labs(x = NULL, y = "Carrier abundance (% of retained MSPs)", fill = NULL,
                  title = paste0(module, ": carrier species in each sample (numbers = carrier MSPs)")) +
    .m7_carrier_theme() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
                                        legend.position = "right", legend.text = ggplot2::element_text(size = 8));
  if (length(samples) <= 50) p <- p + ggplot2::geom_text(data = lab, ggplot2::aes(x = sample, y = y, label = n), inherit.aes = FALSE, vjust = -0.4, size = 2.6);
  Cairo::Cairo(file = paste0(imgName, ".", format), unit = "in", dpi = dpi, width = 12, height = 6, type = format, bg = "white");
  print(p); dev.off();
  st <- tapply(d$counts[, module], k$group, median);
  return(paste0(module, ": median carrier MSPs per sample ", paste0(names(st), " ", st, collapse = ", "), "."));
}

#'Baseline Redundancy Retention (Khoi's method)
#'@param ref reference group; prob reference percentile (0.10, 0.25 or 0.50); types module types kept
M7CarrierBRR <- function(ref, prob = 0.25, types = c("KEGG", "GMM", "GBM"), imgName = "attr_khoi_brr_0", format = "png", dpi = 72) {
  a <- .m7_attr_get();
  k <- a$khoi;
  if (is.null(k)) stop("Run the carrier count analysis first.", call. = FALSE);
  counts <- k$d$counts;
  if (!ref %in% k$levels) stop("Select a reference group with samples.", call. = FALSE);
  if (!(prob > 0 && prob < 1)) stop("Choose a reference percentile between 0 and 100.", call. = FALSE);
  mt <- ifelse(grepl("^MGB[0-9]", colnames(counts)), "GBM", ifelse(grepl("^MF[0-9]", colnames(counts)), "GMM", "KEGG"));
  sel <- colnames(counts)[mt %in% types];
  if (!length(sel)) stop("No module of the selected types was kept by the filters.", call. = FALSE);
  refr <- which(k$group == ref);
  thr <- vapply(sel, function(m) unname(stats::quantile(counts[refr, m], prob, type = 7)), 0);
  elig <- sel[thr > 0];
  if (!length(elig)) stop("No selected module has a positive reference threshold.", call. = FALSE);
  below <- vapply(seq_len(nrow(counts)), function(i) sum(counts[i, elig] < thr[elig]), 0);
  score <- 100 * (1 - below / length(elig));
  tab <- data.frame("Sample" = rownames(counts), "Group" = as.character(k$group), "BRR (%)" = round(score, 2),
                    "Modules below reference" = below, "Eligible modules" = length(elig), check.names = FALSE);
  fast.write(tab, file = "attr_khoi_brr.csv", row.names = FALSE);
  th <- data.frame(module = sel, reference_threshold = thr, eligible = sel %in% elig);
  fast.write(th, file = "attr_khoi_brr_thresholds.csv", row.names = FALSE);
  df <- data.frame(Group = k$group, BRR = score);
  pal <- .m7_carrier_palette(k$levels);
  p <- ggplot2::ggplot(df, ggplot2::aes(x = Group, y = BRR, fill = Group)) +
    ggplot2::geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.85) +
    ggplot2::geom_jitter(width = 0.12, size = 2, colour = "#202731", alpha = 0.75) +
    ggplot2::scale_fill_manual(values = pal) +
    ggplot2::labs(x = NULL, y = "Baseline Redundancy Retention (%)",
                  title = paste0("Reference: ", ref, " (Q", round(100 * prob), "), ", length(elig), " eligible modules")) +
    .m7_carrier_theme() + ggplot2::theme(legend.position = "none");
  Cairo::Cairo(file = paste0(imgName, ".", format), unit = "in", dpi = dpi, width = 7, height = 5.5, type = format, bg = "white");
  print(p); dev.off();
  md <- tapply(score, k$group, median);
  return(paste0("Median retention: ", paste0(names(md), " ", round(md, 1), "%", collapse = ", "),
                ". A sample at 100% has every eligible module at or above the ", ref, " Q", round(100 * prob), " carrier count."));
}

## ---------------------------------------------------------------- Functional redundancy: microeco method
## microeco trans_func, abundance-weighted functional redundancy (Liu et al. 2021):
##   FR(sample, function) = 100 x sum(abundance x trait) / sum(abundance), over taxa present in the sample.
## Traits: HUMAnN -> MetaPhlAn species matched to the NJC19 database (cal_func / cal_spe_func);
##         Meteor2 -> MSP carries a module when its completeness is at or above the threshold in at least
##         half of the samples where the MSP is detected (agreed with Khoi 2026-12-11).
## Ranking: random forest (500 trees, seed 90) MeanDecreaseGini for the selected metadata column.

.m7_attr_meteor2_traits <- function(a, msp) {
  comp <- .m7_attr_read(a$comp.file, colClasses = list(character = 1:2));
  colnames(comp)[1:2] <- c("msp_name", "mod_id");
  comp <- comp[comp$msp_name %in% msp, c("msp_name", "mod_id", a$samples), drop = FALSE];
  cm <- as.matrix(comp[, a$samples, drop = FALSE]); cm[is.na(cm)] <- 0;
  det <- a$abund[comp$msp_name, a$samples, drop = FALSE] > 0;
  nd <- rowSums(det);
  share <- ifelse(nd > 0, rowSums(det & cm >= a$threshold) / pmax(nd, 1), 0);
  hit <- comp[share >= 0.5, c("msp_name", "mod_id"), drop = FALSE];
  mods <- sort(unique(hit$mod_id));
  tr <- matrix(0, nrow = length(msp), ncol = length(mods), dimnames = list(msp, mods));
  tr[cbind(match(hit$msp_name, msp), match(hit$mod_id, mods))] <- 1;
  as.data.frame(tr, check.names = FALSE);
}

#'Functional redundancy with microeco (trans_func, abundance weighted)
#'@return one-line answer; writes attr_microeco_fr.csv (samples x functions) and attr_microeco_rank.csv
M7AttrMicroeco <- function(meta.nm, imgName = "attr_microeco_0", format = "png", dpi = 72, top = 15L) {
  if (!requireNamespace("microeco", quietly = TRUE)) stop("The R package microeco is not installed on the server.", call. = FALSE);
  if (!requireNamespace("randomForest", quietly = TRUE)) stop("The R package randomForest is not installed on the server.", call. = FALSE);
  a <- .m7_attr_get();
  m <- .m7_attr_meta(meta.nm);
  samples <- a$samples;
  otu <- a$abund[, samples, drop = FALSE];
  otu <- otu[rowSums(otu) > 0, , drop = FALSE];
  lin <- a$lineage[match(rownames(otu), rownames(a$lineage)), , drop = FALSE];
  if (a$pipeline == "humann") {
    # species names from MetaPhlAn; lineage from the MetaPhlAn rows (prefix-free, as NJC19 expects).
    # Khoi round 3 #2 (2026-12-14): a$lineage holds only the species in the stratified pathway table, so
    # MetaPhlAn species without stratified rows gave "subscript out of bounds"; use the full MetaPhlAn lineage.
    L <- if (!is.null(a$sp.lineage)) a$sp.lineage else a$lineage;
    lin <- L[match(rownames(otu), rownames(L)), , drop = FALSE];
    rownames(lin) <- rownames(otu);
    lin[is.na(lin)] <- "";
    lin[, "Species"] <- rownames(otu);
  }
  lin[is.na(lin)] <- "";
  tax <- as.data.frame(lin, stringsAsFactors = FALSE); rownames(tax) <- rownames(otu);
  tax$Kingdom[!nzchar(tax$Kingdom)] <- "Bacteria";
  smp <- data.frame(SampleID = samples, Group = as.character(m$smpl[samples, m$meta.nm]), row.names = samples, stringsAsFactors = FALSE);
  ds <- microeco::microtable$new(otu_table = as.data.frame(otu, check.names = FALSE), sample_table = smp, tax_table = tax);
  t1 <- microeco::trans_func$new(ds);
  t1$for_what <- "prok";
  if (a$pipeline == "humann") {
    if ("cal_func" %in% names(t1)) t1$cal_func(prok_database = "NJC19") else t1$cal_spe_func(prok_database = "NJC19");
    db <- "NJC19 database";
  } else {
    tr <- .m7_attr_meteor2_traits(a, rownames(t1$otu_table));
    t1$res_func <- tr; t1$res_spe_func <- tr;
    db <- paste0("Meteor2 module completeness (carrier at or above ", a$threshold, " in at least half of the samples where the MSP is detected)");
  }
  if ("cal_func_FR" %in% names(t1)) {
    t1$cal_func_FR(abundance_weighted = TRUE, perc = TRUE); fr <- t1$res_func_FR;
  } else {
    t1$cal_spe_func_perc(abundance_weighted = TRUE); fr <- t1$res_spe_func_perc;
  }
  fr <- as.matrix(fr[samples, , drop = FALSE]);
  fr <- fr[, apply(fr, 2, function(x) length(unique(x)) > 1), drop = FALSE];
  if (!ncol(fr)) stop("No function varies between samples.", call. = FALSE);
  fast.write(data.frame(sample = samples, group = smp$Group, fr, check.names = FALSE), file = "attr_microeco_fr.csv", row.names = FALSE);

  grp <- factor(smp$Group);
  if (nlevels(grp) < 2) stop("Select a metadata column with at least two groups.", call. = FALSE);
  set.seed(90);
  x <- fr; colnames(x) <- make.names(colnames(fr), unique = TRUE);
  rf <- randomForest::randomForest(x = x, y = grp, ntree = 500, importance = TRUE);
  gini <- randomForest::importance(rf, type = 2)[, 1];
  names(gini) <- colnames(fr);
  ord <- order(-gini);
  tab <- data.frame("Function" = colnames(fr)[ord], "MeanDecreaseGini" = signif(gini[ord], 4), check.names = FALSE);
  if (a$pipeline == "meteor2") {
    # Full module name in the table (Khoi, 2026-12-12); the plot keeps the IDs.
    tab <- data.frame(tab[1], "Module name" = .m7_attr_module_name_only(tab$Function), tab[-1], check.names = FALSE);
  }
  for (l in levels(grp)) tab[[paste("Mean FR (%)", l)]] <- round(colMeans(fr[grp == l, ord, drop = FALSE]), 3);
  fast.write(tab, file = "attr_microeco_rank.csv", row.names = FALSE);

  # 2026-12-15 (Khoi): page redesigned like the other Module 7 / Jeff pages. Keep the scores for the
  # importance plot (copy of Jeff's PlotImpVar, Random Forest > Important Features) and the View box plots.
  lv <- levels(grp); if (setequal(lv, c("Young", "Elderly", "Centenarian"))) grp <- factor(grp, levels = c("Young", "Elderly", "Centenarian"));
  assign(".attrMicroeco", list(fr = fr, grp = grp, gini = gini, meta.nm = m$meta.nm), envir = .GlobalEnv);
  M7AttrMicroecoImp(imgName, top, format, dpi);
  .m7_attr_me_json(tab, a$pipeline);
  return(paste0(ncol(fr), " functions scored from the ", db, ". The function that best separates the ", m$meta.nm,
                " groups is ", tab$Function[1], " (random forest importance; ", nrow(otu), " taxa)."));
}

#'microeco importance plot: copy of Jeff's PlotRF.VIP + PlotImpVar (general_anal.R) on the
#'abundance-weighted functional redundancy scores (Mean Decrease Gini). Only change: the left
#'margin grows with the longest function name so names are not cut.
M7AttrMicroecoImp <- function(imgName = "attr_microeco_0", feature = 15, format = "png", dpi = 72, width = NA) {
  if (!exists(".attrMicroeco", envir = .GlobalEnv)) stop("Click Submit first.", call. = FALSE);
  me <- get(".attrMicroeco", envir = .GlobalEnv);
  imgName = paste(imgName, ".", format, sep="");
  if(is.na(width)){
    w <- 9;
  }else if(width == 0){
    w <- 8;
  }else{
    w <- width;
  }
  h <- w-1; # margin is big
  cls <- me$grp;
  cls.lbl <- levels(cls);
  cls.len <- length(levels(cls));
  rt.mrg <- cls.len + 3;
  w <- w + rt.mrg/72; # convert to inch
  xlbl <- "Mean Decrease Gini";

  imp.vec <- me$gini;
  feat.num = as.integer(feature);
  if(is.na(feat.num) || feat.num <= 0){
    feat.num = 15;
  }
  if(feat.num > length(imp.vec)){
    feat.num <- length(imp.vec);
  }
  imp.vec <- rev(sort(imp.vec))[1:feat.num];
  imp.vec <- sort(imp.vec);
  data1 <- as.data.frame(me$fr, check.names = FALSE);
  mns <- by(data1[, names(imp.vec), drop = FALSE], cls,
            function(x){
              apply(x, 2, mean, trim=0.1)
            });
  mns <- t(matrix(unlist(mns), ncol=feat.num, byrow=TRUE));
  vip.nms <- names(imp.vec);
  vip.nms <- ifelse(nchar(vip.nms) > 40, paste0(substr(vip.nms, 1, 39), "..."), vip.nms);
  names(imp.vec) <- NULL;
  lf.mrg <- max(7, ceiling(max(nchar(vip.nms)) * 0.45) + 1);
  w <- w + max(0, lf.mrg - 7) * 0.2;

  Cairo::Cairo(file = imgName,  unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");
  w <- w + 1.4;   # room for the redundancy key (Khoi 2026-12-15)
  op <- par(mar=c(5,lf.mrg,3,rt.mrg+8));
  dotcolor <- "#585855";
  dotchart(imp.vec, bg=dotcolor, xlab= xlbl, cex=1.35);
  mtext(side=2, at=1:feat.num, vip.nms, las=2, line=1, cex=1.1)
  axis.lims <- par("usr"); # x1, x2, y1 ,y2
  shift <- 2*par("cxy")[1];
  lgd.x <- axis.lims[2] + shift;
  x <- rep(lgd.x, feat.num);
  y <- 1:feat.num;
  par(xpd=T);
  nc <- ncol(mns);
  # Khoi round 4 #2 (2026-12-15): white (low redundancy) to blue (high redundancy)
  # Khoi 2026-12-15: Jeff's rank colouring (highest group red), with royal blue in place of his blue
  ramp <- grDevices::colorRampPalette(c("#A50026", "#FC8D59", "#FFFFBF", "#91BFDB", "#4169E1"));
  col <- ramp(max(nc, 2)); # set colors for each class
  bg <- matrix("", nrow(mns), nc);
  for (m in 1:nrow(mns)){
    bg[m,] <- (col[nc:1])[rank(mns[m,])];
  }
  for (n in 1:ncol(mns)){
    points(x,y, bty="n", pch=22, bg=bg[,n], cex=3);
    text(x[1], axis.lims[4], cls.lbl[n], srt=45, adj=c(0.2,0.5), cex=1.1);
    x <- x + shift/1.25;
  }
  col <- ramp(50)
  nc <- length(col);
  x <- rep(x[1] + shift, nc);
  shifty <- (axis.lims[4]-axis.lims[3])/3;
  starty <- axis.lims[3] + shifty;
  endy <- axis.lims[3] + 2*shifty;
  y <- seq(from = starty, to = endy, length = nc);
  points(x,y, bty="n", pch=15, col=rev(col), cex=2);
  text(x[1] - shift/3, endy+shifty/8, "higher redundancy", cex=0.9, adj=0);
  text(x[1] - shift/3, starty-shifty/8, "lower redundancy", cex=0.9, adj=0);
  par(op);
  dev.off();
  return(1);
}

#'Data of the interactive microeco Graphical Summary (Khoi round 4 #2): every function ranked by Gini,
#'group means (%) and per-sample values by group, for chart_attr_microeco.js.
.m7_attr_me_json <- function(tab, pipeline) {
  me <- get(".attrMicroeco", envir = .GlobalEnv);
  grp <- me$grp; lv <- levels(grp);
  nm <- if (pipeline == "meteor2") .m7_attr_module_name_only(tab$Function) else rep("", nrow(tab));
  fns <- lapply(seq_len(nrow(tab)), function(i) {
    f <- tab$Function[i]; v <- me$fr[, f];
    list(id = f, name = if (is.na(nm[i])) "" else as.character(nm[i]), gini = unname(me$gini[f]),
         means = unname(sapply(lv, function(l) mean(v[grp == l], trim = 0.1))),
         values = unname(lapply(lv, function(l) round(unname(v[grp == l]), 4))));
  });
  out <- list(meta = me$meta.nm, groups = lv, functions = fns);
  writeLines(jsonlite::toJSON(out, auto_unbox = TRUE, digits = 6), "attr_microeco.json");
  invisible(TRUE);
}

#'microeco View: one function's redundancy by group, in the style of Jeff's PlotBoxData box plots.
M7AttrMicroecoBox <- function(fn, imgName = "attr_microeco_box_0", format = "png", dpi = 72) {
  if (!exists(".attrMicroeco", envir = .GlobalEnv)) stop("Click Submit first.", call. = FALSE);
  me <- get(".attrMicroeco", envir = .GlobalEnv);
  if (!fn %in% colnames(me$fr)) stop(paste0("Unknown function: ", fn), call. = FALSE);
  data <- data.frame(class = me$grp, value = me$fr[, fn]);
  variable <- me$meta.nm;
  Cairo::Cairo(file = paste0(imgName, ".", format), unit = "in", dpi = dpi, width = 6.0, height = 5.0, type = format, bg = "white");
  box <- ggplot2::ggplot(data, ggplot2::aes(x = class, y = value, fill = class)) +
    ggplot2::geom_boxplot(notch=FALSE, outlier.shape = NA, outlier.colour=NA) +
    ggplot2::theme_bw() + ggplot2::geom_jitter(size=1, width = 0.2) +
    ggplot2::stat_summary(fun=mean, colour="yellow", geom="point", shape=18, size=3, show.legend = FALSE) +
    ggplot2::labs(y = "Abundance-weighted functional redundancy (%)", x = variable, fill = variable) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle=90, hjust=1)) +
    ggplot2::ggtitle(fn) +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5), legend.position = "none") +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank());
  print(box);
  dev.off();
  return(1);
}

## ---------------------------------------------------------------- menus

#'Groups of a metadata column (Contribution shift, BRR reference)
M7GetAttrGroupLevels <- function(meta.nm) {
  m <- .m7_attr_meta(meta.nm);
  v <- m$smpl[[m$meta.nm]];
  lv <- if (is.factor(v)) levels(droplevels(v)) else unique(as.character(v));
  lv <- lv[!is.na(lv) & nzchar(lv)];
  if (setequal(lv, c("Young", "Elderly", "Centenarian"))) lv <- c("Young", "Elderly", "Centenarian");
  lv;
}

#'Modules of the carrier explorer (Khoi's method): Top 50 first, then the other retained modules
M7GetCarrierModules <- function() {
  k <- .m7_attr_get()$khoi;
  if (is.null(k)) return(character(0));
  c(k$top, setdiff(sort(k$d$panel), k$top));
}

#'Groups of the last carrier count analysis (Khoi's method)
M7GetCarrierGroups <- function() {
  k <- .m7_attr_get()$khoi;
  if (is.null(k)) return(character(0));
  k$levels;
}

## ---------------------------------------------------------------- Contributors: Sample wise view
## Copy of Jeff's PlotSampleTaxaAundanceBar (mdp_utils.R) with the changes agreed with Khoi 2026-12-12:
## upright bars with the species names under the plot (45 degrees), Jeff's width (2x until the 2026-12-12 review).
## Also fixes "object 'top_data' not found" of the "Number of top taxa" option. Used only by
## M7AttrContribDo (Contributors); Jeff's pages keep his version.
M7AttrSampleTaxaBar<-function(mbSetObj, barplotName, taxalvl, samplnm,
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
        top_data <- head(data, n = toptaxa);   # Jeff's version assigns data here and then reads an undefined top_data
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
# Upright bars, species names under the plot (Khoi 2026-12-12; Jeff's version uses coord_flip)
box <- ggplot(data, aes(x = reorder(variable, -value), y = value)) +
  geom_bar(stat = "identity", width = 0.6, fill = "steelblue") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
  labs(y = yLbl, x = "") +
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
  .m7_attr_sample_layout(jsonName, as.character(data$variable));

  mbSetObj$analSet$stack<-data;
  mbSetObj$analSet$stack.taxalvl<-taxalvl;
  mbSetObj$analSet$plot<-"Stacked Bar";
  return(.set.mbSetObj(mbSetObj));
}

# plotly layout of the Sample wise view: the width Jeff's function gives the PNG (Khoi review 2026-12-12,
# was 2x); the plot area keeps the height of the page's viewer (800 px), the names get their own space below it
.m7_attr_sample_layout <- function(json, names, base.h = 800) {
  if (!file.exists(json) || !requireNamespace("jsonlite", quietly = TRUE)) return(invisible(FALSE));
  x <- tryCatch(jsonlite::fromJSON(json, simplifyVector = FALSE), error = function(e) NULL);
  if (is.null(x) || is.null(x$x$layout)) return(invisible(FALSE));
  n <- length(unique(names));
  w <- 600 + c(0, 100, 200, 400, 500)[findInterval(n, c(0, 3, 5, 10, 20))];
  label <- ceiling(max(nchar(names), 1) * 7 * 0.71) + 30;
  L <- x$x$layout;
  L$width <- w;
  L$height <- base.h + label;
  L$xaxis$automargin <- TRUE;
  L$yaxis$automargin <- TRUE;
  x$x$layout <- L;
  writeLines(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", digits = NA), json);
  invisible(TRUE);
}
