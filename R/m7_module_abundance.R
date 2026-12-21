#'Species-Resolved Function Profiling, Module 7 "Module abundance": Stacked bar
#'@description PLAN_3.0_species-resolved-shotgun-modules.md line 148 ("stacked bars of modules by
#'type (KEGG, GMM, GBM)"). The page Secure/analysis/moduleabundance/stacked_bar.xhtml is a copy of
#'composition/taxa_abundance.xhtml and draws with the same Marker Data Profiling functions
#'(PlotTaxaAundanceBar, PlotTaxaAbundanceBarSamGrp, PlotSampleTaxaAundanceBar, PlotTaxaAbundanceArea
#'in mdp_utils.R). Those read mbSet$dataSet$filt.data and the tax/sample tables of proc.phyobj.
#'M7ModuleAbundanceDo gives them the filtered module table of one module type, with "Module" as the
#'only rank, runs the call, and puts the session's mbSet back whatever happens.

# Module type of each feature ID. Meteor2: KEGG modules M00001, gut metabolic modules (GMM) MF0001,
# gut-brain modules (GBM) MGB001. Any other ID (HUMAnN MetaCyc pathways) is one type.
.m7_ma_types <- function(ids) {
  ifelse(grepl("^MGB[0-9]", ids), "GBM",
         ifelse(grepl("^MF[0-9]", ids), "GMM",
                ifelse(grepl("^M[0-9]", ids), "KEGG", "Pathway")));
}

.m7_ma_filt <- function() {
  filt <- mbSet$dataSet$filt.data;
  if (is.null(filt)) stop("The module table has not been filtered yet. Please run Data Filtering first.", call. = FALSE);
  as.matrix(as.data.frame(as(filt, "matrix"), check.names = FALSE));
}

# Module labels (Khoi review 2026-12-12): "ID | name" from the Meteor2 module definitions bundled with
# the app (resources/data/meteor2_modules_definition.tsv: id, type, name). On plots a label is cut at
# 40 characters (39 + "\u2026", same limit as the Module 8 pages); tables and downloads keep the full label.
# IDs not in that file (e.g. HUMAnN pathways) keep their ID, also cut at 40 on plots.
.m7_ma_names <- function(ids, full = FALSE) {
  out <- ids;
  f <- paste0(rpath, "data/meteor2_modules_definition.tsv");
  d <- if (file.exists(f)) tryCatch(read.delim(f, colClasses = "character", check.names = FALSE, quote = ""), error = function(e) NULL) else NULL;
  if (!is.null(d) && all(c("id", "name") %in% colnames(d))) {
    nm <- trimws(d$name[match(ids, d$id)]);
    ok <- !is.na(nm) & nzchar(nm);
    out[ok] <- paste0(ids[ok], " | ", nm[ok]);
  }
  if (full) out else .sr_cut_label(out);
}

#'Module types present in the filtered table, in a fixed order
M7GetModuleAbundanceTypes <- function() {
  t <- unique(.m7_ma_types(rownames(.m7_ma_filt())));
  c("KEGG", "GMM", "GBM", "Pathway")[c("KEGG", "GMM", "GBM", "Pathway") %in% t];
}

#'Runs one Stacked bar call on the modules of one type
#'@param mtype "KEGG", "GMM", "GBM" or "Pathway"
#'@param call the PlotTaxa... call; it is evaluated only after the module dataset is in place
#'@param pct "Merge the lowest pct % by mean abundance into Others" (Khoi review 2026-12-12)
M7ModuleAbundanceDo <- function(mtype, call, pct = 10) {
  if (!exists("PlotTaxaAundanceBar", mode = "function")) .load.scripts.on.demand("mdp_utils.Rc");
  if (!exists(".sr_run", mode = "function")) .load.scripts.on.demand("sr_plots.Rc");
  suppressMessages(library(phyloseq));
  saved <- mbSet;
  filt <- .m7_ma_filt();
  keep <- .m7_ma_types(rownames(filt)) == mtype;
  if (sum(keep) < 2) stop(paste0("Fewer than two ", mtype, " modules remain after filtering."), call. = FALSE);
  filt <- filt[keep, , drop = FALSE];
  smpl <- saved$dataSet$sample_data;
  if (inherits(smpl, "sample_data")) smpl <- as(smpl, "data.frame");
  filt <- filt[, colnames(filt) %in% rownames(smpl), drop = FALSE];
  tax <- matrix(.m7_ma_names(rownames(filt)), ncol = 1, dimnames = list(rownames(filt), "Module"));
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
  # Merge rule, top-N, the two fixed copies of Jeff's views and the plot size: .sr_run (sr_plots.R)
  res <- .sr_run(substitute(call), pct, parent.frame());
  # the Abundance Table download keeps the full module labels
  if (isTRUE(res == 1)) .sr_full_names("taxa_abund.csv", rownames(filt));
  res;
}
