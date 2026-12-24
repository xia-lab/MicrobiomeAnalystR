##################################################
## R script for MicrobiomeAnalyst
## Microbial Systems Network (standalone module): a list of taxa or an abundance table, matched to the genome-scale
## metabolic models (GEMs) of MicrobiomeNet. Called from ctx/GemBean.java (pages Secure/gem/*.xhtml). The pairwise
## indices, the matching and the sample scores are those of m12_gem.R.
##
## State: `.m12.set` in the session's R process. Each function returns a simple value (named vector, data frame of
## character columns, "OK") or stops with a message for the page. Uploaded values are kept as uploaded; numbers are
## rounded only in the tables built for display.
##
## What B can supply to A (the metabolites behind the complementarity index):
##   A must take it up (A's seed set), B makes it (in B's network, not in B's seed set) and B's models export it
##   (more than 30% of the GEMs of B's taxon, the cutoff MicrobiomeNet uses).
###################################################

.m12_export_freq <- 0.3;

.m12_get <- function(what = NULL){
  if(!exists(".m12.set", envir = .GlobalEnv)) stop("Upload a list of taxa or an abundance table first.", call. = FALSE);
  set <- get(".m12.set", envir = .GlobalEnv);
  if(is.null(what)) return(set);
  if(is.null(set[[what]])){
    stop(if(what == "match") "Match the taxa to GEMs first." else "Submit the interaction settings first.", call. = FALSE);
  }
  set[[what]];
}

.m12_put <- function(set){ assign(".m12.set", set, envir = .GlobalEnv); invisible(TRUE); }

.m12_some <- function(x, n = 5L){
  x <- unique(as.character(x));
  paste0(paste(utils::head(x, n), collapse = ", "), if(length(x) > n) paste0(" and ", length(x) - n, " more") else "");
}

.m12_num <- function(x, d = 3) ifelse(is.na(x), "", formatC(x, format = "f", digits = d));

.m12_label <- function(x) gsub("_", " ", sub("^[a-z]__", "", x));

.m12_quote <- function(x) paste0("'", gsub("'", "''", unique(as.character(x)), fixed = TRUE), "'", collapse = ",");

.m12_device <- function(imgName, format, dpi, width, height){
  if(!format %in% c("png", "pdf", "svg", "tiff")) stop("Unsupported image format.", call. = FALSE);
  Cairo::Cairo(file = paste0(imgName, ".", format), unit = "in", dpi = dpi, width = width, height = height,
               type = format, bg = "white");
}

.m12_wide <- function(path, name, what){
  sep <- if(grepl("\\.csv$", name, ignore.case = TRUE)) "," else "\t";
  x <- tryCatch(utils::read.table(path, header = TRUE, sep = sep, quote = '"', comment.char = "", check.names = FALSE,
                                  colClasses = "character", na.strings = c("", "NA", "NaN"), fileEncoding = "UTF-8-BOM"),
                error = function(e) stop("The ", what, " could not be read: ", conditionMessage(e), call. = FALSE));
  if(ncol(x) < 2) stop("The ", what, " has one column. Use tabs in .txt or .tsv files and commas in .csv files.", call. = FALSE);
  id <- trimws(x[[1]]);
  if(anyNA(id)) stop("The ", what, " has an empty name in its first column.", call. = FALSE);
  if(anyDuplicated(id)) stop("The ", what, " lists these names more than once: ", .m12_some(id[duplicated(id)]), ".", call. = FALSE);
  names(x) <- trimws(names(x));
  if(anyDuplicated(names(x))) stop("The ", what, " has repeated column names: ", .m12_some(names(x)[duplicated(names(x))]), ".", call. = FALSE);
  x <- x[-1]; rownames(x) <- id;
  x;
}

#' Read a list of taxa, one name per line
#' @param file Text file in the working directory
#' @return Named vector: input, taxa, samples
M12ReadTaxaList <- function(file){
  if(exists(".m12.set", envir = .GlobalEnv)) rm(".m12.set", envir = .GlobalEnv);
  x <- trimws(readLines(file, warn = FALSE, encoding = "UTF-8"));
  x <- unique(x[nzchar(x)]);
  if(length(x) < 2) stop("Enter at least two taxa, one per line.", call. = FALSE);
  if(length(x) > 2000) stop("Enter at most 2,000 taxa.", call. = FALSE);
  .m12_put(list(input = "list", taxa = x, tab = NULL, meta = NULL));
  c(input = "list", taxa = length(x), samples = 0);
}

#' Read an abundance table (taxa in rows, samples in columns) and, optionally, its sample metadata
M12ReadAbundance <- function(file, file.name, meta = "", meta.name = ""){
  if(exists(".m12.set", envir = .GlobalEnv)) rm(".m12.set", envir = .GlobalEnv);
  x <- .m12_wide(file, file.name, "abundance table");
  m <- suppressWarnings(vapply(x, as.numeric, numeric(nrow(x))));
  m <- matrix(m, nrow(x), dimnames = list(rownames(x), names(x)));
  bad <- which(is.na(m) & !is.na(as.matrix(x)), arr.ind = TRUE);
  if(nrow(bad)) stop("The abundance table has a value that is not a number: ", x[bad[1, 1], bad[1, 2]], " (",
                     rownames(x)[bad[1, 1]], ", ", names(x)[bad[1, 2]], "). Taxa must be in rows and samples in columns.", call. = FALSE);
  if(anyNA(m)) stop("The abundance table has empty cells. Enter 0 for a taxon that was not detected.", call. = FALSE);
  if(any(m < 0)) stop("The abundance table has negative values; upload counts or relative abundances.", call. = FALSE);
  if(nrow(m) < 2) stop("The abundance table has fewer than two taxa.", call. = FALSE);
  md <- NULL;
  if(nzchar(meta)){
    md <- .m12_wide(meta, meta.name, "sample metadata");
    both <- intersect(colnames(m), rownames(md));
    if(length(both) < 2) stop("The sample names of the abundance table and the metadata do not match.", call. = FALSE);
    dropped <- setdiff(colnames(m), both);
    m <- m[, both, drop = FALSE]; md <- md[both, , drop = FALSE];
  } else dropped <- character(0);
  empty <- colSums(m) == 0;
  if(any(empty)) stop("These samples have no reads: ", .m12_some(colnames(m)[empty]), ".", call. = FALSE);
  .m12_put(list(input = "table", taxa = rownames(m), tab = m, meta = md, dropped = dropped));
  c(input = "table", taxa = nrow(m), samples = ncol(m));
}

# Names at the chosen rank. MetaPhlAn ("|") tables repeat the abundance of each clade at every rank, so only the rows
# that end at the rank are used; a ";" lineage describes one feature, so features of the same name are added.
.m12_names_at <- function(taxa, level){
  pre <- if(level == "Species") "s__" else "g__";
  pipe <- grepl("|", taxa, fixed = TRUE) | (any(grepl("|", taxa, fixed = TRUE)) & grepl("^[a-z]__", taxa));
  semi <- !pipe & grepl(";", taxa, fixed = TRUE);
  out <- taxa;
  last <- sub("^.*\\|", "", taxa);
  out[pipe] <- ifelse(startsWith(last[pipe], pre), sub("^[a-z]__", "", last[pipe]), NA);
  if(any(semi)){
    out[semi] <- vapply(strsplit(taxa[semi], ";", fixed = TRUE), function(p){
      p <- trimws(p); h <- p[startsWith(p, pre)];
      v <- if(length(h)) sub("^[a-z]__", "", h[1]) else "";
      g <- sub("^g__", "", c(p[startsWith(p, "g__")], "")[1]);
      if(level == "Species" && nzchar(v) && !grepl("[ _]", v) && nzchar(g)) v <- paste(g, v);
      if(nzchar(v)) v else NA_character_;
    }, "");
  }
  plain <- !pipe & !semi;
  if(level == "Genus") out[plain] <- sub("^([^ ]+) .*$", "\\1", sub("^([A-Z][a-z]+)_([a-z].*)$", "\\1 \\2", sub("^[a-z]__", "", taxa[plain])));
  out;
}

.m12_default_level <- function(taxa){
  sp <- .m12_names_at(taxa, "Species");
  if(mean(!is.na(sp) & grepl("[ _][a-z]{3,}", sub("^[a-z]__", "", sp))) >= 0.3) "Species" else "Genus";
}

# Taxa x samples (one column of equal shares for a list), each sample divided by its total.
.m12_rel_input <- function(set, level){
  nm <- .m12_names_at(set$taxa, level);
  if(set$input == "list"){
    nm <- unique(nm[!is.na(nm)]);
    if(length(nm) < 2) stop("Fewer than two names at ", tolower(level), " level.", call. = FALSE);
    return(matrix(1 / length(nm), length(nm), 1, dimnames = list(nm, "List")));
  }
  keep <- !is.na(nm);
  if(sum(keep) < 2) stop("The table has fewer than two taxa named at ", tolower(level), " level.", call. = FALSE);
  m <- rowsum(set$tab[keep, , drop = FALSE], nm[keep]);
  # shares of the whole sample: a MetaPhlAn table by the total of this rank, any other by all its features
  tot <- if(any(grepl("|", set$taxa, fixed = TRUE))) colSums(m) else colSums(set$tab);
  if(any(tot <= 0)) stop("These samples have no taxon at ", tolower(level), " level: ", .m12_some(names(tot)[tot <= 0]), ".", call. = FALSE);
  m <- m[rowSums(m) > 0, , drop = FALSE];
  sweep(m, 2, tot, "/");
}

#' Match the taxa to GEMs
#' @param level "Species", "Genus" or "" (chosen from the names)
#' @return Named vector: level, taxa, matched, abundance (% of the mean abundance; empty for a list)
M12MatchGems <- function(level = ""){
  set <- .m12_get();
  if(!nzchar(level)) level <- .m12_default_level(set$taxa);
  .m12_level_code(level);
  rel <- .m12_rel_input(set, level);
  gem <- .m12_match(rownames(rel), level);
  ab <- rowMeans(rel);
  map <- data.frame(Taxon = rownames(rel), gem, Mean_Relative_Abundance = ab, stringsAsFactors = FALSE);
  if(set$input == "list") map$Mean_Relative_Abundance <- NULL else map <- map[order(-ab), ];
  utils::write.csv(map, "gem_matches.csv", row.names = FALSE, na = "");
  set$level <- level; set$rel <- rel; set$match <- map; set$res <- NULL; set$exchange <- NULL;
  .m12_put(set);
  c(level = level, taxa = nrow(map), matched = sum(!is.na(map$GEM_ID)), gems = length(unique(stats::na.omit(map$GEM_ID))),
    abundance = if(set$input == "list") "" else sprintf("%.0f", 100 * sum(ab[!is.na(gem$GEM_ID)])),
    dropped = length(set$dropped));
}

M12GetMatchTable <- function(){
  x <- .m12_get("match");
  ab <- x$Mean_Relative_Abundance;
  data.frame(taxon = .m12_label(x$Taxon), gem = ifelse(is.na(x$GEM_Name), "", x$GEM_Name),
             how = ifelse(is.na(x$Matched_By), "No GEM", x$Matched_By),
             abundance = if(is.null(ab)) "" else paste0(formatC(100 * ab, digits = 3, format = "g"), "%"), stringsAsFactors = FALSE);
}

#' Metadata columns with 2 to 10 groups of at least two samples
M12GetGroupColumns <- function(){
  md <- .m12_get()$meta;
  if(is.null(md)) return(character(0));
  ok <- vapply(md, function(v){ n <- table(v); length(n) >= 2 && length(n) <= 10 && all(n >= 2) }, TRUE);
  names(md)[ok];
}

#' Interaction settings: compute the pairwise indices and the metabolites behind them
M12SetInteractions <- function(top = 30L, subsys = "prim"){
  set <- .m12_get(); .m12_get("match");
  top <- as.integer(top);
  if(is.na(top) || top < 2 || top > 100) stop("Compare between 2 and 100 taxa.", call. = FALSE);
  if(!subsys %in% c("prim", "all")) stop("Unknown subsystem set.", call. = FALSE);
  res <- .m12_compute_rel(set$rel, set$level, top, subsys, weighted = set$input == "table");
  set$res <- res;
  set$exchange <- .m12_exchange(res$used, subsys);
  .m12_put(set);
  utils::write.csv(set$exchange[c("Donor", "Recipient", "Metabolite", "Metabolite_ID", "Recipient_Imports")],
                   "gem_cross_feeding.csv", row.names = FALSE, na = "");
  c(taxa = nrow(res$used), pairs = nrow(res$pairs), links = nrow(unique(set$exchange[c("Donor", "Recipient")])),
    metabolites = length(unique(set$exchange$Metabolite_ID)));
}

.m12_met_names <- function(ids){
  if(!length(ids)) return(character(0));
  x <- .m12_query("tax2met.duckdb", sprintf("SELECT DISTINCT met, met_name FROM tax2met WHERE met IN (%s)", .m12_quote(ids)));
  nm <- x$met_name[match(ids, x$met)];
  ifelse(is.na(nm) | !nzchar(nm), ids, nm);
}

# Needs and supplies of each taxon, and every donor -> recipient -> metabolite among them.
.m12_exchange <- function(used, subsys){
  ids <- .m12_sql_in(used$GEM_ID);
  pick <- function(db, sql) unique(.m12_query(db, sql));
  seed <- pick("seeds.duckdb", sprintf("SELECT id, seed AS met FROM seed_%s_gaint WHERE id IN (%s)", subsys, ids));
  node <- pick("seeds.duckdb", sprintf("SELECT id, node AS met FROM node_%s_gaint WHERE id IN (%s)", subsys, ids));
  exp <- pick("tax2trans.duckdb", sprintf("SELECT id, met FROM export WHERE id IN (%s) AND freq > %s", ids, .m12_export_freq));
  imp <- pick("tax2trans.duckdb", sprintf("SELECT id, met FROM import WHERE id IN (%s)", ids));
  key <- function(x) paste(x$id, x$met, sep = "\t");
  give <- node[!key(node) %in% key(seed) & key(node) %in% key(exp), ];
  x <- merge(data.frame(d = give$id, met = give$met), data.frame(r = seed$id, met = seed$met), by = "met");
  taxon <- function(id) .m12_label(used$Taxon[match(id, used$GEM_ID)]);
  out <- data.frame(Donor = taxon(x$d), Recipient = taxon(x$r), Metabolite = .m12_met_names(as.character(x$met)),
                    Metabolite_ID = as.character(x$met),
                    Recipient_Imports = ifelse(paste(x$r, x$met, sep = "\t") %in% key(imp), "yes", "not modelled"),
                    stringsAsFactors = FALSE);
  out[order(match(out$Donor, taxon(used$GEM_ID)), match(out$Recipient, taxon(used$GEM_ID)), out$Metabolite), ];
}

M12PlotMap <- function(imgName, format = "png", dpi = 72, labels = 10L){
  .m12_draw_map(.m12_get("res"), imgName, format, dpi, as.integer(labels));
  "OK";
}

M12GetPairs <- function(){
  x <- .m12_get("res")$pairs;
  data.frame(a = .m12_label(x$Taxon_A), b = .m12_label(x$Taxon_B),
             compA = .m12_num(x$Competition_on_A), compB = .m12_num(x$Competition_on_B),
             supA = .m12_num(x$B_supplies_A), supB = .m12_num(x$A_supplies_B),
             dist = .m12_num(x$Metabolic_Distance), stringsAsFactors = FALSE);
}

#' The cross-feeding network as JSON (gem_network.json) for the interactive view
M12WriteNetwork <- function(){
  used <- .m12_get("res")$used; x <- .m12_get("exchange"); w <- isTRUE(.m12_get("res")$weighted);
  nm <- .m12_label(used$Taxon);
  key <- paste(match(x$Donor, nm), match(x$Recipient, nm));
  links <- lapply(split(seq_len(nrow(x)), factor(key, unique(key))), function(i){
    list(s = match(x$Donor[i[1]], nm) - 1L, t = match(x$Recipient[i[1]], nm) - 1L, m = I(x$Metabolite[i]));
  });
  out <- list(nodes = lapply(seq_along(nm), function(i) list(name = nm[i], ab = if(w) used$Mean_Abundance[i] else NA)),
              links = unname(links));
  writeLines(jsonlite::toJSON(out, auto_unbox = TRUE, digits = NA, na = "null"), "gem_network.json", useBytes = TRUE);
  "OK";
}

.m12_met_summary <- function(){
  x <- .m12_get("exchange");
  if(!nrow(x)) return(data.frame());
  s <- split(x, x$Metabolite_ID);
  out <- data.frame(Metabolite_ID = names(s), Metabolite = vapply(s, function(d) d$Metabolite[1], ""),
                    Makers = vapply(s, function(d) length(unique(d$Donor)), 0L),
                    Needers = vapply(s, function(d) length(unique(d$Recipient)), 0L),
                    Made_by = vapply(s, function(d) paste(unique(d$Donor), collapse = "; "), ""),
                    Needed_by = vapply(s, function(d) paste(unique(d$Recipient), collapse = "; "), ""),
                    stringsAsFactors = FALSE);
  out[order(-out$Makers * out$Needers, out$Metabolite), ];
}

#' Metabolites that some taxa make and export and others need
M12ComputeMetabolites <- function(){
  x <- .m12_met_summary();
  utils::write.csv(x, "gem_metabolites.csv", row.names = FALSE);
  c(metabolites = nrow(x), sole = sum(x$Makers == 1));
}

M12GetMetabolites <- function(){
  x <- .m12_met_summary();
  if(!nrow(x)) return(data.frame());
  data.frame(met = x$Metabolite, makers = as.character(x$Makers), needers = as.character(x$Needers),
             madeby = vapply(strsplit(x$Made_by, "; ", fixed = TRUE), .m12_some, "", n = 4L),
             neededby = vapply(strsplit(x$Needed_by, "; ", fixed = TRUE), .m12_some, "", n = 4L), stringsAsFactors = FALSE);
}

M12PlotMetabolites <- function(imgName, format = "png", dpi = 72, top = 40L){
  x <- .m12_get("exchange"); s <- utils::head(.m12_met_summary(), as.integer(top));
  if(!nrow(s)) stop("No metabolite is made by one of these taxa and needed by another.", call. = FALSE);
  x <- x[x$Metabolite_ID %in% s$Metabolite_ID, ];
  d <- unique(rbind(data.frame(taxon = x$Donor, met = x$Metabolite_ID, role = "Makes and exports"),
                    data.frame(taxon = x$Recipient, met = x$Metabolite_ID, role = "Needs")));
  m <- xtabs(ifelse(d$role == "Needs", -1, 1) ~ d$taxon + d$met);
  ord <- if(nrow(m) > 2) rownames(m)[stats::hclust(stats::dist(m))$order] else rownames(m);
  d$taxon <- factor(d$taxon, levels = ord);
  d$met <- factor(d$met, levels = s$Metabolite_ID, labels = make.unique(substr(s$Metabolite, 1, 45)));
  p <- ggplot2::ggplot(d, ggplot2::aes(x = taxon, y = stats::reorder(met, -as.integer(met)), fill = role)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::scale_fill_manual(values = c("Makes and exports" = "#2F6FA8", "Needs" = "#D0912A")) +
    ggplot2::labs(x = NULL, y = NULL, fill = NULL) + ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, face = "italic"), legend.position = "top",
                   panel.grid = ggplot2::element_blank());
  .m12_device(imgName, format, dpi, max(8, 4.5 + 0.24 * length(ord)), 3 + 0.22 * nrow(s));
  on.exit(grDevices::dev.off(), add = TRUE);
  print(p);
  "OK";
}

M12GetTaxa <- function() .m12_label(.m12_get("res")$used$Taxon);

#' What one taxon needs from, or supplies to, the others. side: "needs" or "supplies"
M12GetTaxonProfile <- function(taxon, side = "needs"){
  x <- .m12_get("exchange");
  if(!taxon %in% M12GetTaxa()) stop("Unknown taxon.", call. = FALSE);
  me <- if(side == "needs") "Recipient" else "Donor"; other <- if(side == "needs") "Donor" else "Recipient";
  x <- x[x[[me]] == taxon, ];
  if(!nrow(x)) return(data.frame());
  s <- split(x, x$Metabolite_ID);
  out <- data.frame(met = vapply(s, function(d) d$Metabolite[1], ""),
                    n = vapply(s, function(d) length(unique(d[[other]])), 0L),
                    taxa = vapply(s, function(d) .m12_some(d[[other]], 6L), ""),
                    transport = vapply(s, function(d) if(side == "needs") d$Recipient_Imports[1] else paste0(sum(d$Recipient_Imports == "yes"), " of ", nrow(d)), ""),
                    stringsAsFactors = FALSE);
  out <- out[order(-out$n, out$met), ]; out$n <- as.character(out$n);
  out;
}

# ---------------------------------------------------------------- one pair, read from their two GEMs

# The GEM id of a labelled taxon, as the menus of the pair page give it.
.m12_gem_of <- function(taxon){
  used <- .m12_get("res")$used;
  i <- match(taxon, .m12_label(used$Taxon));
  if(is.na(i)) stop("Unknown taxon: ", taxon, ".", call. = FALSE);
  used$GEM_ID[i];
}

# What the two GEMs need, make and can move across the membrane, for one pair.
.m12_pair_sets <- function(a, b){
  res <- .m12_get("res");
  ids <- .m12_sql_in(c(.m12_gem_of(a), .m12_gem_of(b)));
  pick <- function(db, sql) unique(.m12_query(db, sql));
  sub <- res$subsys;
  list(seed = pick("seeds.duckdb", sprintf("SELECT id, seed AS met FROM seed_%s_gaint WHERE id IN (%s)", sub, ids)),
       node = pick("seeds.duckdb", sprintf("SELECT id, node AS met FROM node_%s_gaint WHERE id IN (%s)", sub, ids)),
       exp = pick("tax2trans.duckdb", sprintf("SELECT id, met FROM export WHERE id IN (%s) AND freq > %s",
                                              ids, .m12_export_freq)),
       imp = pick("tax2trans.duckdb", sprintf("SELECT id, met FROM import WHERE id IN (%s)", ids)));
}

#' The two taxa of a pair, as MicrobiomeNet scores them against each other
#' @return Named vector: a, b, comp.a, comp.b, sup.a, sup.b, dist, bg.comp, bg.compl, pair
M12SetPair <- function(a, b){
  if(identical(a, b)) stop("Choose two different taxa.", call. = FALSE);
  res <- .m12_get("res");
  ga <- .m12_gem_of(a); gb <- .m12_gem_of(b);
  one <- function(m, i, j) if(is.null(m) || is.na(m[i, j])) NA_real_ else m[i, j];
  set <- .m12_get();
  set$pair <- list(a = a, b = b,
                   comp.a = one(res$comp, ga, gb),     # competition of b on a
                   comp.b = one(res$comp, gb, ga),
                   sup.a = one(res$compl, ga, gb),     # what b can supply to a
                   sup.b = one(res$compl, gb, ga),
                   sets = .m12_pair_sets(a, b), ga = ga, gb = gb);
  .m12_put(set);
  # res$pairs keeps the taxon names as uploaded; the menus give them labelled, so match on the labels.
  la <- .m12_label(res$pairs$Taxon_A); lb <- .m12_label(res$pairs$Taxon_B);
  d <- res$pairs[(la == a & lb == b) | (la == b & lb == a), , drop = FALSE];
  ex <- M12GetPairExchange("both"); shared <- M12GetPairShared();
  utils::write.csv(ex, "m12_pair_metabolites.csv", row.names = FALSE, na = "");
  utils::write.csv(shared, "m12_pair_shared_nutrients.csv", row.names = FALSE, na = "");
  c(a = a, b = b,
    comp.a = .m12_num(set$pair$comp.a), comp.b = .m12_num(set$pair$comp.b),
    sup.a = .m12_num(set$pair$sup.a), sup.b = .m12_num(set$pair$sup.b),
    dist = if(nrow(d)) .m12_num(d$Metabolic_Distance[1]) else "",
    bg.comp = .m12_num(unname(res$bg["competition"])), bg.compl = .m12_num(unname(res$bg["complementarity"])),
    shared = as.character(nrow(shared)),
    gives.a = as.character(sum(ex$Direction == paste(b, "\u2192", a))),
    gives.b = as.character(sum(ex$Direction == paste(a, "\u2192", b))));
}

.m12_pair <- function(){
  p <- .m12_get()$pair;
  if(is.null(p)) stop("Choose two taxa first.", call. = FALSE);
  p;
}

#' The metabolites one of the pair can hand to the other. side: "a" (b feeds a), "b" (a feeds b) or "both"
M12GetPairExchange <- function(side = "both"){
  p <- .m12_pair(); st <- p$sets;
  key <- function(x) paste(x$id, x$met, sep = "\t");
  one <- function(donor, recipient, dn, rn){
    give <- st$node[st$node$id == donor & !key(st$node) %in% key(st$seed[st$seed$id == donor, ]) &
                      key(st$node) %in% key(st$exp), "met"];
    need <- st$seed[st$seed$id == recipient, "met"];
    met <- intersect(give, need);
    if(!length(met)) return(NULL);
    data.frame(Direction = paste(dn, "\u2192", rn), Metabolite = .m12_met_names(met), Metabolite_ID = met,
               Recipient_Imports = ifelse(paste(recipient, met, sep = "\t") %in% key(st$imp), "yes", "not modelled"),
               stringsAsFactors = FALSE);
  }
  out <- NULL;
  if(side %in% c("a", "both")) out <- rbind(out, one(p$gb, p$ga, p$b, p$a));
  if(side %in% c("b", "both")) out <- rbind(out, one(p$ga, p$gb, p$a, p$b));
  if(is.null(out)) return(data.frame(Direction = character(0), Metabolite = character(0),
                                     Metabolite_ID = character(0), Recipient_Imports = character(0)));
  out[order(out$Direction, out$Metabolite), , drop = FALSE];
}

#' The nutrients both taxa need: what the competition index rests on
M12GetPairShared <- function(){
  p <- .m12_pair(); st <- p$sets;
  met <- intersect(st$seed$met[st$seed$id == p$ga], st$seed$met[st$seed$id == p$gb]);
  if(!length(met)) return(data.frame(Metabolite = character(0), Metabolite_ID = character(0),
                                     Made_By = character(0)));
  made <- function(g) paste(g, met, sep = "\t") %in% paste(st$node$id, st$node$met, sep = "\t");
  ma <- made(p$ga); mb <- made(p$gb);
  out <- data.frame(Metabolite = .m12_met_names(met), Metabolite_ID = met,
                    Made_By = ifelse(ma & mb, "both", ifelse(ma, p$a, ifelse(mb, p$b, "neither"))),
                    stringsAsFactors = FALSE);
  out[order(out$Metabolite), , drop = FALSE];
}

#' The exchange table of the pair, for the page
M12GetPairExchangeTable <- function(){
  x <- M12GetPairExchange("both");
  data.frame(direction = x$Direction, met = x$Metabolite, id = x$Metabolite_ID,
             transport = x$Recipient_Imports, stringsAsFactors = FALSE);
}

#' The shared-nutrient table of the pair, for the page
M12GetPairSharedTable <- function(){
  x <- M12GetPairShared();
  data.frame(met = x$Metabolite, id = x$Metabolite_ID, made = x$Made_By, stringsAsFactors = FALSE);
}

#' Pathway coverage: share of each subsystem's reactions found in the GEMs of each taxon
M12ComputePathways <- function(){
  set <- .m12_get(); used <- .m12_get("res")$used;
  x <- .m12_query("tax2rxn.duckdb", sprintf("SELECT id, subsystem, max(coverage) AS coverage FROM tax2path WHERE id IN (%s) GROUP BY id, subsystem",
                                            .m12_sql_in(used$GEM_ID)));
  x <- x[!grepl("^(exchange|transport|biomass|miscellaneous|unassigned)", x$subsystem, ignore.case = TRUE), ];
  paths <- unique(x$subsystem);
  m <- matrix(0, length(paths), nrow(used), dimnames = list(paths, .m12_label(used$Taxon)));
  m[cbind(match(x$subsystem, paths), match(x$id, used$GEM_ID))] <- x$coverage;
  m <- m[order(-apply(m, 1, stats::var)), , drop = FALSE];
  utils::write.csv(data.frame(Pathway = rownames(m), m, check.names = FALSE), "gem_pathway_coverage.csv", row.names = FALSE);
  set$paths <- m; .m12_put(set);
  c(pathways = nrow(m), taxa = ncol(m));
}

M12PlotPathways <- function(imgName, format = "png", dpi = 72, top = 40L){
  m <- .m12_get("paths"); m <- m[seq_len(min(as.integer(top), nrow(m))), , drop = FALSE];
  o <- function(z) if(nrow(z) > 2) stats::hclust(stats::dist(z))$order else seq_len(nrow(z));
  d <- data.frame(path = factor(rep(rownames(m), ncol(m)), levels = rownames(m)[o(m)]),
                  taxon = factor(rep(colnames(m), each = nrow(m)), levels = colnames(m)[o(t(m))]), coverage = as.vector(m));
  p <- ggplot2::ggplot(d, ggplot2::aes(x = taxon, y = path, fill = coverage)) + ggplot2::geom_tile(colour = "white") +
    ggplot2::scale_fill_gradient(low = "#f3f6f8", high = "#1f5f8b", limits = c(0, 1)) +
    ggplot2::labs(x = NULL, y = NULL, fill = "Reactions present") + ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, face = "italic"), panel.grid = ggplot2::element_blank(),
                   legend.position = "top");
  .m12_device(imgName, format, dpi, max(8, 5 + 0.24 * ncol(m)), 3 + 0.22 * nrow(m));
  on.exit(grDevices::dev.off(), add = TRUE);
  print(p);
  "OK";
}

#' Abundance-weighted competition and complementarity of each sample, tested between the groups of a factor
M12ComputeScores <- function(meta){
  set <- .m12_get(); res <- .m12_get("res");
  if(set$input != "table") stop("Sample scores need an abundance table.", call. = FALSE);
  if(nzchar(meta) && !meta %in% M12GetGroupColumns()) stop("Choose a metadata factor with groups of at least two samples.", call. = FALSE);
  sd <- if(is.null(set$meta)) data.frame(row.names = colnames(set$tab)) else set$meta;
  res <- .m12_scores(res, sd, meta);
  set$res <- res; .m12_put(set);
  p <- if(is.null(res$test)) c(NA, NA) else res$test$P_value;
  c(samples = nrow(res$scores), method = if(is.null(res$test)) "" else res$test$Method[1],
    competition = if(is.na(p[1])) "" else format(signif(p[1], 3)), complementarity = if(is.na(p[2])) "" else format(signif(p[2], 3)),
    covered = sprintf("%.0f", 100 * mean(res$scores$Abundance_Compared)));
}

M12PlotScores <- function(imgName, format = "png", dpi = 72){
  res <- .m12_get("res");
  if(is.null(res$scores)) stop("Compute the sample scores first.", call. = FALSE);
  .m12_draw_scores(res, imgName, format, dpi);
  "OK";
}

#' Published associations (MicrobiomeNet's curated co-occurrence studies) between the compared taxa
M12GetEvidence <- function(){
  res <- .m12_get("res"); used <- res$used;
  lv <- tolower(res$level); inn <- .m12_quote(used$GEM_Name);
  x <- .m12_query("association.duckdb", sprintf(paste(
    "SELECT source, target, TRY_CAST(weight AS DOUBLE) AS weight, interaction_type, CAST(PMID AS VARCHAR) AS pmid, level1, context",
    "FROM microbial_association WHERE source_taxlvl = '%s' AND target_taxlvl = '%s' AND source IN (%s) AND target IN (%s) AND source <> target"),
    lv, lv, inn, inn));
  if(!nrow(x)){ utils::write.csv(x, "gem_published_associations.csv", row.names = FALSE); return(data.frame()); }
  utils::write.csv(x, "gem_published_associations.csv", row.names = FALSE, na = "");
  i <- match(x$source, used$GEM_Name); j <- match(x$target, used$GEM_Name);
  a <- pmin(i, j); b <- pmax(i, j);
  s <- split(seq_len(nrow(x)), paste(a, b));
  nm <- used$Taxon; pk <- paste(res$pairs$Taxon_A, res$pairs$Taxon_B, sep = "\t");
  u <- function(v){ v <- unique(v[!is.na(v) & nzchar(v)]); .m12_some(v, 3L) };
  out <- do.call(rbind, lapply(s, function(k){
    A <- nm[a[k[1]]]; B <- nm[b[k[1]]]; h <- match(paste(A, B, sep = "\t"), pk);
    w <- x$weight[k];
    data.frame(a = .m12_label(A), b = .m12_label(B), pos = sum(w > 0, na.rm = TRUE), neg = sum(w < 0, na.rm = TRUE),
               comp = .m12_num(res$pairs$Mean_Competition[h]), compl = .m12_num(res$pairs$Mean_Complementarity[h]),
               host = u(x$level1[k]), context = u(x$context[k]), pmid = u(x$pmid[k]), stringsAsFactors = FALSE);
  }));
  out <- out[order(-(out$pos + out$neg)), ];
  out$pos <- as.character(out$pos); out$neg <- as.character(out$neg);
  out;
}


## ---- The GEM view: one model drawn on the reference metabolic map -----------------------------------------
## The map (resources/data/gem/gem_map.json) is MicrobiomeNet's curated layout: 1,731 placed reactions over 93
## subsystems. Here we only say which of them a chosen taxon's GEM carries, so the browser can draw the rest.

#' Reactions of one taxon's GEM, as drawn on the reference map
#' @param taxon a taxon as the menus label it
#' @export
M12SetModel <- function(taxon){
  res <- .m12_get("res");
  gid <- .m12_gem_of(taxon);
  rxn <- .m12_query("tax2rxn.duckdb",
                    sprintf("SELECT DISTINCT rxn FROM tax2rxn WHERE id = '%s'", gid))$rxn;
  if(!length(rxn)) stop("No reactions are stored for this GEM.", call. = FALSE);
  path <- .m12_query("tax2rxn.duckdb",
                     sprintf("SELECT subsystem, max(coverage) AS coverage FROM tax2path WHERE id = '%s' GROUP BY subsystem", gid));
  cov <- stats::setNames(as.numeric(path$coverage), path$subsystem);
  set <- .m12_get(); set$model <- list(taxon = taxon, gem = gid, rxn = rxn, cov = cov); .m12_put(set);
  out <- list(taxon = .m12_label(taxon), gem = gid, rxn = sort(rxn),
              cov = as.list(round(cov[order(names(cov))], 4)));
  writeLines(jsonlite::toJSON(out, auto_unbox = TRUE, digits = 6), "gem_model.json");
  utils::write.csv(data.frame(Reaction = sort(rxn), stringsAsFactors = FALSE),
                   "gem_model_reactions.csv", row.names = FALSE);
  c(taxon = .m12_label(taxon), gem = gid, reactions = length(rxn),
    subsystems = sum(cov > 0), file = "gem_model.json");
}

#' The subsystems of the chosen GEM, most complete first
#' @export
M12GetModelTable <- function(){
  m <- .m12_get()$model;
  if(is.null(m)) stop("Choose a taxon first.", call. = FALSE);
  cov <- m$cov[order(-m$cov)];
  data.frame(subsystem = names(cov), coverage = sprintf("%.0f%%", 100 * cov),
             stringsAsFactors = FALSE);
}
