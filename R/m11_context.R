##################################################
## R script for MicrobiomeAnalyst
## Context-Aware Functional Analysis (standalone module): a taxonomic abundance table read against a curated
## reference catalogue of the body site the samples came from. Called from ctx/CtxBean.java (pages Secure/ctx/*.xhtml).
##
## The catalogues ship in resources/libs/ctx, one folder each (hs_10_4_gut, hs_8_4_oral, hs_2_9_skin, the seven
## animal catalogues and whatever is added later). Each holds the catalogue's species (context_species.tsv), its map
## to NCBI taxonomy (crosswalk/msp_to_ncbi.tsv), the completeness of every KEGG module in every genome
## (metabolic_completeness_all.parquet and _core.parquet), the CAZy families each genome carries
## (cazy_family_carriage.tsv), the antibiotic-resistance determinants they carry (mustard_, resfinder_ and
## resfinderfg_carriage.parquet, with the classes in resistance_class_mapping.tsv) and the module names
## (module_names.tsv). A folder is a catalogue if it holds a summary.json, so new catalogues need no code change.
##
## What is computed: the uploaded taxa are matched to the catalogue's genomes (MSPs), and a genome counts as a
## carrier of a module when its completeness reaches the cutoff. A taxon's carrier share is the share of its genomes
## that carry the module, and a sample's score is that share averaged over the matched taxa, weighted by their
## abundance in that sample. CAZy families are scored the same way. The score therefore says what the matched part
## of the community could do; how large that part is, is reported separately and never hidden.
##
## This is functional potential read from a catalogue, not measured activity: a gene that is present may be silent.
##
## State: `.m11.set` in the session's R process. Each function returns a simple value (named vector, data frame of
## character columns, "OK") or stops with a message for the page. Uploaded values are kept as uploaded; numbers are
## rounded only in the tables built for display.
###################################################

# The display name of a catalogue folder, in the order the menu offers them: the human body sites first, then the
# animal hosts. A folder not named here is titled from its own key and listed last.
.m11_names <- c(hs_10_4_gut = "Human gut", hs_8_4_oral = "Human oral", hs_2_9_skin = "Human skin",
                mm_5_0_gut = "Mouse gut", rn_5_9_gut = "Rat gut", ssc_9_3_gut = "Pig gut",
                clf_1_0_gut = "Dog gut", fc_1_3_gut = "Cat gut", oc_5_7_gut = "Rabbit gut",
                gg_13_6_caecal = "Chicken caecum");

# What the resistance table says in place of a drug class when the annotation source gives none, by the mapping's own
# status. These stand in a column of classes, so they have to read as an answer, not as a blank.
.m11_class_gaps <- c(family_only_no_exact_class_crosswalk = "Gene family only; the source infers no drug class",
                     unclassified_source_missing = "Not classified in the source",
                     source_non_antibiotic_category = "Not an antibiotic class",
                     none = "Not in the class mapping");

.m11_lib <- function(){
  dir <- Sys.getenv("CTX_LIB_DIR", "");
  if(!nzchar(dir)) dir <- .get.mb.lib.path("ctx");
  dir;
}

.m11_site_dir <- function(site){
  dir <- file.path(.m11_lib(), site);
  if(!nzchar(site) || !file.exists(file.path(dir, "summary.json"))){
    stop("That reference catalogue is not available on this server (", site, ").", call. = FALSE);
  }
  dir;
}

.m11_site_name <- function(site){
  nm <- .m11_names[site];
  if(!is.na(nm)) return(unname(nm));
  x <- gsub("_", " ", sub("^[a-z]+_[0-9]+_[0-9]+_", "", site));
  paste0(toupper(substring(x, 1, 1)), substring(x, 2));
}

.m11_get <- function(what = NULL){
  if(!exists(".m11.set", envir = .GlobalEnv)) stop("Upload an abundance table first.", call. = FALSE);
  set <- get(".m11.set", envir = .GlobalEnv);
  if(is.null(what)) return(set);
  if(is.null(set[[what]])){
    stop(if(what == "match") "Match the taxa to a catalogue first." else "Submit the context settings first.", call. = FALSE);
  }
  set[[what]];
}

.m11_put <- function(set){ assign(".m11.set", set, envir = .GlobalEnv); invisible(TRUE); }

.m11_some <- function(x, n = 5L){
  x <- unique(as.character(x));
  paste0(paste(utils::head(x, n), collapse = ", "), if(length(x) > n) paste0(" and ", length(x) - n, " more") else "");
}

.m11_num <- function(x, d = 3) ifelse(is.na(x), "", formatC(x, format = "f", digits = d));

.m11_pct <- function(x) ifelse(is.na(x), "", paste0(formatC(100 * x, format = "f", digits = 1), "%"));

# Lower case letters and digits only: the catalogues spell some names with a hyphen or an extra space.
.m11_flat <- function(x) gsub("[^a-z0-9]", "", tolower(as.character(x)));

.m11_read_tsv <- function(path){
  utils::read.table(path, header = TRUE, sep = "\t", quote = "", comment.char = "", check.names = FALSE,
                    colClasses = "character", na.strings = c("", "NA"));
}

# The parquet tables are read through DuckDB, which the app already uses, so the catalogue needs no further package.
.m11_read_parquet <- function(path){
  if(!file.exists(path)) stop("The reference catalogue is incomplete on this server (", basename(path), ").", call. = FALSE);
  con <- DBI::dbConnect(duckdb::duckdb());
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE));
  DBI::dbGetQuery(con, paste0("SELECT * FROM read_parquet('", gsub("'", "''", path, fixed = TRUE), "')"));
}

#' The reference catalogues this server holds
#' @return Data frame of character columns: key, name, species, modules
M11ListCatalogues <- function(){
  lib <- .m11_lib();
  keys <- if(dir.exists(lib)) sort(list.dirs(lib, full.names = FALSE, recursive = FALSE)) else character(0);
  keys <- keys[file.exists(file.path(lib, keys, "summary.json"))];
  if(!length(keys)) stop("No reference catalogue is installed on this server.", call. = FALSE);
  n <- vapply(keys, function(k){
    x <- tryCatch(.m11_read_tsv(file.path(lib, k, "context_species.tsv")), error = function(e) NULL);
    if(is.null(x)) 0L else nrow(x);
  }, 0L);
  m <- vapply(keys, function(k){
    x <- tryCatch(.m11_read_tsv(file.path(lib, k, "module_names.tsv")), error = function(e) NULL);
    if(is.null(x)) 0L else nrow(x);
  }, 0L);
  # The menu follows the host order of .m11_names, humans first; a catalogue not named there is listed last, by size.
  rank <- match(keys, names(.m11_names), nomatch = length(.m11_names) + 1L);
  ord <- order(rank, -n);
  data.frame(key = keys[ord], name = vapply(keys[ord], .m11_site_name, ""),
             species = format(n[ord], big.mark = ",", trim = TRUE),
             modules = as.character(m[ord]), stringsAsFactors = FALSE, row.names = NULL);
}

.m11_wide <- function(path, name, what){
  sep <- if(grepl("\\.csv$", name, ignore.case = TRUE)) "," else "\t";
  x <- tryCatch(utils::read.table(path, header = TRUE, sep = sep, quote = '"', comment.char = "", check.names = FALSE,
                                  colClasses = "character", na.strings = c("", "NA", "NaN"), fileEncoding = "UTF-8-BOM"),
                error = function(e) stop("The ", what, " could not be read: ", conditionMessage(e), call. = FALSE));
  if(ncol(x) < 2) stop("The ", what, " has one column. Use tabs in .txt or .tsv files and commas in .csv files.", call. = FALSE);
  id <- trimws(x[[1]]);
  if(anyNA(id)) stop("The ", what, " has an empty name in its first column.", call. = FALSE);
  if(anyDuplicated(id)) stop("The ", what, " lists these names more than once: ", .m11_some(id[duplicated(id)]), ".", call. = FALSE);
  names(x) <- trimws(names(x));
  if(anyDuplicated(names(x))) stop("The ", what, " has repeated column names: ", .m11_some(names(x)[duplicated(names(x))]), ".", call. = FALSE);
  x <- x[-1]; rownames(x) <- id;
  x;
}

#' Read an abundance table (taxa in rows, samples in columns) and, optionally, its sample metadata
#' @return Named vector: taxa, samples
M11ReadAbundance <- function(file, file.name, meta = "", meta.name = ""){
  if(exists(".m11.set", envir = .GlobalEnv)) rm(".m11.set", envir = .GlobalEnv);
  x <- .m11_wide(file, file.name, "abundance table");
  m <- suppressWarnings(vapply(x, as.numeric, numeric(nrow(x))));
  m <- matrix(m, nrow(x), dimnames = list(rownames(x), names(x)));
  bad <- which(is.na(m) & !is.na(as.matrix(x)), arr.ind = TRUE);
  if(nrow(bad)) stop("The abundance table has a value that is not a number: ", x[bad[1, 1], bad[1, 2]], " (",
                     rownames(x)[bad[1, 1]], ", ", names(x)[bad[1, 2]], "). Taxa must be in rows and samples in columns.",
                     call. = FALSE);
  if(anyNA(m)) stop("The abundance table has empty cells. Enter 0 for a taxon that was not detected.", call. = FALSE);
  if(any(m < 0)) stop("The abundance table has negative values; upload counts or relative abundances.", call. = FALSE);
  if(nrow(m) < 2) stop("The abundance table has fewer than two taxa.", call. = FALSE);
  md <- NULL;
  if(nzchar(meta)){
    md <- .m11_wide(meta, meta.name, "sample metadata");
    both <- intersect(colnames(m), rownames(md));
    if(length(both) < 2) stop("The sample names of the abundance table and the metadata do not match.", call. = FALSE);
    dropped <- setdiff(colnames(m), both);
    m <- m[, both, drop = FALSE]; md <- md[both, , drop = FALSE];
  } else dropped <- character(0);
  empty <- colSums(m) == 0;
  if(any(empty)) stop("These samples have no reads: ", .m11_some(colnames(m)[empty]), ".", call. = FALSE);
  .m11_put(list(taxa = rownames(m), tab = m, meta = md, dropped = dropped));
  c(taxa = nrow(m), samples = ncol(m));
}

# Names at the chosen rank. MetaPhlAn ("|") tables repeat the abundance of each clade at every rank, so only the rows
# that end at the rank are used; a ";" lineage describes one feature, so features of the same name are added.
# A "|" lineage without rank prefixes (Meteor2: msp|kingdom|phylum|class|order|family|genus|species) is one genome
# per row and is read by position: the last field is the species, the field before it the genus.
.m11_pipe_plain <- function(taxa) grepl("|", taxa, fixed = TRUE) & !grepl("(^|\\|)[a-z]__", taxa);
.m11_names_at <- function(taxa, level){
  pre <- if(level == "Species") "s__" else "g__";
  plainpipe <- .m11_pipe_plain(taxa);
  pipe <- !plainpipe & (grepl("|", taxa, fixed = TRUE) | (any(grepl("|", taxa, fixed = TRUE)) & grepl("^[a-z]__", taxa)));
  semi <- !pipe & !plainpipe & grepl(";", taxa, fixed = TRUE);
  out <- taxa;
  if(any(plainpipe)){
    f <- strsplit(taxa[plainpipe], "|", fixed = TRUE);
    out[plainpipe] <- vapply(f, function(p){
      p <- trimws(p); n <- length(p);
      v <- if(level == "Species") p[n] else if(n >= 3) p[n - 1] else sub(" .*$", "", p[n]);   # id|species: genus from the name
      if(is.na(v) || !nzchar(v) || grepl("^(unclassified|unknown|NA)$", v, ignore.case = TRUE)) NA_character_ else v;
    }, "");
  }
  last <- sub("^.*\\|", "", taxa);
  out[pipe] <- ifelse(startsWith(last[pipe], pre), sub("^[a-z]__", "", last[pipe]), NA);
  # a table that lists only deeper rows (species, or strains) has no row ending at the rank: read the rank from
  # inside those rows instead; rows of the same name are then added, as for one feature per row
  if(any(pipe) && all(is.na(out[pipe]))){
    hit <- regmatches(taxa[pipe], regexpr(paste0("(^|\\|)", pre, "[^|]+"), taxa[pipe]));
    got <- grepl(paste0("(^|\\|)", pre, "[^|]+"), taxa[pipe]);
    tmp <- rep(NA_character_, sum(pipe)); tmp[got] <- sub(paste0("^\\|?", pre), "", hit);
    out[pipe] <- tmp;
  }
  if(any(semi)){
    out[semi] <- vapply(strsplit(taxa[semi], ";", fixed = TRUE), function(p){
      p <- trimws(p); h <- p[startsWith(p, pre)];
      v <- if(length(h)) sub("^[a-z]__", "", h[1]) else "";
      g <- sub("^g__", "", c(p[startsWith(p, "g__")], "")[1]);
      if(level == "Species" && nzchar(v) && !grepl("[ _]", v) && nzchar(g)) v <- paste(g, v);
      if(nzchar(v)) v else NA_character_;
    }, "");
  }
  plain <- !pipe & !semi & !plainpipe;
  if(level == "Genus") out[plain] <- sub("^([^ ]+) .*$", "\\1", sub("^([A-Z][a-z]+)_([a-z].*)$", "\\1 \\2",
                                                                   sub("^[a-z]__", "", taxa[plain])));
  gsub("_", " ", out);
}

.m11_default_level <- function(taxa){
  sp <- .m11_names_at(taxa, "Species");
  if(mean(!is.na(sp) & grepl("[ _][a-z]{3,}", sp)) >= 0.3) "Species" else "Genus";
}

# Taxa x samples, each sample divided by the total of everything uploaded for it.
.m11_rel_input <- function(set, level){
  nm <- .m11_names_at(set$taxa, level);
  keep <- !is.na(nm) & nzchar(nm);
  if(sum(keep) < 2) stop("The table has fewer than two taxa named at ", tolower(level), " level.", call. = FALSE);
  m <- rowsum(set$tab[keep, , drop = FALSE], nm[keep]);
  metaphlan <- grepl("|", set$taxa, fixed = TRUE) & !.m11_pipe_plain(set$taxa);
  tot <- if(any(metaphlan)) colSums(m) else colSums(set$tab);   # MetaPhlAn: the rows at this rank, without double counting
  if(any(tot <= 0)) stop("These samples have no taxon at ", tolower(level), " level: ",
                         .m11_some(colnames(m)[tot <= 0]), ".", call. = FALSE);
  m <- m[rowSums(m) > 0, , drop = FALSE];
  sweep(m, 2, tot, "/");
}

# Every name the catalogue answers to, at both ranks: species name -> its MSPs, genus name -> all of its MSPs.
.m11_index <- function(site){
  dir <- .m11_site_dir(site);
  sp <- .m11_read_tsv(file.path(dir, "context_species.tsv"));
  mp <- .m11_read_tsv(file.path(dir, "crosswalk", "msp_to_ncbi.tsv"));
  msp <- sp$msp_name;
  nc <- mp[match(msp, mp$msp), , drop = FALSE];
  species <- c(sp$species, nc$ncbi_species_name);
  genus <- c(sp$genus, nc$ncbi_genus_name);
  pair <- function(nm, id){
    ok <- !is.na(nm) & nzchar(nm) & !grepl("^(sp\\.?|unclassified)$", nm, ignore.case = TRUE);
    split(id[ok], .m11_flat(nm[ok]));
  }
  list(species = pair(species, rep(msp, 2)), genus = pair(genus, rep(msp, 2)), msp = msp,
       lineage = stats::setNames(sp$gtdb_r226_classification, msp));
}

#' Match the uploaded taxa to a reference catalogue
#' @param site Catalogue key, e.g. hs_10_4_gut
#' @param level "Species", "Genus" or "" (chosen from the names)
#' @return Named vector: site, name, level, taxa, matched, genomes, abundance (% of the mean sample), dropped
M11MatchCatalogue <- function(site, level = ""){
  set <- .m11_get();
  .m11_site_dir(site);
  if(!nzchar(level)) level <- .m11_default_level(set$taxa);
  if(!level %in% c("Species", "Genus")) stop("Match at species or genus level.", call. = FALSE);
  rel <- .m11_rel_input(set, level);
  idx <- .m11_index(site);
  nm <- rownames(rel);
  key <- .m11_flat(nm);
  hit <- if(level == "Species") idx$species[key] else idx$genus[key];
  how <- rep(if(level == "Species") "Species" else "Genus", length(nm));
  if(level == "Species"){
    # a species the catalogue does not hold still tells us its genus, whose genomes stand in for it
    gk <- .m11_flat(sub("^([^ ]+) .*$", "\\1", nm));
    miss <- vapply(hit, is.null, TRUE);
    hit[miss] <- idx$genus[gk[miss]];
    how[miss] <- "Genus of the catalogue";
  }
  found <- !vapply(hit, is.null, TRUE);
  how[!found] <- "Not in the catalogue";
  genomes <- vapply(seq_along(hit), function(i) if(found[i]) length(unique(hit[[i]])) else 0L, 0L);
  ab <- rowMeans(rel);
  map <- data.frame(Taxon = nm, Matched_By = how, Genomes = genomes, Mean_Relative_Abundance = ab,
                    stringsAsFactors = FALSE);
  map <- map[order(-ab), ];
  utils::write.csv(map, "ctx_matches.csv", row.names = FALSE, na = "");
  set$site <- site; set$level <- level; set$rel <- rel;
  set$match <- map;
  set$msps <- lapply(hit[found], unique);
  names(set$msps) <- nm[found];
  set$res <- NULL;
  .m11_put(set);
  c(site = site, name = .m11_site_name(site), level = level, taxa = nrow(map), matched = sum(found),
    genomes = length(unique(unlist(set$msps))),
    abundance = sprintf("%.0f", 100 * sum(ab[found])), dropped = length(set$dropped));
}

M11GetMatchTable <- function(){
  x <- .m11_get("match");
  data.frame(taxon = x$Taxon, how = x$Matched_By,
             genomes = ifelse(x$Genomes == 0, "", as.character(x$Genomes)),
             abundance = .m11_pct(x$Mean_Relative_Abundance), stringsAsFactors = FALSE);
}

#' Metadata columns with 2 to 10 groups of at least two samples
M11GetGroupColumns <- function(){
  md <- .m11_get()$meta;
  if(is.null(md)) return(character(0));
  ok <- vapply(md, function(v){ n <- table(v); length(n) >= 2 && length(n) <= 10 && all(n >= 2) }, TRUE);
  names(md)[ok];
}

# taxa x features: the share of a taxon's genomes that carry the feature, from a genome x feature carrier matrix.
.m11_taxon_share <- function(carrier, msps){
  out <- matrix(0, length(msps), ncol(carrier), dimnames = list(names(msps), colnames(carrier)));
  for(i in seq_along(msps)){
    g <- intersect(msps[[i]], rownames(carrier));
    if(length(g)) out[i, ] <- colMeans(carrier[g, , drop = FALSE]);
  }
  out;
}

# The resistance determinants of a catalogue, from its three annotation sources, as one genome x determinant carrier
# matrix. A determinant is keyed by its database and its own label, because the databases name genes differently and
# the same label in two of them is not the same call. Each determinant carries the antimicrobial class the pinned
# ResFinder 2.4.0 metadata gives it; a determinant the source leaves unclassified says so rather than being dropped.
.m11_resistance <- function(dir, genes){
  dbs <- c(mustard = "MUSTARD", resfinder = "ResFinder", resfinderfg = "ResFinderFG");
  map <- tryCatch(.m11_read_tsv(file.path(.m11_lib(), "resistance_class_mapping.tsv")), error = function(e) NULL);
  key <- function(db, ann) paste(db, ann, sep = "\u2016");
  rows <- NULL;
  for(db in names(dbs)){
    f <- file.path(dir, paste0(db, "_carriage.parquet"));
    if(!file.exists(f)) next;
    d <- tryCatch(.m11_read_parquet(f), error = function(e) NULL);
    if(is.null(d) || !nrow(d)) next;
    if(identical(genes, "core")) d <- d[tolower(as.character(d$has_core_gene)) %in% c("true", "1", "yes"), , drop = FALSE];
    if(!nrow(d)) next;
    rows <- rbind(rows, data.frame(id = key(db, d$annotation), genome = d$msp_name, db = unname(dbs[db]),
                                   name = d$annotation, stringsAsFactors = FALSE));
  }
  if(is.null(rows)) return(list(carrier = matrix(0, 0, 0), class = character(0), db = character(0),
                                name = character(0)));
  id <- sort(unique(rows$id));
  genome <- sort(unique(rows$genome));
  carrier <- matrix(0, length(genome), length(id), dimnames = list(genome, id));
  carrier[cbind(match(rows$genome, genome), match(rows$id, id))] <- 1;
  one <- rows[match(id, rows$id), , drop = FALSE];
  cls <- rep(unname(.m11_class_gaps["none"]), length(id));
  if(!is.null(map)){
    # Where the source gives no drug class, the table says which kind of gap it is instead of leaving the cell empty.
    gap <- .m11_class_gaps;
    lab <- ifelse(is.na(map$antimicrobial_class) | !nzchar(map$antimicrobial_class),
                  unname(gap[map$status]),
                  ifelse(map$status %in% "source_non_antibiotic_category",
                         paste0(map$antimicrobial_class, " (not an antibiotic class)"), map$antimicrobial_class));
    lab[is.na(lab)] <- "Not classified in the source";
    j <- match(key(map$database, map$annotation), id);
    ok <- !is.na(j);
    cls[j[ok]] <- lab[ok];
  }
  list(carrier = carrier, class = stats::setNames(cls, id), db = stats::setNames(one$db, id),
       name = stats::setNames(one$name, id));
}

# samples x features: each taxon's share, weighted by its abundance among the matched taxa of that sample.
.m11_sample_score <- function(share, rel){
  w <- rel[rownames(share), , drop = FALSE];
  tot <- colSums(w);
  if(any(tot <= 0)) stop("These samples hold none of the matched taxa: ", .m11_some(colnames(w)[tot <= 0]), ".",
                         call. = FALSE);
  t(sweep(crossprod(w, share), 1, tot, "/"));
}

#' Context settings: score every module and CAZy family of the catalogue in every sample
#' @param genes "all" (every gene of the genome) or "core" (the genome's core genes only)
#' @param cutoff Completeness at which a genome counts as a carrier of a module
#' @param min.prev Keep a feature scored above zero in at least this share of samples
#' @return Named vector: samples, modules, cazy, coverage, dropped.modules, dropped.cazy
M11SetContext <- function(genes = "all", cutoff = 0.9, min.prev = 0.1){
  set <- .m11_get(); .m11_get("match");
  if(!genes %in% c("all", "core")) stop("Choose all genes or core genes only.", call. = FALSE);
  cutoff <- as.numeric(cutoff); min.prev <- as.numeric(min.prev);
  if(is.na(cutoff) || cutoff <= 0 || cutoff > 1) stop("The completeness cutoff must be above 0 and at most 1.", call. = FALSE);
  if(is.na(min.prev) || min.prev < 0 || min.prev > 1) stop("The prevalence filter must be between 0 and 1.", call. = FALSE);
  if(!length(set$msps)) stop("No uploaded taxon is in this catalogue. Try another body site or match at genus level.",
                             call. = FALSE);
  dir <- .m11_site_dir(set$site);

  comp <- .m11_read_parquet(file.path(dir, paste0("metabolic_completeness_", genes, ".parquet")));
  id <- names(comp)[vapply(comp, is.character, TRUE)];
  if(!length(id)) stop("The completeness table of this catalogue has no genome column.", call. = FALSE);
  rn <- comp[[id[1]]];
  comp <- as.matrix(comp[, setdiff(names(comp), id), drop = FALSE]);
  rownames(comp) <- rn;
  mod.share <- .m11_taxon_share((comp >= cutoff) * 1, set$msps);
  mod <- .m11_sample_score(mod.share, set$rel);

  cz <- .m11_read_tsv(file.path(dir, "cazy_family_carriage.tsv"));
  if(identical(genes, "core")) cz <- cz[tolower(cz$has_core_gene) %in% c("true", "1", "yes"), , drop = FALSE];
  fam <- sort(unique(cz$cazy_family));
  genome <- sort(unique(cz$msp_name));
  carrier <- matrix(0, length(genome), length(fam), dimnames = list(genome, fam));
  carrier[cbind(match(cz$msp_name, genome), match(cz$cazy_family, fam))] <- 1;
  cazy <- .m11_sample_score(.m11_taxon_share(carrier, set$msps), set$rel);

  rz <- .m11_resistance(dir, genes);
  resist <- if(nrow(rz$carrier)) .m11_sample_score(.m11_taxon_share(rz$carrier, set$msps), set$rel)
            else matrix(numeric(0), 0, ncol(mod), dimnames = list(NULL, colnames(mod)));

  keep <- function(x) x[rowMeans(x > 0) >= min.prev, , drop = FALSE];
  n.mod <- nrow(mod); n.cz <- nrow(cazy); n.rz <- nrow(resist);
  mod <- keep(mod); cazy <- keep(cazy); resist <- keep(resist);
  if(!nrow(mod)) stop("No module is present in that share of the samples. Lower the prevalence filter.", call. = FALSE);

  names.tab <- .m11_read_tsv(file.path(dir, "module_names.tsv"));
  set$res <- list(genes = genes, cutoff = cutoff, min.prev = min.prev, modules = mod, cazy = cazy,
                  resistance = resist, resist.class = rz$class, resist.db = rz$db, resist.name = rz$name,
                  covered = colSums(set$rel[names(set$msps), , drop = FALSE]),
                  module.name = stats::setNames(names.tab$name, names.tab$id),
                  module.type = stats::setNames(names.tab$type, names.tab$id));
  set$tests <- list();
  .m11_put(set);
  utils::write.csv(data.frame(Module = rownames(mod), Name = unname(set$res$module.name[rownames(mod)]), mod,
                              check.names = FALSE),
                   "ctx_module_potential.csv", row.names = FALSE, na = "");
  utils::write.csv(data.frame(CAZy_family = rownames(cazy), cazy, check.names = FALSE),
                   "ctx_cazy_potential.csv", row.names = FALSE, na = "");
  if(nrow(resist)){
    utils::write.csv(data.frame(Determinant = unname(rz$name[rownames(resist)]),
                                Database = unname(rz$db[rownames(resist)]),
                                Resistance_class = unname(rz$class[rownames(resist)]), resist, check.names = FALSE),
                     "ctx_resistance_potential.csv", row.names = FALSE, na = "");
  }
  c(samples = ncol(mod), modules = nrow(mod), cazy = nrow(cazy), resistance = nrow(resist),
    coverage = sprintf("%.0f", 100 * mean(set$res$covered)),
    dropped.modules = n.mod - nrow(mod), dropped.cazy = n.cz - nrow(cazy), dropped.resistance = n.rz - nrow(resist));
}

# Wilcoxon for two groups, Kruskal-Wallis for more; BH over the features tested.
.m11_test <- function(x, g){
  g <- factor(g);
  method <- if(nlevels(g) == 2) "Wilcoxon rank-sum test" else "Kruskal-Wallis test";
  p <- apply(x, 1, function(v){
    if(length(unique(v)) < 2) return(NA_real_);
    out <- tryCatch(if(nlevels(g) == 2) stats::wilcox.test(v ~ g, exact = FALSE)$p.value
                    else stats::kruskal.test(v, g)$p.value, error = function(e) NA_real_);
    out;
  });
  mean.by <- t(apply(x, 1, function(v) tapply(v, g, mean)));
  data.frame(Feature = rownames(x), mean.by, P_value = p, FDR = stats::p.adjust(p, "BH"),
             Method = method, check.names = FALSE, stringsAsFactors = FALSE);
}

.m11_rank <- function(x){
  data.frame(Feature = rownames(x), Mean = rowMeans(x), SD = apply(x, 1, stats::sd),
             Prevalence = rowMeans(x > 0), stringsAsFactors = FALSE);
}

# One scored matrix with its comparison, kept so the table and the figure agree.
.m11_analyse <- function(what, meta){
  set <- .m11_get(); res <- .m11_get("res");
  x <- res[[what]];
  g <- NULL;
  if(nzchar(meta)){
    if(!meta %in% M11GetGroupColumns()) stop("Choose a metadata factor with groups of at least two samples.", call. = FALSE);
    g <- set$meta[colnames(x), meta];
    keep <- !is.na(g) & nzchar(g);
    x <- x[, keep, drop = FALSE]; g <- g[keep];
  }
  tab <- if(is.null(g)) .m11_rank(x) else .m11_test(x, g);
  tab <- tab[order(if(is.null(g)) -tab$SD else tab$P_value, na.last = TRUE), , drop = FALSE];
  set$tests[[what]] <- list(meta = meta, x = x, g = g, tab = tab);
  .m11_put(set);
  tab;
}

.m11_tested <- function(what){
  t <- .m11_get("tests")[[what]];
  if(is.null(t)) stop("Run this analysis first.", call. = FALSE);
  t;
}

#' Compare the metabolic modules between groups (or rank them when no factor is chosen)
#' @return Named vector: features, method, significant, top, top.name
M11CompareModules <- function(meta = ""){
  tab <- .m11_analyse("modules", meta);
  res <- .m11_get("res");
  out <- data.frame(Module = tab$Feature, Name = unname(res$module.name[tab$Feature]),
                    Type = unname(res$module.type[tab$Feature]), tab[setdiff(names(tab), "Feature")],
                    check.names = FALSE, stringsAsFactors = FALSE);
  utils::write.csv(out, "ctx_module_tests.csv", row.names = FALSE, na = "");
  sig <- if(is.null(tab$FDR)) NA_integer_ else sum(tab$FDR < 0.05, na.rm = TRUE);
  c(features = nrow(tab), method = if(is.null(tab$Method)) "" else tab$Method[1],
    significant = if(is.na(sig)) "" else as.character(sig),
    top = tab$Feature[1], top.name = unname(res$module.name[tab$Feature[1]]));
}

M11GetModuleTable <- function(){
  t <- .m11_tested("modules"); res <- .m11_get("res"); tab <- t$tab;
  grp <- setdiff(names(tab), c("Feature", "P_value", "FDR", "Method", "Mean", "SD", "Prevalence"));
  data.frame(id = tab$Feature, name = unname(res$module.name[tab$Feature]),
             type = unname(res$module.type[tab$Feature]),
             group1 = if(length(grp) >= 1) .m11_pct(tab[[grp[1]]]) else .m11_pct(tab$Mean),
             group2 = if(length(grp) >= 2) .m11_pct(tab[[grp[2]]]) else .m11_pct(tab$Prevalence),
             p = if(is.null(tab$P_value)) "" else format(signif(tab$P_value, 3)),
             fdr = if(is.null(tab$FDR)) "" else format(signif(tab$FDR, 3)), stringsAsFactors = FALSE);
}

#' The headers of the two value columns of the module and CAZy tables, which depend on the comparison
M11GetValueHeaders <- function(what){
  t <- .m11_tested(what);
  grp <- setdiff(names(t$tab), c("Feature", "P_value", "FDR", "Method", "Mean", "SD", "Prevalence"));
  if(length(grp) >= 2) c(grp[1], grp[2]) else if(length(grp) == 1) c(grp[1], "") else c("Mean", "Prevalence");
}

#' Compare the CAZy families between groups (or rank them when no factor is chosen)
M11CompareCazy <- function(meta = ""){
  tab <- .m11_analyse("cazy", meta);
  utils::write.csv(data.frame(CAZy_family = tab$Feature, tab[setdiff(names(tab), "Feature")], check.names = FALSE),
                   "ctx_cazy_tests.csv", row.names = FALSE, na = "");
  sig <- if(is.null(tab$FDR)) NA_integer_ else sum(tab$FDR < 0.05, na.rm = TRUE);
  c(features = nrow(tab), method = if(is.null(tab$Method)) "" else tab$Method[1],
    significant = if(is.na(sig)) "" else as.character(sig), top = tab$Feature[1]);
}

M11GetCazyTable <- function(){
  t <- .m11_tested("cazy"); tab <- t$tab;
  grp <- setdiff(names(tab), c("Feature", "P_value", "FDR", "Method", "Mean", "SD", "Prevalence"));
  data.frame(family = tab$Feature,
             group1 = if(length(grp) >= 1) .m11_pct(tab[[grp[1]]]) else .m11_pct(tab$Mean),
             group2 = if(length(grp) >= 2) .m11_pct(tab[[grp[2]]]) else .m11_pct(tab$Prevalence),
             p = if(is.null(tab$P_value)) "" else format(signif(tab$P_value, 3)),
             fdr = if(is.null(tab$FDR)) "" else format(signif(tab$FDR, 3)), stringsAsFactors = FALSE);
}

#' Compare the resistance determinants between groups (or rank them when no factor is chosen)
#' @return Named vector: features, method, significant, top, top.class
M11CompareResistance <- function(meta = ""){
  res <- .m11_get("res");
  if(!nrow(res$resistance)){
    stop("No resistance determinant of this catalogue passed the prevalence filter. Lower it in the context settings.",
         call. = FALSE);
  }
  tab <- .m11_analyse("resistance", meta);
  out <- data.frame(Determinant = unname(res$resist.name[tab$Feature]), Database = unname(res$resist.db[tab$Feature]),
                    Resistance_class = unname(res$resist.class[tab$Feature]),
                    tab[setdiff(names(tab), "Feature")], check.names = FALSE, stringsAsFactors = FALSE);
  utils::write.csv(out, "ctx_resistance_tests.csv", row.names = FALSE, na = "");
  sig <- if(is.null(tab$FDR)) NA_integer_ else sum(tab$FDR < 0.05, na.rm = TRUE);
  c(features = nrow(tab), method = if(is.null(tab$Method)) "" else tab$Method[1],
    significant = if(is.na(sig)) "" else as.character(sig),
    top = unname(res$resist.name[tab$Feature[1]]), top.class = unname(res$resist.class[tab$Feature[1]]));
}

M11GetResistanceTable <- function(){
  t <- .m11_tested("resistance"); res <- .m11_get("res"); tab <- t$tab;
  grp <- setdiff(names(tab), c("Feature", "P_value", "FDR", "Method", "Mean", "SD", "Prevalence"));
  data.frame(determinant = unname(res$resist.name[tab$Feature]), database = unname(res$resist.db[tab$Feature]),
             class = unname(res$resist.class[tab$Feature]),
             group1 = if(length(grp) >= 1) .m11_pct(tab[[grp[1]]]) else .m11_pct(tab$Mean),
             group2 = if(length(grp) >= 2) .m11_pct(tab[[grp[2]]]) else .m11_pct(tab$Prevalence),
             p = if(is.null(tab$P_value)) "" else format(signif(tab$P_value, 3)),
             fdr = if(is.null(tab$FDR)) "" else format(signif(tab$FDR, 3)), stringsAsFactors = FALSE);
}

.m11_device <- function(imgName, format, dpi, width, height){
  if(!format %in% c("png", "pdf", "svg", "tiff")) stop("Unsupported image format.", call. = FALSE);
  Cairo::Cairo(file = paste0(imgName, ".", format), unit = "in", dpi = dpi, width = width, height = height,
               type = format, bg = "white");
}

.m11_short <- function(x, n = 44L) ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "\u2026"), x);

# The leading features, as boxplots by group or as a bar of the mean when no factor is chosen.
.m11_draw_features <- function(what, imgName, format, dpi, top, label){
  t <- .m11_tested(what); tab <- t$tab;
  top <- max(2L, min(as.integer(top), nrow(tab)));
  f <- tab$Feature[seq_len(top)];
  res <- .m11_get("res");
  nm <- if(identical(what, "modules")) paste0(f, ": ", .m11_short(unname(res$module.name[f])))
        else if(identical(what, "resistance")){
          # The drug class goes in the strip, but a gap label is long and says nothing here: the table carries it.
          cl <- unname(res$resist.class[f]);
          ifelse(cl %in% .m11_class_gaps, unname(res$resist.name[f]),
                 paste0(unname(res$resist.name[f]), " (", .m11_short(cl, 30), ")"));
        }
        else f;
  if(is.null(t$g)){
    d <- data.frame(Feature = factor(nm, rev(nm)), Value = rowMeans(t$x[f, , drop = FALSE]));
    p <- ggplot2::ggplot(d, ggplot2::aes(x = Feature, y = Value)) +
      ggplot2::geom_col(fill = "#2F6FA8", width = 0.7) + ggplot2::coord_flip() +
      ggplot2::scale_y_continuous(labels = function(v) paste0(round(100 * v), "%")) +
      ggplot2::labs(x = NULL, y = label);
  } else {
    d <- data.frame(Feature = factor(rep(nm, each = ncol(t$x)), nm),
                    Group = rep(t$g, times = top),
                    Value = as.vector(t(t$x[f, , drop = FALSE])));
    p <- ggplot2::ggplot(d, ggplot2::aes(x = Group, y = Value, fill = Group)) +
      ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.6) +
      ggplot2::geom_jitter(width = 0.15, height = 0, size = 0.8, alpha = 0.5) +
      ggplot2::facet_wrap(~ Feature, scales = "free_y", ncol = 3,
                          labeller = ggplot2::label_wrap_gen(width = 34)) +
      ggplot2::scale_y_continuous(labels = function(v) paste0(round(100 * v), "%")) +
      ggplot2::labs(x = NULL, y = label) + ggplot2::theme(legend.position = "none");
  }
  p <- p + ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(legend.position = "none", strip.text = ggplot2::element_text(size = 8.5));
  h <- if(is.null(t$g)) max(3, 0.32 * top + 1.2) else max(3.5, 2.3 * ceiling(top / 3));
  .m11_device(imgName, format, dpi, if(is.null(t$g)) 9 else 9.5, min(h, 14));
  print(p);
  grDevices::dev.off();
  "OK";
}

M11PlotModules <- function(imgName, format = "png", dpi = 72, top = 9L){
  .m11_draw_features("modules", imgName, format, dpi, top, "Share of the matched community carrying the module");
}

M11PlotCazy <- function(imgName, format = "png", dpi = 72, top = 9L){
  .m11_draw_features("cazy", imgName, format, dpi, top, "Share of the matched community carrying the family");
}

M11PlotResistance <- function(imgName, format = "png", dpi = 72, top = 9L){
  .m11_draw_features("resistance", imgName, format, dpi, top,
                     "Share of the matched community carrying the determinant");
}

#' The modules of the catalogue, for the menu of the carriers page
#' @return Data frame of character columns: id, label
M11GetModuleChoices <- function(){
  res <- .m11_get("res");
  id <- rownames(res$modules);
  data.frame(id = id, label = paste0(id, " \u2013 ", .m11_short(unname(res$module.name[id]), 60)),
             stringsAsFactors = FALSE);
}

#' Which matched taxa carry one module, and how much of the community they are
#' @return Named vector: module, name, type, carriers, abundance
M11SetCarriers <- function(module){
  set <- .m11_get(); res <- .m11_get("res");
  if(!module %in% rownames(res$modules)) stop("Choose one of the modules scored in this analysis.", call. = FALSE);
  dir <- .m11_site_dir(set$site);
  comp <- .m11_read_parquet(file.path(dir, paste0("metabolic_completeness_", res$genes, ".parquet")));
  id <- names(comp)[vapply(comp, is.character, TRUE)][1];
  rn <- comp[[id]];
  v <- (comp[[module]] >= res$cutoff) * 1;
  share <- vapply(set$msps, function(g){
    i <- match(intersect(g, rn), rn);
    if(length(i)) mean(v[i]) else 0;
  }, 0);
  ab <- rowMeans(set$rel[names(share), , drop = FALSE]);
  out <- data.frame(Taxon = names(share), Carrier_Share = share, Mean_Relative_Abundance = ab,
                    Genomes = vapply(set$msps, length, 0L), stringsAsFactors = FALSE);
  out <- out[order(-out$Carrier_Share, -out$Mean_Relative_Abundance), ];
  set$carriers <- list(module = module, tab = out);
  .m11_put(set);
  utils::write.csv(out, "ctx_module_carriers.csv", row.names = FALSE, na = "");
  c(module = module, name = unname(res$module.name[module]), type = unname(res$module.type[module]),
    carriers = sum(out$Carrier_Share > 0),
    abundance = sprintf("%.1f", 100 * sum(out$Carrier_Share * out$Mean_Relative_Abundance)));
}

M11GetCarrierTable <- function(){
  x <- .m11_get("carriers")$tab;
  data.frame(taxon = x$Taxon, share = .m11_pct(x$Carrier_Share), genomes = as.character(x$Genomes),
             abundance = .m11_pct(x$Mean_Relative_Abundance), stringsAsFactors = FALSE);
}

M11PlotCarriers <- function(imgName, format = "png", dpi = 72, top = 20L){
  x <- .m11_get("carriers")$tab;
  x <- x[x$Carrier_Share > 0, , drop = FALSE];
  if(!nrow(x)) stop("No matched taxon carries this module.", call. = FALSE);
  x <- utils::head(x[order(-x$Mean_Relative_Abundance), ], max(2L, as.integer(top)));
  d <- data.frame(Taxon = factor(.m11_short(x$Taxon, 48), rev(.m11_short(x$Taxon, 48))),
                  Value = x$Mean_Relative_Abundance, Share = x$Carrier_Share);
  p <- ggplot2::ggplot(d, ggplot2::aes(x = Taxon, y = Value, fill = Share)) +
    ggplot2::geom_col(width = 0.7) + ggplot2::coord_flip() +
    ggplot2::scale_fill_gradient(low = "#C9D8E6", high = "#2F6FA8", limits = c(0, 1), name = "Carrier share") +
    ggplot2::scale_y_continuous(labels = function(v) paste0(signif(100 * v, 2), "%")) +
    ggplot2::labs(x = NULL, y = "Mean relative abundance") + ggplot2::theme_bw(base_size = 11);
  .m11_device(imgName, format, dpi, 9, max(3, 0.3 * nrow(d) + 1.5));
  print(p);
  grDevices::dev.off();
  "OK";
}

#' The coverage audit: what the catalogue accounted for, per sample and over the taxa it could not place
#' @return Named vector: mean, lowest, lowest.sample, unmatched, unmatched.abundance
M11GetCoverage <- function(){
  set <- .m11_get(); res <- .m11_get("res"); m <- .m11_get("match");
  cov <- res$covered;
  miss <- m[m$Matched_By == "Not in the catalogue", , drop = FALSE];
  out <- data.frame(Sample = names(cov), Matched_Abundance = unname(cov), stringsAsFactors = FALSE);
  if(!is.null(set$meta)) out <- cbind(out, set$meta[names(cov), , drop = FALSE]);
  utils::write.csv(out, "ctx_coverage.csv", row.names = FALSE, na = "");
  c(mean = sprintf("%.1f", 100 * mean(cov)), lowest = sprintf("%.1f", 100 * min(cov)),
    lowest.sample = names(cov)[which.min(cov)], unmatched = nrow(miss),
    unmatched.abundance = sprintf("%.1f", 100 * sum(miss$Mean_Relative_Abundance)));
}

#' Every sample's coverage, least covered first
#' @param meta Metadata column to show beside it; empty for none
M11GetCoverageTable <- function(meta = ""){
  res <- .m11_get("res"); set <- .m11_get();
  cov <- res$covered;
  g <- if(!nzchar(meta) || is.null(set$meta) || !meta %in% names(set$meta)) rep("", length(cov))
       else as.character(set$meta[names(cov), meta]);
  data.frame(sample = names(cov), covered = .m11_pct(unname(cov)), group = ifelse(is.na(g), "", g),
             stringsAsFactors = FALSE)[order(cov), ];
}

#' The taxa the catalogue could not place, most abundant first
M11GetUnmatchedTable <- function(){
  m <- .m11_get("match");
  x <- m[m$Matched_By == "Not in the catalogue", , drop = FALSE];
  data.frame(taxon = x$Taxon, abundance = .m11_pct(x$Mean_Relative_Abundance), stringsAsFactors = FALSE);
}

M11PlotCoverage <- function(imgName, format = "png", dpi = 72){
  res <- .m11_get("res"); set <- .m11_get();
  cov <- res$covered;
  d <- data.frame(Sample = names(cov), Covered = unname(cov));
  d$Group <- "All samples";
  t <- .m11_get("tests")$modules;
  if(!is.null(t) && !is.null(t$g)) d$Group <- t$g[match(d$Sample, colnames(t$x))];
  d <- d[!is.na(d$Group), ];
  p <- ggplot2::ggplot(d, ggplot2::aes(x = Group, y = Covered, fill = Group)) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.6) +
    ggplot2::geom_jitter(width = 0.15, height = 0, size = 1.2, alpha = 0.6) +
    ggplot2::scale_y_continuous(labels = function(v) paste0(round(100 * v), "%")) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(x = NULL, y = "Share of the sample matched to the catalogue") +
    ggplot2::theme_bw(base_size = 12) + ggplot2::theme(legend.position = "none");
  .m11_device(imgName, format, dpi, 6.5, 4.5);
  print(p);
  grDevices::dev.off();
  "OK";
}
