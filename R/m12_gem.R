##################################################
## R script for MicrobiomeAnalyst
## Module 12: Community Interactions
## Metabolic competition and complementarity between the taxa in a study, read from the
## genome-scale metabolic models (GEMs) of MicrobiomeNet. The indices are precomputed by
## MicrobiomeNet for every pair of its taxa (seed-set method, CalcIndex in MicrobiomeNetR);
## they are looked up here, not recomputed.
##
## For two taxa A and B, from their GEM seed sets (the nutrients each must take up):
##   competition of B on A    = share of A's seed nutrients that B also needs
##   complementarity of B to A = share of A's seed nutrients that B can make
## Neither is symmetric; MicrobiomeNet's "mean" is the average of both directions.
###################################################

# The MicrobiomeNet library (lib) and DuckDB index folder (db). MICROBIOMENET_DIR and
# MICROBIOMENET_DB_DIR override; otherwise the folders MicrobiomeNet itself reads on the server,
# then the copy on a development machine.
.m12_dirs <- function(){
  lib <- Sys.getenv("MICROBIOMENET_DIR", "");
  db <- Sys.getenv("MICROBIOMENET_DB_DIR", "");
  if(!nzchar(lib)){
    for(p in c("/home/glassfish/resources/microbiomenet", "~/Dropbox/resources/microbiomenet")){
      if(dir.exists(path.expand(p))){ lib <- path.expand(p); break; }
    }
  }
  if(!nzchar(db)){
    for(p in c("/home/glassfish/duckdb", file.path(lib, "duckdb"))){
      if(nzchar(p) && file.exists(file.path(p, "seeds.duckdb"))){ db <- p; break; }
    }
  }
  list(lib = lib, db = db);
}

.m12_query <- function(dbfile, sql){
  dirs <- .m12_dirs();
  path <- file.path(dirs$db, dbfile);
  if(!file.exists(path)){
    stop("The MicrobiomeNet GEM library is not available on this server (", dbfile, ").", call. = FALSE);
  }
  con <- DBI::dbConnect(duckdb::duckdb(dbdir = path, read_only = TRUE));
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE));
  x <- DBI::dbGetQuery(con, sql);
  # DuckDB returns rows in no fixed order unless asked: sorted here, so that the same input gives the same files
  if(nrow(x) > 1 && !grepl("order by", sql, ignore.case = TRUE)){
    x <- x[do.call(order, c(unname(as.list(x)), method = "radix")), , drop = FALSE];
    rownames(x) <- NULL;
  }
  x;
}

.m12_sql_in <- function(x){
  x <- unique(as.character(x));
  if(any(!grepl("^[a-z][0-9]+$", x))) stop("Invalid MicrobiomeNet taxon ID.", call. = FALSE);
  paste(sprintf("'%s'", x), collapse = ",");
}

# Names compared in one form: lower case, rank prefix and brackets removed, "_" as space.
.m12_norm <- function(x){
  x <- tolower(as.character(x));
  x <- sub("^[a-z]__", "", x);
  x <- gsub("[][]", "", x);
  x <- gsub("[_ ]+", " ", x);
  trimws(x);
}

.m12_synonyms <- function(){
  f <- .get.mb.lib.path("microbiomenet/gem_species_synonyms.txt");
  if(!file.exists(f)) return(data.frame(Synonym = character(0), GEM_Name = character(0)));
  utils::read.delim(f, quote = "", comment.char = "", stringsAsFactors = FALSE);
}

.m12_plural <- function(level) if(level == "Genus") "genera" else "species";

.m12_level_code <- function(level){
  switch(level, Species = "s", Genus = "g",
         stop("Choose Species or Genus.", call. = FALSE));
}

# Taxa x samples relative abundances at the chosen rank, from the processed (filtered) table.
# Each sample is divided by its total; the uploaded values are not otherwise changed.
# Shotgun Data Profiling may run on a function table with the species table as its companion,
# saved as uploaded in shotgun-integrity-input/taxonomy.(txt|csv). Taxa x samples (active samples),
# named at the chosen rank from the MetaPhlAn lineage (k__...|s__...), the Meteor2 MSP lineage
# (msp|kingdom|...|genus|species) or plain species names.
.m12_companion_table <- function(mbSetObj, level){
  f <- list.files("shotgun-integrity-input", pattern = "^taxonomy\\.(txt|csv)$", full.names = TRUE);
  if(!length(f)) return(NULL);
  tab <- data.table::fread(f[1], header = TRUE, check.names = FALSE, data.table = FALSE);
  ids <- intersect(rownames(as.data.frame(as.matrix(mbSetObj$dataSet$sample_data))), colnames(tab));
  if(!length(ids)) return(NULL);
  id <- trimws(as.character(tab[[1]]));
  mat <- as.matrix(tab[, ids, drop = FALSE]); storage.mode(mat) <- "double"; mat[is.na(mat)] <- 0;
  if(any(grepl("(^|\\|)s__", id))){                                  # MetaPhlAn: species rows only
    keep <- grepl("\\|s__[^|]*$", id) & !grepl("\\|t__", id);
    sp <- gsub("_", " ", sub("^.*\\|s__", "", id[keep]));
    gn <- gsub("_", " ", sub("^.*\\|g__([^|]*)\\|s__.*$", "\\1", id[keep]));
    mat <- mat[keep, , drop = FALSE];
  } else if(all(lengths(strsplit(id, "|", fixed = TRUE)) == 8L)){     # Meteor2 MSP lineage
    p <- strsplit(id, "|", fixed = TRUE);
    sp <- trimws(vapply(p, `[`, "", 8)); gn <- trimws(vapply(p, `[`, "", 7));
  } else {
    sp <- gsub("_", " ", id); gn <- sub(" .*$", "", sp);
  }
  nm <- if(level == "Genus") gn else sp;
  nm[is.na(nm) | !nzchar(nm)] <- "Not_Assigned";
  mat <- rowsum(mat, nm);
  tot <- colSums(mat);
  if(any(tot <= 0)) stop("A sample has no abundance in the species table.", call. = FALSE);
  sweep(mat, 2, tot, "/");
}

.m12_rel_table <- function(mbSetObj, level){
  data <- mbSetObj$dataSet$proc.phyobj;
  if(is.null(phyloseq::access(data, "tax_table"))){
    comp <- .m12_companion_table(mbSetObj, level);
    if(!is.null(comp)) return(comp);
    stop("The data have no taxonomy: Metabolic interactions need a species (taxonomic) table.", call. = FALSE);
  }
  ranks <- phyloseq::rank_names(data);
  if(!level %in% ranks){
    stop("The data have no ", level, " annotation.", call. = FALSE);
  }
  data <- fast_tax_glom_mem(data, level);
  if(is.null(data)) stop("The taxa could not be merged at ", level, " level.", call. = FALSE);
  tax <- as.data.frame(as(phyloseq::tax_table(data), "matrix"), stringsAsFactors = FALSE);
  nm <- as.character(tax[[level]]);
  # A species given as an epithet only ("vulgatus") is named with its genus.
  if(level == "Species" && "Genus" %in% names(tax)){
    gen <- sub("^[a-z]__", "", as.character(tax$Genus));
    sp <- sub("^[a-z]__", "", nm);
    bare <- !is.na(sp) & !grepl("[ _]", sp) & !is.na(gen) & nzchar(gen);
    nm[bare] <- paste(gen[bare], sp[bare]);
  }
  nm[is.na(nm) | !nzchar(nm)] <- "Not_Assigned";
  mat <- as(phyloseq::otu_table(data), "matrix");
  if(!phyloseq::taxa_are_rows(data)) mat <- t(mat);
  mat <- rowsum(mat, nm);
  tot <- colSums(mat);
  if(any(tot <= 0)) stop("A sample has no reads after filtering.", call. = FALSE);
  sweep(mat, 2, tot, "/");
}

#' Map the study's taxa to MicrobiomeNet GEMs and look up their pairwise indices
#' @param level "Species" or "Genus"
#' @param top the most abundant mapped taxa to compare (2 to 200)
#' @param subsys "prim" (primary metabolism, MicrobiomeNet's default) or "all" (all subsystems)
M12ComputeInteractions <- function(mbSetObj = NA, level = "Species", top = 50, subsys = "prim"){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  res <- tryCatch(.m12_compute(mbSetObj, level, as.integer(top), subsys),
                  error = function(e){ AddErrMsg(conditionMessage(e)); NULL; });
  if(is.null(res)) return(0);
  mbSetObj$analSet$m12 <- res;
  return(.set.mbSetObj(mbSetObj));
}

.m12_compute <- function(mbSetObj, level, top, subsys){
  if(!subsys %in% c("prim", "all")) stop("Unknown subsystem set.", call. = FALSE);
  if(is.na(top) || top < 2 || top > 200) stop("Compare between 2 and 200 taxa.", call. = FALSE);
  .m12_compute_rel(.m12_rel_table(mbSetObj, level), level, top, subsys);
}

# The GEM of each name: data frame with GEM_ID, GEM_Name and Matched_By (NA when there is none).
.m12_match <- function(taxa, level, subsys = "prim"){
  code <- .m12_level_code(level);
  # Only the taxa of this rank: the seed table also holds strain GEMs ("str1702"), whose first letter is "s" but
  # which MicrobiomeNet's precomputed pair tables do not cover.
  gems <- .m12_query("seeds.duckdb", sprintf(
    "SELECT DISTINCT id, name FROM seed_%s_gaint WHERE regexp_matches(id, '^%s[0-9]+$')", subsys, code));
  key <- .m12_norm(gems$name);
  user <- .m12_norm(taxa);
  hit <- match(user, key);
  # MicrobiomeNet keeps "Candidatus" in some names that studies drop, and the reverse.
  how <- ifelse(is.na(hit), NA_character_, "Name");
  alt <- is.na(hit);
  hit[alt] <- match(sub("^candidatus ", "", user[alt]), sub("^candidatus ", "", key));
  how[alt & !is.na(hit)] <- "Name";
  # A species under its former name: the old binomials of MicrobiomeNet's own GEM strains
  # (libs/microbiomenet/gem_species_synonyms.txt), e.g. Bacteroides vulgatus -> Phocaeicola vulgatus.
  if(code == "s"){
    syn <- .m12_synonyms();
    alt <- is.na(hit);
    hit[alt] <- match(.m12_norm(syn$GEM_Name[match(user[alt], .m12_norm(syn$Synonym))]), key);
    how[alt & !is.na(hit)] <- "Former name";
  }
  # GTDB splits some NCBI genera and species with a letter ("Bacteroides_F"); MicrobiomeNet has the NCBI name.
  gtdb <- .m12_norm(gsub("_[A-Z]{1,2}(?=$|[ _])", "", as.character(taxa), perl = TRUE));
  alt <- is.na(hit) & gtdb != user;
  hit[alt] <- match(gtdb[alt], key);
  how[alt & !is.na(hit)] <- "Without the GTDB suffix";
  # "Akkermansia muciniphila ATCC BAA-835": the species of the strain.
  if(code == "s"){
    sp <- ifelse(grepl("^[a-z]+ [a-z-]{3,} .+", user), sub("^([a-z]+ [a-z-]+) .*$", "\\1", user), NA);
    alt <- is.na(hit) & !is.na(sp);
    hit[alt] <- match(sp[alt], key);
    syn <- .m12_synonyms();
    alt <- is.na(hit) & !is.na(sp);
    hit[alt] <- match(.m12_norm(syn$GEM_Name[match(sp[alt], .m12_norm(syn$Synonym))]), key);
    how[is.na(how) & !is.na(hit)] <- "Species of the strain";
  }
  data.frame(GEM_ID = gems$id[hit], GEM_Name = gems$name[hit], Matched_By = how, stringsAsFactors = FALSE);
}

# The pairwise indices of the most abundant matched taxa. rel: taxa x samples relative abundances. weighted = FALSE
# for a list of taxa, which has no abundances: the pairs are then ordered by complementarity.
.m12_compute_rel <- function(rel, level, top, subsys, weighted = TRUE){
  code <- .m12_level_code(level);
  gem <- .m12_match(rownames(rel), level, subsys);

  mean.ab <- rowMeans(rel);
  map <- data.frame(Taxon = rownames(rel),
                    gem,
                    Mean_Abundance = mean.ab,
                    stringsAsFactors = FALSE, check.names = FALSE);
  map <- map[order(-map$Mean_Abundance), ];
  assigned <- map$Taxon != "Not_Assigned";
  mapped <- map[!is.na(map$GEM_ID), ];
  # Two study taxa matching one GEM are one taxon here, with their abundances added.
  ab.mapped <- mean(colSums(rel[rownames(rel) %in% mapped$Taxon, , drop = FALSE]));
  sums <- rowsum(rel[mapped$Taxon, , drop = FALSE], mapped$GEM_ID);
  mapped <- mapped[!duplicated(mapped$GEM_ID), ];
  rel <- sums[mapped$GEM_ID, , drop = FALSE];
  rownames(rel) <- mapped$Taxon;
  mapped$Mean_Abundance <- rowMeans(rel);
  mapped <- mapped[order(-mapped$Mean_Abundance), ];
  if(nrow(mapped) < 2){
    stop("Fewer than two ", .m12_plural(level), " matched a MicrobiomeNet GEM by name.", call. = FALSE);
  }
  used <- head(mapped, top);
  fast.write(map, "m12_gem_mapping.csv", row.names = FALSE);

  ids <- .m12_sql_in(used$GEM_ID);
  idx <- sprintf("indexes_%s_giant.duckdb", subsys);
  get <- function(tab, col){
    x <- .m12_query(idx, sprintf("SELECT id1, id2, %s AS v FROM %s_%s_gaint WHERE id1 IN (%s) AND id2 IN (%s)",
                                 col, tab, subsys, ids, ids));
    m <- matrix(NA_real_, nrow(used), nrow(used), dimnames = list(used$GEM_ID, used$GEM_ID));
    m[cbind(match(x$id1, used$GEM_ID), match(x$id2, used$GEM_ID))] <- x$v;
    m;
  }
  comp <- get("competition", "competition");      # comp[a, b]: competition of b on a
  compl <- get("complementarity", "complementarity"); # compl[a, b]: complementarity of b to a
  dist <- get("distance", "distance");
  dist[is.na(dist)] <- t(dist)[is.na(dist)];       # stored once per pair

  bg <- .m12_background(subsys, code);

  ij <- which(upper.tri(comp), arr.ind = TRUE);
  a <- ij[, 1]; b <- ij[, 2];
  pairs <- data.frame(Taxon_A = used$Taxon[a], Taxon_B = used$Taxon[b],
                      Competition_on_A = comp[ij], Competition_on_B = comp[cbind(b, a)],
                      B_supplies_A = compl[ij], A_supplies_B = compl[cbind(b, a)],
                      Mean_Competition = (comp[ij] + comp[cbind(b, a)]) / 2,
                      Mean_Complementarity = (compl[ij] + compl[cbind(b, a)]) / 2,
                      Metabolic_Distance = dist[ij],
                      Abundance_Product = used$Mean_Abundance[a] * used$Mean_Abundance[b],
                      stringsAsFactors = FALSE, check.names = FALSE);
  pairs <- pairs[!(is.na(pairs$Mean_Competition) & is.na(pairs$Mean_Complementarity)), ];
  pairs <- if(weighted) pairs[order(-pairs$Abundance_Product), ] else pairs[order(-pairs$Mean_Complementarity), ];
  if(nrow(pairs) == 0) stop("MicrobiomeNet has no indices for these taxa.", call. = FALSE);
  fast.write(pairs, "m12_gem_pairs.csv", row.names = FALSE);

  list(level = level, subsys = subsys, top = top,
       n.taxa = sum(assigned), n.mapped = nrow(mapped),
       ab.mapped = ab.mapped, weighted = weighted,
       used = used, comp = comp, compl = compl, pairs = pairs, bg = bg,
       rel = rel[used$Taxon, , drop = FALSE], scores = NULL, test = NULL);
}

# Median of each index over all MicrobiomeNet pairs at this rank: the reference lines of the map.
.m12_background <- function(subsys, code){
  key <- paste(subsys, code, sep = "_");
  if(!exists(".m12_bg_cache", envir = .GlobalEnv)) assign(".m12_bg_cache", list(), envir = .GlobalEnv);
  cache <- get(".m12_bg_cache", envir = .GlobalEnv);
  if(is.null(cache[[key]])){
    idx <- sprintf("indexes_%s_giant.duckdb", subsys);
    med <- function(tab) .m12_query(idx, sprintf(
      "SELECT median(mean) AS m FROM %s_%s_gaint WHERE level = '%s'", tab, subsys, code))$m;
    # The medians read the whole library (seconds), and only change with it: they are kept for the other sessions in
    # the tempdir() that all sessions of the server share, under the size and date of the library file.
    info <- file.info(file.path(.m12_dirs()$db, idx));
    kept <- file.path(tempdir(), sprintf("m12_background_%s_%.0f_%.0f.rds", key, info$size, as.numeric(info$mtime)));
    val <- if(file.exists(kept)) tryCatch(readRDS(kept), error = function(e) NULL) else NULL;
    if(!is.numeric(val) || !identical(names(val), c("competition", "complementarity"))){
      val <- c(competition = med("competition"), complementarity = med("complementarity"));
      tmp <- paste0(kept, ".", Sys.getpid());         # written aside, so that no session reads half a file
      tryCatch({ saveRDS(val, tmp); file.rename(tmp, kept); }, error = function(e) NULL, warning = function(w) NULL);
    }
    cache[[key]] <- val;
    assign(".m12_bg_cache", cache, envir = .GlobalEnv);
  }
  cache[[key]];
}

#' Compatibility map: mean competition against mean complementarity for each pair of taxa
M12PlotCompatibility <- function(mbSetObj = NA, imgName, format = "png", dpi = 72, labels = 10){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  res <- mbSetObj$analSet$m12;
  if(is.null(res)){ AddErrMsg("Compute the interactions first."); return(0); }
  .m12_draw_map(res, imgName, format, dpi, labels);
  return(.set.mbSetObj(mbSetObj));
}

.m12_draw_map <- function(res, imgName, format, dpi, labels = 10){
  pairs <- res$pairs[!is.na(res$pairs$Mean_Competition) & !is.na(res$pairs$Mean_Complementarity), ];
  pairs$Pair <- gsub("_", " ", paste(pairs$Taxon_A, pairs$Taxon_B, sep = " \u2013 "));
  lab <- head(pairs, labels);
  imgName <- paste0(imgName, ".", format);
  p <- ggplot2::ggplot(pairs, ggplot2::aes(x = Mean_Competition, y = Mean_Complementarity)) +
    ggplot2::geom_vline(xintercept = res$bg["competition"], linetype = "dashed", colour = "grey60") +
    ggplot2::geom_hline(yintercept = res$bg["complementarity"], linetype = "dashed", colour = "grey60") +
    ggplot2::geom_point(ggplot2::aes(size = Abundance_Product), shape = 21, fill = "#4C78A8",
                        colour = "white", alpha = 0.75) +
    ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = Pair), size = 3, max.overlaps = 30,
                             min.segment.length = 0, colour = "grey20") +
    ggplot2::scale_size_area(max_size = 9, guide = "none") +
    ggplot2::labs(x = "Mean competition", y = "Mean complementarity",
                  caption = paste0("Each point is a pair of ", .m12_plural(res$level), if(isFALSE(res$weighted)) "" else "; size: product of mean relative abundances",
                                   ".\nDashed lines: medians over all MicrobiomeNet pairs at this level.")) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(plot.caption = ggplot2::element_text(colour = "grey40", hjust = 0));
  Cairo::Cairo(file = imgName, unit = "in", dpi = dpi, width = 8.5, height = 7, type = format, bg = "white");
  print(p);
  dev.off();
}

#' Per-sample scores: the abundance-weighted mean competition and complementarity among the
#' compared taxa in each sample, and their test across the groups of a metadata factor.
M12ComputeSampleScores <- function(mbSetObj = NA, meta = "", imgName, format = "png", dpi = 72){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  res <- mbSetObj$analSet$m12;
  if(is.null(res)){ AddErrMsg("Compute the interactions first."); return(0); }
  sd <- as(phyloseq::sample_data(mbSetObj$dataSet$proc.phyobj), "data.frame");
  if(nzchar(meta) && !meta %in% names(sd)){ AddErrMsg("Unknown metadata factor."); return(0); }
  res <- .m12_scores(res, sd, meta);
  mbSetObj$analSet$m12 <- res;
  .m12_draw_scores(res, imgName, format, dpi);
  return(.set.mbSetObj(mbSetObj));
}

.m12_scores <- function(res, sd, meta){
  rel <- res$rel;
  score <- function(m, p){
    w <- outer(p, p); diag(w) <- 0; ok <- !is.na(m) & w > 0;
    if(!any(ok)) return(NA_real_);
    sum(w[ok] * m[ok]) / sum(w[ok]);
  }
  sc <- data.frame(Sample = colnames(rel),
                   Competition = apply(rel, 2, function(p) score(res$comp, p)),
                   Complementarity = apply(rel, 2, function(p) score(res$compl, p)),
                   Abundance_Compared = colSums(rel),
                   stringsAsFactors = FALSE, check.names = FALSE);
  test <- NULL;
  if(nzchar(meta)){
    grp <- factor(sd[colnames(rel), meta]);
    sc$Group <- as.character(grp);
    keep <- !is.na(grp);
    n <- table(droplevels(grp[keep]));
    if(length(n) >= 2 && all(n >= 2)){
      tst <- function(y){
        if(length(n) == 2) stats::wilcox.test(y[keep] ~ droplevels(grp[keep]), exact = FALSE)$p.value
        else stats::kruskal.test(y[keep], droplevels(grp[keep]))$p.value;
      }
      test <- data.frame(Score = c("Competition", "Complementarity"),
                         Method = if(length(n) == 2) "Wilcoxon rank-sum" else "Kruskal-Wallis",
                         P_value = c(tst(sc$Competition), tst(sc$Complementarity)),
                         stringsAsFactors = FALSE);
    }
  }
  fast.write(sc, "m12_sample_scores.csv", row.names = FALSE);
  res$scores <- sc; res$test <- test; res$meta <- meta;
  res;
}

.m12_draw_scores <- function(res, imgName, format, dpi){
  sc <- res$scores; test <- res$test;
  long <- rbind(data.frame(Sample = sc$Sample, Score = "Competition", Value = sc$Competition),
                data.frame(Sample = sc$Sample, Score = "Complementarity", Value = sc$Complementarity));
  long$Group <- if(is.null(sc$Group)) "All samples" else rep(sc$Group, 2);
  long <- long[!is.na(long$Group), ];
  if(!is.null(test)){
    pv <- setNames(signif(test$P_value, 3), test$Score);
    long$Score <- paste0(long$Score, " (p = ", pv[long$Score], ")");
  }
  p <- ggplot2::ggplot(long, ggplot2::aes(x = Group, y = Value, fill = Group)) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.6) +
    ggplot2::geom_jitter(width = 0.15, size = 1.2, alpha = 0.6) +
    ggplot2::facet_wrap(~ Score, scales = "free_y") +
    ggplot2::labs(x = NULL, y = "Abundance-weighted mean index") +
    ggplot2::theme_bw(base_size = 12) + ggplot2::theme(legend.position = "none");
  imgName <- paste0(imgName, ".", format);
  Cairo::Cairo(file = imgName, unit = "in", dpi = dpi, width = 8.5, height = 4.5, type = format, bg = "white");
  print(p);
  dev.off();
}

#' Summary lines for the result page
M12GetSummary <- function(mbSetObj = NA){
  res <- .get.mbSetObj(mbSetObj)$analSet$m12;
  if(is.null(res)) return(character(0));
  lv <- .m12_plural(res$level);
  out <- c(sprintf("%d of %d %s matched a MicrobiomeNet GEM (%.0f%% of the mean relative abundance).",
                   res$n.mapped, res$n.taxa, lv, 100 * res$ab.mapped),
           sprintf("Compared: the %d most abundant matched %s, %d pairs (%s).",
                   nrow(res$used), lv, nrow(res$pairs),
                   if(res$subsys == "prim") "primary metabolism" else "all subsystems"));
  if(!is.null(res$test)){
    out <- c(out, sprintf("%s by %s (%s test): p = %s.", res$test$Score, res$meta, res$test$Method,
                          signif(res$test$P_value, 3)));
  }
  out;
}

#' The most abundant pairs, as columns of text for the result table
M12GetPairTable <- function(mbSetObj = NA, n = 100){
  res <- .get.mbSetObj(mbSetObj)$analSet$m12;
  if(is.null(res)) return(list());
  x <- head(res$pairs, n);
  f <- function(v) ifelse(is.na(v), "", formatC(v, format = "f", digits = 3));
  list(a = x$Taxon_A, b = x$Taxon_B, compA = f(x$Competition_on_A), compB = f(x$Competition_on_B),
       supA = f(x$B_supplies_A), supB = f(x$A_supplies_B), dist = f(x$Metabolic_Distance));
}
