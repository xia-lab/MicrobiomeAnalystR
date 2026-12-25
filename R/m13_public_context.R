##################################################
## R script for MicrobiomeAnalyst
## Module 13: Public Data Context
## Places the user's samples among public samples of the same ecosystem.
##   - catalogue of public reference samples (curatedMetagenomicData 3, MetaPhlAn 3 species
##     profiles; Pasolli et al. 2017, Nat Methods 14:1023), chosen by body site, condition and age
##   - Bray-Curtis PCoA of the chosen reference; the user's samples are added to the fixed
##     reference space without moving it (Gower 1968, Biometrika 55:582)
##   - the k most similar reference samples of each user sample, and what they were
##   - dysbiosis score: median Bray-Curtis distance to the control samples of the reference, flagged
##     above the 90th percentile of the controls (Lloyd-Price et al. 2019, Nature 569:655); the
##     flag is given only for shotgun input, since amplicon profiles differ from shotgun ones by platform
##   - names are matched directly, or through NCBI taxonomy synonyms and the GTDB-NCBI crosswalk of the
##     Context-Aware catalogues (publicref/name_synonyms.tsv: renamed taxa keep their NCBI taxonomy ID)
## Exported M13*, internal .m13_*.
###################################################

.m13_lib_file <- c(cmd = "publicref/cmd_species.qs");

# the reference collection: list(m = species x samples relative abundance (fractions, dgCMatrix),
# meta = sample metadata, source, version)
.m13_reference <- function(collection = "cmd"){
  key <- paste0(".m13_ref_", collection);
  if(exists(key, envir = .GlobalEnv)) return(get(key, envir = .GlobalEnv));
  f <- .get.mb.lib.path(.m13_lib_file[[collection]]);
  if(!file.exists(f)) stop("The public reference collection is not installed on this server.", call. = FALSE);
  ref <- ov_qs_read(f);
  assign(key, ref, envir = .GlobalEnv);
  ref
}

# one spelling for names on both sides: lower case, no rank prefix, words joined by "_"
.m13_norm <- function(x){
  x <- tolower(trimws(as.character(x)));
  x <- sub("^.*\\|", "", x);                 # last field of a lineage string
  x <- sub("^[a-z]__", "", x);               # s__, g__ ...
  x <- gsub("[][()'\"]", "", x);
  x <- gsub("[ .]+", "_", x);
  gsub("_+", "_", x)
}
.m13_genus_of <- function(sp) sub("_.*$", "", sp);

# old or new name -> the reference's name, per rank (built by validation/uc_public_context/syn.py)
.m13_synonyms <- function(level){
  if(!exists(".m13_syn", envir = .GlobalEnv)){
    f <- .get.mb.lib.path("publicref/name_synonyms.tsv");
    syn <- if(file.exists(f)) utils::read.delim(f, quote = "", stringsAsFactors = FALSE) else data.frame(name = character(0), reference_name = character(0), rank = character(0));
    assign(".m13_syn", syn, envir = .GlobalEnv);
  }
  syn <- get(".m13_syn", envir = .GlobalEnv);
  syn <- syn[syn$rank == level, ];
  setNames(syn$reference_name, syn$name)
}
.m13_translate <- function(lab, level, ref.feats){
  syn <- .m13_synonyms(level);
  miss <- !(lab %in% ref.feats) & lab %in% names(syn);
  lab[miss] <- syn[lab[miss]];
  lab
}

.m13_state_file <- "m13_state.qs";
.m13_state <- function() if(file.exists(.m13_state_file)) ov_qs_read(.m13_state_file) else list();
.m13_save <- function(st) ov_qs_save(st, .m13_state_file);

.m13_label <- function(x){
  x <- gsub("_", " ", x); x[is.na(x) | x == ""] <- "not recorded"; x
}

#'Catalogue of public reference samples
#'@description One row per body site, condition and age group, with its number of samples,
#'studies and countries. Written to m13_catalogue.csv; columns are read with M13GetCatalogueColumn.
#'@param collection reference collection ("cmd": curatedMetagenomicData 3)
#'@export
M13GetCatalogue <- function(collection = "cmd"){
  ref <- .m13_reference(collection);
  md <- ref$meta;
  key <- paste(md$body_site, md$study_condition, md$age_category, sep = "\r");
  sp <- split(seq_len(nrow(md)), key);
  cat.df <- do.call(rbind, lapply(names(sp), function(k){
    i <- sp[[k]]; p <- strsplit(k, "\r", fixed = TRUE)[[1]];
    cn <- sort(table(md$country[i]), decreasing = TRUE);
    data.frame(body_site = p[1], condition = p[2], age_group = p[3], samples = length(i),
               studies = length(unique(md$study_name[i])), countries = length(cn),
               top_countries = paste(head(names(cn), 3), collapse = ", "),
               stringsAsFactors = FALSE)
  }));
  cat.df <- cat.df[order(cat.df$body_site != "stool", cat.df$body_site, cat.df$condition != "control",
                         -cat.df$samples), ];
  cat.df$id <- seq_len(nrow(cat.df));
  rownames(cat.df) <- NULL;
  st <- .m13_state(); st$collection <- collection; st$catalogue <- cat.df; .m13_save(st);
  fast.write(cat.df, file = "m13_catalogue.csv", row.names = FALSE);
  nrow(cat.df)
}

#'@export
M13GetCatalogueColumn <- function(col){
  x <- .m13_state()$catalogue[[col]];
  if(col %in% c("body_site", "condition", "age_group")) x <- .m13_label(x);
  if(is.numeric(x)) x else as.character(x)
}

# the user's table at the chosen level: matched feature x sample relative abundance, and the
# share of each sample's abundance that has a match in the reference
.m13_user_profile <- function(mbSetObj, level, ref.feats){
  dataName <- mbSetObj$dataSet$name;
  # Shotgun Data Profiling may run on a function table with the species table as its companion:
  # the species table as uploaded is then shotgun-integrity-input/taxonomy.(txt|csv)
  sg <- list.files("shotgun-integrity-input", pattern = "^taxonomy\\.(txt|csv)$", full.names = TRUE);
  if(length(sg)){
    tab <- data.table::fread(sg[1], header = TRUE, check.names = FALSE, data.table = FALSE);
    ids <- intersect(rownames(mbSetObj$dataSet$sample_data), colnames(tab));
    x <- as.matrix(tab[, ids, drop = FALSE]); storage.mode(x) <- "double";
    rownames(x) <- make.unique(trimws(as.character(tab[[1]])));
    tax <- NULL;
  } else {
    x <- as.matrix(readDataQs("data.proc", mbSetObj$module.type, dataName));
    tax <- mbSetObj$dataSet$taxa_table;
  }
  x[is.na(x)] <- 0;
  # a MetaPhlAn table listing every rank: keep the species rows (not genus or strain rows)
  rn <- rownames(x);
  if(any(grepl("(^|\\|)s__", rn))) x <- x[grepl("(^|\\|)s__", rn) & !grepl("\\|t__", rn), , drop = FALSE];
  lab <- rownames(x);
  if(!is.null(tax)){
    tax <- as.matrix(tax);
    # amplicon tables keep ASV sequences as row names; the taxonomy uses the short IDs (ASV_1, ...)
    if(!any(rownames(x) %in% rownames(tax)) && file.exists("ASV_ID_mapping.csv")){
      mp <- read.csv("ASV_ID_mapping.csv", stringsAsFactors = FALSE);
      if(all(c("NewID", "OriginalID") %in% colnames(mp))){
        nid <- mp$NewID[match(rownames(x), mp$OriginalID)];
        if(any(!is.na(nid))) rownames(x)[!is.na(nid)] <- nid[!is.na(nid)];
      }
    }
    col <- if(level == "species") grep("^species$", colnames(tax), ignore.case = TRUE, value = TRUE)
           else grep("^genus$", colnames(tax), ignore.case = TRUE, value = TRUE);
    if(length(col)){
      tl <- tax[match(rownames(x), rownames(tax)), col[1]];
      if(level == "species"){
        gcol <- grep("^genus$", colnames(tax), ignore.case = TRUE, value = TRUE);
        # a species column holding only the epithet ("prausnitzii") gets its genus in front
        if(length(gcol)){
          g <- tax[match(rownames(x), rownames(tax)), gcol[1]];
          epi <- !is.na(tl) & !grepl("[ _]", .m13_norm(tl)) & !is.na(g);
          tl[epi] <- paste(.m13_norm(g[epi]), .m13_norm(tl[epi]), sep = "_");
        }
      }
      ok <- !is.na(tl) & nzchar(tl) & !grepl("^(NA|unclassified|unknown)$", tl, ignore.case = TRUE);
      lab[ok] <- tl[ok];
    }
  }
  lab <- .m13_norm(lab);
  if(level == "genus"){
    sp.lab <- .m13_translate(lab, "species", character(0));   # a renamed species gives its old genus
    lab <- .m13_genus_of(ifelse(sp.lab != lab, sp.lab, lab));
  }
  direct <- unique(lab[lab %in% ref.feats]);
  lab <- .m13_translate(lab, level, ref.feats);
  tot <- colSums(x);
  if(any(tot <= 0)) x <- x[, tot > 0, drop = FALSE];
  rel <- sweep(x, 2, colSums(x), "/");
  agg <- rowsum(rel, lab);
  hit <- rownames(agg) %in% ref.feats;
  share <- colSums(agg[hit, , drop = FALSE]);
  list(rel = agg[hit, , drop = FALSE], share = share, n.feat = nrow(agg), n.match = sum(hit),
       n.syn = sum(hit) - length(intersect(rownames(agg)[hit], direct)))
}

.m13_ref_level <- function(ref, level){
  m <- ref$m;
  rn <- .m13_norm(rownames(m));
  if(level == "genus") rn <- .m13_genus_of(rn);
  if(anyDuplicated(rn)) m <- Matrix::Matrix(rowsum(as.matrix(m), rn), sparse = TRUE) else rownames(m) <- rn;
  m
}

#'How well the user's data match the public reference
#'@param level "species" (shotgun profiles) or "genus" (amplicon or shotgun)
#'@return median share (%) of a sample's abundance with a match in the reference
#'@export
M13CheckMatch <- function(mbSetObj = NA, level = "species", collection = "cmd"){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  ref <- .m13_reference(collection);
  rm <- .m13_ref_level(ref, level);
  up <- .m13_user_profile(mbSetObj, level, rownames(rm));
  st <- .m13_state();
  st$match <- list(level = level, n.feat = up$n.feat, n.match = up$n.match, n.syn = up$n.syn,
                   median.share = 100 * stats::median(up$share), min.share = 100 * min(up$share),
                   samples = length(up$share));
  .m13_save(st);
  round(st$match$median.share, 1)
}

#'@export
M13GetMatchSummary <- function(){
  m <- .m13_state()$match;
  if(is.null(m)) return("");
  sprintf("%d of %d %s in your table are found in the reference%s; they carry a median %.1f%% of a sample's abundance (lowest sample %.1f%%).",
          m$n.match, m$n.feat, if(m$level == "genus") "genera" else "species",
          if(isTRUE(m$n.syn > 0)) sprintf(" (%d of them under another name, through NCBI taxonomy synonyms)", m$n.syn) else "",
          m$median.share, m$min.share)
}

# Classical scaling (Gower 1966) on the first two axes. Only the two leading eigenvectors are needed,
# so they are found by the Lanczos method (RSpectra) when it is installed; each axis's share is its
# eigenvalue over the total variation, the trace of the centred matrix (Legendre & Legendre 2012).
.m13_pcoa2 <- function(D){
  A <- -0.5 * D^2;
  m <- rowMeans(A);                                             # A is symmetric
  B <- A - outer(m, m, "+") + mean(A);
  if(requireNamespace("RSpectra", quietly = TRUE)){
    e <- RSpectra::eigs_sym(B, 2, which = "LA");
    val <- e$values; vec <- e$vectors;
  } else {
    e <- eigen(B, symmetric = TRUE);
    val <- e$values[1:2]; vec <- e$vectors[, 1:2];
  }
  pts <- sweep(vec, 2, sqrt(pmax(val, 0)), "*");
  rownames(pts) <- rownames(D);
  list(points = pts, eig = val, total = sum(diag(B)))
}

# Gower (1968): coordinates of new points in a fixed principal coordinate space.
# X: reference coordinates (n x k), lambda: their eigenvalues, D2: squared reference distances,
# d2: squared distances from each new point to the reference (new x n)
.m13_gower_add <- function(X, lambda, D2, d2){
  b <- rowMeans(D2) - mean(D2) / 2;            # diagonal of the doubly centred matrix B
  Y <- 0.5 * sweep(d2, 2, b, function(d, bb) bb - d) %*% X;
  sweep(Y, 2, lambda, "/")
}

# Bray-Curtis between the columns of two relative-abundance matrices on the same features
# (each column sums to 1): 1 - sum of the smaller of the two abundances
.m13_bray_cross <- function(U, R){
  t(apply(U, 2, function(u) 1 - colSums(pmin(R, u))))
}

#'Place the user's samples among the chosen public samples
#'@param rows catalogue row ids, comma separated (one body site)
#'@param level "species" or "genus"
#'@param metadata the user's group column, for the plots and the group comparison
#'@param k number of most similar reference samples reported per user sample
#'@param input "shotgun" or "amplicon": amplicon profiles differ from the shotgun reference by platform,
#'  so their scores are compared only between the user's own groups, without the control-percentile flag
#'@param max.ref most reference samples used (sampled evenly across studies, fixed seed)
#'@export
M13PlaceSamples <- function(mbSetObj = NA, rows = "", level = "species", metadata = "", k = 10,
                            input = "shotgun",
                            max.ref = 2000, imgPcoa = "m13_pcoa", imgScore = "m13_score",
                            format = "png", dpi = default.dpi){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  err.vec <<- "";
  st <- .m13_state(); collection <- if(is.null(st$collection)) "cmd" else st$collection;
  ref <- .m13_reference(collection); md <- ref$meta;
  cat.df <- st$catalogue;
  ids <- suppressWarnings(as.integer(strsplit(rows, ",")[[1]])); ids <- ids[!is.na(ids)];
  if(!length(ids) || is.null(cat.df)){ AddErrMsg("Please choose at least one group of public samples."); return(0) }
  sel <- cat.df[cat.df$id %in% ids, ];
  if(length(unique(sel$body_site)) > 1){
    AddErrMsg("Please choose public samples from one body site: samples from different body sites are not comparable."); return(0)
  }
  site <- sel$body_site[1];
  in.sel <- paste(md$body_site, md$study_condition, md$age_category) %in% paste(sel$body_site, sel$condition, sel$age_group);
  # controls of the same body site and the chosen age groups: the reference for the score
  healthy <- md$body_site == site & md$study_condition %in% "control" & md$age_category %in% sel$age_group;

  rm <- .m13_ref_level(ref, level);
  up <- .m13_user_profile(mbSetObj, level, rownames(rm));
  if(up$n.match < 5){ AddErrMsg("Fewer than five names in your table match the public reference. Check that the names are species or genus names."); return(0) }

  # a public study holding any of the user's sample IDs is the user's own data: left out
  own <- unique(md$study_name[md$sample_id %in% colnames(up$rel)]);
  keep <- (in.sel | healthy) & !(md$study_name %in% own) & md$sample_id %in% colnames(rm);
  if(sum(healthy & keep) < 20){ AddErrMsg("Fewer than 20 public control samples match this body site and age group, too few to score against."); return(0) }

  # at most max.ref reference samples, taken evenly across studies (fixed seed)
  pick <- which(keep);
  if(length(pick) > max.ref){
    set.seed(20271);
    by.study <- split(pick, md$study_name[pick]);
    quota <- pmax(1, round(max.ref * lengths(by.study) / length(pick)));
    pick <- unlist(mapply(function(i, q) if(length(i) > q) sample(i, q) else i, by.study, quota, SIMPLIFY = FALSE));
  }
  rmd <- md[pick, ];
  R <- as.matrix(rm[, rmd$sample_id, drop = FALSE]);
  R <- R[rowSums(R) > 0, , drop = FALSE];
  R <- sweep(R, 2, pmax(colSums(R), 1e-12), "/");
  U <- matrix(0, nrow(R), ncol(up$rel), dimnames = list(rownames(R), colnames(up$rel)));
  com <- intersect(rownames(R), rownames(up$rel));
  U[com, ] <- up$rel[com, , drop = FALSE];
  cs <- colSums(U);
  if(any(cs <= 0)){ AddErrMsg("Some of your samples share no named taxa with the reference; they are left out."); U <- U[, cs > 0, drop = FALSE]; cs <- cs[cs > 0] }
  U <- sweep(U, 2, cs, "/");

  # the reference map depends only on the reference samples and the level: kept for the session
  key <- paste(level, paste(colnames(R), collapse = ","));
  pc <- if(exists(".m13_pcoa_cache", envir = .GlobalEnv) && identical(.GlobalEnv$.m13_pcoa_cache$key, key))
          .GlobalEnv$.m13_pcoa_cache else NULL;
  if(is.null(pc)){
    D <- as.matrix(vegan::vegdist(t(R), method = "bray"));
    pc <- .m13_pcoa2(D);
    pc$D2 <- D^2; pc$key <- key;
    assign(".m13_pcoa_cache", pc, envir = .GlobalEnv);
  }
  pct <- round(100 * pc$eig / pc$total, 1);
  Dx <- .m13_bray_cross(U, R);                                 # user x reference
  Y <- .m13_gower_add(pc$points, pc$eig, pc$D2, Dx^2);

  # most similar reference samples
  nn <- t(apply(Dx, 1, function(d) order(d)[seq_len(min(k, length(d)))]));
  if(ncol(U) == 1) nn <- matrix(nn, nrow = 1);
  top.of <- function(v){ t <- sort(table(v), decreasing = TRUE); sprintf("%s (%d of %d)", .m13_label(names(t)[1]), t[1], length(v)) };
  ref.share <- table(rmd$study_condition) / nrow(rmd);
  # the condition most common among the neighbours, with its share of the whole reference beside it
  nn.cond <- apply(nn, 1, function(i){ t <- sort(table(rmd$study_condition[i]), decreasing = TRUE);
    sprintf("%s (%d of %d; %.0f%% of reference)", .m13_label(names(t)[1]), t[1], length(i), 100 * ref.share[[names(t)[1]]]) });
  # the condition most over-represented among the neighbours relative to the reference (at least 2 of k)
  nn.over <- apply(nn, 1, function(i){ t <- table(rmd$study_condition[i]); t <- t[t >= 2];
    if(!length(t)) return("none");
    r <- (t / length(i)) / ref.share[names(t)]; b <- names(r)[which.max(r)];
    sprintf("%s (%d of %d vs %.0f%% of reference)", .m13_label(b), t[[b]], length(i), 100 * ref.share[[b]]) });
  nn.study <- apply(nn, 1, function(i) top.of(rmd$study_name[i]));
  nn.dist <- sapply(seq_len(nrow(Dx)), function(j) stats::median(Dx[j, nn[j, ]]));

  # dysbiosis score: median distance to the reference's control samples; a control is scored
  # against controls of other studies, so no sample is compared with its own study
  hi <- which(rmd$study_condition %in% "control" & rmd$age_category %in% sel$age_group);
  score.u <- apply(Dx[, hi, drop = FALSE], 1, stats::median);
  score.h <- sapply(hi, function(i){ o <- hi[rmd$study_name[hi] != rmd$study_name[i]]; if(length(o)) stats::median(D[i, o]) else NA });
  thr <- stats::quantile(score.h, 0.9, na.rm = TRUE);
  pctl <- 100 * stats::ecdf(score.h[!is.na(score.h)])(score.u);

  amplicon <- identical(input, "amplicon");
  # sample_data may be a phyloseq sample_data object: read it as a plain character table
  smp <- as.data.frame(as.matrix(mbSetObj$dataSet$sample_data), stringsAsFactors = FALSE);
  grp <- if(nzchar(metadata) && metadata %in% colnames(smp)) as.character(smp[colnames(U), metadata]) else rep("Your samples", ncol(U));
  grp[is.na(grp)] <- "not recorded";
  res <- data.frame(Sample = colnames(U), Group = grp, Matched = round(100 * up$share[colnames(U)], 1),
                    PC1 = round(Y[, 1], 4), PC2 = round(Y[, 2], 4),
                    Nearest_condition = nn.cond, Most_overrepresented = nn.over, Nearest_study = nn.study,
                    Nearest_distance = round(nn.dist, 3), Dysbiosis_score = round(score.u, 3),
                    Control_percentile = if(amplicon) NA else round(pctl, 1),
                    Beyond_control_90th = if(amplicon) "not given (amplicon)" else ifelse(score.u > thr, "yes", "no"),
                    stringsAsFactors = FALSE);
  fast.write(res, file = "m13_samples.csv", row.names = FALSE);

  # the user's groups compared on the score (within the user's own data, so free of study effects)
  test <- "";
  g <- factor(grp);
  if(nlevels(g) >= 2 && all(table(g) >= 3)){
    if(nlevels(g) == 2){
      p <- stats::wilcox.test(score.u ~ g, exact = FALSE)$p.value; tn <- "Wilcoxon rank-sum";
    } else {
      p <- stats::kruskal.test(score.u ~ g)$p.value; tn <- "Kruskal-Wallis";
    }
    med <- tapply(score.u, g, stats::median); fl <- tapply(score.u > thr, g, mean);
    test <- sprintf("%s test of the dysbiosis score between %s: p = %s. Median score %s%s.",
                    tn, metadata, signif(p, 2),
                    paste(sprintf("%s %.2f", names(med), med), collapse = ", "),
                    if(amplicon) "" else paste0("; beyond the control 90th percentile ", paste(sprintf("%s %.0f%%", names(fl), 100 * fl), collapse = ", ")));
  }

  refd <- data.frame(PC1 = pc$points[, 1], PC2 = pc$points[, 2], cond = .m13_label(rmd$study_condition), stringsAsFactors = FALSE);
  top <- names(sort(table(refd$cond), decreasing = TRUE))[1:min(7, length(unique(refd$cond)))];
  refd$cond[!refd$cond %in% top] <- "other";
  pd <- list(ref = refd, user = res[, c("PC1", "PC2", "Group")], pct = pct, site = .m13_label(site),
             score.u = score.u, grp = grp, score.h = score.h[!is.na(score.h)], thr = if(amplicon) NA else thr, metadata = metadata);
  DrawM13Pcoa(pd, imgPcoa, format, dpi);
  .ov_plot_data(paste0(imgPcoa, ".", format), pd, "DrawM13Pcoa", list(imgName = imgPcoa, format = format, dpi = dpi));
  DrawM13Score(pd, imgScore, format, dpi);
  .ov_plot_data(paste0(imgScore, ".", format), pd, "DrawM13Score", list(imgName = imgScore, format = format, dpi = dpi));

  st$result <- list(n.ref = ncol(R), n.studies = length(unique(rmd$study_name)), n.healthy = length(hi),
                    own = own, thr = unname(thr), pct = pct, n.user = ncol(U), level = level, test = test,
                    site = site, flagged = sum(score.u > thr), sampled = sum(keep) > max.ref, n.avail = sum(keep),
                    amplicon = amplicon);
  .m13_save(st);
  mbSetObj$imgSet$m13.pcoa <- paste0(imgPcoa, ".", format);
  mbSetObj$imgSet$m13.score <- paste0(imgScore, ".", format);
  .set.mbSetObj(mbSetObj);
  return(1);
}

#'@export
M13GetResultSummary <- function(){
  r <- .m13_state()$result;
  if(is.null(r)) return("");
  paste0(sprintf("%d of your samples placed among %d public %s samples from %d studies%s; %d control samples form the reference for the score. ",
                 r$n.user, r$n.ref, .m13_label(r$site), r$n.studies,
                 if(isTRUE(r$sampled)) sprintf(" (taken evenly across studies from %d available)", r$n.avail) else "",
                 r$n.healthy),
         if(isTRUE(r$amplicon)) "Your data are amplicon profiles and the reference is shotgun: the scores are compared between your groups only, without the control-percentile flag. "
         else sprintf("%d of %d samples score beyond the 90th percentile of the controls (%.2f). ", r$flagged, r$n.user, r$thr),
         if(length(r$own)) sprintf("Left out as your own data: %s. ", paste(r$own, collapse = ", ")) else "",
         r$test)
}

#'@export
M13GetSampleColumn <- function(col){
  f <- "m13_samples.csv";
  if(!file.exists(f)) return(character(0));
  x <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)[[col]];
  as.character(x)
}

# Draws the reference map from its plot data alone (pd: ref (PC1, PC2, cond), user (PC1, PC2, Group), pct, site).
DrawM13Pcoa <- function(pd, imgName, format = "png", dpi = default.dpi){
  library(ggplot2);
  pal <- c("#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3", "#937860", "#DA8BC3", "grey75");
  lv <- c(setdiff(unique(pd$ref$cond), "other"), if("other" %in% pd$ref$cond) "other");
  pd$ref$cond <- factor(pd$ref$cond, levels = lv);
  cols <- setNames(c(pal[seq_len(length(lv) - ("other" %in% lv))], if("other" %in% lv) "grey75"), lv);
  g <- ggplot() +
    geom_point(data = pd$ref, aes(PC1, PC2, colour = cond), size = 1.1, alpha = 0.45) +
    scale_colour_manual(values = cols, name = paste("Public", pd$site, "samples")) +
    geom_point(data = pd$user, aes(PC1, PC2, shape = Group), fill = "black", colour = "white", size = 3, stroke = 0.6) +
    scale_shape_manual(values = c(21, 24, 22, 23, 25)[seq_along(unique(pd$user$Group))], name = "Your samples") +
    labs(x = sprintf("PCo1 (%.1f%%)", pd$pct[1]), y = sprintf("PCo2 (%.1f%%)", pd$pct[2]),
         caption = "Bray-Curtis PCoA of the public samples; your samples are added without moving the map (Gower 1968)") +
    theme_bw() + theme(legend.text = element_text(size = 10), plot.caption = element_text(size = 8, colour = "grey30")) +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)));
  Cairo::Cairo(file = paste0(imgName, ".", format), unit = "in", dpi = dpi, width = 9, height = 6.2, type = format, bg = "white");
  print(g); dev.off();
  invisible(g)
}

# Draws the dysbiosis score plot from its plot data alone (pd: score.u, grp, score.h, thr, metadata).
DrawM13Score <- function(pd, imgName, format = "png", dpi = default.dpi){
  library(ggplot2);
  d <- rbind(data.frame(set = "Public controls", score = pd$score.h, stringsAsFactors = FALSE),
             data.frame(set = pd$grp, score = pd$score.u, stringsAsFactors = FALSE));
  d$set <- factor(d$set, levels = c("Public controls", sort(unique(pd$grp))));
  g <- ggplot(d, aes(set, score)) +
    geom_boxplot(aes(fill = set == "Public controls"), outlier.shape = NA, width = 0.5, alpha = 0.6) +
    geom_jitter(width = 0.12, size = 1.3, alpha = 0.6) +
    (if(is.na(pd$thr)) NULL else geom_hline(yintercept = pd$thr, linetype = "dashed", colour = "firebrick")) +
    scale_fill_manual(values = c(`TRUE` = "grey80", `FALSE` = "#4C72B0"), guide = "none") +
    labs(x = if(nzchar(pd$metadata)) pd$metadata else "", y = "Dysbiosis score (median Bray-Curtis distance to controls)",
         caption = if(is.na(pd$thr)) "Amplicon input: compare your groups with each other; the public controls are shotgun profiles"
                   else "Dashed line: 90th percentile of the public controls (Lloyd-Price et al. 2019)") +
    theme_bw() + theme(axis.text.x = element_text(size = 11), plot.caption = element_text(size = 8, colour = "grey30"));
  Cairo::Cairo(file = paste0(imgName, ".", format), unit = "in", dpi = dpi, width = 2.2 + 1.3 * nlevels(d$set), height = 5.5, type = format, bg = "white");
  print(g); dev.off();
  invisible(g)
}
