## Microbial Systems Network (module 12): one network of the compared taxa, whose edges keep the layer they
## come from and that layer's own score. Nothing is merged into a single number.
##
## Layers, and where each comes from:
##   competition, complementarity  MicrobiomeNet's GEM seed-set indices (m12_gem.R, already computed)
##   crossfeeding                  donor -> recipient with the metabolites (.m12_exchange)
##   coabundance                   Spearman correlation across the user's samples
##   reported                      microbial_association: the pair as published studies report it
##   micmet                        micmet_association: metabolites correlated with a taxon in published cohorts
##   host                          the taxon sets that ship with Taxon Set Enrichment Analysis: the host conditions,
##                                 medications, diets and host genotypes a taxon has been reported with
##
## The edges are kept in `.m12.set$net`; m12_workflow.R holds that state and this file is loaded with it.

.m12_layers <- c("competition", "complementarity", "crossfeeding", "coabundance", "reported", "micmet", "host");

.m12_edge <- function(source, target, layer, score, directed, detail = "", n = 1L,
                      source.type = "taxon", target.type = "taxon"){
  if(!length(source)) return(NULL);
  data.frame(Source = source, Target = target, Source_Type = source.type, Target_Type = target.type,
             Layer = layer, Score = as.numeric(score), Direction = if(directed) "directed" else "undirected",
             Support = as.integer(n), Detail = detail, stringsAsFactors = FALSE);
}

# Spearman correlation between the compared taxa over the samples. The Benjamini-Hochberg FDR is taken over
# every pair tested (not only those passing the rho cutoff); an edge needs |rho| >= cutoff and FDR < 0.05.
.m12_coabundance <- function(rel, cutoff, fdr.cut = 0.05){
  if(ncol(rel) < 5) return(NULL);
  r <- suppressWarnings(stats::cor(t(rel), method = "spearman"));
  n <- ncol(rel);
  ij <- which(upper.tri(r), arr.ind = TRUE);
  rho <- r[ij];
  ok <- !is.na(rho);
  ij <- ij[ok, , drop = FALSE]; rho <- rho[ok];
  if(!length(rho)) return(NULL);
  # t approximation to the null distribution of Spearman's rho (as in cor.test with exact = FALSE)
  tst <- rho * sqrt((n - 2) / pmax(1e-12, 1 - rho^2));
  p <- 2 * stats::pt(-abs(tst), df = n - 2);
  fdr <- stats::p.adjust(p, "BH");
  keep <- abs(rho) >= cutoff & fdr < fdr.cut;
  if(!any(keep)) return(NULL);
  ij <- ij[keep, , drop = FALSE]; rho <- rho[keep]; fdr <- fdr[keep];
  nm <- .m12_label(rownames(rel));
  .m12_edge(nm[ij[, 1]], nm[ij[, 2]], "coabundance", rho, FALSE,
            sprintf("Spearman rho %s, FDR %s", .m12_num(rho), .m12_num(fdr)), 1L);
}

# Published association types whose weight is a signed co-occurrence measure, so its sign is a direction.
# MINE, Dice index and binding are unsigned, and "metabolic influence" is not a co-occurrence measure.
.m12_signed_types <- c("SparCC", "FlashWeave", "Spearman correlation", "Pearson correlation");

# One edge per pair the studies report, carrying how many said positive and how many negative.
.m12_reported_edges <- function(res){
  used <- res$used; lv <- tolower(res$level); inn <- .m12_quote(used$GEM_Name);
  x <- .m12_query("association.duckdb", sprintf(paste(
    "SELECT source, target, TRY_CAST(weight AS DOUBLE) AS weight, interaction_type, CAST(PMID AS VARCHAR) AS pmid",
    "FROM microbial_association WHERE source_taxlvl = '%s' AND target_taxlvl = '%s'",
    "AND source IN (%s) AND target IN (%s) AND source <> target"), lv, lv, inn, inn));
  if(!nrow(x)) return(NULL);
  i <- match(x$source, used$GEM_Name); j <- match(x$target, used$GEM_Name);
  a <- pmin(i, j); b <- pmax(i, j);
  s <- split(seq_len(nrow(x)), paste(a, b));
  nm <- .m12_label(used$Taxon);
  do.call(rbind, lapply(s, function(k){
    sg <- x$interaction_type[k] %in% .m12_signed_types; w <- x$weight[k][sg];
    pos <- sum(w > 0, na.rm = TRUE); neg <- sum(w < 0, na.rm = TRUE); nod <- sum(!sg);
    .m12_edge(nm[a[k[1]]], nm[b[k[1]]], "reported", (pos - neg) / max(1, pos + neg), FALSE,
              sprintf("%d positive, %d negative%s; %s", pos, neg,
                      if(nod) sprintf(", %d without a direction", nod) else "",
                      .m12_some(unique(x$interaction_type[k]), 3L)), length(k));
  }));
}

# Metabolites correlated with these taxa in published cohorts. Kept to the metabolites with most support,
# so one taxon cannot pull hundreds of nodes into the picture.
# The genus of a name, for the published cohorts that report at genus level.
.m12_genus_of <- function(x) sub("[ _].*$", "", .m12_label(x));

.m12_micmet_edges <- function(res, rho, susc, top.met){
  used <- res$used; lv <- tolower(res$level);
  ask <- function(level, names) .m12_query("association.duckdb", sprintf(paste(
    "SELECT tax, metnm, spearman, susceptibility, disease, CAST(pmid AS VARCHAR) AS pmid",
    "FROM micmet_association WHERE taxlvl = '%s' AND tax IN (%s)",
    "AND abs(spearman) >= %s AND abs(susceptibility) >= %s"),
    level, .m12_quote(names), as.numeric(rho), as.numeric(susc)));
  x <- ask(lv, used$GEM_Name);
  x$by <- if(nrow(x)) used$GEM_Name[match(x$tax, used$GEM_Name)] else character(0);
  if(lv == "species"){
    # these cohorts measured genera: the edge belongs to every species of that genus, and says so
    g <- .m12_genus_of(used$GEM_Name);
    y <- ask("genus", unique(g));
    if(nrow(y)){
      k <- lapply(seq_len(nrow(y)), function(i) which(g == y$tax[i]));
      n <- lengths(k);
      y <- y[rep(seq_len(nrow(y)), n), , drop = FALSE];
      y$by <- used$GEM_Name[unlist(k)];
      y$genus.level <- TRUE;
      x$genus.level <- if(nrow(x)) FALSE else logical(0);
      x <- rbind(x, y);
    }
  }
  if(!is.data.frame(x) || !nrow(x)) return(NULL);
  if(is.null(x$genus.level)) x$genus.level <- FALSE;
  n.met <- sort(table(x$metnm), decreasing = TRUE);
  x <- x[x$metnm %in% names(utils::head(n.met, top.met)), , drop = FALSE];
  if(!nrow(x)) return(NULL);
  nm <- .m12_label(used$Taxon);
  s <- split(seq_len(nrow(x)), paste(x$by, x$metnm, sep = "\t"));
  do.call(rbind, lapply(s, function(k){
    r <- mean(x$spearman[k], na.rm = TRUE);
    .m12_edge(nm[match(x$by[k[1]], used$GEM_Name)], x$metnm[k[1]], "micmet", r, FALSE,
              sprintf("%sSpearman rho %s in %s; PMID %s",
                      if(all(x$genus.level[k])) "reported for the genus: " else "",
                      .m12_num(r), .m12_some(unique(x$disease[k]), 2L), .m12_some(unique(x$pmid[k]), 2L)),
              length(k), target.type = "metabolite");
  }));
}

# The host side comes from the taxon sets of Taxon Set Enrichment Analysis, which ship with the app: each set is a
# host condition, medication, diet or host gene, and its members are the taxa reported with it.
.m12_host_sets <- c("tsea_host_int_%s.csv", "tsea_host_ext_%s.csv", "tsea_host_medication_%s.csv",
                    "tsea_host_snps_%s.csv", "tsea_host_diet_lifestyle_%s.csv");

.m12_host_edges <- function(res, top.host){
  used <- res$used; nm <- .m12_label(used$Taxon);
  lvl <- if(tolower(res$level) == "genus") "genus" else "species";
  flat <- function(x) gsub("[^a-z]", "", tolower(x));     # the files spell members with and without the space
  key <- flat(used$GEM_Name);
  out <- list();
  for(f in .m12_host_sets){
    path <- tryCatch(.get.mb.lib.path(file.path("tsea", sprintf(f, lvl))), error = function(e) "");
    if(!nzchar(path) || !file.exists(path)) next;
    d <- tryCatch(utils::read.csv(path, stringsAsFactors = FALSE), error = function(e) NULL);
    if(is.null(d) || !nrow(d) || is.null(d$member)) next;
    for(i in seq_len(nrow(d))){
      hit <- match(flat(strsplit(d$member[i], ";")[[1]]), key);
      hit <- hit[!is.na(hit)];
      if(!length(hit)) next;
      term <- trimws(d$name[i]);
      up <- grepl("increase|enrich", term, ignore.case = TRUE);
      down <- grepl("decrease|deplet|reduc", term, ignore.case = TRUE);
      out[[length(out) + 1L]] <- .m12_edge(nm[hit], rep(term, length(hit)), "host",
                                           rep(if(up) 1 else if(down) -1 else 0, length(hit)), FALSE,
                                           rep(sprintf("%s%s", d$tsea_category[i],
                                                       if(up) ", more of it" else if(down) ", less of it" else ""),
                                               length(hit)), 1L, target.type = "host");
    }
  }
  if(!length(out)) return(NULL);
  e <- do.call(rbind, out);
  n.term <- sort(table(e$Target), decreasing = TRUE);       # the terms that most of these taxa are reported with
  e[e$Target %in% names(utils::head(n.term, top.host)), , drop = FALSE];
}

#' Build the systems network from the layers asked for.
#'
#' @param layers which of competition, complementarity, crossfeeding, coabundance, reported, micmet
#' @param comp.cut,compl.cut index above which a GEM pair becomes an edge; "" uses MicrobiomeNet's typical pair
#' @param coab.cut smallest |Spearman rho| between taxa in the user's data
#' @param met.rho,met.susc the published microbe-metabolite filters (MicrobiomeNet's defaults)
#' @param top.met how many metabolites the micmet layer may add
#' @param cross.min how many metabolites a donor must pass to a recipient for a cross-feeding edge
#' @param top.host how many host terms the host layer may add
M12BuildNetwork <- function(layers = .m12_layers, comp.cut = "", compl.cut = "", coab.cut = 0.4,
                            met.rho = 0.6, met.susc = 0.95, top.met = 25L, cross.min = 2L, top.host = 15L){
  set <- .m12_get(); res <- .m12_get("res");
  layers <- intersect(as.character(layers), .m12_layers);
  if(!length(layers)) stop("Choose at least one layer.", call. = FALSE);
  q75 <- function(v) if(all(is.na(v))) 0 else stats::quantile(v, 0.75, na.rm = TRUE);
  if(!nzchar(as.character(comp.cut))) comp.cut <- q75(res$pairs$Mean_Competition);
  if(!nzchar(as.character(compl.cut))) compl.cut <- q75(res$pairs$Mean_Complementarity);
  comp.cut <- as.numeric(comp.cut); compl.cut <- as.numeric(compl.cut);
  if(is.na(comp.cut)) comp.cut <- 0; if(is.na(compl.cut)) compl.cut <- 0;
  coab.cut <- min(1, max(0, as.numeric(coab.cut)));
  cross.min <- max(1L, as.integer(cross.min));
  top.met <- max(1L, min(100L, as.integer(top.met)));

  p <- res$pairs; nmA <- .m12_label(p$Taxon_A); nmB <- .m12_label(p$Taxon_B);
  e <- list();
  if("competition" %in% layers){
    k <- which(!is.na(p$Mean_Competition) & p$Mean_Competition >= comp.cut);
    e$competition <- .m12_edge(nmA[k], nmB[k], "competition", p$Mean_Competition[k], FALSE,
                               sprintf("competition %s", .m12_num(p$Mean_Competition[k])));
  }
  if("complementarity" %in% layers){
    k <- which(!is.na(p$Mean_Complementarity) & p$Mean_Complementarity >= compl.cut);
    e$complementarity <- .m12_edge(nmA[k], nmB[k], "complementarity", p$Mean_Complementarity[k], FALSE,
                                   sprintf("complementarity %s", .m12_num(p$Mean_Complementarity[k])));
  }
  if("crossfeeding" %in% layers && !is.null(set$exchange) && nrow(set$exchange)){
    x <- set$exchange;
    s <- split(seq_len(nrow(x)), paste(x$Donor, x$Recipient, sep = "\t"));
    s <- s[lengths(s) >= cross.min];
    k <- vapply(s, `[`, 1L, 1L, USE.NAMES = FALSE);   # one table for all edges: binding a table per edge took seconds
    e$crossfeeding <- .m12_edge(x$Donor[k], x$Recipient[k], "crossfeeding", unname(lengths(s)), TRUE,
                                vapply(s, function(i) .m12_some(x$Metabolite[i], 5L), "", USE.NAMES = FALSE), unname(lengths(s)));
  }
  if("coabundance" %in% layers && set$input == "table"){
    e$coabundance <- .m12_coabundance(res$rel, coab.cut);
  }
  if("reported" %in% layers) e$reported <- .m12_reported_edges(res);
  if("micmet" %in% layers) e$micmet <- .m12_micmet_edges(res, met.rho, met.susc, top.met);
  if("host" %in% layers) e$host <- .m12_host_edges(res, max(1L, min(60L, as.integer(top.host))));

  edges <- do.call(rbind, e);
  if(is.null(edges) || !nrow(edges)) stop("No edge passed these settings. Lower the thresholds or add a layer.", call. = FALSE);
  rownames(edges) <- NULL;
  set$net <- list(edges = edges, layers = layers, taxa = .m12_label(res$used$Taxon),
                  abundance = if(set$input == "table") res$used$Mean_Abundance else NULL,
                  cuts = list(comp = comp.cut, compl = compl.cut, coab = coab.cut, cross = cross.min,
                              rho = met.rho, susc = met.susc, top.met = top.met, top.host = top.host));
  .m12_put(set);
  utils::write.csv(edges, "gem_network_edges.csv", row.names = FALSE, na = "");
  n <- table(factor(edges$Layer, levels = .m12_layers));
  c(edges = nrow(edges), taxa = length(unique(c(edges$Source[edges$Source_Type == "taxon"],
                                                edges$Target[edges$Target_Type == "taxon"]))),
    metabolites = sum(edges$Target_Type == "metabolite"), hostterms = sum(edges$Target_Type == "host"),
    stats::setNames(as.integer(n), names(n)));
}

M12GetNetworkEdges <- function(layer = ""){
  x <- .m12_get("net")$edges;
  if(nzchar(layer)) x <- x[x$Layer == layer, , drop = FALSE];
  if(!nrow(x)) return(data.frame());
  data.frame(a = x$Source, b = x$Target, layer = x$Layer, score = .m12_num(x$Score),
             dir = ifelse(x$Direction == "directed", "A to B", "either way"),
             n = x$Support, detail = x$Detail, stringsAsFactors = FALSE);
}

.m12_graph <- function(net){
  e <- net$edges;
  g <- igraph::graph_from_data_frame(data.frame(from = e$Source, to = e$Target, stringsAsFactors = FALSE),
                                     directed = FALSE);
  igraph::E(g)$layer <- e$Layer;
  igraph::simplify(g, remove.multiple = TRUE, remove.loops = TRUE, edge.attr.comb = "first");
}

#' Degree, betweenness and the communities of the network, as the network statistics of the other tools.
M12ComputeNetworkStats <- function(){
  net <- .m12_get("net");
  g <- .m12_graph(net);
  cl <- igraph::cluster_louvain(g);
  deg <- igraph::degree(g); btw <- igraph::betweenness(g, normalized = TRUE);
  nm <- igraph::V(g)$name;
  kind <- .m12_kind(nm, net);
  per.layer <- vapply(.m12_layers, function(l){
    keep <- igraph::E(g)[igraph::E(g)$layer == l];
    sub <- if(utils::packageVersion("igraph") >= "2.1.0") igraph::subgraph_from_edges(g, keep, delete.vertices = FALSE)
           else igraph::subgraph.edges(g, keep, delete.vertices = FALSE);
    igraph::degree(sub)[nm];
  }, numeric(length(nm)));
  tab <- data.frame(Node = nm, Kind = kind, Degree = as.integer(deg),
                    Betweenness = round(btw, 4), Community = as.integer(igraph::membership(cl)),
                    per.layer, stringsAsFactors = FALSE, check.names = FALSE);
  tab <- tab[order(-tab$Degree, -tab$Betweenness), ];
  set <- .m12_get(); set$net$stats <- tab; set$net$graph.n <- c(igraph::vcount(g), igraph::ecount(g));
  .m12_put(set);
  utils::write.csv(tab, "gem_network_nodes.csv", row.names = FALSE);
  c(nodes = igraph::vcount(g), edges = igraph::ecount(g), communities = length(unique(igraph::membership(cl))),
    hub = tab$Node[1], hub.degree = tab$Degree[1]);
}

M12GetNetworkStats <- function(){
  x <- .m12_get("net")$stats;
  if(is.null(x)) return(data.frame());
  data.frame(node = x$Node, kind = x$Kind, degree = x$Degree, between = .m12_num(x$Betweenness, 3),
             community = x$Community, stringsAsFactors = FALSE);
}

#' Each pair that co-varies in the user's data, next to what published studies say about the same pair.
M12GetReplication <- function(){
  net <- .m12_get("net"); e <- net$edges;
  mine <- e[e$Layer == "coabundance", , drop = FALSE];
  if(!nrow(mine)) return(data.frame());
  res <- .m12_get("res"); used <- res$used; lv <- tolower(res$level);
  x <- .m12_query("association.duckdb", sprintf(paste(
    "SELECT source, target, TRY_CAST(weight AS DOUBLE) AS weight, interaction_type, context,",
    "CAST(PMID AS VARCHAR) AS pmid FROM microbial_association",
    "WHERE source_taxlvl = '%s' AND target_taxlvl = '%s' AND source IN (%s) AND target IN (%s) AND source <> target"),
    lv, lv, .m12_quote(used$GEM_Name), .m12_quote(used$GEM_Name)));
  nm <- .m12_label(used$Taxon);
  key <- if(nrow(x)) {
    i <- match(x$source, used$GEM_Name); j <- match(x$target, used$GEM_Name);
    paste(nm[pmin(i, j)], nm[pmax(i, j)], sep = "\t");
  } else character(0);
  out <- do.call(rbind, lapply(seq_len(nrow(mine)), function(k){
    a <- mine$Source[k]; b <- mine$Target[k];
    hit <- which(key == paste(min(a, b), max(a, b), sep = "\t"));
    rho <- mine$Score[k];
    if(!length(hit)){
      return(data.frame(a = a, b = b, rho = .m12_num(rho), studies = 0L, agree = "",
                        methods = "", contexts = "", pmid = "not reported", stringsAsFactors = FALSE));
    }
    sg <- x$interaction_type[hit] %in% .m12_signed_types; w <- x$weight[hit][sg];
    same <- sum(sign(w) == sign(rho), na.rm = TRUE); other <- sum(sign(w) == -sign(rho), na.rm = TRUE);
    data.frame(a = a, b = b, rho = .m12_num(rho), studies = length(unique(x$pmid[hit])),
               agree = if(same + other) sprintf("%d of %d in the same direction", same, same + other)
                       else "no signed measure reported",
               methods = .m12_some(unique(x$interaction_type[hit]), 3L),
               contexts = .m12_some(unique(x$context[hit]), 2L),
               pmid = .m12_some(unique(x$pmid[hit]), 3L), stringsAsFactors = FALSE);
  }));
  out <- out[order(-out$studies, out$a), ];
  utils::write.csv(out, "gem_replication.csv", row.names = FALSE);
  out;
}

# A node is a taxon, a metabolite or a host term, as the edges that reach it say.
.m12_kind <- function(nodes, net){
  e <- net$edges;
  k <- rep("taxon", length(nodes));
  k[nodes %in% e$Target[e$Target_Type == "metabolite"]] <- "metabolite";
  k[nodes %in% e$Target[e$Target_Type == "host"]] <- "host";
  k[nodes %in% net$taxa] <- "taxon";
  k;
}

#' The network as the page draws it: nodes with their kind, abundance and degree, edges with their layer.
#'
#' @param tag appended to the file name, so each build is its own file and no cache can serve an older one
M12WriteSystemsNetwork <- function(tag = ""){
  net <- .m12_get("net"); e <- net$edges;
  nodes <- unique(c(e$Source, e$Target));
  kind <- .m12_kind(nodes, net);
  ab <- rep(NA_real_, length(nodes));
  if(!is.null(net$abundance)) ab[match(net$taxa, nodes, nomatch = 0)] <-
      net$abundance[net$taxa %in% nodes];
  deg <- table(c(e$Source, e$Target));
  out <- list(
    nodes = lapply(seq_along(nodes), function(i) list(name = nodes[i], kind = kind[i],
                                                      ab = if(is.na(ab[i])) NULL else round(ab[i], 6),
                                                      deg = as.integer(deg[nodes[i]]))),
    links = lapply(seq_len(nrow(e)), function(i) list(s = match(e$Source[i], nodes) - 1L,
                                                      t = match(e$Target[i], nodes) - 1L,
                                                      l = e$Layer[i], w = round(e$Score[i], 4),
                                                      d = e$Direction[i] == "directed", n = e$Support[i],
                                                      x = e$Detail[i])),
    layers = net$layers);
  file <- sprintf("gem_systems_network%s.json", gsub("[^A-Za-z0-9_]", "", as.character(tag)));
  writeLines(jsonlite::toJSON(out, auto_unbox = TRUE, null = "null", digits = 6), file);
  c(nodes = length(nodes), links = nrow(e), file = file);
}
