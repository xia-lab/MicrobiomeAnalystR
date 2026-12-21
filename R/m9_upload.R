#'Module 9 Strain Tracking: build the results page data from an uploaded strain ZIP
#'@description Module 9 functions are named M9* (called from the web pages) and .m9_* (internal); the strain
#'statistics are in m9_strain.R. M9BuildUpload reads the tables the upload page saved in `dir` (metadata,
#'taxonomy and the files of the strain ZIP) and writes result.json there for the results renderer
#'(module9/hillege.html). The figures are always computed from the uploaded tables.
.m9_table <- function(path, name) {
  sep <- if (grepl("\\.csv$", name, ignore.case = TRUE)) "," else "\t"
  utils::read.table(path, header = TRUE, sep = sep, quote = '"',
                    comment.char = "", check.names = FALSE, colClasses = "character",
                    na.strings = c("", "NA", "NaN"), fileEncoding = "UTF-8-BOM")
}

.m9_preview <- function(x, name) {
  top <- utils::head(x[, seq_len(min(ncol(x), 5L)), drop = FALSE], 5L)
  list(name = name, columns = ncol(x), n = nrow(x), head = as.list(names(top)),
       rows = lapply(seq_len(nrow(top)), function(i) unname(as.list(as.character(top[i, ])))))
}

.m9_svg <- function(draw, dir, width, height) {
  path <- tempfile("figure_", tmpdir = dir, fileext = ".svg")
  on.exit(unlink(path), add = TRUE)
  grDevices::svg(path, width = width, height = height, onefile = TRUE)
  tryCatch(draw(), finally = grDevices::dev.off())
  jsonlite::base64_enc(readBin(path, "raw", n = file.info(path)$size))
}

.m9_distance_figures <- function(mat, meta, dir, draw.heatmap = TRUE) {
  ids <- rownames(mat)
  visit <- stats::setNames(meta$timepoint, meta$sample_id)
  # Reuse the visit-grouped heatmap convention and the sequential (zero-based) scale.
  ord <- ids[order(visit[ids], ids)]
  result <- list(heatmap_order = as.list(ord))
  max.dist <- max(mat, na.rm = TRUE)
  if (draw.heatmap && is.finite(max.dist) && max.dist > 0) {
    marker <- data.frame(Visit = factor(visit[ord], levels = c("T1", "T3"),
      labels = c("Baseline (T1)", "After treatment (T3)")), row.names = ord)
    result$heatmap <- .m9_svg(function() {
      hm <- pheatmap::pheatmap(mat[ord, ord, drop = FALSE], cluster_rows = FALSE,
        cluster_cols = FALSE, scale = "none", annotation_col = marker,
        annotation_colors = list(Visit = c("Baseline (T1)" = "#00BFC4", "After treatment (T3)" = "#F8766D")),
        show_rownames = FALSE, gaps_col = sum(visit[ord] == "T1"),
        color = grDevices::colorRampPalette(c("white", "#08306b"))(80L),
        breaks = seq(0, max.dist, length.out = 81L), na_col = "#d3d3d3",
        angle_col = "45", border_color = NA, silent = TRUE)
      grid::grid.draw(hm$gtable)
    }, dir, 7.5, 6)
  }
  if (length(ids) > 2L && all(is.finite(mat)) && max.dist > 0) {
    # Same PCoA engine and point/theme conventions as 2-D Beta Diversity.
    ordination <- tryCatch(ape::pcoa(stats::as.dist(mat)), error = function(e) NULL)
    coord <- ordination$vectors
    if (!is.null(coord) && ncol(coord) >= 2L) {
      scores <- data.frame(sample_id = ids, PCoA1 = coord[ids, 1L], PCoA2 = coord[ids, 2L])
      result$positions <- scores
      scores$Visit <- factor(visit[ids], levels = c("T3", "T1"))
      ell <- scores[ave(seq_len(nrow(scores)), scores$Visit, FUN = length) >= 4L, , drop = FALSE]
      # Non-Euclidean distances can have negative eigenvalues. Do not divide
      # the plotted positive axes by the signed trace.
      eig <- ordination$values$Eigenvalues
      positive <- eig[seq_len(ncol(coord))]
      share <- 100 * positive[1:2] / sum(positive)
      axes <- sprintf("PCoA%d (%.1f%%)", 1:2, share)
      result$axis_percent_positive_inertia <- as.list(share)
      result$ordination <- .m9_svg(function() {
        plt <- ggplot2::ggplot(scores, ggplot2::aes(x = PCoA1, y = PCoA2, colour = Visit)) +
          ggplot2::geom_point(size = 4, alpha = 0.6) + ggplot2::theme_bw(base_size = 13) +
          ggplot2::scale_colour_manual(values = c(T1 = "#00BFC4", T3 = "#F8766D")) +
          ggplot2::scale_fill_manual(values = c(T1 = "#00BFC4", T3 = "#F8766D"), guide = "none") +
          ggplot2::labs(x = axes[1L], y = axes[2L], caption = "% of positive inertia")
        if (nrow(ell)) plt <- plt + ggplot2::stat_ellipse(data = ell, geom = "polygon",
          ggplot2::aes(fill = Visit), alpha = 0.22, linetype = 2L, show.legend = FALSE)
        print(plt)
      }, dir, 7.2, 7.2)
    }
  }
  result
}

M9BuildUpload <- function(dir, metadata.name, taxonomy.name) {
  meta <- .m9_table(file.path(dir, "metadata"), metadata.name)
  tax <- .m9_table(file.path(dir, "taxonomy"), taxonomy.name)
  b <- M9ReadStrainTables(dir, meta, tax)
  md <- b$metadata
  if (!setequal(md$timepoint, c("T1", "T3")) ||
      anyDuplicated(md[c("subject_id", "timepoint")]) ||
      !any(table(md$subject_id) == 2L)) {
    stop("Module 9 needs T1 and T3 visits and at most one sample per subject per visit.", call. = FALSE)
  }
  ids <- b$manifest$msp_name[b$manifest$kind == "comparison"]
  if (!length(ids) || length(ids) > 500L || nrow(md) > 60L ||
      length(ids) * nrow(md)^2 > 5e5) {
    stop("Module 9 supports up to 500 species tables, 60 samples and 500,000 potential comparisons.", call. = FALSE)
  }
  if (is.null(b$detection)) stop("The strain ZIP needs sample_detection.txt for the detection plot.", call. = FALSE)
  if (!length(b$matrices) || !length(b$trees)) {
    stop("The strain ZIP needs raw-distance matrices and species trees to open all five views.", call. = FALSE)
  }
  p <- M9ClassifyStrainPairs(b$pairs)
  tn <- stats::setNames(as.character(b$taxonomy$species), b$taxonomy$msp_name)
  labels <- unname(tn[ids]); labels[is.na(labels)] <- "Unassigned species"
  visit <- c("T1", "T3")
  summary <- stats::setNames(lapply(visit, function(v) {
    M9ComputeStrainSharing(p, md, visit[1L], visit[2L], v, fisher = TRUE, msp.ids = ids)
  }), visit)
  pers <- M9ComputeStrainPersistence(p, md, visit, matches.only = FALSE, msp.ids = ids)
  trees <- lapply(names(b$trees), function(id) {
    tr <- M9PlotStrainTree(b$trees, md, id)$tree
    list(edge = tr$edge, lengths = as.list(tr$edge.length), tips = as.list(tr$tip.label))
  })
  names(trees) <- names(b$trees)
  set.seed(13134L)
  distances <- lapply(b$matrices, function(mat) {
    fit <- M9PerformStrainPermanova(mat, md, "timepoint", paired = TRUE)
    fit$group_sizes <- as.list(as.integer(fit$group_sizes))
    list(ids = as.list(rownames(mat)), z = unname(mat), fit = fit)
  })
  figures <- lapply(b$matrices, .m9_distance_figures, meta = md, dir = dir)
  detection <- stats::setNames(lapply(md$sample_id, function(id) {
    as.list(as.character(b$detection$msp_name[b$detection$sample_id == id &
                                              b$detection$profile_status == "profiled"]))
  }), md$sample_id)
  files <- b$manifest$file[b$manifest$kind == "comparison"]
  previews <- stats::setNames(lapply(files, function(x)
    .m9_preview(.m9_strain_read(file.path(dir, x)), x)), files)
  tx <- M9ComputeStrainTransmission(p, md)
  result <- list(ids = as.list(ids), md = md, original = p, summary = summary,
    species = data.frame(msp_name = ids, species = labels),
    persistence = pers, transmission = list(tx$status), trees = trees, distances = distances,
    isHillege = FALSE,
    jeff_distance_plots = figures,
    profile_detection = list(samples = detection, taxonomy = as.list(tn)))
  entry <- list(pairs = previews,
    counts = as.list(c(length(ids), length(b$matrices), length(b$trees))),
    subjects = length(unique(md$subject_id)), isHillege = FALSE,
    manifest = .m9_preview(b$manifest, "manifest.csv"),
    detection = .m9_preview(b$detection, "sample_detection.txt"),
    metadata = .m9_preview(meta, metadata.name), taxonomy = .m9_preview(tax, taxonomy.name))
  invisible(jsonlite::write_json(list(result = result, entry = entry), file.path(dir, "result.json"),
                        auto_unbox = TRUE, na = "null", null = "null", digits = NA))
}
