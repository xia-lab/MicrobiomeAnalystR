context("Metatranscriptome and metaproteome tables (mmp_expression.R)")

# All tables here are synthetic.
env <- new.env(parent = globalenv())
sys.source(testthat::test_path("../../R", "mmp_expression.R"), envir = env)
env$.on.public.web <- TRUE
env$err.vec <- ""
env$AddErrMsg <- function(msg) env$err.vec <- c(env$err.vec, msg)
env$.get.mbSetObj <- function(x = NA) env$mbSet
env$.set.mbSetObj <- function(x = NA) { env$mbSet <- x; 1 }
env$.is.normalized.input <- function(x) identical(x$dataSet$is.normalized, "true")
env$.readDataTable <- function(f) utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
env$.read.microbiomeanalyst.lib.rds <- function(...) data.frame(KO = "K00001", Name = "alcohol dehydrogenase")

kos <- sprintf("K%05d", 1:60)
smp <- paste0("S", 1:16)
grp <- rep(c("A", "B"), each = 8)
.write <- function(m, ids = rownames(m)) {
  f <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(`#NAME` = ids, m, check.names = FALSE), f, row.names = FALSE, na = "")
  f
}
# gene counts of varying depth; K00002 doubles as a gene in B, K00001 is expressed 8-fold more per gene in B
.sim <- function(seed = 1) {
  set.seed(seed)
  g <- matrix(2^rnorm(60 * 16, 10, 0.3), 60, dimnames = list(kos, smp)) * 2^rnorm(60, 0, 2)
  g["K00002", grp == "B"] <- g["K00002", grp == "B"] * 8
  e <- g * matrix(2^rnorm(60 * 16, 0, 0.3), 60)
  e["K00001", grp == "B"] <- e["K00001", grp == "B"] * 8
  list(gene = round(sweep(g, 2, runif(16, 0.5, 2), "*")), expr = round(sweep(e, 2, rep(c(1, 5), each = 8), "*")))
}
.load <- function(e, g, omics, normalized = "false") {
  env$err.vec <- ""
  md <- data.frame(group = grp, batch = rep(c("x", "y"), 8), age = as.character(c(31:38, 38:31)), row.names = smp)
  env$mbSet <- list(dataSet = list(sample_data = md, meta_info = list(disc.inx = c(group = TRUE, batch = TRUE, age = FALSE),
                                                                    cont.inx = c(group = FALSE, batch = FALSE, age = TRUE))))
  expect_equal(env$MMPReadExpression(NA, .write(e), omics, normalized), 1)
  expect_equal(env$MMPReadGeneTable(NA, .write(g)), 1)
}

test_that("values are kept as uploaded, and only KO rows are read", {
  m <- matrix(c(1.23456789, 0, NA, 3e10), 2, dimnames = list(NULL, c("S1", "S2")))
  env$mbSet <- list()
  expect_equal(env$MMPReadExpression(NA, .write(rbind(m, 9, 9), c("ko:K00001", "K00002: name", "UNMAPPED", "K00001|g__X")), "metaproteome"), 1)
  d <- env$mbSet$dataSet$data.orig
  expect_equal(rownames(d), c("K00001", "K00002"))
  expect_equal(unname(d), unname(m))
  expect_equal(env$mbSet$dataSet$n.dropped.expr, 2)
  expect_equal(env$mbSet$micOmics, "metaproteome")
  expect_equal(env$mbSet$micDataType, "ko")
})

test_that("tables that cannot be used are refused with the reason", {
  bad <- function(m, ids, omics, normalized = FALSE) {
    env$err.vec <- ""; env$mbSet <- list()
    expect_equal(env$MMPReadExpression(NA, .write(m, ids), omics, normalized), 0)
    paste(env$err.vec, collapse = " ")
  }
  m <- matrix(1:4, 2, dimnames = list(NULL, c("S1", "S2")))
  expect_match(bad(m, c("K00001", "K00001"), "metatranscriptome"), "one row")
  expect_match(bad(replace(m, 1, NA), c("K00001", "K00002"), "metatranscriptome"), "empty cells")
  expect_match(bad(replace(m, 1, -1), c("K00001", "K00002"), "metaproteome"), "negative values")
  expect_match(bad(m, c("K00001", "K00002"), "metagenome"), "Unknown expression")
  env$mbSet <- list()
  expect_equal(env$MMPReadExpression(NA, .write(replace(m, 1, -1), c("K00001", "K00002")), "metaproteome", "true"), 1)
})

test_that("0 is not detected in intensities, and a value on the log2 scale", {
  m <- matrix(c(0, 8, NA, 4), 2)
  expect_equal(env$.mmp_protein_log2(m, FALSE), matrix(c(NA, 3, NA, 2), 2))
  expect_equal(env$.mmp_protein_log2(m, TRUE), m)
  x <- matrix(c(NA, 5, 7, 6, 4, NA), 2, byrow = TRUE)
  expect_equal(env$.mmp_impute_low(x), matrix(c(5 - log2(5), 5, 7, 6, 4, 4 - log2(5)), 2, byrow = TRUE))
})

test_that("the ratio leaves out genes not detected in the metagenome and keeps unexpressed genes", {
  s <- .sim(); g <- s$gene; e <- s$expr
  g["K00010", 1:2] <- 0          # expression without a detected gene
  e["K00011", 3] <- 0            # a detected gene without transcripts
  r <- env$.mmp_expr_ratio(e, g, "metatranscriptome", FALSE)
  expect_true(all(is.na(r$ratio["K00010", 1:2])))
  expect_equal(unname(r$expr.without.gene["K00010"]), 2)
  rel <- sweep(e, 2, colSums(e), "/")["K00011", ]
  low <- log2(min(rel[rel > 0]) / 2)
  shift <- log2(rel[5]) - r$expr["K00011", 5]
  shift3 <- log2(e["K00020", 3] / sum(e[, 3])) - r$expr["K00020", 3]
  expect_equal(unname(r$expr["K00011", 3]), unname(low - shift3))
  expect_true(is.finite(shift))
  expect_equal(r$ratio, r$expr - r$gene)
  p <- env$.mmp_expr_ratio(replace(e, e == 0, NA), g, "metaproteome", FALSE)
  expect_true(is.na(p$ratio["K00011", 3]))
  # sequencing depth and intensity scale do not matter
  r2 <- env$.mmp_expr_ratio(sweep(e, 2, 1:16, "*"), sweep(g, 2, 16:1, "*"), "metatranscriptome", FALSE)
  expect_equal(r2$ratio, r$ratio)
})

test_that("the comparison finds the change in expression per gene, not the change in gene abundance", {
  for (omics in c("metatranscriptome", "metaproteome")) {
    s <- .sim(2)
    .load(s$expr, s$gene, omics)
    i <- env$MMPExprIntegrity(NA)
    expect_equal(unname(i[c("matched", "shared_kos")]), c("16", "60"))
    expect_equal(env$MMPExprFactors(NA), c("group", "batch"))
    n <- withr::with_tempdir({
      n <- env$MMPExprCompare(NA, "group", "B", "A", "age")
      expect_true(all(file.exists(c("expression_vs_gene.csv", "expression_gene_log2ratio.csv"))))
      expect_equal(env$MMPPlotExpr(NA, "fig"), "OK")
      expect_equal(env$MMPPlotExprKO(NA, "K00001", "ko"), "OK")
      expect_true(all(file.exists(c("fig.png", "ko.png"))))
      n
    })
    res <- env$mbSet$analSet$mmp.expr$res
    expect_equal(res$KO[1], "K00001")
    expect_equal(res$Log2FC[1], 3, tolerance = 0.15)
    k2 <- res[res$KO == "K00002", ]
    expect_gt(k2$gene.diff, 2)
    expect_gt(k2$FDR, 0.05)
    expect_equal(as.numeric(n["tested"]), 60)
    expect_equal(env$MMPExprTable(NA)$name[1], "alcohol dehydrogenase")
  }
})

test_that("a KO needs three values per group, and impossible designs are refused", {
  s <- .sim(3)
  s$expr["K00005", which(grp == "B")[1:6]] <- NA
  .load(s$expr, s$gene, "metaproteome")
  withr::with_tempdir({
    n <- env$MMPExprCompare(NA, "group", "B", "A")
    expect_equal(as.numeric(n["untested"]), 1)
    expect_false("K00005" %in% env$mbSet$analSet$mmp.expr$res$KO)
    expect_error(env$MMPExprCompare(NA, "group", "A", "A"), "different groups")
    expect_error(env$MMPExprCompare(NA, "group", "B", "A", "group"), "different columns")
    env$mbSet$dataSet$sample_data$same <- grp
    expect_error(env$MMPExprCompare(NA, "group", "B", "A", "same"), "cannot be separated")
  })
  env$mbSet$dataSet$mmp.gene <- NULL
  expect_error(env$MMPExprIntegrity(NA), "metagenome KO table")
})

test_that("the linear model equals lm on a complete table and accepts a blocking factor", {
  set.seed(4)
  y <- matrix(rnorm(40 * 16), 40, dimnames = list(sprintf("K%05d", 1:40), smp))
  md <- data.frame(group = grp, subject = rep(paste0("P", 1:8), 2), row.names = smp)
  a <- env$.mmp_limma(y, md, "group", "B", "A")
  expect_equal(a["K00007", "Log2FC"], unname(coef(lm(y["K00007", ] ~ (grp == "B")))[2]))
  b <- env$.mmp_limma(y, md, "group", "B", "A", block = "subject")
  expect_equal(nrow(b), 40)
  expect_error(env$.mmp_limma(y, md[1:10, , drop = FALSE], "group", "B", "A"))
})

test_that("a curved trend is labelled by its shape, read only at the sampled values", {
  x <- c(0, 1, 2, 3, 4, 5, 6)
  f <- cbind(up = x, down = -x, peak = -(x - 3)^2, dip = (x - 3)^2, shoulder = c(0, 1, 2, 3, 4, 4.4, 4), gone = NA)
  expect_equal(unname(env$.mmp_curve_shape(f)), c("rises", "falls", "peaks", "dips", "rises", NA))
  set.seed(5)
  d <- stats::setNames(seq(0, 100, length.out = 30), paste0("S", 1:30))
  m <- matrix(rnorm(40 * 30, 0, 0.3), 40, dimnames = list(sprintf("K%05d", 1:40), names(d)))
  m[1, ] <- m[1, ] + d / 20; m[2, ] <- m[2, ] - d / 20
  m[3, ] <- m[3, ] - (d - 50)^2 / 500; m[4, ] <- m[4, ] + (d - 50)^2 / 500
  md <- data.frame(site = rep(c("a", "b"), 15), row.names = names(d))
  r <- env$.mmp_limma_trend(m, md, d, "curve", character(), character(), "NA", 3L)
  expect_equal(r$Shape[1:4], c("rises", "falls", "peaks", "dips"))
  expect_true(all(r$FDR[1:4] < 0.001))
  # also with a covariate
  expect_equal(env$.mmp_limma_trend(m, md, d, "curve", "site", character(), "NA", 3L)$Shape[1:4], c("rises", "falls", "peaks", "dips"))
})
