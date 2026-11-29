context("Mummichog pathway statistics of the peaks of a metabolite table: P(Gamma) from the permutations, and a permutation's p-values are the real list's")

# The pathway p-values of the peaks of a paired metabolite table (performPeakEnrich, utils_peak2fun.R) were taken from MetaboAnalystR, with its faults:
# P(Gamma) was 1 - pgamma(1 - p) of a gamma distribution fitted to ALL the p-values of the permutations pooled (most of them 1, a pathway no random list hit) with the scale of
# the fit passed as the rate, so it was below 0.05 for 95% to 99.7% of the pathway tests when the sample labels of a table were shuffled; and a permutation computed Fisher's
# exact test with the hits added to the compounds outside the pathway, and kept no EASE score, so the p-values it was compared with were not the real list's.
# The functions are read from the SOURCE file; the rest of the package they call to write the table is stubbed.
env <- new.env()
suppressMessages(sys.source(testthat::test_path("../../R/utils_peak2fun.R"), envir = env))
assign(".mmp.lib.path", function(...) paste0(...), envir = env)
assign("ov_qs_read", function(f) data.frame(ID = paste0("C", 1:400), Name = paste0("name", 1:400), id = paste0("n", 1:400), stringsAsFactors = FALSE), envir = env)
assign("convert2JsonList", function(x) x, envir = env)
assign("fast.write", function(dat, file, row.names = TRUE, quote = "auto") utils::write.csv(dat, file, row.names = row.names), envir = env)
assign(".get.mbSetObj", function(x) list(paramSet = list()), envir = env)
assign(".set.mbSetObj", function(x) x, envir = env)
assign("recordEnrTable", function(mbSetObj, ...) mbSetObj, envir = env)
assign(".on.public.web", FALSE, envir = env)
assign("AddErrMsg", function(msg) NULL, envir = env)

# a universe of n.ec empirical compounds (each one compound) and n.path pathways of random members, hit by no list in particular
universe <- function(n.ec = 400, n.path = 60) {
  ecs <- paste0("E", seq_len(n.ec)); emp <- lapply(sample(5:20, n.path, TRUE), function(s) sample(ecs, s)); names(emp) <- paste0("path", seq_len(n.path))
  list(ecs = ecs, pathways = list(emp_cpds = emp, cpds = lapply(emp, function(x) sub("E", "C", x))))
}
# the state of a run: the permutations of the random lists of as many empirical compounds as the significant list holds, and the significant list
state <- function(u, sig, n.perm = 100, sig.n = 30) {
  rec <- hits <- ease <- vector("list", n.perm)
  for (i in seq_len(n.perm)) {
    perm <- env$ComputeMummichogRTPermPvals(sample(u$ecs, sig.n), u$ecs, u$pathways, NULL, NULL)
    rec[[i]] <- perm[1]; hits[[i]] <- perm[2]; ease[[i]] <- perm[3]
  }
  list(pathways = u$pathways, total_matched_ecpds = u$ecs, input_ecpdlist = sig,
       ecpd_cpd_dict = stats::setNames(as.list(sub("E", "C", u$ecs)), u$ecs), cpd_ecpd_dict = stats::setNames(as.list(u$ecs), sub("E", "C", u$ecs)),
       ec_exp = stats::setNames(stats::rnorm(length(u$ecs)), u$ecs), cpd_exp_dict = stats::setNames(as.list(stats::rnorm(length(u$ecs))), sub("E", "C", u$ecs)),
       perm_record = rec, perm_hits = hits, perm_ease = ease)
}
old.wd <- setwd(tempdir())
on.exit(setwd(old.wd), add = TRUE)

test_that("P(Gamma) is the share of the tests in which a random list hit the pathway whose p-value is at most the pathway's", {
  gamma.p <- get(".mummichog.gamma.p", envir = env)
  # three permutations of four pathways: 1 = the random list did not hit the pathway (not a test)
  perm <- list(matrix(c(0.01, 1, 0.5, 1), ncol = 1), matrix(c(0.02, 1, 1, 1), ncol = 1), matrix(c(1, 1, 0.5, 0.2), ncol = 1))
  # tests with a hit: 0.01 0.02 0.5 0.5 0.2 -> five
  expect_equal(gamma.p(perm, c(0.015, 0.4, 0.001)), c((1 + 1) / 6, (1 + 3) / 6, (1 + 0) / 6))
  expect_equal(gamma.p(perm, 1), 1, info = "a pathway no peak hit is not tested")
  expect_true(all(is.na(gamma.p(list(matrix(c(1, 1), ncol = 1)), c(0.01, 0.5)))), info = "no permutation hit any pathway")
  expect_gt(gamma.p(perm, 1e-9), 0)
})

test_that("a permutation's p-values are the real list's: Fisher's exact test on total - set size compounds outside the pathway, and the EASE score", {
  set.seed(11)
  u <- universe()
  sig <- sample(u$ecs, 30)
  # the real list's table (the function computes it for every pathway before it keeps the pathways with a hit)
  st <- state(u, sig, n.perm = 3)
  real <- env$.compute.mummichogRTSigPvals(st)$pvals
  perm <- env$ComputeMummichogRTPermPvals(sig, u$ecs, u$pathways, NULL, NULL)
  expect_length(perm, 3)
  expect_equal(as.numeric(perm[[1]]), as.numeric(real[, "FET"]), info = "Fisher's exact test of the same list")
  expect_equal(as.numeric(perm[[3]]), as.numeric(real[, "EASE"]), info = "the EASE score of the same list")
})

test_that("a list that is unrelated to the pathways does not give them small P(Gamma) (it was below 0.05 for most pathways of data with shuffled labels)", {
  set.seed(21)
  below <- tests <- 0
  for (r in 1:25) {
    u <- universe()
    out <- env$.compute.mummichogRTSigPvals(state(u, sample(u$ecs, 30)))
    g <- out$mummi.resmat[, 9]
    below <- below + sum(g < 0.05, na.rm = TRUE); tests <- tests + sum(!is.na(g))
  }
  expect_gt(tests, 500)
  expect_lt(below / tests, 0.12)
})

test_that("a pathway the list is built from keeps a small P(Gamma)", {
  set.seed(31)
  u <- universe()
  member <- u$pathways$emp_cpds[[1]]
  sig <- unique(c(member, sample(setdiff(u$ecs, member), 30 - length(member))))
  g <- env$.compute.mummichogRTSigPvals(state(u, sig))$mummi.resmat
  expect_lt(g["path1", 9], 0.05)
})
