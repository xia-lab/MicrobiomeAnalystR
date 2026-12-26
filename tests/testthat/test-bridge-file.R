# Two sessions with the same seed must never share a bridge file (they share one tempdir() under Rserve).
src <- readLines(test_path("..", "..", "R", "general_misc.R"))
i <- grep("^\\.bridge_file <- local", src); j <- i + which(src[-(1:i)] == "})")[1]
eval(parse(text = src[i:j]))

test_that("names differ between calls, and between forked sessions with the same seed", {
  set.seed(1); a <- .bridge_file(); set.seed(1); b <- .bridge_file()
  expect_false(a == b)
  expect_match(a, "_in\\.qs$")
  skip_on_os("windows")
  x <- unlist(parallel::mclapply(1:8, function(k) { set.seed(1); .bridge_file() }, mc.cores = 4, mc.preschedule = FALSE))
  expect_equal(length(unique(x)), 8L)
})

test_that("no random number is drawn", {
  set.seed(7); a <- runif(1); set.seed(7); .bridge_file(); expect_identical(runif(1), a)
})

test_that("no other place names a file with random letters", {
  r <- unlist(lapply(list.files(test_path("..", "..", "R"), "\\.R$", full.names = TRUE), readLines, warn = FALSE))
  expect_length(grep("sample\\(letters", r), 0)
})
