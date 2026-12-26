context("Microbial systems network (m12_network.R)")

env <- new.env(parent = globalenv())
suppressMessages({
  sys.source(testthat::test_path("../../R", "m12_gem.R"), envir = env)
  sys.source(testthat::test_path("../../R", "sr_taxa_table.R"), envir = env)
  sys.source(testthat::test_path("../../R", "m12_workflow.R"), envir = env)
  sys.source(testthat::test_path("../../R", "m12_network.R"), envir = env)
})
env$fast.write <- function(x, file, row.names = TRUE) utils::write.csv(x, file, row.names = row.names)
lib.dir <- normalizePath(testthat::test_path("../../../../libs"), mustWork = FALSE)   # resolved here: the tests run elsewhere
env$.get.mb.lib.path <- function(f) file.path(lib.dir, f)

# A small state that stands in for a run, so the layers can be checked without the library.
fake <- function(samples = 8){
  set.seed(7)
  taxa <- c("Bacteroides ovatus", "Roseburia hominis", "Blautia wexlerae", "Escherichia coli")
  rel <- matrix(abs(stats::rnorm(length(taxa) * samples, 1, .3)), nrow = length(taxa),
                dimnames = list(taxa, paste0("S", seq_len(samples))))
  rel[2, ] <- rel[1, ] * 2 + .01     # a pair that co-varies strongly
  rel[4, ] <- -rel[3, ] + 5          # and one that moves the other way
  pairs <- data.frame(Taxon_A = c(taxa[1], taxa[1], taxa[2]), Taxon_B = c(taxa[2], taxa[3], taxa[3]),
                      Mean_Competition = c(.9, .1, .5), Mean_Complementarity = c(.2, .8, .4),
                      stringsAsFactors = FALSE)
  res <- list(level = "Species", used = data.frame(Taxon = taxa, GEM_Name = taxa,
                                                   Mean_Abundance = rowMeans(rel), stringsAsFactors = FALSE),
              pairs = pairs, rel = rel, bg = c(competition = .4, complementarity = .3));
  exchange <- data.frame(Donor = c(taxa[1], taxa[1], taxa[2]), Recipient = c(taxa[3], taxa[3], taxa[4]),
                         Metabolite = c("Acetate", "L-valine", "Butanoate"), stringsAsFactors = FALSE)
  env$.m12_put(list(input = "table", res = res, exchange = exchange))
}

test_that("each layer makes the edges it should, and the thresholds bite", {
  owd <- setwd(tempdir()); on.exit(setwd(owd))
  fake()
  n <- env$M12BuildNetwork(c("competition", "complementarity", "crossfeeding", "coabundance"),
                           comp.cut = 0.4, compl.cut = 0.3, coab.cut = 0.8, cross.min = 2)
  e <- env$.m12_get("net")$edges
  expect_equal(sum(e$Layer == "competition"), 2)        # 0.9 and 0.5 pass, 0.1 does not
  expect_equal(sum(e$Layer == "complementarity"), 2)
  expect_equal(sum(e$Layer == "crossfeeding"), 1)       # only the pair that shares two metabolites
  expect_true(all(e$Direction[e$Layer == "crossfeeding"] == "directed"))
  expect_equal(unname(n["edges"]), nrow(e))

  co <- e[e$Layer == "coabundance", ]
  expect_true(any(co$Score > 0.9) && any(co$Score < -0.9))
  expect_true(all(abs(co$Score) >= 0.8))
  expect_true(file.exists("gem_network_edges.csv"))

  # the default cutoff keeps the top quarter of the pairs compared, not half of them
  env$M12BuildNetwork("competition")
  expect_equal(nrow(env$.m12_get("net")$edges), 1)
  expect_error(env$M12BuildNetwork(character(0)), "at least one layer")
  expect_error(env$M12BuildNetwork("competition", comp.cut = 5), "No edge")
})

test_that("a list of taxa has no samples, so it has no co-abundance layer", {
  owd <- setwd(tempdir()); on.exit(setwd(owd))
  fake()
  set <- env$.m12_get(); set$input <- "list"; env$.m12_put(set)
  env$M12BuildNetwork(c("competition", "coabundance"), comp.cut = 0)
  expect_false("coabundance" %in% env$.m12_get("net")$edges$Layer)
  expect_equal(nrow(env$M12GetReplication()), 0)
})

test_that("the statistics and the file the page reads follow the edges", {
  owd <- setwd(tempdir()); on.exit(setwd(owd))
  skip_if_not(requireNamespace("igraph", quietly = TRUE))
  fake()
  env$M12BuildNetwork(c("competition", "complementarity", "crossfeeding"), comp.cut = 0, compl.cut = 0, cross.min = 1)
  s <- env$M12ComputeNetworkStats()
  tab <- env$.m12_get("net")$stats
  expect_equal(as.integer(s["nodes"]), nrow(tab))   # R returns the summary as strings, as the page shows them
  expect_equal(as.integer(s["hub.degree"]), max(tab$Degree))
  expect_true(all(tab$Degree == sort(tab$Degree, decreasing = TRUE)))   # busiest first
  expect_true(all(tab$Kind == "taxon"))
  expect_true(file.exists("gem_network_nodes.csv"))

  skip_if_not(requireNamespace("jsonlite", quietly = TRUE))
  w <- env$M12WriteSystemsNetwork("_7")
  expect_equal(unname(w["file"]), "gem_systems_network_7.json")   # one file per build, never overwritten
  j <- jsonlite::fromJSON("gem_systems_network_7.json", simplifyVector = FALSE)
  expect_equal(length(j$nodes), as.integer(w["nodes"]))   # the summary carries the file name, so it is character
  expect_equal(length(j$links), nrow(env$.m12_get("net")$edges))
  expect_true(all(vapply(j$links, function(l) l$s >= 0 && l$t >= 0, logical(1))))
  expect_true(all(vapply(j$nodes, function(n) n$kind == "taxon", logical(1))))
})

test_that("the host layer comes from the taxon sets that ship with the app", {
  owd <- setwd(tempdir()); on.exit(setwd(owd))
  fake()
  sets <- env$.get.mb.lib.path(file.path("tsea", "tsea_host_int_species.csv"))
  skip_if_not(file.exists(sets))
  env$M12BuildNetwork(c("competition", "host"), comp.cut = 0, top.host = 5)
  e <- env$.m12_get("net")$edges
  h <- e[e$Layer == "host", ]
  skip_if(nrow(h) == 0, "none of these four taxa is in a host set")
  expect_true(all(h$Target_Type == "host"))
  expect_true(length(unique(h$Target)) <= 5)              # the cap holds
  expect_true(all(h$Score %in% c(-1, 0, 1)))
  expect_true(all(nzchar(h$Detail)))                      # each carries the category it came from
  net <- env$.m12_get("net")
  expect_equal(env$.m12_kind(c(net$taxa[1], h$Target[1]), net), c("taxon", "host"))
  skip_if_not(requireNamespace("igraph", quietly = TRUE))
  env$M12ComputeNetworkStats()
  expect_true("host" %in% env$.m12_get("net")$stats$Kind)
})

test_that("the genus of a name is what the published cohorts are asked for", {
  expect_equal(env$.m12_genus_of(c("Bacteroides ovatus", "s__Roseburia_hominis", "Blautia")),
               c("Bacteroides", "Roseburia", "Blautia"))
})

test_that("published layers come back with their evidence, against the real library", {
  skip_if_not(requireNamespace("duckdb", quietly = TRUE)); skip_if_not(nzchar(env$.m12_dirs()$db))
  owd <- setwd(tempdir()); on.exit(setwd(owd))
  fake()
  n <- env$M12BuildNetwork(c("coabundance", "reported", "micmet"), coab.cut = 0.8)
  e <- env$.m12_get("net")$edges
  if (any(e$Layer == "micmet")) {
    m <- e[e$Layer == "micmet", ]
    expect_true(all(m$Target_Type == "metabolite"))
    expect_true(all(abs(m$Score) >= 0.6))
    expect_true(length(unique(m$Target)) <= 25)
  }
  if (any(e$Layer == "reported")) {
    expect_true(all(e$Support[e$Layer == "reported"] >= 1))
    expect_true(all(grepl("positive", e$Detail[e$Layer == "reported"])))
  }
  r <- env$M12GetReplication()
  expect_equal(nrow(r), sum(e$Layer == "coabundance"))
  expect_true(all(r$studies[r$pmid == "not reported"] == 0))
})
