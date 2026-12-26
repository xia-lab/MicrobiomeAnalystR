context("Taxon tables of the context and systems network modules (sr_taxa_table.R)")

env <- new.env(parent = globalenv())
sys.source(testthat::test_path("../../R", "sr_taxa_table.R"), envir = env)

.read <- function(lines, name = "a.txt"){
  f <- tempfile(); on.exit(unlink(f)); writeLines(lines, f)
  env$.sr_read_wide(f, name, "abundance table")
}
a <- "k__Bacteria|g__Blautia|s__Blautia_wexlerae"; b <- "k__Bacteria|g__Roseburia|s__Roseburia_hominis"

test_that("MetaPhlAn tables are read as MetaPhlAn writes them", {
  want <- data.frame(S1 = c("1.5", "2"), S2 = c("0", "3"), row.names = c(a, b))
  merged <- c("#mpa_vJun23_CHOCOPhlAnSGB_202307", "clade_name\tS1\tS2", paste(a, "1.5", "0", sep = "\t"), paste(b, "2", "3", sep = "\t"))
  expect_equal(.read(merged), want)
  ids <- c("#mpa_v30", "clade_name\tNCBI_tax_id\tS1\tS2", paste(a, "2|1", "1.5", "0", sep = "\t"), paste(b, "2|3", "2", "3", sep = "\t"))
  expect_equal(.read(ids), want)
  one <- c("#mpa_v30", "#/bin/metaphlan x.fq", "#1000 reads processed", "#SampleID\tMetaphlan_Analysis",
           "#clade_name\tNCBI_tax_id\trelative_abundance\tadditional_species", paste(a, "2|1", "60", "", sep = "\t"),
           paste(b, "2|3", "40", "x", sep = "\t"))
  expect_equal(.read(one), data.frame(relative_abundance = c("60", "40"), row.names = c(a, b)))
})

test_that("other header styles keep the first column as the names", {
  want <- data.frame(S1 = c("1", "2"), S2 = c("3", "4"), row.names = c("Blautia", "Roseburia"))
  expect_equal(.read(c("#NAME\tS1\tS2", "Blautia\t1\t3", "Roseburia\t2\t4")), want)
  expect_equal(.read(c("S1\tS2", "Blautia\t1\t3", "Roseburia\t2\t4")), want)              # R's write.table
  expect_equal(.read(c("# Constructed from biom file", "#OTU ID\tS1\tS2", "Blautia\t1\t3", "Roseburia\t2\t4")), want)
  expect_equal(.read(c("#NAME,S1,S2", "Blautia,1,3", "Roseburia,2,4"), "a.csv"), want)
})

test_that("Meteor2 lineages and strain-only tables give species and genera", {
  m <- "msp_0001|Bacteria|Bacillota|Clostridia|Lachnospirales|Lachnospiraceae|Blautia|Blautia wexlerae"
  expect_equal(env$.sr_names_at(m, "Species"), "Blautia wexlerae")
  expect_equal(env$.sr_names_at(m, "Genus"), "Blautia")
  expect_equal(env$.sr_names_at(paste0(a, "|t__SGB1"), "Species"), "Blautia_wexlerae")
})
