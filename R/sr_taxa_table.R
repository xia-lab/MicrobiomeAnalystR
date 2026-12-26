# Taxon tables of the modules that start from an abundance table: Context-Aware Functional Analysis (m11_context.R)
# and Microbial Systems Network (m12_workflow.R). One reader and one set of name rules for both.

.sr_some <- function(x, n = 5L){
  x <- unique(as.character(x));
  paste0(paste(utils::head(x, n), collapse = ", "), if(length(x) > n) paste0(" and ", length(x) - n, " more") else "");
}

# Columns that profilers write beside the abundances: MetaPhlAn's taxonomy ids and notes.
.sr_not_samples <- c("ncbi_tax_id", "clade_taxid", "additional_species");

# Lines above the header: MetaPhlAn starts its tables with "#mpa_v..." (and, for one sample, the command and the
# number of reads), BIOM exports with "# Constructed from biom file". A comment line belongs to the table only when it
# has as many fields as the lines below the comments (or one fewer: a header without a name for the first column).
.sr_skip_lines <- function(path, sep){
  x <- readLines(path, n = 50L, warn = FALSE, encoding = "UTF-8");
  x <- sub("^\ufeff", "", x);
  body <- which(nzchar(trimws(x)) & !startsWith(x, "#") & !startsWith(x, "\"#"))[1];
  if(is.na(body) || body == 1) return(0L);
  width <- lengths(regmatches(x, gregexpr(sep, x, fixed = TRUE)));
  ok <- which(width[seq_len(body - 1)] >= max(1, width[body] - 1));
  as.integer(if(length(ok)) ok[length(ok)] - 1 else body - 1);
}

# A table with names in the first column, all values as text. what: how to call it in a message.
.sr_read_wide <- function(path, name, what){
  sep <- if(grepl("\\.csv$", name, ignore.case = TRUE)) "," else "\t";
  # row.names = NULL: a header without a name for the first column (R's write.table) must not shift the columns
  x <- tryCatch(utils::read.table(path, header = TRUE, sep = sep, quote = '"', comment.char = "", check.names = FALSE,
                                  colClasses = "character", na.strings = c("", "NA", "NaN"), fileEncoding = "UTF-8-BOM",
                                  row.names = NULL, skip = .sr_skip_lines(path, sep)),
                error = function(e) stop("The ", what, " could not be read: ", conditionMessage(e), call. = FALSE));
  if(ncol(x) < 2) stop("The ", what, " has one column. Use tabs in .txt or .tsv files and commas in .csv files.", call. = FALSE);
  id <- trimws(x[[1]]);
  if(anyNA(id)) stop("The ", what, " has an empty name in its first column.", call. = FALSE);
  if(anyDuplicated(id)) stop("The ", what, " lists these names more than once: ", .sr_some(id[duplicated(id)]), ".", call. = FALSE);
  names(x) <- trimws(names(x));
  if(anyDuplicated(names(x))) stop("The ", what, " has repeated column names: ", .sr_some(names(x)[duplicated(names(x))]), ".", call. = FALSE);
  x <- x[-1]; rownames(x) <- id;
  if(what == "abundance table") x <- x[!tolower(names(x)) %in% .sr_not_samples];
  if(!ncol(x)) stop("The ", what, " has no sample columns.", call. = FALSE);
  x;
}

# Names at the chosen rank. MetaPhlAn ("|") tables repeat the abundance of each clade at every rank, so only the rows
# that end at the rank are used; a ";" lineage describes one feature, so features of the same name are added.
# A "|" lineage without rank prefixes (Meteor2: msp|kingdom|phylum|class|order|family|genus|species) is one genome
# per row and is read by position: the last field is the species, the field before it the genus.
.sr_pipe_plain <- function(taxa) grepl("|", taxa, fixed = TRUE) & !grepl("(^|\\|)[a-z]__", taxa);
.sr_names_at <- function(taxa, level){
  pre <- if(level == "Species") "s__" else "g__";
  plainpipe <- .sr_pipe_plain(taxa);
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
  out;
}
