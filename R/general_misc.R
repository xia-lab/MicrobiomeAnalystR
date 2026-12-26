##################################################
## R scripts for MicrobiomeAnalyst
## Various utility methods
## Author: Jeff Xia, jeff.xia@mcgill.ca
###################################################

#' Adds an error message
#'@description The error message will be printed in all cases.
#'Used in higher functions.
#'@param msg Error message to print
#'@export
AddErrMsg <- function(msg){
  err.vec <<- c(err.vec, msg);
  message("[ERROR] ", msg);
}

#' Gets the error message
#'@description The error message will be printed in all cases.
#'Used in higher functions.
#'@param msg Error message to print
#'@export
GetErrMsg<-function(){
  return(err.vec);
}

# Plot-data hook. A plotter hands over what its drawing reads (`data`, small, never the mbSetObj), the NAME of the
# Draw<X> function in this package that draws from it alone (`draw`) and that function's other arguments (`args`,
# named). Whoever wants the plot data sets options(ov.plot_data_hook = function(img, data, draw, args) ...); when
# nobody does, or the hook fails, this does nothing -- the package names nothing outside itself.
# `export` (optional): a named list of the data frames / matrices behind the figure, e.g. list(fc = fc_data); the hook keeps each
# as the downloadable <name>_data.csv the figure has always had.
.ov_plot_data <- function(img, data, draw, args = list(), export = NULL) {
  h <- getOption("ov.plot_data_hook")
  if (is.function(h)) tryCatch(if (is.null(export)) h(img, data, draw, args) else h(img, data, draw, args, export), error = function(e) NULL)
  invisible(NULL)
}

GetCurrentMsg <- function(){
    msg <-paste(current.msg, collapse="; ");
    current.msg <<- "";
    return(msg);
}

GetRandomNumbers <- function(){
  rm(.Random.seed);
  runif(1);
  return(.Random.seed[3:626]);
}

# need to obtain the full path to convert (from imagemagik) for cropping images
GetBashFullPath<-function(){
  path <- system("which bash", intern=TRUE);
    
  if(length(path) == 0){
    print("Could not find bash in the PATH!");
    return("NA");
  }
  return(path);
}

# tell if window/mac/unix
GetOS <- function(){
  sysinf <- Sys.info()
  if (!is.null(sysinf)){
    os <- sysinf['sysname']
    if (os == 'Darwin')
      os <- "mac"
  } else { ## mystery machine
    os <- .Platform$OS.type
    if (grepl("^darwin", R.version$os))
      os <- "mac"
    if (grepl("linux-gnu", R.version$os))
      os <- "linux"
  }
  tolower(os)
}

UnzipUploadedFile<-function(zip_file){
    dataName <- unzip(zip_file, list = TRUE)$Name;
    if(length(dataName) > 1){
      # test if "__MACOSX" or ".DS_Store"
      osInx <- grep('MACOSX',dataName,perl=TRUE);
      if(length(osInx) > 0){
        dataName <- dataName[-osInx];
      }
      dsInx <- grep('DS_Store',dataName,perl=TRUE);
      if(length(dsInx) > 0){
        dataName <- dataName[-dsInx];
      }
      if(length(dataName) != 1){
        AddErrMsg("More than one data files found in the zip file.");
        print(dataName);
        return("NA");
      }
    }
    a <- try(unzip(zip_file));
    if(class(a) == "try-error" | length(a)==0){
      AddErrMsg("Failed to unzip the uploaded files!");
      return ("NA");
    }
    return(dataName);
}

# get qualified inx with at least number of replicates
GetDiscreteInx <- function(my.dat, min.rep=2){
  good.inx <- apply(my.dat, 2, function(x){
                    good1.inx <- length(x) > length(unique(x));
                    good2.inx <- min(table(x)) >= min.rep;
                    return (good1.inx & good2.inx);
            });
   return(good.inx);
}

# get columns that are "most likely" continuous values
GetNumbericalInx <- function(my.dat){
  good.inx <- apply(my.dat, 2, function(x){
                return(all(!is.na(as.numeric(as.character(x))))); 
            });
   return(good.inx);
}

###########
# improved list of objects
.ls.objects <- function (pos = 1, pattern, order.by,
                        decreasing=FALSE, head=FALSE, n=5) {
  
  napply <- function(names, fn) sapply(names, function(x)
                                         fn(get(x, pos = pos)))
  names <- ls(pos = pos, pattern = pattern)
  obj.class <- napply(names, function(x) as.character(class(x))[1])
  obj.mode <- napply(names, mode)
  obj.type <- ifelse(is.na(obj.class), obj.mode, obj.class)
  obj.prettysize <- napply(names, function(x) {
                           capture.output(format(utils::object.size(x), units = "auto")) })
  obj.size <- napply(names, object.size)
  obj.dim <- t(napply(names, function(x)
                        as.numeric(dim(x))[1:2]))
  vec <- is.na(obj.dim)[, 1] & (obj.type != "function")
  obj.dim[vec, 1] <- napply(names, length)[vec];

  mbSetObj <- .get.mbSetObj(mbSetObj);
  print(lapply(mbSetObj$dataSet, object.size));
  print(lapply(mbSetObj$analSet, object.size));

  out <- data.frame(obj.type, obj.size, obj.prettysize, obj.dim,check.names=FALSE);
  names(out) <- c("Type", "Size", "PrettySize", "Rows", "Columns")
    
  if (!missing(order.by))
      out <- out[order(out[[order.by]], decreasing=decreasing), ]
  if (head)
      out <- head(out, n)
  out
}

# shorthand
ShowMemoryUse <- function(..., n=20) {
 
  sink(); # make sure print to screen
  print(structure(sum(gc()[, 2]) * 1024^2, class = "object_size"), units = "auto");
  print(sessionInfo());
  print(.ls.objects(..., order.by="Size", decreasing=TRUE, head=TRUE, n=n));
  print(warnings());
}

GetExtendRange<-function(vec, unit=10){
  var.max <- max(vec, na.rm=T);
  var.min <- min(vec, na.rm=T);
  exts <- (var.max - var.min)/unit;
  c(var.min-exts, var.max+exts);
}

ComputeColorGradient <- function(nd.vec, centered=TRUE){
  
  if(sum(nd.vec<0, na.rm=TRUE) > 0){
    centered <- T;
  }else{
    centered <- F;
  }
    
  color <- grDevices::colorRampPalette(c("green", "yellow", "red"))(100);
  breaks <- generate_breaks(nd.vec, length(color), center = centered);
  return(scale_vec_colours(nd.vec, col = color, breaks = breaks));
}


generate_breaks = function(x, n, center = F){
    
  if(center){
    m = max(abs(c(min(x, na.rm = T), max(x, na.rm = T))))
    res = seq(-m, m, length.out = n + 1)
  }else{
        res = seq(min(x, na.rm = T), max(x, na.rm = T), length.out = n + 1)
  }
  return(res)
}

scale_vec_colours = function(x, col = rainbow(10), breaks = NA){
  breaks <- sort(unique(breaks));
  if(length(breaks) < 2) return(rep(col[1], length(x)))
  return(col[as.numeric(cut(x, breaks = breaks, include.lowest = T))])
}

scale_colours = function(mat, col = rainbow(10), breaks = NA){
  mat = as.matrix(mat)
  return(matrix(scale_vec_colours(as.vector(mat), col = col, breaks = breaks), nrow(mat), ncol(mat), dimnames = list(rownames(mat), colnames(mat))))
}

#'Read data table
#'@description Function to read in a data table. First, it will try to use fread, however, it has issues with 
#'some windows 10 files. In such case, use the slower read.table method.
#'@param fileName Input filename
#'@author Jeff Xia\email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
.readDataTable <- function (fileName) {
  dat <- try(data.table::fread(fileName, header=TRUE, check.names=FALSE, blank.lines.skip=TRUE, data.table=FALSE));
 
  if(any(c(class(dat) == "try-error", any(dim(dat) == 0)))){
      print("Using slower file reader ...");
      formatStr <- substr(fileName, nchar(fileName)-2, nchar(fileName))
      if(formatStr == "txt"){
        dat <- try(read.table(fileName, header=TRUE, comment.char = "", check.names=F, as.is=T));
      }else{ # note, read.csv is more than read.table with sep=","
        dat <- try(read.csv(fileName, header=TRUE, comment.char = "", check.names=F, as.is=T));
      }
  }
  # need to remove potential empty columns and rows
  # fread reads ISO dates as dates, which cannot be compared with "": compare them as text
  dat[] <- lapply(dat, function(x) if(inherits(x, c("Date", "POSIXt", "IDate", "ITime"))) as.character(x) else x);
  dat <- dat[!sapply(dat, function(x) all(x == "", na.rm = TRUE) || all(is.na(x)))];
  dat <- dat[!apply(dat, 1, function(x)  all(x == "" | is.na(x))),];
  return(dat);
}

# this is to be validated (data.table), not done yet, very promising need to validate
# https://github.com/joey711/phyloseq/issues/517
fast_tax_glom <- function(physeq, taxrank, NArm=TRUE, bad_empty=c(NA, "", " ", "\t")){

	# Make a vector from the taxonomic data.
	CN  <- which(rank_names(physeq) %in% taxrank);
  tax.lvls <- rank_names(physeq)[1:CN];

	tax <- as(access(physeq, "tax_table"), "matrix")[, CN];
	if(NArm){ # if NArm is TRUE, remove the empty, white-space, NA values from
    keep_species <- names(tax)[ !(tax %in% bad_empty) ]
    physeq <- prune_taxa(keep_species, physeq)
	}

  taxS4_dt <- data.table(physeq@tax_table,keep.rownames = TRUE,key = "rn");
  otuS4_dt <- as.data.table(physeq@otu_table,keep.rownames = TRUE,key = "rn");
  tax_dt  <- as.data.table(lapply(taxS4_dt, unclass));
  otu_dt  <- as.data.table(lapply(otuS4_dt, unclass));
  otu_nms <- setdiff(names(otu_dt), 'rn');
  otab_dt <- merge(otu_dt, tax_dt, by = "rn");

  setkeyv(otab_dt, tax.lvls);
  o_wm <- copy(otab_dt);
  o_wm[, taxa_sums := Reduce(`+`, .SD), .SDc = otu_nms];
  o_wm[, taxa_max   := max(taxa_sums),   by = key(o_wm)];
  o_wm[, c(otu_nms) := lapply(.SD, sum), by = key(o_wm), .SDc = otu_nms];
  o_wm2 <- o_wm[taxa_max == taxa_sums, .SD, .SDc = c('rn')];

        # TODO here to recreate phyloseq

        # now recreate the new phyloseq object
        #physeqNew <- phyloseq(otu_table(countsNew, taxa_are_rows = TRUE),
        #                tax_table(TaxTableNew),
        #                sample_data(physeq));

	# "Empty" the values to the right of the rank, using NA_character_.
	if( CN < length(rank_names(physeqNew)) ){
		badcolumns <- (CN+1):length(rank_names(physeqNew))
		tax_table(physeqNew)[, badcolumns] <- NA_character_
	}
	return(physeqNew)
}

# same as fast_tax_glom_first, but cached, no repeat computing
fast_tax_glom_mem <- function(physeq, taxrank){
   # set up the cache for reuse (i.e updating colors)
   if(!exists("FastTaxGlom_mem")){
        require("memoise");
        FastTaxGlom_mem<<- memoise(fast_tax_glom_first); # the cache will be empty after 5 min
    }
    res <- FastTaxGlom_mem(physeq, taxrank);
    return(res);
}

fast_tax_glom_first <- function(physeq, taxrank){

  # setup data. we are going to glob the OTU table based on the Class Taxonomy
  CN  <- which(rank_names(physeq) %in% taxrank);
  if(length(CN) == 0){
      print("name not in the rank!");
      return(NULL);
  }
  tax <- as(access(physeq, "tax_table"), "matrix")[, 1:CN, drop=FALSE];
  tax <- apply(tax, 1, function(i){paste(i, sep=";_;", collapse=";_;")});

  # using Map-Reduce/vectorized
  otab2 <- data.frame(otu_table(physeq),check.names=FALSE);
  taxdf <- data.frame(tax,check.names=FALSE);
  otab2 <- merge(otab2, taxdf, by = "row.names");
  row.names(otab2) <- otab2$Row.names
  otab2 <- otab2[ , 2:ncol(otab2)]
  otab2 <- condenseOTUs(otab2,"tax");
  otab2<-otu_table(otab2,taxa_are_rows = T);
  colnames(otab2)<-sample_names(physeq);

  # check if this is meaningful 
  if(sum(is.na(otab2))/length(otab2) > 0.7){
    AddErrMsg("More than 70% values are missing at this level!");
    return(NULL);
  }

  if(length(phy_tree(physeq,errorIfNULL = FALSE))==0){
    phy_data<-merge_phyloseq(otab2,tax_table(physeq),sample_data(physeq));
  }else{
    phy_data<-merge_phyloseq(otab2,tax_table(physeq),sample_data(physeq),phy_tree(physeq));
  }
  return(phy_data)
}

#'  Helper Function that will take the OTU Table (as a data.frame())
#'  to which column representing taxa has been added.
#'  There is some munging to handle rownames and
#'  the tax column but the basic idea is there.
# convert tax col to numeric
# needed to allow colSums to work
condenseOTUs <- function(otutable, splitcol) {

  # one group per taxon, in the order of the sorted taxon names
  grp <- as.integer(factor(otutable[[splitcol]]))

  # sum each group's rows in one vectorized pass (rowsum); growing the result with
  # Reduce(rbind) copied it once per group, quadratic in the number of taxa
  counts <- as.matrix(otutable[, colnames(otutable) != splitcol, drop=FALSE])
  storage.mode(counts) <- "double"
  summeddf <- rowsum(counts, grp, reorder = TRUE)

  # rownames: the first OTU of each group
  # this needs to be changed to get most abundant OTU if thats what is used elsewhere
  first <- !duplicated(grp)
  rownames(summeddf) <- rownames(otutable)[first][order(grp[first])]
  summeddf
}

# need to return consistent color assignments for the same taxa
#'@export
GetSeriesColors <- function(taxa=NULL, mbSetObj=NULL){
  if(!exists("pie.cols")){
    InitPieColors();
  }

  if(is.null(taxa)){
    # If mbSetObj not provided, retrieve it from session
    if(is.null(mbSetObj)){
      mbSetObj <- .get.mbSetObj(NA);
    } else {
      mbSetObj <- .get.mbSetObj(mbSetObj);
    }

    # Try to get taxa from mbSetObj
    if(!is.null(mbSetObj$temp$pie$piedata)){
      taxa <- as.character(mbSetObj$temp$pie$piedata$variable);
    } else {
      stop("piedata not found in mbSetObj$temp$pie or global environment.");
    }
  }

  col.len <- length(pie.cols);
  taxa.len <- length(taxa);
  
  while(taxa.len > col.len){
    pie.cols <- c(pie.cols, pie.cols);
    col.len <- length(pie.cols);
  }

  # need to see if already assigned in the previous analysis
  hit.inx <- taxa %in% names(pie.cols);
    
  if(sum(!hit.inx) > 0){
    taxa1 <- taxa[!hit.inx];
    # get unused colors index in the original pie.cols
    hit.inx2 <- which(!(names(pie.cols) %in% taxa));
    # assign them to next in line
    free.inx <- hit.inx2[1:length(taxa1)];
    names(pie.cols)[free.inx] <- taxa1;
  }
    
  pie.cols <<- pie.cols;
  return(paste("#", pie.cols[taxa], sep=""));
}

InitPieColors <- function(){
  pie.cols <- "ff6347,ffff00,ee82ee,f4a460,2e8b57,4682b4,9acd32,ffe4c4,8a2be2,a52a2a,deb887,5f9ea0,7fff00,d2691e,ff7f50,7fffd4,6495ed,fff8dc,dc143c,00ffff,00ff7f,00008b,b8860b,a9a9a9,006400,bdb76b,556b2f,9932cc,e9967a,8fbc8f,483d8b,2f4f4f,00ced1,9400d3,ff1493,00bfff,696969,1e90ff,b22222,fffaf0,228b22,ff00ff,dcdcdc,f8f8ff,ffd700,daa520,808080,008000,adff2f,f0fff0,ff69b4,cd5c5c,4b0082,fffff0,f0e68c,e6e6fa,fff0f5,7cfc00,fffacd,add8e6,f08080,e0ffff,fafad2,d3d3d3,90ee90,ffb6c1,ffa07a,20b2aa,87cefa,778899,b0c4de,ffffe0,00ff00,32cd32,faf0e6,800000,66cdaa,0000cd,ba55d3,9370d8,3cb371,7b68ee,00fa9a,48d1cc,c71585,191970,f5fffa,ffe4e1,ffe4b5,ffdead,fdf5e6,6b8e23,ffa500,ff4500,da70d6,eee8aa,98fb98,afeeee,d87093,ffefd5,ffdab9,cd853f,ffc0cb,dda0dd,b0e0e6,ff0000,bc8f8f,4169e1,8b4513,fa8072,fff5ee,a0522d,c0c0c0,87ceeb,6a5acd,708090,fffafa,d2b48c,008080,d8bfd8,40e0d0,f5deb3,ffffff,f5f5f5";
  pie.cols <- strsplit(pie.cols,",")[[1]];
  names(pie.cols) <- paste("nm", 1:length(pie.cols), sep="");
  pie.cols <<- pie.cols;
}

# utils to remove from
# within, leading and trailing spaces
ClearStrings<-function(query){
  # kill multiple white space
  query <- gsub(" +"," ",query);
  # remove leading and trailing space
  query <- sub("^[[:space:]]*(.*?)[[:space:]]*$", "\\1", query, perl=TRUE);
  return(query);
}

cleanMem <- function() { 
    gc(); 
}

# based on phyloseq post: https://github.com/joey711/shiny-phyloseq/blob/master/panels/paneldoc/Transform.md
clr_transform <- function(x, base=2){
  x <- log((x / gm_mean(x)), base)
  x[!is.finite(x) | is.na(x)] <- 0.0
  return(x)
}

gm_mean <- function(x, na.rm=TRUE){
  # The geometric mean, with some error-protection bits.
  exp(sum(log(x[x > 0 & !is.na(x)]), na.rm=na.rm) / length(x))
}

# generate Latex table
#'@import xtable
GetSigTable<-function(mat, method){
  
  if(!isEmptyMatrix(mat)){ # test if empty
    cap<-"Important features identified by";
    suppressMessages(library(xtable));      
    if(nrow(mat)>50){
      smat<-as.matrix(mat[1:50,]); # only print top 50 if too many
      colnames(smat)<-colnames(mat); # make sure column names are also copied
      mat<-smat;
      cap<-"Top 50 features identified by";
    }
        
    # change the rowname to first column
    col1<-rownames(mat);
    cname<-colnames(mat);
    cname<-c("Features", cname);
    mat<-cbind(col1, mat);
    rownames(mat)<-NULL;
    colnames(mat)<-cname;
    print(xtable(mat, caption=paste(cap, method)), ,caption.placement="top", size="\\scriptsize");
  }else{
    print(paste("No significant features were found using the given threshold for", method));
  }
}

# test if a sig table matrix is empty
isEmptyMatrix<-function(mat){
  if(is.null(mat) | length(mat)==0){
    return(TRUE);
  }
  if(nrow(mat)==0 | ncol(mat)==0){
    return(TRUE);
  }
  if(is.na(mat[1,1])){
    return(TRUE);
  }
  return(FALSE);
}

#######################################
###########Color-palettes##############
#######################################

custom_col42<-  c("#781156","#A51876","#D21E96","#E43FAD","#EA6CC0","#F098D3","#114578","#185EA5","#1E78D2","#3F91E4",
                "#6CABEA","#98C4F0","#117878","#18A5A5","#3FE4E4","#6CEAEA","#98F0F0", "#117845","#18A55E","#1ED278",
                "#3FE491","#6CEAAB","#98F0C4","#787811","#A5A518","#D2D21E","#E4E43F","#EAEA6C","#F0F098","#F7F7C5",
                "#784511","#A55E18","#D2781E","#E4913F","#EAAB6C","#F0C498","#781122","#A5182F","#D21E2C","#E43F5B",
                "#EA6C81","#F098A7");

custom_final28<-c("#771155", "#AA4488", "#EA6CC0", "#CC99BB", "#114477", "#4477AA","#1E78D2", "#77AADD", "#117777",
                "#44AAAA", "#3FE4E4", "#77CCCC", "#117744","#44AA77", "#1ED278", "#88CCAA", "#771122", "#AA4455",
                "#D21E2C","#DD7788","#777711", "#AAAA44", "#D2D21E", "#DDDD77","#774411", "#AA7744", "#D2781E",
                "#DDAA77");

custom_col21<-  c("#771155","#AA4488", "#CC99BB", "#114477", "#4477AA", "#77AADD", "#117777", "#44AAAA", "#77CCCC",
                "#117744", "#44AA77", "#88CCAA", "#777711", "#AAAA44", "#DDDD77", "#774411", "#AA7744", "#DDAA77",
                "#771122", "#AA4455", "#DD7788");
col_vector<-c("#7FC97F","#BEAED4","#FDC086","#FFFF99","#386CB0","#F0027F","#BF5B17","#666666","#A6CEE3","#6A3D9A",
              "#33A02C","#FB9A99","#E31A1C","#FDBF6F","#F781BF","#999999","#66C2A5","#FC8D62","#8DA0CB",
              "#E78AC3","#A6D854","#FFD92F","#E5C494","#B3B3B3","#8DD3C7",
              "#FFFFB3","#BEBADA","#FB8072","#80B1D3","#FDB462","#B3DE69","#FCCDE5","#FFFF99","#FBB4AE","#B3CDE3",
              "#984EA3","#FF7F00","#FFFF33","#CCEBC5","#DECBE4","#FED9A6","#FFFFCC","#E5D8BD","#FDDAEC","#F2F2F2",
              "#B3E2CD","#FDCDAC","#CBD5E8","#F4CAE4","#E6F5C9","#FFF2AE","#F1E2CC","#666666","#1B9E77","#D95F02",
              "#7570B3","#E7298A","#66A61E","#E6AB02","#A6761D","#CCCCCC","#E41A1C","#377EB8","#4DAF4A","#D9D9D9",
              "#BC80BD","#CCEBC5","#FFED6F","#B2DF8A","#FF7F00","#B15928","#CAB2D6","#1F78B4","#A65628");

ComputeColorGradientCorr <- function(nd.vec, centered=TRUE){
  
  if(sum(nd.vec<0, na.rm=TRUE) > 0){
    centered <- T;
  }else{
    centered <- F;
  }
    
  color <- c(grDevices::colorRampPalette(c("#003366", "#add8e6"))(50), grDevices::colorRampPalette(c("#FF9DA6", "#FF7783", "#E32636", "#BD0313"))(50));
  breaks <- generate_breaks(nd.vec, length(color), center = centered);
  return(scale_vec_colours(nd.vec, col = color, breaks = breaks));
}


# utility method to get anova results
.do.anova<- function(cls, data, nonpar){
  if(nonpar){
    anova.res <- apply(as.matrix(data), 2, function(x){kruskal.test(x ~ cls)});
    res <- unlist(lapply(anova.res, function(x) {c(x$statistic, x$p.value)}));
    return(matrix(res, nrow=length(anova.res), byrow=T));
  }else{
    aov.res <- apply(as.matrix(data), 2, function(x){aov(x ~ cls)});
    anova.res <- lapply(aov.res, anova);
    res <- unlist(lapply(anova.res, function(x) { c(x["F value"][1,], x["Pr(>F)"][1,])}));
    return(matrix(res, nrow=length(aov.res), byrow=T));
  }
}

# utility method to get p values
#'@import genefilter
.do.ttests<- function(cls, data, nonpar=F){

  data <- na.omit(data); 
  inx1 <- which(cls==levels(cls)[1]);
  inx2 <- which(cls==levels(cls)[2]); 
  
  if(nonpar){
    my.fun <- function(x){
      tmp <- try(wilcox.test(x[inx1], x[inx2]));
      if(class(tmp) == "try-error") {
        return(c(NA, NA));
      }else{
        return(c(tmp$statistic, tmp$p.value));
      }
    };
  }else{
    my.fun <- function(x) {
      tmp <- try(t.test(x[inx1], x[inx2]));
      if(class(tmp) == "try-error") {
        return(c(NA, NA));
      }else{
        return(c(tmp$statistic, tmp$p.value));
      }
    };
  }
  
  res <- apply(data, 2, my.fun);
  return(t(res));
}

PerformUnivTests <- function(cls, data, nonpar){
    cls <- as.factor(cls);
    if(length(levels(cls)) > 2){
        return(.do.anova(cls, data, nonpar));
    }else{
        return(.do.ttests(cls, data, nonpar));
    }
}

## fast T-tests/F-tests using C++
PerformFastUnivTests <- function(data, cls, var.equal=TRUE,nonpar=F){
    print("Performing fast univariate tests ....");
    # note, feature in rows for gene expression
    data <- as.matrix(data);
    cls <- as.factor(cls);
    # print(cls)

    if(length(levels(cls)) > 2){
        res <- try(rowcolFt(data, cls, var.equal = var.equal));
    }else{
        res <- try(rowcoltt(data, cls,  var.equal, 1L, nonpar));
    }  

    if(class(res) == "try-error") {
        res <- cbind(NA, NA);
    }else{
        res <- cbind(res$statistic, res$p.value);
    }

    return(res);
}

###

# This function allows you to vectorise multiple `if` and `else if`
# statements. It is an R equivalent of the SQL `CASE WHEN` statement
#' https://github.com/s-fleck/lest/tree/master/R
case_when <- function(...) {
  formulas <- list(...)
  n <- length(formulas)
  
  if (n == 0) {
    stop("No cases provided")
  }
  
  query <- vector("list", n)
  value <- vector("list", n)
  
  for (i in seq_len(n)) {
    f <- formulas[[i]]
    if (any(c(!inherits(f, "formula"), length(f) != 3))) {
      stop(sprintf(
        "Case %s (`%s`) must be a two-sided formula, not a %s",
        i,
        deparse_trunc(substitute(list(...))[[i + 1]]),
        typeof(f)
      ))
    }
    
    env <- environment(f)
    query[[i]] <- eval(f[[2]], env)
    
    if (!is.logical(query[[i]])) {
      stop(sprintf(
        "LHS of case %s (%s) must be a logical, not %s",
        i,
        backticks(deparse_trunc(f_lhs(f))),
        typeof(query[[i]])
      ))
    }
    
    value[[i]] <- eval(f[[3]], env)
  }
  
  lhs_lengths <- vapply(query, length, integer(1))
  rhs_lengths <- vapply(value, length, integer(1))
  all_lengths <- unique(c(lhs_lengths, rhs_lengths))
  
  if (length(all_lengths) <= 1) {
    m <- all_lengths[[1]]
  } else {
    non_atomic_lengths <- all_lengths[all_lengths != 1]
    m <- non_atomic_lengths[[1]]
    if (length(non_atomic_lengths) > 1) {
      inconsistent_lengths <- non_atomic_lengths[-1]
      lhs_problems <- lhs_lengths %in% inconsistent_lengths
      rhs_problems <- rhs_lengths %in% inconsistent_lengths
      
      bad_calls(
        formulas[lhs_problems | rhs_problems],
        inconsistent_lengths_message(inconsistent_lengths, m)
      )
    }
  }
  
  out <- value[[1]][rep(NA_integer_, m)]
  replaced <- rep(FALSE, m)
  
  for (i in seq_len(n)) {
    out <- replace_with(out, query[[i]] & !replaced, value[[i]], NULL)
    replaced <- replaced | (query[[i]] & !is.na(query[[i]]))
  }
  
  out
}

replace_with <- function (
  x,
  i,
  val,
  name,
  reason = NULL
){
  if (is.null(val)) {
    return(x)
  }
  
  assert_length_1_or_n(val, length(x), name, reason)
  assert_equal_type(val, x, name)
  assert_equal_class(val, x, name)
  
  i[is.na(i)] <- FALSE
  if (length(val) == 1L) {
    x[i] <- val
  } else {
    x[i] <- val[i]
  }
  x
}

assert_length_1_or_n <- function(
  x,
  n,
  header,
  reason
){
  chk <- check_length_1_or_n(x, n, header, reason)
  
  if (is.null(chk)){
    TRUE
  } else {
    stop(chk)
  }
}

check_length_1_or_n <- function(
  x,
  n,
  header,
  reason
){
  if (length(x) %in% c(1, n)){
    return(NULL)
  }
  
  
  if (is.null(reason))
    reason <- ""
  else
    reason <- paste0(" (", reason, ")")
  
  if (is.null(header))
    header <- ""
  else
    header <- paste0(header, " ")
  
  
  inconsistent_lengths_message(length(x), n, header = header, reason = reason)
}

inconsistent_lengths_message <- function(
  length_is,
  length_should,
  header = "",
  reason = ""
){
  if (length_should == 1) {
    sprintf("%smust be length 1%s, not %s", header, reason, paste(length_is, collapse = ", "))
  } else {
    sprintf("%smust be length %s%s or one, not %s", header, length_should, reason, paste(length_is, collapse = ", "))
  }
}

assert_equal_class <- function(
  x,
  template,
  header
){
  if (!is.object(x)) {
    return(TRUE)
    
  } else if (identical(class(x), class(template))) {
    return(TRUE)
    
  } else {
    
    if (is.null(header))
      header <- ""
    else
      header <- paste0(header, " ")
    
    
    stop(
      sprintf(
        "%smust be %s, not %s",
        header,
        paste(class(template), collapse = "/"),
        paste(class(x), collapse = "/")
      )
    )
  }
}

assert_equal_type <- function(
  x,
  template,
  header
){
  if (identical(typeof(x), typeof(template)))
    return(TRUE)
  
  if (is.null(header))
    header <- ""
  else
    header <- paste0(header, " ")
  
  stop(sprintf("%smust be type %s, not %s", header, typeof(template), typeof(x)))
}

# =============================================================================
# qs read/save/exists wrappers (master session)
# =============================================================================
# Master-session counterparts of the helpers injected into Rserve subprocesses
# below. Many master-session callers invoke these directly, so they must exist
# as top-level definitions — not only inside the RS.eval block (which only
# reaches the subprocess R session).

# An earlier version wrote the original qs format (first bytes 0b 0e 0a 0c); it is read only where the qs package happens to be installed (qs left CRAN on 17 Jan 2026 and does not
# build on R 4.6). Without it: one plain sentence. A file qs2 could not read that is not that format is qs2's to explain.
.ov_qs_old <- function(file, ...) {
  if (!identical(readBin(file, "raw", 4L), as.raw(c(0x0b, 0x0e, 0x0a, 0x0c)))) return(qs2::qs_read(file, ...))
  if (requireNamespace("qs", quietly = TRUE)) return(qs::qread(file, ...))
  stop(basename(file), " was saved by an earlier version, in a format this R cannot read. Reopen the project on the R it was made with and save it again, or run the analysis again.", call. = FALSE)
}
ov_qs_read <- function(file, ...) {
  if (file.exists(file)) {
    r <- try(qs2::qs_read(file, ...), silent = TRUE)
    if (!inherits(r, "try-error")) return(r)
    return(.ov_qs_old(file, ...))
  }
  if (endsWith(tolower(file), ".qs")) {
    v2 <- paste0(substr(file, 1, nchar(file) - 3L), ".qs2")
    if (file.exists(v2)) { r <- try(qs2::qs_read(v2, ...), silent = TRUE); if (!inherits(r, "try-error")) return(r); return(.ov_qs_old(v2, ...)) }
  } else if (endsWith(tolower(file), ".qs2")) {
    v1 <- paste0(substr(file, 1, nchar(file) - 4L), ".qs")
    if (file.exists(v1)) { r <- try(qs2::qs_read(v1, ...), silent = TRUE); if (!inherits(r, "try-error")) return(r); return(.ov_qs_old(v1, ...)) }
  }
  stop("ov_qs_read: neither .qs2 nor .qs found for: ", file, call. = FALSE)
}

ov_qs_save <- function(obj, file, ...) {
  .args <- list(...)
  for (.k in c("preset", "nthreads", "check_hash")) .args[[.k]] <- NULL
  do.call(qs2::qs_save, c(list(object = obj, file = file), .args))
  invisible(file)
}

ov_qs_exists <- function(file) {
  if (file.exists(file)) return(TRUE)
  if (endsWith(tolower(file), ".qs"))  return(file.exists(paste0(substr(file, 1, nchar(file) - 3L), ".qs2")))
  if (endsWith(tolower(file), ".qs2")) return(file.exists(paste0(substr(file, 1, nchar(file) - 4L), ".qs")))
  FALSE
}

# =============================================================================
# RSclient subprocess execution (Rserve fork) — available on all deployments
# =============================================================================
# Backward-compatible alias: external/community callers of the old name still resolve.
run_func_via_rc_microservice <- function(...) run_func_via_microservice(...)

run_func_via_microservice <- function(func, args = list(), timeout_sec = 60, allow_fallback = TRUE) {
  # RSclient has been retired — always run in a fresh callr subprocess (falling
  # back to in-process below); never dispatch to the nested RSclient fork.
  # Run the closure in a fresh, short-lived R process (a microservice), which then exits and reclaims
  # all memory it used plus any packages it attached. Replaces the old nested Rserve-client path, which
  # reliably crashed the worker with "Fatal error: unable to initialize the JIT" (Rserve error 127) —
  # the failure that left count normalization (logcount/RLE/TMM/MORlog) throwing and downstream DE
  # running on raw counts. Falls back to in-process if callr is unavailable or the child errors, so a
  # caller never breaks. `func` is a self-contained closure that exchanges data via ov_qs_* bridge
  # files, so the child only needs those helpers defined; the result travels back through the files.
  if (requireNamespace("callr", quietly = TRUE)) {
    child_failed <- FALSE
    timed_out <- FALSE
    child_err <- NULL
    res <- tryCatch(
      callr::r(
        func = function(func, args) {
          .ov_qs_old <- function(file, ...) { if (!identical(readBin(file, "raw", 4L), as.raw(c(0x0b, 0x0e, 0x0a, 0x0c)))) return(qs2::qs_read(file, ...)); if (requireNamespace("qs", quietly = TRUE)) return(qs::qread(file, ...)); stop(basename(file), " was saved by an earlier version, in a format this R cannot read. Reopen the project on the R it was made with and save it again, or run the analysis again.", call. = FALSE) }
          ov_qs_read <- function(file, ...) {
            if (file.exists(file)) { r <- try(qs2::qs_read(file, ...), silent = TRUE); if (!inherits(r, "try-error")) return(r); return(.ov_qs_old(file, ...)) }
            if (endsWith(tolower(file), ".qs")) { v2 <- paste0(substr(file, 1, nchar(file) - 3L), ".qs2"); if (file.exists(v2)) { r <- try(qs2::qs_read(v2, ...), silent = TRUE); if (!inherits(r, "try-error")) return(r); return(.ov_qs_old(v2, ...)) } }
            else if (endsWith(tolower(file), ".qs2")) { v1 <- paste0(substr(file, 1, nchar(file) - 4L), ".qs"); if (file.exists(v1)) { r <- try(qs2::qs_read(v1, ...), silent = TRUE); if (!inherits(r, "try-error")) return(r); return(.ov_qs_old(v1, ...)) } }
            stop("ov_qs_read: neither .qs2 nor .qs found for: ", file, call. = FALSE)
          }
          ov_qs_save <- function(obj, file, ...) { .a <- list(...); for (.k in c("preset", "nthreads", "check_hash")) .a[[.k]] <- NULL; do.call(qs2::qs_save, c(list(object = obj, file = file), .a)); invisible(file) }
          ov_qs_exists <- function(file) { if (file.exists(file)) return(TRUE); if (endsWith(tolower(file), ".qs")) return(file.exists(paste0(substr(file, 1, nchar(file) - 3L), ".qs2"))); if (endsWith(tolower(file), ".qs2")) return(file.exists(paste0(substr(file, 1, nchar(file) - 4L), ".qs"))); FALSE }
          assign("ov_qs_read", ov_qs_read, globalenv()); assign("ov_qs_save", ov_qs_save, globalenv()); assign("ov_qs_exists", ov_qs_exists, globalenv())
          do.call(func, args)
        },
        args = list(func = func, args = args), timeout = timeout_sec, show = FALSE,
        # supervise: the child dies with this process. callr enforces the timeout from here, so a child left behind when this
        # process is killed would run without any limit.
        supervise = TRUE
      ),
      error = function(e) {
        if (inherits(e, "callr_timeout_error")) {
          # A job that ran out of time is not run again in-process: setTimeLimit cannot stop C code (dist, hclust, BLAS),
          # so it would run without a limit inside this process. The caller sees no result, as for any failed child.
          message("[rc_microservice] child stopped after ", timeout_sec, " s; not run again in-process")
          timed_out <<- TRUE
          return(NULL)
        }
        child_err <<- conditionMessage(e)
        message("[rc_microservice] child failed (", child_err, ")", if (allow_fallback) "; running in-process" else "")
        child_failed <<- TRUE; NULL })
    if (timed_out) return(if (allow_fallback) invisible(NULL) else list(success = FALSE, message = paste0("the analysis ran longer than ", timeout_sec, " s and was stopped")))
    if (!child_failed) return(res)
    # Heavy fits (e.g. ANCOM-BC2) must not fall back: in-process they load their dependencies into the
    # session's Rserve worker and leave it holding GBs, which _clean_jobs.sh then kills (session lost).
    if (!allow_fallback) return(list(success = FALSE, message = paste("the analysis subprocess failed:", child_err)))
  } else if (!allow_fallback) {
    return(list(success = FALSE, message = "the callr package is not installed on this server"))
  }
  # Fallback: run in-process (correct result; no separate-process memory reclaim).
  setTimeLimit(elapsed = timeout_sec, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
  invisible(do.call(func, args))
}


# A new file name for passing data to a subprocess. All Rserve sessions share one tempdir(), and set.seed() in the
# analyses makes sample() return the same letters in each of them, so a random name could belong to two users at
# once. The process id keeps the sessions apart and the counter the calls within one; no random number is drawn.
.bridge_file <- local({
  n <- 0L
  function(dir = tempdir()) {
    n <<- n + 1L
    file.path(dir, paste0("bridge_", Sys.getpid(), "_", format(as.numeric(Sys.time()) * 1000, digits = 15, scientific = FALSE), "_", n, "_in.qs"))
  }
})

rsclient_isolated_exec <- function(func_body, input_data, packages = character(0),
                                   timeout = 180, output_type = "qs", allow_fallback = TRUE) {
  bridge_tmp <- file.path(tempdir(), "rsclient_bridge")
  if (!dir.exists(bridge_tmp)) dir.create(bridge_tmp, recursive = TRUE)
  input_path <- .bridge_file(bridge_tmp)
  output_path <- sub("_in.qs$", "_out.qs", input_path)
  ov_qs_save(input_data, input_path, preset = "fast"); Sys.sleep(0.02)
  on.exit({ for (p in c(input_path, output_path)) if (file.exists(p)) unlink(p) }, add = TRUE)
  result <- run_func_via_microservice(
    func = function(input_path, output_path, func_body, pkgs) {
      tryCatch({
        for (pkg in pkgs) suppressPackageStartupMessages(library(pkg, character.only = TRUE))
        res <- func_body(ov_qs_read(input_path))
        ov_qs_save(res, output_path, preset = "fast"); Sys.sleep(0.02)
        list(success = TRUE)
      }, error = function(e) list(success = FALSE, message = e$message))
    },
    args = list(input_path = input_path, output_path = output_path,
                func_body = func_body, pkgs = packages),
    timeout_sec = timeout, allow_fallback = allow_fallback)
  if (file.exists(output_path)) return(ov_qs_read(output_path))  # bridge-file existence = success (callr returns NULL)
  msg <- if (!is.null(result$message)) result$message else "RSclient subprocess failed"
  message("[rsclient_isolated_exec] ", msg)
  return(list(success = FALSE, message = msg))
}

# Closure executor — always forks via RSclient (available on all deployments)
.perform.computing <- function(){
  run_func_via_microservice(
    func = function(wd) {
      setwd(wd)
      dat.in <- ov_qs_read("dat.in.qs")
      dat.in$my.res <- dat.in$my.fun()
      ov_qs_save(dat.in, file = "dat.in.qs")
    },
    args = list(wd = getwd()),
    timeout_sec = 300
  )
}


# Round numerics on CSV export. A double carries ~15 significant digits; for normalized
# intensities, log-CPM and p-values that is roughly ten digits of arithmetic noise, and it
# dominates the file: a 16354 x 134 normalized matrix wrote 37.6 MB, 58% of which was
# trailing digits. Applied per COLUMN, never to a whole data.frame -- signif() over a
# character column errors -- and only to doubles, so integer counts and IDs stay exact.
# Digits come from an option so the precision can be tuned without editing every package:
#   options(ov.csv.signif = 8)   # more precision
#   options(ov.csv.signif = 0)   # disable, write full precision
# Any failure returns the input untouched: rounding must never be able to break a write.
.ov_signif_cols <- function(dat, digits = getOption("ov.csv.signif", 6)) {
    tryCatch({
        if (is.null(dat)) return(dat);
        if (is.null(digits) || !is.numeric(digits) || length(digits) != 1 ||
            is.na(digits) || digits <= 0) return(dat);
        if (is.matrix(dat)) {
            if (is.double(dat)) dat <- signif(dat, digits);
            return(dat);
        }
        if (is.data.frame(dat)) {
            for (.j in seq_along(dat)) {
                if (is.double(dat[[.j]])) dat[[.j]] <- signif(dat[[.j]], digits);
            }
        }
        dat;
    }, error = function(e) dat);
}

fast.write <- function(dat, file, row.names=TRUE, quote="auto"){
    dat <- .ov_signif_cols(dat);

    tryCatch(
        {
            if(is.data.frame(dat)){
                data.table::fwrite(dat, file, row.names=row.names);
            }else{
                write.csv(dat, file, row.names=row.names); 
            }
        }, error=function(e){
            print(e);
            write.csv(dat, file, row.names=row.names);   
        }, warning=function(w){
            print(w);
            write.csv(dat, file, row.names=row.names); 
        });
            
}

rowcolFt =  function(x, fac, var.equal, which = 1L) {
  
  if(!(which %in% c(1L, 2L)))
    stop(sQuote("which"), " must be 1L or 2L.")
  
  if(which==2L)
    x = t(x)

  if (typeof(x) == "integer")
      x[] <- as.numeric(x)

  sqr = function(x) x*x
  
  if(length(fac)==nrow(x)){
    x <- t(x)
  }

  stopifnot(length(fac)==ncol(x), is.factor(fac), is.matrix(x))
  x   <- x[,!is.na(fac), drop=FALSE]
  fac <- fac[!is.na(fac)]

  ## Number of levels (groups)
  k <- nlevels(fac)

  ## xm: a nrow(x) x nlevels(fac) matrix with the means of each factor
  ## level
  xm <- matrix(
     sapply(levels(fac), function(fl) rowMeans(x[,which(fac==fl), drop=FALSE])),
     nrow = nrow(x),
     ncol = nlevels(fac))

  ## x1: a matrix of group means, with as many rows as x, columns correspond to groups 
  x1 <- xm[,fac, drop=FALSE]

  ## degree of freedom 1
  dff    <- k - 1

  if(var.equal){
    ## x0: a matrix of same size as x with overall means
    x0 <- matrix(rowMeans(x), ncol=ncol(x), nrow=nrow(x))
  
    ## degree of freedom 2
    dfr    <- ncol(x) - dff - 1

    ## mean sum of squares
    mssf   <- rowSums(sqr(x1 - x0)) / dff
    mssr   <- rowSums(sqr( x - x1)) / dfr

    ## F statistic
    fstat  <- mssf/mssr

  } else{

    ## a nrow(x) x nlevels(fac) matrix with the group size  of each factor
    ## level
    ni <- t(matrix(tapply(fac,fac,length),ncol=nrow(x),nrow=k))

    ## wi: a nrow(x) x nlevels(fac) matrix with the variance * group size of each factor
    ## level
    sss <- sqr(x-x1)
    x5 <- matrix(
       sapply(levels(fac), function(fl) rowSums(sss[,which(fac==fl), drop=FALSE])),
       nrow = nrow(sss),
       ncol = nlevels(fac))          
    wi <- ni*(ni-1) /x5

    ## u : Sum of wi
    u  <- rowSums(wi)

    ## F statistic
    MR <- rowSums(sqr((1 - wi/u)) * 1/(ni-1))*1/(sqr(k)-1)
    fsno <- 1/dff * rowSums(sqr(xm - rowSums(wi*xm)/u) * wi)
    fsdeno <- 1+ 2* (k-2)*MR
    fstat <- fsno/fsdeno

    ## degree of freedom 2: Vector with length nrow(x)
    dfr <- 1/(3 * MR)
  
  }
  
  res = data.frame(statistic = fstat,
                   p.value   = pf(fstat, dff, dfr, lower.tail=FALSE),
                   row.names = rownames(x),check.names=FALSE)

  attr(res, "df") = c(dff=dff, dfr=dfr)
  return(res)
}

rowcoltt =  function(x, fac, tstatOnly, which, na.rm) {
 
  f = checkfac(fac)
  if (any(c((f$nrgrp > 2), (f$nrgrp <= 0))))
    stop("Number of groups is ", f$nrgrp, ", but must be >0 and <=2 for 'rowttests'.")

  if (typeof(x) == "integer")
      x[] <- as.numeric(x)

  cc = .rowcolttests(x, f$fac, f$nrgrp, which, na.rm)
    
  res = data.frame(statistic = cc$statistic,
                   dm        = cc$dm,
                   row.names = dimnames(x)[[which]],check.names=FALSE)

  if (!tstatOnly)
    res = cbind(res, p.value = 2*pt(abs(res$statistic), cc$df, lower.tail=FALSE))

  attr(res, "df") = cc$df    
  return(res)
}

## rowcoltt() and checkfac() follow genefilter (W. Huber, Artistic-2.0), whose compiled routine this
## package no longer carries. .rowcolttests() gives the same numbers in vectorised base R: the one- or
## two-sample (pooled variance) t statistic, mean difference and degrees of freedom of every row
## (which = 1) or column (which = 2) of x. 'fac' holds 0/1, NA leaves a sample out; with na.rm = TRUE an
## NA value is left out of its test (a NaN is not an NA: it is kept and makes the statistic NaN), and a
## test with an empty group is NA throughout.
.rowcolttests = function(x, fac, nrgrp, which, na.rm) {
  if (!is.matrix(x) || !is.double(x))
    stop("Invalid argument 'x': must be a real matrix.")
  if (!is.logical(na.rm) || length(na.rm) != 1L || is.na(na.rm))
    stop("'na.rm' must be TRUE or FALSE")
  xm <- if (which == 2L) t(x) else x
  if (length(fac) != ncol(xm))
    stop(sprintf("length(fac)=%d, %s(x)=%d, should be the same.", length(fac),
                 if (which == 2L) "nrow" else "ncol", ncol(xm)))
  grp <- function(g) {                       # n, mean and sum of squares about the mean, per test
    m <- xm[, which(fac == g), drop = FALSE]
    gone <- if (na.rm) is.na(m) & !is.nan(m) else matrix(FALSE, nrow(m), ncol(m))
    n <- ncol(m) - rowSums(gone)
    mu <- rowSums(replace(m, gone, 0)) / n
    list(n = n, mean = mu, ss = rowSums(replace((m - mu)^2, gone, 0)))
  }
  g0 <- grp(0L)
  if (nrgrp == 1L) {
    df <- g0$n - 1
    dm <- g0$mean
    stat <- sqrt(df * g0$n) * dm / sqrt(g0$ss)
    none <- g0$n == 0
  } else {
    g1 <- grp(1L)
    df <- g0$n + g1$n - 2
    dm <- g0$mean - g1$mean
    stat <- sqrt(df * g0$n * g1$n / (g0$n + g1$n)) * dm / sqrt(g0$ss + g1$ss)
    none <- g0$n == 0 | g1$n == 0
  }
  df[none] <- dm[none] <- stat[none] <- NA_real_
  list(statistic = as.numeric(stat), dm = as.numeric(dm), df = as.numeric(df))
}

checkfac = function(fac) {

  if(is.numeric(fac)) {
    nrgrp = as.integer(max(fac, na.rm=TRUE)+1)
    fac   = as.integer(fac)
  }
  ## this must precede the factor test
  if(is.character(fac))
    fac = factor(fac)

  if (is.factor(fac)) {
    nrgrp = nlevels(fac)
    fac   = as.integer(as.integer(fac)-1)
  } 
  if(!is.integer(fac))
    stop("'fac' must be factor, character, numeric, or integer.")
  
  if(any(fac<0, na.rm=TRUE))
    stop("'fac' must not be negative.")
    
  return(list(fac=fac, nrgrp=nrgrp))
}

# Text to numbers. A number written with thousands separators ("1,522", as Excel exports a formatted cell)
# is that number, not a missing value; any other text is NA, as with as.numeric.
.text.to.number <- function(x){
  if(is.factor(x)){
    x <- as.character(x);
  }
  if(is.character(x)){
    inx <- grepl("^\\s*[+-]?[1-9][0-9]{0,2}(,[0-9]{3})+(\\.[0-9]+)?\\s*$", x);
    x[inx] <- gsub(",", "", x[inx], fixed=TRUE);
  }
  return(as.numeric(x));
}

# obtain a numeric matrix, exclude comments if any
.to.numeric.mat <- function(dat1){
  # now remove all comments in dat1
  # assign rownames after covert to matrix as data.frame does not allow duplicate names
  comments.inx <- grep("^#", dat1[,1]);
  if(sum(comments.inx) > 0){
    row.nms <- dat1[-comments.inx,1];
    dat1 <- dat1[-comments.inx,-1];
  }else{
    row.nms <- dat1[,1];
    dat1 <- dat1[,-1];
  }
  dimensions <- dim(dat1)
  col.nms <- colnames(dat1)
  dat1 <- sapply(dat1, .text.to.number);
  dat1 <- matrix(data=dat1, ncol=dimensions[2], nrow=dimensions[1])
  rownames(dat1) <- row.nms;
  colnames(dat1) <- col.nms;
  return(dat1);
}

# for scatter
gg_color_hue_scatter <- function(grp.num, type="green", filenm=NULL) {
  grp.num <- as.numeric(grp.num)
    if(type == "green"){
    pal18 <- c("#e6194B", "#3cb44b", "#4363d8", "#ffff00", "#f032e6", "#ffe119", "#911eb4", "#f58231", "#bfef45", "#fabebe", "#469990", "#e6beff", "#9A6324", "#800000", "#aaffc3", "#808000", "#ffd8b1", "#000075");
    }else{
    pal18 <- c( "#4363d8","#e6194B" , "#3cb44b", "#f032e6", "#ffe119", "#e6194B", "#f58231", "#bfef45", "#fabebe", "#469990", "#e6beff", "#9A6324", "#800000", "#aaffc3", "#808000", "#ffd8b1", "#42d4f4","#000075", "#ff4500");
    }
if(grp.num <= 18){ # update color and respect default
    colArr <- pal18[1:grp.num];
  }else{
    colArr <- colorRampPalette(pal18)(grp.num);
  }
  if(is.null(filenm)){
    return(colArr);
  }else{
    require(RJSONIO)
    sink(filenm);
    cat(toJSON(colArr));
    sink();
    return(filenm);
  }
}


.load.scripts.on.demand <- function(fileName=""){
    complete.path <- paste0(rpath, "rscripts/MicrobiomeAnalystR/R/", fileName);
    r.path <- sub("\\.Rc$", ".R", complete.path);
    if (file.exists(r.path)) {
      source(r.path, local = FALSE);
    } else {
      warning(paste("Script not found:", r.path));
    }
}

SetCurrentMetaData <- function(meta.data, type){
  current.proc$analysisVar<<- meta.data
  selected.meta.data <<- meta.data
  enrich.type <<- type;
}

AutoScale <- function(data){apply(data, 2, function(x){
    (x - mean(x))/sd(x, na.rm=T);
  });
}

#' Validate data before rarefaction
#' @description Checks if data is suitable for rarefaction (requires count data).
#' Handles three cases: integer counts (pass), estimated counts with fractions (round),
#' and normalized continuous data (reject).
#' @param data Matrix of abundance data
#' @return Data matrix (possibly rounded) or NULL if data is unsuitable
#' @export
ValidateRarefactionData <- function(data){
  tol <- 1e-5
  is_fractional <- any(abs(data - round(data)) > tol, na.rm = TRUE)
  if(is_fractional){
    if(mean(data, na.rm = TRUE) < 1){
      AddErrMsg("Rarefaction can only be applied to raw or estimated count data. Your data appears to be normalized (values < 1).")
      return(NULL)
    } else {
      data <- round(data)
      current.msg <<- c(current.msg, "Note: Fractional counts detected. Values have been rounded to the nearest integer to allow for rarefaction.")
    }
  }
  return(data)
}

#univ/metagenome/rnaseq/lefse/maaslin/list/global
GetKeggProjectionType <- function(mbSetObj=NA){
    mbSetObj <- .get.mbSetObj(mbSetObj);
    if(is.null(mbSetObj$paramSet$koProj.type)){
        res <- "global";
    }else{
        res <- mbSetObj$paramSet$koProj.type;
    }
    #print(res);
    return(res);
}

SetParam<- function(mbSetObj=NA, paramName, value){
    mbSetObj <- .get.mbSetObj(mbSetObj);
    mbSetObj$paramSet[[paramName]] <- value;
    .set.mbSetObj(mbSetObj);
}

#either mmp or sdp;
recordEnrTable <- function(mbSetObj, vis.type, dataTable, library, algo, mset=NA,hits.query=NA,setids=NA){
        # Resolve the public-web "NA" sentinel to the global mbSet — every
        # other mutator in the codebase does this first; without it
        # mbSetObj$imgSet errors with "$ operator is invalid for atomic
        # vectors" when callers pass NA (e.g. PerformKOEnrichAnalysis_List
        # in utils_sdp.R, .run.global.enrich, etc.).
        mbSetObj <- .get.mbSetObj(mbSetObj);
       # vis.type <- mbSetObj$paramSet$koProj.type;
        if(is.null(mbSetObj$imgSet$enrTables)){
            mbSetObj$imgSet$enrTables <- list();
        }
        #print("recordEnr");
        #print(vis.type);
        mbSetObj$imgSet$enrTables[[vis.type]] <- list();
        mbSetObj$imgSet$enrTables[[vis.type]]$table <- dataTable;
        mbSetObj$imgSet$enrTables[[vis.type]]$library <- library;
        mbSetObj$imgSet$enrTables[[vis.type]]$algo <- algo;
        mbSetObj$imgSet$enrTables[[vis.type]]$current.mset <- mset;
        mbSetObj$imgSet$enrTables[[vis.type]]$hits.query <- hits.query;
        mbSetObj$imgSet$enrTables[[vis.type]]$current.setids <- setids;

        .set.mbSetObj(mbSetObj);
        return(mbSetObj);
}

rescale2NewRange <- function(qvec, new_min, new_max) {
  # Print the first few elements of qvec
  #print(head(qvec))
  
  # Replace zeros with ones
  qvec = replace(qvec, qvec == 0, 1)
  
  # Find the minimum value in qvec, excluding NA values
  min_value <- min(qvec, na.rm = TRUE)
  
  # Replace NA values with the minimum value
  qvec[is.na(qvec)] <- min_value
  
  # Recalculate the minimum and maximum values after replacing NAs
  q_min <- min(qvec, na.rm = TRUE)
  q_max <- max(qvec, na.rm = TRUE)
  
  # Print the max and min values
  print(q_max)
  print(q_min)
  
  # Initialize new_vec
  new_vec <- numeric(length(qvec))
  
  # Handle the case where all qvec values are the same
  if(q_max == q_min) {
    # If all values in qvec are the same, set them all to the midpoint of the new range
    new_vec <- rep((new_max + new_min) / 2, length(qvec))
  } else {
    # Calculate the scale and offset for the new range
    coef_a <- (new_max - new_min) / (q_max - q_min)
    const_b <- new_max - coef_a * q_max
    # Apply the transformation to qvec
    new_vec <- coef_a * qvec + const_b
  }
  
  # Return the rescaled vector
  return(new_vec)
}

# for 3D ellipsoid — rgl quarantined, run in subprocess for memory control
ComputeEncasing <- function(filenm, type, names.vec, level=0.95, omics="NA"){
  tryCatch({
    level <- as.numeric(level)
    names = strsplit(names.vec, "; ")[[1]]

    if (!file.exists("pos.xyz.qs")) {
      sink(filenm); cat("{}"); sink()
      return(filenm)
    }
    pos.xyz <- ov_qs_read("pos.xyz.qs")
    inx = rownames(pos.xyz) %in% names
    coords = as.matrix(pos.xyz[inx, c(1:3)])

    if (nrow(coords) < 4) {
      sink(filenm); cat(RJSONIO::toJSON(list())); sink()
      return(filenm)
    }

    mesh <- rsclient_isolated_exec(
      func_body = function(input_data) {
        Sys.setenv(RGL_USE_NULL = TRUE)
        pos <- cov(input_data$coords, y = NULL, use = "everything")
        center <- colMeans(input_data$coords)
        t_val <- sqrt(qchisq(input_data$level, 3))
        mesh <- list()
        mesh[[1]] <- rgl::ellipse3d(x = as.matrix(pos), centre = center, t = t_val)
        mesh
      },
      input_data = list(coords = coords, level = level),
      packages = c("rgl", "qs2"),
      timeout = 120,
      output_type = "qs"
    )

    if (!is.list(mesh) || !isFALSE(mesh$success)) {
      sink(filenm); cat(RJSONIO::toJSON(mesh)); sink()
    }
  }, error = function(e) {
    message("[ComputeEncasing] ", e$message)
    sink(filenm); cat("{}"); sink()
  })
  return(filenm)
}

AddFeatureToReport <- function(mbSetObj=NA, id, imgName){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  if (is.null(mbSetObj$imgSet$featureList)) {
    mbSetObj$imgSet$featureList <- list();
  }
  mbSetObj$imgSet$featureList[[id]] <- imgName; 
  return(.set.mbSetObj(mbSetObj));
}

setResourceDir <- function(path){
  # Normalise to exactly one trailing slash: paste0(rpath, "rscripts/...") calls
  # (the .so + on-demand script loads) assume it; an absolute path arrives without
  # one and would build ".../resourcesrscripts/...".
  rpath <<- paste0(sub("/+$", "", path), "/");
  # Every libs/ read goes through .get.mb.lib.path (general_io.R), which reads rpath at each
  # call: nothing derived from rpath is kept here to go stale. (lib.path.mmp used to be such a
  # variable, computed once at source time; an AI-orchestrated MMP run failed on its old
  # relative value, 17 Sep 2026.)
}

CheckResTableExists <- function(mbSetObj = NA, type) {
  mbSetObj <- .get.mbSetObj(mbSetObj)
  
  # Default to 1 (exists), but change to 0 if missing
  res <- 1
  
  # Check different types
  if (type == "correlation") {
    res <- ifelse(is.null(mbSetObj$analSet$resTable.cor), 0, 1)
    
  } else if (type == "pairAlphaDiv") {
    res <- ifelse(is.null(mbSetObj$analSet$alpha.stat.pair), 0, 1)
    
  } else if (type == "pairPermanova") {
    res <- ifelse(is.null(mbSetObj$analSet$beta.stat.pair), 0, 1)
    
  } else if (type == "lefse") {
    res <- ifelse(is.null(mbSetObj$analSet$lefse$resTable), 0, 1)
    
  } else if (type == "maaslin") {
    if(mbSetObj$module.type == "mmp"){
        res <- ifelse(is.null(mbSetObj$analSet$maaslin), 0, 1)
    }else{
        res <- ifelse(is.null(mbSetObj$analSet$cov$resTable), 0, 1)
    }
  } else if (type %in% c("EdgeR", "DESeq2")) {
    res <- ifelse(
      !is.null(mbSetObj$analSet$rnaseq$resTable) && 
      !is.null(mbSetObj$paramSet$rnaseq) &&
      mbSetObj$paramSet$rnaseq$method == type, 1, 0
    )
    
  } else if (type %in% c("nonpar", "tt")) {
    res <- ifelse(
      !is.null(mbSetObj$analSet$univar$resTable) && 
      !is.null(mbSetObj$paramSet$univar) &&
      mbSetObj$paramSet$univar$method == type, 1, 0
    )
    
  } else if (type %in% c("zigfit", "ffm")) {
    res <- ifelse(
      !is.null(mbSetObj$analSet$metagenoseq$resTable) && 
      !is.null(mbSetObj$paramSet$metagenoseq) &&
      mbSetObj$paramSet$metagenoseq$method == type, 1, 0
    )
  }else if (type == "koEnr") {
    vis.type <- "global";
    res.mat <- mbSetObj$imgSet$enrTables[[vis.type]]$table;
    res <- ifelse(is.null(res.mat), 0, 1)


  }else if (type %in% c("mmp_ko", "mmp_metabolite", "mmp_otu", "mmp",
                         "mmp_mic", "mmp_met")) {
    # mmp_mic / mmp_met are the keys that mmp_utils.R's
    # .finalize.global.ko.res and .finalize.global.met.res actually
    # write to enrTables (KO/microbiome and metabolite enrichment
    # respectively). The Rmarkdown report reads from these same keys.
    # Adding them here lets the Result Dashboard populate matching
    # resTableStore entries so the same tables appear in both views.
    res.mat <- mbSetObj$imgSet$enrTables[[type]]$table;
    res <- ifelse(is.null(res.mat), 0, 1)
  }else if (type == "list") {
    res.mat <- mbSetObj$imgSet$enrTables[["list"]]$table;
    res <- ifelse(is.null(res.mat), 0, 1)
    
  }else if (type == "tsea") {
    res <- ifelse(is.null(mbSetObj$analSet$ora.mat), 0, 1);
  } else if (type == "rawOutput") {
    res <- ifelse(is.null(mbSetObj$dataSet$rawOutput), 0, 1);
  }else if (type == "rawOutputMeta") {
    res <- ifelse(is.null(mbSetObj$dataSet$rawOutputMeta), 0, 1);
  }else if (type == "rf") {
    res <- ifelse(is.null(mbSetObj$analSet$rf.sigmat), 0, 1)
    
  }else if (type == "metaAlpha") {
    res <- ifelse(is.null(mbSetObj$analSet$alpha.summary), 0, 1)
    
  }else if (type == "metaBeta") {
    res <- ifelse(is.null(mbSetObj$analSet$beta.summary), 0, 1)
    
  }else if (type == "metaMarker") {
    analSet <- readSet(analSet, "analSet");
    res <- ifelse(is.null(analSet$meta.mat.all), 0, 1)
  } 
  
  return(res)
}
      
SetCurrentResTable <- function(mbSetObj = NA, type) {
  mbSetObj <- .get.mbSetObj(mbSetObj)
  
  if (type == "correlation") {
    mbSetObj$analSet$resTable <- apply_signif_df(mbSetObj$analSet$resTable.cor)
    
  } else if (type == "pairAlphaDiv") {
    mbSetObj$analSet$resTable <- apply_signif_df(mbSetObj$analSet$alpha.stat.pair)
    
  } else if (type == "pairPermanova") {
    mbSetObj$analSet$resTable <- apply_signif_df(mbSetObj$analSet$beta.stat.pair)
    
  } else if (type == "lefse") {
    mbSetObj$analSet$resTable <- apply_signif_df(mbSetObj$analSet$lefse$resTable)
    
  } else if (type == "maaslin") {
    if(mbSetObj$module.type == "mmp"){
        mbSetObj$analSet$resTable <- apply_signif_df(mbSetObj$analSet$maaslin$resTable)
    }else{
        mbSetObj$analSet$resTable <- apply_signif_df(mbSetObj$analSet$cov$resTable)
    }
    
  } else if (type %in% c("EdgeR", "DESeq2")) {
    if (!is.null(mbSetObj$analSet$rnaseq$resTable) &&
        !is.null(mbSetObj$paramSet$rnaseq) &&
        mbSetObj$paramSet$rnaseq$method == type) {
      mbSetObj$analSet$resTable <- apply_signif_df(mbSetObj$analSet$rnaseq$resTable)
    } else {
      #mbSetObj$analSet$resTable <- NULL
    }
    
  } else if (type %in% c("nonpar", "tt")) {
    if (!is.null(mbSetObj$analSet$univar$resTable) &&
        !is.null(mbSetObj$paramSet$univar) &&
        mbSetObj$paramSet$univar$method == type) {
      mbSetObj$analSet$resTable <- apply_signif_df(mbSetObj$analSet$univar$resTable)
    } else {
      #mbSetObj$analSet$resTable <- NULL
    }
    
  } else if (type %in% c("zigfit", "ffm")) {
    if (!is.null(mbSetObj$analSet$metagenoseq$resTable) &&
        !is.null(mbSetObj$paramSet$metagenoseq) &&
        mbSetObj$paramSet$metagenoseq$method == type) {
      mbSetObj$analSet$resTable <- apply_signif_df(mbSetObj$analSet$metagenoseq$resTable)
    } else {
      #mbSetObj$analSet$resTable <- NULL
    }
  } else if (type == "rawOutput") {
    mbSetObj$analSet$resTable <- apply_signif_df(mbSetObj$dataSet$rawOutput);
  }else if (type == "rawOutputMeta") {
    mbSetObj$analSet$resTable <- apply_signif_df(mbSetObj$dataSet$rawOutputMeta);
  }else if (type == "rf") {
    mbSetObj$analSet$resTable <- signif(mbSetObj$analSet$rf.sigmat, 5);
  }else if (type %in% c("mmp_ko", "mmp_metabolite", "mmp_otu", "mmp",
                         "mmp_mic", "mmp_met")) {
    # See CheckResTableExists comment — mmp_mic / mmp_met are the keys
    # the MMP pipeline writes for KO/microbiome and metabolite
    # enrichment tables.
    mbSetObj$analSet$resTable <- apply_signif_df(mbSetObj$imgSet$enrTables[[type]]$table, 5);
  } else {
    stop("Invalid type provided")
  }
  return(.set.mbSetObj(mbSetObj));
}


GetHTMLPathSet <- function(type, setNm){
  mbSetObj <- .get.mbSetObj(mbSetObj)

  imgSet <- mbSetObj$imgSet;
  current.mset <- imgSet$enrTables[[type]]$current.mset;
  hits.query <- imgSet$enrTables[[type]]$hits.query;
  set <- current.mset[[setNm]]; 
  
  #set <- cur.setids[[setNm]];
  
  hits <- hits.query
  
  # highlighting with different colors
  red.inx <- which(set %in% hits[[setNm]]);
  
  # use actual cmpd names
  #nms <- names(set);
  nms <- set;
  nms[red.inx] <- paste("<font color=\"red\">", "<b>", nms[red.inx], "</b>", "</font>",sep="");

  return(cbind(setNm, paste(unique(nms), collapse="; ")));
}

apply_signif_df <- function(df, digits = 5) {
  df[] <- lapply(df, function(col) {
    if (is.numeric(col)) {
      signif(col, digits)
    } else {
      col  # Keep character and other non-numeric columns unchanged
    }
  })
  return(df)
}

PopulateRawOutput <- function(mbSetObj = NA, dataName = "microbiomeAnalyst_16s_abund.txt", metaName = "microbiomeAnalyst_16s_meta.txt") {
  
  mbSetObj <- .get.mbSetObj(mbSetObj)
  
  if (!file.exists(dataName)) {
    cat("Error: Data file not found:", dataName, "\n")
    return(0)
  }
  
  if (!file.exists(metaName)) {
    cat("Error: Metadata file not found:", metaName, "\n")
    return(0)
  }
  
  otu_table <- read.table(dataName, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE, comment.char = "")
  meta_data <- read.table(metaName, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE, comment.char = "")
  
  if (colnames(otu_table)[1] == "#NAME") {
    colnames(otu_table)[1] <- "SampleID"
  }
  
  if (colnames(meta_data)[1] == "#NAME") {
    colnames(meta_data)[1] <- "SampleID"
  }
  
  if (any(duplicated(otu_table[, 1]))) {
    otu_table[, 1] <- make.unique(as.character(otu_table[, 1]))
  }
  rownames(otu_table) <- otu_table[, 1]
  otu_table <- otu_table[, -1, drop = FALSE]
  
  if (any(duplicated(meta_data[, 1]))) {
    meta_data[, 1] <- make.unique(as.character(meta_data[, 1]))
  }
  rownames(meta_data) <- meta_data[, 1]
  meta_data <- meta_data[, -1, drop = FALSE]
  
  mbSetObj$dataSet$rawOutput <- apply_signif_df(otu_table)
  mbSetObj$dataSet$rawOutputMeta <- apply_signif_df(meta_data)

  cat("OTU Table Dimensions:", dim(otu_table), "\n")
  cat("Metadata Table Dimensions:", dim(meta_data), "\n")

  return(.set.mbSetObj(mbSetObj))
}


doGene2KONameMapping <- function(enIDs) {
library(RSQLite)

  obtainSqlitePath();

  # Establish connection to the SQLite database
  db_path <- paste0(sqlite.path, "/ko_genes.sqlite")
  if (exists("ov_require_ref_sqlite", mode = "function")) ov_require_ref_sqlite(db_path);

  con <- dbConnect(SQLite(), dbname = db_path)
  
  # Ensure gene_id values are properly formatted as strings in SQL query
  formatted_ids <- paste0("'", enIDs, "'", collapse = ", ")
  query <- paste0("SELECT gene_id, symbol FROM entrez WHERE gene_id IN (", formatted_ids, ")")
  
  
  # Execute the query
  ko.dic <- dbGetQuery(con, query)

  # Close the database connection
  dbDisconnect(con)
  
  # Map enIDs to their corresponding symbols
  ko.dic.enIDs <- ko.dic$gene_id  # Keep as character, no conversion needed
  hit.inx <- match(enIDs, ko.dic.enIDs)
  kos <- ko.dic$symbol[hit.inx]

  # Assign original KO IDs to unmapped entries
  na.inx <- is.na(kos)
  kos[na.inx] <- enIDs[na.inx]
  #print(head(kos));
  return(kos)
}

obtainSqlitePath <- function(){
  if(file.exists("/data/sqlite/")){ #vip server
    sqlite.path <<- "/data/sqlite/";
  }else if(file.exists("/home/zgy/sqlite/")){
    sqlite.path <<-"/home/zgy/sqlite/"; #zgy local)
  }else if(nzchar(Sys.getenv("OMICS_LIB_DIR", "")) && dir.exists(Sys.getenv("OMICS_LIB_DIR", "")) && any(file.info(list.files(Sys.getenv("OMICS_LIB_DIR", ""), pattern = "\\.sqlite$", full.names = TRUE))$size > 0, na.rm = TRUE)){  # shared sqlite library directory
    sqlite.path <<- paste0(sub("/+$", "", Sys.getenv("OMICS_LIB_DIR", "")), "/");
  }else if(file.exists("/home/glassfish/sqlite/")){ #.on.public.web
    sqlite.path <<- "/home/glassfish/sqlite/";
  }else if(file.exists("/Users/xialab/Dropbox/sqlite/")){ # xia local
    sqlite.path<<- "/Users/xialab/Dropbox/sqlite/";
  }else if(file.exists("/Users/xia/Dropbox/sqlite/")){ # xia local
    sqlite.path <<- "/Users/jeffxia/Dropbox/sqlite/";
  }else if(file.exists("/Users/jeffxia/Dropbox/sqlite/")){ # xia local2
    sqlite.path <<- "/Users/jeffxia/Dropbox/sqlite/";
  }else if(file.exists("/home/qiang/Music/")){# qiang local
    sqlite.path <<-"/home/qiang/sqlite/";
  }else{
    #url.pre <<- paste0(dirname(system.file("database", "sqlite/GeneID_25Species_JE/ath_genes.sqlite", package="MetaboAnalystR")), "/")
    sqlite.path <<- "";
  }
}

setKeggEnrOpt <- function(mbSetObj = NA, type){

}
