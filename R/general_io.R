##################################################
## R script for MicrobiomeAnalyst
## Description: Data/resource management functions
## Author: Jeff Xia, jeff.xia@mcgill.ca
###################################################
  rpath <<- "../../"

# This is only for web version
#.on.public.web <- TRUE; # only TRUE when on MicrobiomeAnalyst web server

# note, this is usually used at the end of a function
# for local, return itself; for web, push to global environment
.set.mbSetObj <- function(mbSetObj=NA){
  if(.on.public.web){
    mbSet <<- mbSetObj;
    return (1);
  }
  return(mbSetObj);
}

# Saves a plot object (ggplot or plotly widget) built in the calling function. A plot keeps the
# environment it was built in (its plot_env and every aes() mapping point to the function frame),
# so a plain save() writes that whole frame along with it, mbSetObj included: tens of megabytes and
# seconds per plot. The frame's large objects are set aside while the plot is saved and put back
# afterwards; the plot and its small surroundings are saved as before. Unevaluated arguments are
# left alone (reading one would evaluate it).
.save.plot.light <- function(name, file, frame = parent.frame(), max.bytes = 2e6){
  nms <- setdiff(ls(frame, all.names = TRUE), name);
  if(length(nms) > 0){
    nms <- nms[!rlang::env_binding_are_lazy(frame, nms) & !rlang::env_binding_are_active(frame, nms)];
  }
  big <- nms[vapply(nms, function(n){
    tryCatch(as.numeric(object.size(get(n, envir = frame))) > max.bytes, error = function(e) FALSE)
  }, logical(1))];
  if(length(big) > 0){
    stash <- mget(big, envir = frame);
    rm(list = big, envir = frame);
    on.exit(list2env(stash, envir = frame), add = TRUE);
  }
  save(list = name, envir = frame, file = file);
}

.get.mbSetObj <- function(mbSetObj=NA){
  if(.on.public.web){
    return(mbSet);
  }else{
    return(mbSetObj);
  }
}

#'Constructs a mbSet object for storing data 
#'@description This functions handles the construction of a mbSetObj object for storing data 
#'produced by MicrobiomeAnalystR for further processing and analysis.
#'@usage Init.mbSetObj()
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
Init.mbSetObj <- function(default.dpi=72){

  default.dpi <<- default.dpi;
  rm(list = ls(all.names = TRUE))
  dataSet <- list();
  analSet <- list();
  imgSet <- list();
   if(!exists(".on.public.web")){
    .on.public.web <<- FALSE
  }

  mbSetObj <- list();
  mbSetObj$dataSet <- dataSet;
  mbSetObj$analSet <- analSet;
  mbSetObj$imgSet <- imgSet;
  mbSetObj$is.ASV <- FALSE;
  mbSetObj$poor.replicate <- FALSE; # flag to show if all unique values
  mbSetObj$tree.uploaded <- FALSE;
  mbSetObj$cmdSet <- vector(mode="character"); # store R command
  # set global variables
  current.msg <<- "";
  err.vec <<- "";
  current.selected.tax <<- "NA";
  enrich.type <<- "hyper";
  
  # to control parallel computing for some packages
  BiocParallel::register(BiocParallel::SerialParam());
  Sys.setenv("OMP_NUM_THREADS" = 2);
  Sys.setenv("OPENBLAS_NUM_THREADS" = 2);

  if(.on.public.web){
    Set.Config("web");
  } else {
    Set.Config("api");
  }
  
  suppressMessages(library(methods));
  # preload some general package
  suppressMessages(library(Cairo));
  suppressMessages(library(RColorBrewer));
  # .LOAD_PHYLOSEQ: TRUE (default) = load package, FALSE = skip (pre-loaded)
  if (!isFALSE(get0(".LOAD_PHYLOSEQ", envir = .GlobalEnv))) {
    suppressMessages(library(phyloseq));
  }
  if (!exists("asMethod", mode = "function")) {
    try({
      assign("asMethod", getFromNamespace("asMethod", "methods"), envir = .GlobalEnv)
    }, silent = TRUE)
  }
  suppressMessages(library(ggplot2));
  suppressMessages(library(reshape));

  Cairo::CairoFonts("Arial:style=Regular","Arial:style=Bold","Arial:style=Italic","Helvetica","Symbol")
  print("Init MicrobiomeAnalyst!");
  return(.set.mbSetObj(mbSetObj))
}

# Where a reference library file is read from. The Microbiome libraries (mmp/, ko/, tsea/, ppd/, ...)
# can sit in a downloadable pack folder instead of the webapp, so that folder is asked first:
# $OMICS_LIB_DIR/microbiome/libs/<rel>. A file the pack does not hold, or no OMICS_LIB_DIR at all,
# reads <rpath>libs/<rel> exactly as before. rel = "" answers the library folder itself.
# Package-local on purpose: this package must not depend on the app's own scripts.
.get.mb.lib.path <- function(rel){
    ext <- .get.mb.pack.lib.path(rel);
    if(!is.null(ext)){
        return(ext);
    }
    paste0(rpath, "libs/", sub("^/+", "", rel));
}

# The pack's copy of <rel>, or NULL when OMICS_LIB_DIR is unset or the pack does not hold it.
.get.mb.pack.lib.path <- function(rel){
    pack <- Sys.getenv("OMICS_LIB_DIR", "");
    if(!nzchar(pack)){
        return(NULL);
    }
    ext <- file.path(sub("/+$", "", pack), "microbiome", "libs", sub("^/+", "", rel));
    if(file.exists(ext)) ext else NULL;
}

#' Read RDS files from the internet
#' @description Function downloads the required file and reads it only if not already in working directory.
#' Need to specify the file URL and the destfile. 
#' @param filenm Input the name of the file to download.
#' @param opt Default set to "none".
#' @param ref Default set to "NA".

# read binary RDS files
.read.microbiomeanalyst.lib.rds <- function(filenm, sub.dir = NULL, ref = NA){
  
  if(.on.public.web){
    if(is.null(sub.dir)){
      lib.path <- .get.mb.lib.path(filenm);
    }else{
      lib.path <- .get.mb.lib.path(paste0(sub.dir, "/", filenm));
    }
    return(readRDS(lib.path));
  }else{
    lib.download <- FALSE;
    file_name <- basename(filenm)
    if(!file.exists(filenm)){
      lib.download <- TRUE;
    }else{
      time <- file.info(filenm)
      diff_time <- difftime(Sys.time(), time[,"mtime"], unit="days") 
      if(diff_time>30){
        lib.download <- TRUE;
      }
    }
    # Deal with curl issues
    if(lib.download){
      if(sub.dir == "tsea"){
        lib.url <- paste("https://www.microbiomeanalyst.ca/MicrobiomeAnalyst/resources/libs/tsea/", filenm, sep="");
      }else if(sub.dir == "picrust"){
        lib.url <- paste("https://www.microbiomeanalyst.ca/MicrobiomeAnalyst/resources/libs/picrust/", filenm, sep="");
      }else if(sub.dir == "ppd"){
        lib.url <- paste("https://www.microbiomeanalyst.ca/MicrobiomeAnalyst/resources/libs/ppd", filenm, sep = "");
      }else{
        lib.url <- paste("https://www.microbiomeanalyst.ca/MicrobiomeAnalyst/resources/libs/", filenm, sep="");
      }
      tryCatch(
        {
          download.file(lib.url, destfile=file_name, method="curl")
        }, warning = function(w){ print() },
        error = function(e) {
          print("Download unsucceful. Ensure that curl is downloaded on your computer.")
          print("Attempting to re-try download using libcurl...")
          download.file(lib.url, destfile=file_name, method="libcurl")
        }
      )
    }
    lib.path <- filenm;
  }
  
  # Deal w. corrupt downloaded files
  tryCatch({
    my.lib <- readRDS(file_name); # this is a returned value, my.lib never called outside this function, should not be in global env.
    print("Loaded files from MetaboAnalyst web-server.")
  },
  warning = function(w) { print("Warning, files not successfully downloaded from web.") },
  error = function(err) {
    print("Reading data unsuccessful, attempting to re-download file...")
    tryCatch(
      {
        if(sub.dir == "tsea"){
          lib.url <- paste("https://www.microbiomeanalyst.ca/MicrobiomeAnalyst/resources/libs/tsea/", filenm, sep="");
        }else if(sub.dir == "picrust"){
          lib.url <- paste("https://www.microbiomeanalyst.ca/MicrobiomeAnalyst/resources/libs/picrust/", filenm, sep="");
        }else if(sub.dir == "ppd"){
          lib.url <- paste("https://www.microbiomeanalyst.ca/MicrobiomeAnalyst/resources/libs/ppd", filenm, sep = "");
        }else{
          lib.url <- paste("https://www.microbiomeanalyst.ca/MicrobiomeAnalyst/resources/libs/", filenm, sep="");
        }
        
        download.file(lib.url, destfile=file_name, method="curl")
        my.lib <- readRDS(file_name);
        print("Loaded necessary files.")
      },
      warning = function(w) { print() },
      error = function(err) {
        print("Loading files from server unsuccessful. Ensure curl is downloaded on your computer.")
      }
    )
  })
  return(my.lib)
}

#'Function to set analysis type
#'@description This functions sets the module name.
#'@param analType Input the analysis type. If the data is marker gene data, 
#'use "mdp", if the data is shotgun metagenomics or transcriptomics data, 
#'use ""sdp". If performing the Projection with Public Data module, use "ppd". 
#'If performing Taxon Set Enrichment Analysis, use "tsea". 
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
SetModuleType <- function(mbSetObj, nm){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  mbSetObj$module.type <- nm;
  if(mbSetObj$module.type!="mmp"){
  mbSetObj$micDataType = "na"
  }
  return(.set.mbSetObj(mbSetObj));
}

#'Function to read in sample data
#'@description This functions reads in sample data.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param dataName Input the sample data file name.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
ReadSampleTable <- function(mbSetObj, fileName) {
  suppressMessages(library(stringr));
  mbSetObj <- .get.mbSetObj(mbSetObj);
  module.type <- mbSetObj$module.type;
  mydata <- .readDataTable(fileName);
  mydata[is.na(mydata)] <- "Not Available";
  if(any(c(any(is.na(mydata)), class(mydata) == "try-error"))){
    AddErrMsg("Failed to read in the metadata! Please make sure that the metadata file is in the right format and does not have empty cells or NA.");
    return(0);
  }
  
  # look for #NAME, store in a list
  #sam.nm <- substr(colnames(mydata[1]),1,5);
  #sam.nm <- tolower(sam.nm);
  #sam.inx <- grep("#name",sam.nm);
  #if(length(sam.inx) > 0){
    smpl_nm<-mydata[,1];
    smpl_var<-colnames(mydata[-1]);
  #}else{
  #  AddErrMsg("Please make sure you have the label #NAME in your sample data file!");
  #  return(0);
  #}
  
  # converting to character matrix as duplicate row names not allowed in data frame.
#mydata <- as.matrix(mydata[,-1]);
mydata <- sapply(mydata[,-1,drop=F], format, trim = TRUE)
  if(nrow(mydata)==1){
    AddErrMsg("Only one sample in the dataset or the metadata file must be transposed!")
    return(0);
  }
  rownames(mydata) <- smpl_nm;
  colnames(mydata) <- smpl_var;
  
  # empty cell or NA cannot be tolerated in metadata
  na.inx  <- is.na(mydata);
  na.msg <-na.msg1 <- NULL;
  
  if(sum(na.inx) > 0){
    mydata[na.inx] <- "Unknown";
    na.msg1 <- paste("A total of", sum(na.inx), "empty or NA values were replaced by 'Unknown'.");
  }
  #Check group label names for spaces and replace with underscore
  my.meta<- data.frame(apply(mydata,2,function(x) str_trim(x,side="both")),check.names=FALSE);
  rownames(my.meta) <- smpl_nm;
  my.meta.blank <- any(grepl("[[:blank:]]", my.meta)| grepl("[[:blank:]]", names(my.meta)));
  if(my.meta.blank){
    na.msg1 <- c(na.msg1, "Blank spaces in group names are replaced with underscore '_'");
  }
  names(my.meta) <- SafeGroupNames(names(my.meta));
  my.meta[] <- lapply(my.meta, SafeGroupNames);

  mbSetObj$dataSet$group_names <- colnames(my.meta)
  #na.msg <- paste(na.msg, "The sample data contains a total of ", nrow(mydata), "samples and  ", ncol(mydata), " sample variables.", collapse=" ");

  # as most functions are for discrete groups (not continuous values)
  # require at least one column contains discrete factors with at least two replicates 
  disc.inx <- GetDiscreteInx(my.meta);

  if(sum(disc.inx) == 0){ # No discrete column detected
    AddErrMsg("Metadata Table: make sure there is at least one column contains experimental design for group comparisons (i.e., the primary metadata), with each group contains at least 3 replicate. No unique values are allowed in the primary metadata column.");
    na.msg <- c("<font style=\"color:red\"><b> No.</b></font>", "Cannot find a suitable variable as the primary metadata! Please make sure at least 3 replicate per group!");
    mbSetObj$poor.replicate <- TRUE;
    mbSetObj$dataSet$sample_data <- my.meta
    mbSetObj$dataSet$meta_info$disc.inx <- 0;
    mbSetObj$dataSet$meta_info$cont.inx <- 0;
    shadow_save(mbSetObj$dataSet$sample_data, file = "meta_info.qs")
    return(0);
  }else{
    
    na.msg <- c(na.msg, "Containing at least one discrete factor: <font style=\"color:green\"><b> Yes. </b></font>");
    if(sum(disc.inx) == length(disc.inx)){
      na.msg <- c(na.msg,"All metadata columns are discrete!")
    }else{
      cont.meta<- paste(names(disc.inx)[!disc.inx], collapse="; ");
      na.msg <- c(na.msg, paste0("Continuous variable(s): <b>", cont.meta, "</b>"));
    }
    
    mbSetObj$dataSet$meta_info$disc.inx <- disc.inx;
    mbSetObj$dataSet$sample_data <- my.meta[,disc.inx, drop=FALSE];
    
    cont.inx <- GetNumbericalInx(my.meta);
    cont.inx <- !disc.inx & cont.inx; # discrete is first
    mbSetObj$dataSet$meta_info$cont.inx <- cont.inx;
    
    if(sum(cont.inx)>0){
      # make sure the discrete data is on the left side
      mbSetObj$dataSet$sample_data <- cbind(mbSetObj$dataSet$sample_data, my.meta[,cont.inx, drop=FALSE]);
    }
    shadow_save(mbSetObj$dataSet$sample_data, file = "meta_info.qs")
  }
  mbSetObj$dataSet$smpl.msg <- c(na.msg,na.msg1);
  return(.set.mbSetObj(mbSetObj));
}

#'Function to read in tree files.
#'@description This functions reads in tree files.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param dataName Input the tree file name.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'@import phyloseq
ReadTreeFile <- function(mbSetObj, fileName, dataName="",module.type) {
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  tree <- tryCatch({
    read_tree(fileName);
  })  
  if(!is.null(tree)){
    saveDataQs(tree ,"tree.qs", module.type, dataName);
    mbSetObj$tree.uploaded <- TRUE;
    return(.set.mbSetObj(mbSetObj));
  }else{
    mbSetObj$tree.uploaded <- FALSE;
    AddErrMsg("Failed to parse tree file data!")
    return(0)
  }
}

IsTreeUploaded <- function(mbSetObj) {
  mbSetObj <- .get.mbSetObj(mbSetObj);
  if(mbSetObj$tree.uploaded){
    return(1);
  }else{
    return(0)
  }
}

RecordRCommand <- function(mbSetObj=NA, cmd){
  #write(cmd, file = "Rhistory.R", append = TRUE);
  mbSetObj <- .get.mbSetObj(mbSetObj); 
  mbSetObj$cmdSet <- c(mbSetObj$cmdSet, cmd);
  return(.set.mbSetObj(mbSetObj));
}

RecordRCommand <- function(mbSetObj=NA, cmd){
  mbSetObj <- .get.mbSetObj(mbSetObj); 
  mbSetObj$cmdSet <- c(mbSetObj$cmdSet, cmd);
  return(.set.mbSetObj(mbSetObj));
}

SaveRCommands <- function(mbSetObj=NA){
  mbSetObj <- .get.mbSetObj(mbSetObj);  
  cmds <- paste(mbSetObj$cmdSet, collapse="\n");
  pid.info <- paste0("# PID of current job: ", Sys.getpid());
  cmds <- c(pid.info, cmds);
  write(cmds, file = "Rhistory.R", append = FALSE);
}

GetRCommandHistory <- function(mbSetObj=NA){
  mbSetObj <- .get.mbSetObj(mbSetObj); 
  if(is.null(mbSetObj$cmdSet)){
    return(c("NA"));
  }
  return(mbSetObj$cmdSet);
}

ClearRCommandHistory <- function(mbSetObj=NA){
  mbSetObj <- .get.mbSetObj(mbSetObj); 
  mbSetObj$cmdSet <- c();
  return(.set.mbSetObj(mbSetObj));
}

####################################
############ Get Funs ##############
####################################
GetResRowSymbols <- function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  if(mbSetObj$module.type == "sdp"){
    return(doGene2KONameMapping(rownames(mbSetObj$analSet$resTable)));
  }else{
    return(rownames(mbSetObj$analSet$resTable))
  }
}

GetResRowNames <- function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  nms <- rownames(mbSetObj$analSet$resTable);
  if(is.null(nms)) character(0) else nms;
}

GetResColNames <- function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  nms <- colnames(mbSetObj$analSet$resTable);
  if(is.null(nms)) character(0) else nms;
}

# The page keeps showing its result table (cached as `key`) after another page's analysis replaced analSet$boxdata;
# the box plots of that table are drawn from the data kept here (PlotBoxData src), not from whatever ran last.
KeepBoxData <- function(mbSetObj, key){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  mbSetObj$analSet$boxdata.kept[[key]] <- mbSetObj$analSet$boxdata;
  return(.set.mbSetObj(mbSetObj));
}

# The metabolomics limma result lives only in the in-memory `current.proc$met$res_deAnal`
# global. If the Rserve child is reaped (or current.proc is otherwise wiped) between the
# metabolomics comparison and a later read, that global is NULL — which renders the
# ComparisonAnalysis metabolomics table empty and makes the DIABLO integration fall back to
# a zero placeholder whose column names ("V1","V2",...) break the rbind against the
# microbiome result ("names do not match previous names"), so DIABLO cannot proceed.
# CompareMet always persists the result to limma_output.csv, so restore from there on demand.
.ov_restore_met_res_deAnal <- function(){
  if(exists("current.proc") && is.null(current.proc$met$res_deAnal) && file.exists("limma_output.csv")){
    de <- try(utils::read.csv("limma_output.csv", row.names = 1, check.names = FALSE), silent = TRUE)
    if(!inherits(de, "try-error") && is.data.frame(de) && nrow(de) > 0){
      current.proc$met$res_deAnal <<- de
    }
  }
  invisible(TRUE)
}

GetMetaboResRowNames <- function(){
  .ov_restore_met_res_deAnal();
  return(rownames(current.proc$met$res_deAnal));
}

GetMetaboResColNames <- function(){
  .ov_restore_met_res_deAnal();
  return(colnames(current.proc$met$res_deAnal));
}


GetMetadataMsg <- function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  return(paste0(mbSetObj$dataSet$smpl.msg, collapse="; "));
}


IsPoorReplicate <- function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  if(mbSetObj$poor.replicate){
    return(1);
  }
  return(0);
}

GetResMat <- function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  # Guard signif() to numeric columns only: some result tables (e.g. the MMP KEGG
  # enrichment resTable) carry a leading character "Pathway" column, and signif() on
  # the whole frame dispatches to Math.data.frame and errors ("non-numeric-alike
  # variable(s)"). The Java side reads a pure numeric matrix and takes the row
  # (pathway) names from rownames separately, so dropping the character column is safe.
  df <- as.data.frame(mbSetObj$analSet$resTable, check.names = FALSE);
  num.inx <- vapply(df, is.numeric, logical(1));
  res_mat <- as.matrix(signif(df[, num.inx, drop = FALSE], 5));

  # Safe-Handshake: Arrow save with verification
  tryCatch({
    ExportResultMatArrow(res_mat, "res_mat");
  }, error = function(e) {
    warning(paste("Arrow save failed for res_mat:", e$message));
  });

  return(res_mat);
}

GetResMetabo <- function(){
  .ov_restore_met_res_deAnal();
  res_mat <- as.matrix(current.proc$met$res_deAnal);

  # Safe-Handshake: Arrow save with verification
  tryCatch({
    ExportResultMatArrow(res_mat, "res_metabo");
  }, error = function(e) {
    warning(paste("Arrow save failed for res_metabo:", e$message));
  });

  return(res_mat);
}

# type can be all, discrete or continuous
GetMetaInfo <- function(mbSetObj, type="disc"){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  if(mbSetObj$module.type == "meta"){
    microbiome.meta <- ov_qs_read("microbiome_meta.qs");
    meta.types <- microbiome.meta$meta.types;
  }else{
    meta.types <- mbSetObj$dataSet$meta.types
  }
  meta.nms <- names(meta.types)
  if(type=="all"){

  }else if(type=="disc"){
    meta.nms <- meta.nms[meta.types == "disc"]
  }else if(type=="cont"){
    meta.nms <- meta.nms[meta.types == "cont"]
    if(length(meta.nms) == 0){
      return("NA");
    }
  }
    return(meta.nms);

}

GetMetaTaxaInfo <- function(mbSetObj){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  proc.phyobj <- mbSetObj$dataSet$proc.phyobj;

  if(mbSetObj$module.type == "meta"){
    if(file.exists("merged.data.qs")){
     proc.phyobj <- ov_qs_read("merged.data.qs");
     proc.phyobj <- subsetPhyloseqByDataset(mbSetObj, proc.phyobj);
     }
  }

  #check that each rank has >2 groups
  taxa.tbl <- as(tax_table(proc.phyobj), "matrix")

  if(ncol(taxa.tbl)==1){
    taxa.nms <- "Phylum"
    return(taxa.nms)
  }
  
  #drop taxa with only 1 level (i.e. Viruses at Phylum)
  gd.inx <- apply(taxa.tbl, 2, function(x) length(unique(x))!=1);
  taxa.tbl.update <- taxa.tbl[,gd.inx, drop=FALSE];
  
  if(ncol(taxa.tbl.update) == 0){
    current.msg <<- c("All taxa info for the remaining features are the same!")
    return("OTU")
  }
  
  taxa.nms <- rank_names(taxa.tbl.update);
  return(taxa.nms[!is.na(taxa.nms)]);
}


GetSampleGrpInfo <- function(mbSetObj, clsLbl){
  # Defensive: some execution paths can lose this unexported helper.
  if (!exists("asMethod", mode = "function")) {
    suppressMessages(library(methods))
    try(assign("asMethod", getFromNamespace("asMethod", "methods"), envir = .GlobalEnv), silent = TRUE)
  }
  mbSetObj <- .get.mbSetObj(mbSetObj);
  return(levels(factor(get_variable(mbSetObj$dataSet$norm.phyobj, clsLbl))));
}

GetSampleGrpNo <- function(mbSetObj, clsLbl){
  # Defensive: some execution paths can lose this unexported helper.
  if (!exists("asMethod", mode = "function")) {
    suppressMessages(library(methods))
    try(assign("asMethod", getFromNamespace("asMethod", "methods"), envir = .GlobalEnv), silent = TRUE)
  }
  mbSetObj <- .get.mbSetObj(mbSetObj);
  return(length(levels(factor(get_variable(mbSetObj$dataSet$norm.phyobj, clsLbl)))));
}

GetTaxaNames<- function(mbSetObj, taxlvl){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  
   if(!exists("phyloseq_objs")){
 phyloseq_objs <- readDataQs("phyloseq_objs.qs",mbSetObj$module.type,mbSetObj$dataSet$name)
  }
  
  nm <- taxa_names(phyloseq_objs$merged_obj[[taxlvl]])
  
  if(sum(is.na(nm))/length(nm) > 0.7){
      AddErrMsg("More than 70% values are missing at this level!");
      return(0);
    }
    indx<-which(is.na(nm)==TRUE);
    nm[indx]<-"Not_Assigned";
    return(nm);

}

GetTaxaFeatSize<- function(mbSetObj, taxlvl){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);

  if(!exists("phyloseq_objs")){
 phyloseq_objs <- readDataQs("phyloseq_objs.qs",mbSetObj$module.type,mbSetObj$dataSet$name)
  }

   feat.size <- length(unique(as.character(rownames(phyloseq_objs$count_tables[[taxlvl]]))));

  return(feat.size);
}

GetLowerTaxaLvlNm<- function(mbSetObj, taxrank){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  all.rnks <- colnames(tax_table(mbSetObj$dataSet$proc.phyobj));
  bad.inx <- is.na(all.rnks) | nchar(all.rnks)==0;
  gd.rnks <- all.rnks[!bad.inx];
  indx <- which(gd.rnks==taxrank);
  low.rnks <- gd.rnks[(indx+1):length(gd.rnks)];
  return(low.rnks);
}

GetHighTaxaLvlNm<- function(mbSetObj, taxrank){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  if(taxrank=="OTU"){
    nms = colnames(tax_table(mbSetObj$dataSet$proc.phyobj))[!is.na(colnames(tax_table(mbSetObj$dataSet$proc.phyobj)))]
    return(nms[1:length(nms)]);
  }else{
    indx <- which(colnames(tax_table(mbSetObj$dataSet$proc.phyobj))==taxrank);
    rem <- (indx-1):1;
    return(colnames(tax_table(mbSetObj$dataSet$proc.phyobj))[rev(rem)]);
  }
}

##########################
######## Checks ##########
##########################

ValidateFeatureName <- function(mbSetObj, taxlvl, nm){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  if(taxlvl=="OTU"){
    tax.nms <- taxa_names(mbSetObj$dataSet$norm.phyobj);
  }else{
    taxa_table<-tax_table(mbSetObj$dataSet$proc.phyobj);
    data<-merge_phyloseq(mbSetObj$dataSet$norm.phyobj,taxa_table);
    tax.nms<-unique(as.character(tax_table(data)[,taxlvl]));
    if(sum(is.na(tax.nms))/length(tax.nms) > 0.7){
      AddErrMsg("More than 70% values are missing at this level!");
      return(0);
    }
  }
  if(nm %in% tax.nms){
    return(1);
  }else{
    return(0);
  }
}

# save the processed data with class names
PrepareDownloadData <- function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  if(mbSetObj$module.type %in% c("mdp","sdp")){
    if(!is.null(mbSetObj$dataSet$data.orig)){
      fast.write(mbSetObj$dataSet$data.orig, file="data_original.csv");
    }
    if(!is.null(mbSetObj$dataSet$filt.data)){
      if(class(mbSetObj$dataSet$filt.data)[1]=="matrix"){
        fast.write(mbSetObj$dataSet$filt.data, file="data_filtered.csv");
       }else{
         fast.write(otu_table(mbSetObj$dataSet$filt.data,as.matrix()), file="data_filtered.csv");
      }
    }
    if(!is.null(mbSetObj$dataSet$norm.phyobj)){
      fast.write(otu_table(mbSetObj$dataSet$norm.phyobj,as.matrix()), file="data_normalized.csv");
    }
  }else if(mbSetObj$module.type == "ppd"){
    fast.write(otu_table(userrefdata,as.matrix()), file="merge_otutable.csv");
    fast.write(as.matrix(tax_table(userrefdata)), file="merge_taxtable.csv");
    fast.write(as.data.frame(sample_data(userrefdata),check.names=FALSE), file="merge_sampletable.csv");
  }
  return(.set.mbSetObj(mbSetObj));
};

## utility functions to create phyloseq obs + count tables

UtilMakePhyloseqObjs <- function(mbSetObj, taxrank){

# if(mbSetObj$module.type=="mdp" |mbSetObj$micDataType=="otu" ){
#   
#   taxa_table <- tax_table(mbSetObj$dataSet$proc.phyobj);
#   data <- merge_phyloseq(mbSetObj$dataSet$proc.phyobj, taxa_table);
# }else{
#   data <- mbSetObj$dataSet$proc.phyobj; #for shotgun
# }

  data <- mbSetObj$dataSet$proc.phyobj;
  if(taxrank!="OTU"){
    #merging at taxonomy levels
    # JE note Dec 14, 2022: We are condensing normalized, filtered data. Is this correct? How are the data condensed? 
    # If a sum/mean operation, condensing before/after normalization could have a big impact.
    data <- fast_tax_glom_mem(data, taxrank);

    if(is.null(data)){
      AddErrMsg("Errors in projecting to the selected taxanomy level!");
      return(0);
    }
  }
  return(data)
}

UtilMakeCountTables <- function(phyloseq.obj, taxrank){

  if(taxrank=="OTU"){
    data1 <- as(otu_table(phyloseq.obj), "matrix");

  }else{
    nm <- as.character(tax_table(phyloseq.obj)[,taxrank]);
    #converting NA values to unassigned
    nm[is.na(nm)] <- "Not_Assigned";
    data1 <- as(otu_table(phyloseq.obj), "matrix");
    rownames(data1) <- nm;
    #all NA club together
    data1 <- rowsum(as.matrix(data1), rownames(data1));
  }

  return(data1)
}

saveSet <- function(obj=NA, set="", output=1){

  if(globalConfig$anal.mode == "api"){
    ov_qs_save(obj, paste0(set, ".qs"));
    Sys.sleep(0.05);
    return(output)
  }else{
    if(set == "dataSet"){
      dataSet <<- obj;
    }else if(set == "analSet"){
      analSet <<- obj;
    }else if(set == "imgSet"){
      imgSet <<- obj;
    }else if(set == "paramSet"){
      #head(paramSet);
      paramSet <<- obj;
    }else if(set == "msgSet"){
      msgSet <<- obj;
    }else if(set == "cmdSet"){
      cmdSet <<- obj;
    }
    
    if(globalConfig$anal.mode == "web"){
      return(output);
    }else{
      return(obj);
    }
  }
  
}

readSet <- function(obj=NA, set=""){
  if(globalConfig$anal.mode == "api"){
    path <- "";
    if(exists('user.path')){
      path <- user.path;
    }
    
    if(path != ""){
      obj <- load_qs(paste0(path, set, ".qs"));
    }else{
      obj <- ov_qs_read(paste0(set, ".qs"));
    }
  }
  return(obj);
}

load_qs <- function(url) {
  x <- curl::curl_fetch_memory(url)$content
  if (!identical(x[1:4], as.raw(c(0x0b, 0x0e, 0x0a, 0x0c)))) return(qs2::qs_deserialize(x))
  if (requireNamespace("qs", quietly = TRUE)) return(qs::qdeserialize(x))
  stop(basename(url), " was saved by an earlier version, in a format this R cannot read. Reopen the project on the R it was made with and save it again, or run the analysis again.", call. = FALSE)
}

readDataset <- function(fileName="", obj=NA){

  if(globalConfig$anal.mode == "api"){
    if(exists('user.path')){
      path <- user.path;
      dat <- load_qs(paste0(path, fileName));
    }else{
      dat <- ov_qs_read(fileName);
    }
  }else{
    if(!is.na(obj)){
      dat <- obj$dataSets[[fileName]];
      
    }else{
      mbSetObj <- .get.mbSetObj(NA);
      dat <- mbSetObj$dataSets[[fileName]];
    }
  }
  
  return(dat);
}

Set.Config <-function(anal.mode="web"){
  
  globalConfig <- list();
  globalConfig$anal.mode <- anal.mode
  globalConfig <<- globalConfig;
}

saveDataQs <-function(data, name, module.nm, dataName){
  # Use ov_qs_save (qs2) for internal R workflow files
  # (shadow_save with Arrow is only needed for R-Java data exchange)
  if(module.nm == "meta"){
    ov_qs_save(data, file=paste0(dataName, "_data/", name));
  }else{
    ov_qs_save(data, file=name);
  }
}

readDataQs <- function(name, module.nm, dataName) {
  # Return NULL on missing file — chained passes start in a fresh home
  # without MDP-shape qs files. Callers already guard on is.null().
  fpath <- if (module.nm == "meta") paste0(dataName, "_data/", name) else name
  if (!ov_qs_exists(fpath)) return(NULL)
  ov_qs_read(file = fpath)
}

# utilty function to remove from, within, leading and trailing spaces
# also removes /
# The labels of a group column in letters, digits and "_", with two different labels never made one: "+" and a closing "-" are signs with a meaning
# (HIV+ and HIV-, Ccr2(+/-)) and are written "pos" and "neg"; labels that would still be the same are numbered.
SafeGroupNames <- function(x){
  x <- trimws(as.character(x));
  lab <- sort(unique(x[!is.na(x) & x != ""]), method="radix");
  if(length(lab) == 0){ return(x); }
  nm <- enc2utf8(lab);
  num <- grepl("^[+-]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][+-]?[0-9]+)?$", nm);
  nm <- gsub("[\u2212\u2013\u2014]", "-", nm);
  nm <- gsub(">=|\u2265", "ge", nm); nm <- gsub("<=|\u2264", "le", nm);
  nm <- gsub(">", "gt", nm, fixed=TRUE); nm <- gsub("<", "lt", nm, fixed=TRUE);
  nm <- gsub("(?<![\\s_])[+](?![\\p{L}\\p{N}])|[+]$", "pos", nm, perl=TRUE);
  nm <- gsub("(?<![\\s_])-(?![\\p{L}\\p{N}])|-$", "neg", nm, perl=TRUE);
  nm <- gsub("(?<=[0-9])[.](?=[0-9])", "\001", nm, perl=TRUE);
  nm <- gsub("[^\\p{L}\\p{N}\001]+", "_", nm, perl=TRUE);
  nm <- gsub("^_+|_+$", "", gsub("\001", ".", nm, fixed=TRUE));
  num <- num | toupper(lab) %in% c("NA", "N/A", "#N/A", "NAN", ".", "?") | (lab == "-" & !("+" %in% lab));   # a missing value stays one
  nm[num] <- lab[num];
  same <- nm == "" | nm %in% nm[duplicated(nm)];
  nm[same] <- paste0(ifelse(nm[same] == "", "group", nm[same]), "_", ave(seq_along(nm[same]), nm[same], FUN=seq_along));
  out <- nm[match(x, lab)];
  out[is.na(out)] <- x[is.na(out)];
  return(out);
}
