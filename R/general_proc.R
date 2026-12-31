##################################################
## R script for MicrobiomeAnalyst
## Description: filtering and normalization functions
## Author: Jeff Xia, jeff.xia@mcgill.ca
###################################################

#######################################
# filter zeros and singletons this is not good enough ==> single occurance
# reads occur in only one sample should be treated as artifacts and removed

#'Main function to sanity check on uploaded microbiome data
#'@description This function performs a sanity check on the uploaded
#'user data. It checks the grouping of samples, if a phylogenetic tree
#'was uploaded.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param filetype Character, "biom" if the uploaded data
#'was .biom format, "mothur" if mothur format, or "txt" if
#'as .txt or .csv format.
#'@param disableFilter Boolean. Set to TRUE to bypass the hard-coded filter
#'to remove features occuring in <2 samples.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
SanityCheckData <- function(mbSetObj, filetype, preFilter = "sample", rmConstant = TRUE){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  dataName <- mbSetObj$dataSet$name;
  module.type <- mbSetObj$module.type;
  
   feat.sums <- rowSums(mbSetObj$dataSet$data.orig,na.rm = T) ###
   if(length(which(feat.sums<=1))>0){
     singleton <- TRUE
     singleton_length <- length(which(feat.sums<=1))
   }else{
    singleton <- FALSE
    singleton_length <- 0
  }

  if(preFilter == "sample"){ # sample singleton
    smpl.sums <- apply(mbSetObj$dataSet$data.orig, 1, function(x){sum(x>0, na.rm=T)});
    gd.inx <- smpl.sums > 1; #  occur in at least 2 samples
    if(length(which(gd.inx=="TRUE"))==0){
      AddErrMsg("Reads occur in only one sample.  All these are considered as artifacts and have been removed from data. No data left after such processing.");
      return(0);
    }
    data.proc <- mbSetObj$dataSet$data.orig[gd.inx, ]; 
    print("sample singleton performed");

  }else if(preFilter == "count"){ # global singleton
     gd.inx <- feat.sums > 1; # not singleton
    if(length(which(gd.inx=="TRUE"))==0){
      AddErrMsg("No data left after removing the singleton.");
      return(0);
    }
    data.proc <- mbSetObj$dataSet$data.orig[gd.inx, ]; 
    print("global singleton performed");

  }else{ # none performed
    data.proc <- mbSetObj$dataSet$data.orig;
    print("none filtering performed");
  }
  
 if(rmConstant=="true"){

   # filtering the constant features here
   # check for columns with all constant (var=0)
   varCol <- apply(data.proc, 1, var, na.rm=T);
   constCol <- varCol == 0 | is.na(varCol);
  # making copy of data.proc and proc.phyobj(phyloseq)
   data.proc <- data.proc[!constCol, ];
   if(length(data.proc)==0){
    AddErrMsg("All features are found to be constant and have been removed from data. No data left after such processing.");
    return(0);
  }
  }

  ##### Excluding samples that contain only zero values
  
  smp.sums <- apply(mbSetObj$dataSet$data.orig, 2, function(x){sum(x>0, na.rm=T)});

 if(!all(smp.sums)>0 ){
  kp.inx <- smp.sums > 0;  
  if(length(which(kp.inx=="TRUE"))==0){
    AddErrMsg("Every sample exclusively comprises zero values!");
    return(0);
   }
  data.proc <- data.proc[, kp.inx]; 
 }
  
  saveDataQs(data.proc, "data.proc.orig", module.type, dataName);
  saveDataQs(data.proc, "data.prefilt", module.type, dataName);
  
  if(module.type == "meta"){
    sanCheck <- .checkSampleConsistencyMeta(mbSetObj,dataName);
    if(sanCheck == 0){
      return(0);
    }
  }
  
  # now get stats
  taxa_no <- nrow(mbSetObj$dataSet$data.orig);
  
  # from abundance table
  sample_no <- ncol(mbSetObj$dataSet$data.orig);
  
  if(any(c(filetype=="biom", filetype=="mothur"))){
    samplemeta_no <- nrow(mbSetObj$dataSet$sample_data);
  }else{
    samplemeta_no <- sample_no;
  }
  
  if(!mbSetObj$module.type %in% c("ppd") ){
    mbSetObj$dataSet$sample_data <- mbSetObj$dataSet$sample_data[sapply(mbSetObj$dataSet$sample_data, function(col) length(unique(col))) > 1];
  }
  
  if(ncol(mbSetObj$dataSet$sample_data)==0){
    AddErrMsg("No sample variable have more than one group. Please provide variables with at least two groups.");
    return(0);
  }
  
  #converting all sample variables to factor type
  character_vars <- sapply(mbSetObj$dataSet$sample_data, is.character);
  
  if(any(character_vars)=="TRUE"){
    mbSetObj$dataSet$sample_data[, character_vars] <- sapply(mbSetObj$dataSet$sample_data[, character_vars], as.factor);
  }
  
  num_vars <- sapply(mbSetObj$dataSet$sample_data, is.numeric);
  
  if(any(num_vars)=="TRUE"){
    mbSetObj$dataSet$sample_data[, num_vars] <- sapply(mbSetObj$dataSet$sample_data[, num_vars],as.factor);
  }
  
  if(mbSetObj$tree.uploaded){
    tree_exist <- 1;
    tree <- ov_qs_read("tree.qs");

   # if(identical(rownames(data.proc),tree$tip.label)){
    # no need to be identical, as long as tree can be superset of feature names

    my.diff <- setdiff(rownames(data.proc),tree$tip.label);
    if(length(my.diff) == 0){
      tree_tip <- 1
    }else{
      tree_tip <- 0;
      show.num <- min(10, length(my.diff));
      my.msg <- paste0("A total of ",  length(my.diff), " feature names in the abundance table are not found in the tip labels of the tree! Top ", 
                        show.num, " features are shown here: ", paste(my.diff[1:show.num], collapse="; "), 
                        " You can still proceed, but will not be able to use UniFrac distance in beta diversity analysis.");
      AddErrMsg(my.msg);
    }
  } else {
    tree_exist <- 0
    tree_tip <- 0
  }
  if(identical(sort(row.names(mbSetObj$dataSet$sample_data)),
               sort(colnames(data.proc)))){
    samname_same <- 1;
  } else {
    samname_same <- 0;
  }
  
  sample_no_in_outfile <- ncol(data.proc);
  samname_same_number <- sum(row.names(mbSetObj$dataSet$sample_data) %in% colnames(data.proc));
  if(samname_same_number){
    mis.num <- length(which(!row.names(mbSetObj$dataSet$sample_data) %in% colnames(data.proc)))
    # said only when a sample is missing ("A total of 0 sample names were not included" was said of every complete table)
    if(mis.num==1){
      current.msg <<- paste0("One sample name was not included in the OTU/ASV abundance table.");
    }else if(mis.num > 1){
      current.msg <<- paste0("A total of ",mis.num," sample names were not included in the OTU/ASV abundance table.");
    }
  }
  
  # Values that are not raw counts, in a table not uploaded as Normalized data, are said here with what that option changes: a table of
  # relative abundances otherwise passed in silence and was then filtered and modelled as counts (every sample summing to 1).
  value_kind <- 0;   # what the values are, for the data summary: 0 whole numbers (counts), 1 relative abundances, 2 other fractional values
  if(!.is.normalized.input(mbSetObj)){
    vals <- suppressWarnings(as.numeric(as.matrix(mbSetObj$dataSet$data.orig)));
    if(any(abs(vals - round(vals)) > 1e-6, na.rm = TRUE)){
      cs <- colSums(mbSetObj$dataSet$data.orig, na.rm = TRUE);
      rel <- all(abs(cs - 1) < 0.02) || all(abs(cs - 100) < 2);
      value_kind <- if(rel) 1 else 2;
      # Relative abundances, TPM or intensities are expected in the expression tables, whose own path handles them.
      if(!isTRUE(mbSetObj$micOmics %in% c("metatranscriptome", "metaproteome"))) current.msg <<- c(current.msg, paste0(
        if(rel) "The values look like relative abundances (every sample sums to the same total), not raw counts. "
        else "The values are not whole numbers, so they are not raw counts. ",
        "If the table is normalized, upload it again with Normalized data ticked: filtering and normalization are then bypassed, ",
        "and the methods that need read counts (rarefaction, Chao1 and ACE richness, DESeq2 and edgeR, function prediction) do not apply."));
      singleton <- FALSE; singleton_length <- 0;   # a singleton is one read: fractional values have none to count
    }
  }

  # now store data.orig to RDS
  saveDataQs(mbSetObj$dataSet$data.orig, "data.orig", module.type, dataName);
  saveDataQs(data.proc,"data.proc", module.type, dataName);
  saveDataQs(mbSetObj$dataSet$sample_data, "data.sample_data", module.type, dataName);
  
  mbSetObj$dataSet$tree <- tree_exist;
  mbSetObj$dataSet$tree_tip <- tree_tip;

  vari_no <- ncol(mbSetObj$dataSet$sample_data);
  disc_no <- sum(mbSetObj$dataSet$meta_info$disc.inx);
  cont_no <- sum(mbSetObj$dataSet$meta_info$cont.inx);
  vari_dup_no <- disc_no + cont_no
  smpl.sums <- apply(data.proc, 2, sum, na.rm = TRUE);   # a metaproteome has missing values
  tot_size <- sum(smpl.sums);
  smin <- min(smpl.sums)
  smean <- mean(smpl.sums)
  smax <- max(smpl.sums);
  gd_feat <- nrow(data.proc);

  if(exists("current.proc")){
    # the plots of the check need a complete table: a metaproteome is shown as log2 intensity with low values filled in
    current.proc$mic$data.proc <<- if(identical(mbSetObj$micOmics, "metaproteome")){
      lg <- .mmp_protein_log2(as.matrix(data.proc), .is.normalized.input(mbSetObj));
      .mmp_impute_low(lg[rowSums(!is.na(lg)) > 0, , drop = FALSE])
    } else data.proc
  }
 
  if(.on.public.web){
    .set.mbSetObj(mbSetObj)
    return(c(1,taxa_no,sample_no,vari_no, smin,smean,smax,gd_feat,samplemeta_no,tot_size, tree_exist, samname_same, samname_same_number, sample_no_in_outfile, disc_no, cont_no,vari_dup_no,tree_tip,singleton,singleton_length,value_kind));
  }else{
    print("Sanity check passed!")
    
    return(.set.mbSetObj(mbSetObj))
  }
}

#'Function to sanity check on uploaded metabolomics data
#'@description This function performs a sanity check on the uploaded
#'user data. It checks the grouping of samples, if a phylogenetic tree
#'was uploaded.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param disableFilter Booleanmetabo. Set to TRUE to bypass the hard-coded filter
#'to remove features occuring in <2 samples.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export


SanityCheckMetData <- function(mbSetObj,isNormMetInput, disableFilter = FALSE){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  
  feat.sums <- apply(mbSetObj$dataSet$metabolomics$data.orig, 1, function(x){sum(x>0, na.rm=T)});
 
  if(mbSetObj$dataSet$metabolomics$feature.type=="peak" &  any(grepl("[a-z]|[A-Z]|@",mbSetObj$dataSet$metabolomics$comp_metnm))){
   AddErrMsg("The peak format is not correct! Please use Generic Format if the data is a peak table. Note that if retention times are included, they must
                                be formatted with two underscores between the m/z and retention time. ");
      return(0);
  }
  if(disableFilter){
    data.proc <-mbSetObj$dataSet$metabolomics$data.orig
  }else{
    gd.inx <- feat.sums > 1; # occur in at least 2 samples
    if(length(which(gd.inx=="TRUE"))==0){
      AddErrMsg("Reads occur in only one sample.  All these are considered as artifacts and have been removed from data. No data left after such processing.");
      return(0);
    }
    data.proc <- mbSetObj$dataSet$metabolomics$data.orig[gd.inx, ]; 
  }
  
  # filtering the constant features here
  # check for columns with all constant (var=0)
  varCol <- apply(data.proc, 1, var, na.rm=T);
  constCol <- varCol == 0 | is.na(varCol);
  
  # making copy of data.proc
  data.proc <- data.proc[!constCol, ];
  
  if(length(data.proc)==0){
    AddErrMsg("All features are found to be constant and have been removed from data. No data left after such processing.");
    return(0);
  }
  
  # check zero, NA values
  totalCount <- nrow(data.proc)*ncol(data.proc);
  naCount <- sum(is.na(data.proc));
  naPercent <- round(100*naCount/totalCount,1)
  mbSetObj$dataSet$metabolomics$missingCount <- naCount; 
  msg<-paste("A total of ", naCount, " (", naPercent, "%) missing values were detected.", sep="");
  
  
  #Reset to default
  mbSetObj$dataSet$metabolomics$data.filt<-  mbSetObj$dataSet$metabolomics$edit <- NULL;
  
  # replace zero and missing values using Detection Limit for each variable 
  int.mat <- t(ReplaceMissingByLoD(t(data.proc)));   ##notice that samples in column and features in row
  
  mbSetObj$dataSet$metabolomics$proc.feat.num <- ncol(int.mat);
  
  msg<-c(msg, paste("Zero or missing values were replaced by 1/5 of the min positive value for each variable."));
  
  
  mbSetObj$dataSet$metabolomics$check.msg <- msg;
  mbSetObj$dataSet$metabolomics$isNormInput <- isNormMetInput;
  samname_same_number <- sum(row.names(mbSetObj$dataSet$sample_data) %in% colnames(data.proc));
  # now store data.orig to RDS
  shadow_save(mbSetObj$dataSet$metabolomics$data.orig, file="metabo.data.orig.qs");
  shadow_save(int.mat, file="metabo.data.init.qs");
  current.proc$met$data.proc<<-int.mat
  
  if(.on.public.web){
    .set.mbSetObj(mbSetObj)
    return(c(1,length(feat.sums),nrow(data.proc),naPercent,samname_same_number));
  }else{
    print("Sanity check passed!")
    
    return(.set.mbSetObj(mbSetObj))
  }
}


#'Function to filter uploaded data
#'@description This function filters data based on low counts in high percentage samples.
#'Note, first is abundance, followed by variance.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param filt.opt Character, input the low count filter option. "prevalence" to
#'filter based on prevalence in samples, "mean" to filter by the mean abundance value, and
#'"median" to filter by median abundance value.
#'@param count Numeric, input the minimum count. Set to 0 to disable the low count filter.
#'@param smpl.perc Numeric, input the percentage of samples for which to filter low counts.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export

ApplyAbundanceFilter <- function(mbSetObj, filt.opt, count, smpl.perc){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  
  dataName <- mbSetObj$dataSet$name;
  module.type <- mbSetObj$module.type;
  data <- readDataQs("data.prefilt", module.type, dataName);
  #data <- ov_qs_read("data.prefilt");
  
  #this data is used for sample categorial comparision further
  rmn_feat <- nrow(data);
  
  mbSetObj$dataSet$ab.filtered <- FALSE
  
  if(count==0){# no low-count filtering
    kept.inx <- rep(TRUE, rmn_feat);
  }else{
    mbSetObj$dataSet$ab.filtered <- TRUE
    if(filt.opt == "prevalence"){
      rmn_feat <- nrow(data);
      minLen <- smpl.perc*ncol(data);
      kept.inx <- rowSums(data >= count) >= minLen;
    }else if (filt.opt == "mean"){
      filter.val <- rowMeans(data, na.rm=T);
      kept.inx <- filter.val >= count;
    }else if (filt.opt == "median"){
      filter.val <- apply(data, 1, median, na.rm=T);
      kept.inx <- filter.val >= count;
    }
  }
  
  if(sum(kept.inx)==0){
  AddErrMsg(
    paste0(
      "Filtering removed all features (threshold=", count,
      "). If your data is already normalized, set the count filter to 0."
    )
  )
    return(0)
  }
  
  mbSetObj$dataSet$filt.data <- data[kept.inx, ];
  
  if(exists("current.proc")){
    
    current.proc$mic$data.proc<<-mbSetObj$dataSet$filt.data
    
  }
  
  saveDataQs(mbSetObj$dataSet$filt.data, "filt.data.orig", module.type, dataName);
  #shadow_save(mbSetObj$dataSet$filt.data, file="filt.data.orig"); # save an copy
  current.msg <<- paste("A total of ", sum(!kept.inx), " low abundance features were removed based on ", filt.opt, ".", sep="");
  
  return(.set.mbSetObj(mbSetObj));
}

#'Function to filter uploaded data
#'@description This function filters data based on low abundace or variance.
#'Note, this is applied after abundance filter.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param filtopt Character, input the low variance filter option. "iqr" for 
#'inter-quantile range, "sd" for standard deviation, and "cov" for coefficient of variation.
#'@param filtPerct Numeric, input the percentage cutoff for low variance. 
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export

ApplyVarianceFilter <- function(mbSetObj, filtopt, filtPerct){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  dataName <- mbSetObj$dataSet$name;
  module.type <- mbSetObj$module.type;
  data <- mbSetObj$dataSet$filt.data;

  # Sanitize: ensure numeric matrix, convert non-numeric to NA, remove rows with all NA/non-finite
  if(!is.numeric(data)) {
    rn <- rownames(data); cn <- colnames(data);
    data <- matrix(as.numeric(as.matrix(data)), nrow=nrow(data), dimnames=list(rn, cn));
  }
  # Replace non-finite values (Inf, -Inf, NaN) with NA
  data[!is.finite(data)] <- NA;
  # Remove features (rows) that are entirely NA
  all_na <- apply(data, 1, function(row) all(is.na(row)));
  if(any(all_na)) {
    data <- data[!all_na, , drop=FALSE];
  }
  mbSetObj$dataSet$filt.data <- data;

  rmn_feat <- nrow(data);

  filter.val <- nm <- NULL;

  mbSetObj$dataSet$var.filtered <- FALSE

  # Always remove zero-variance features first (essential for downstream methods like DIABLO)
  vars <- apply(data, 1, var, na.rm=TRUE);
  zero.var <- is.na(vars) | vars == 0;
  if(any(zero.var)) {
    message(paste0("Removed ", sum(zero.var), " zero-variance features"))
    data <- data[!zero.var, , drop=FALSE];
  }

  if(filtPerct==0){# only zero-variance removal (already done above)
    remain <- rep(TRUE, nrow(data));
  }else{
    mbSetObj$dataSet$var.filtered <- TRUE

    if (filtopt == "iqr"){
      filter.val <- apply(data, 1, IQR, na.rm=T);
      nm <- "IQR";
    }else if (filtopt == "sd"){
      filter.val <- apply(data, 1, sd, na.rm=T);
      nm <- "standard deviation";
    }else if (filtopt == "cov"){
      mns <- rowMeans(data, na.rm=T);
      sds <- apply(data, 1, sd, na.rm=T);
      filter.val <- abs(sds/mns);
      nm <- "Coeffecient of variation";
    }
    # get the rank
    rk <- rank(-filter.val, ties.method='first');   # ties kept in input order: a random tie-break kept a different feature set on every run of the same data
    var.num <- nrow(data);
    remain <- rk < var.num*(1-filtPerct);
  }
  
  data <- data[remain,];
  
  if(nrow(data) == 0){
    AddErrMsg("No samples remaining after variance filtering!")
    return(0)
  }
  
  mbSetObj$dataSet$filt.data <- data;
  if(exists("current.proc")){ 
    current.proc$mic$data.proc<<-data
  }
  
  #shadow_save(mbSetObj$dataSet$filt.data, file="filt.data.orig"); # save an copy
  saveDataQs(mbSetObj$dataSet$filt.data, "filt.data.orig", module.type, dataName);

  rm.msg1 <- if(filtPerct==0){
    paste0("A total of ", sum(!remain), " low variance features were removed (variance filtering disabled).");
  }else{
    paste0("A total of ", sum(!remain), " low variance features (bottom ", round(filtPerct*100),
           "% by ", nm, ") were removed.");
  }
  rm.msg2 <- paste0("The number of features remains after the data filtering step: ", nrow(data));
  current.msg <<- c(current.msg, rm.msg1, rm.msg2);

  rm.msg1 <- if(filtPerct==0){
    paste0("A total of ```", sum(!remain), "``` low variance features were removed (variance filtering disabled).");
  }else{
    paste0("A total of ```", sum(!remain), "``` low variance features (bottom ```", round(filtPerct*100),
           "```% by ```", nm, "```) were removed.");
  }
  rm.msg2 <- paste0("The number of features remains after the data filtering step: ```", nrow(data), "```.");
  mbSetObj$dataSet$filt.msg <- c(rm.msg1, rm.msg2);

  return(.set.mbSetObj(mbSetObj));
  
}

#'Function to filter uploaded metabolomic data
#'@description .
#'Note, this is applied after abundance filter.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param filtopt Character, input the low variance filter option. "iqr" for 
#'inter-quantile range, "sd" for standard deviation, and "cov" for coefficient of variation.
#'@param filtPerct Numeric, input the percentage cutoff for low variance. 
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export

ApplyMetaboFilter <- function(mbSetObj=NA, filter,  rsd){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  
  data <- mbSetObj$dataSet$metabolomics$data.orig;
  int.mat <- t(data) ;

  # Sanitize: ensure numeric matrix, convert non-numeric to NA, remove features with all NA/non-finite
  if(!is.numeric(int.mat)) {
    rn <- rownames(int.mat); cn <- colnames(int.mat);
    int.mat <- matrix(as.numeric(as.matrix(int.mat)), nrow=nrow(int.mat), dimnames=list(rn, cn));
  }
  # Replace non-finite values (Inf, -Inf, NaN) with NA
  int.mat[!is.finite(int.mat)] <- NA;
  # Remove features (columns) that are entirely NA
  all_na <- apply(int.mat, 2, function(col) all(is.na(col)));
  if(any(all_na)) {
    int.mat <- int.mat[, !all_na, drop=FALSE];
  }

  # Always remove zero-variance features first (essential for downstream methods like DIABLO)
  vars <- apply(int.mat, 2, var, na.rm=TRUE);
  zero.var <- is.na(vars) | vars == 0;
  if(any(zero.var)) {
    int.mat <- int.mat[, !zero.var, drop=FALSE];
  }

  feat.num <- ncol(int.mat);
  feat.nms <- colnames(int.mat);
  nm <- NULL;
  msg <- "";
  if(filter == "none") {
    remain <- rep(TRUE, feat.num);
    n.removed <- sum(!remain);
    if(n.removed > 0) {
      msg <- paste(msg, "Removed", n.removed, "constant variables (zero variance).");
    } else {
      msg <- paste(msg, "No constant variables found. No filtering was applied.");
    }
  }else {
    if (filter == "rsd"){
      sds <- apply(int.mat, 2, sd, na.rm=T);
      mns <- apply(int.mat, 2, mean, na.rm=T);
      filter.val <- abs(sds/mns);
      nm <- "Relative standard deviation";
    }else if (filter == "nrsd" ){
      mads <- apply(int.mat, 2, mad, na.rm=T);
      meds <- apply(int.mat, 2, median, na.rm=T);
      filter.val <- abs(mads/meds);
      nm <- "Non-paramatric relative standard deviation";
    }else if (filter == "mean"){
      filter.val <- apply(int.mat, 2, mean, na.rm=T);
      nm <- "mean";
    }else if (filter == "sd"){
      filter.val <- apply(int.mat, 2, sd, na.rm=T);
      nm <- "standard deviation";
    }else if (filter == "mad"){
      filter.val <- apply(int.mat, 2, mad, na.rm=T);
      nm <- "Median absolute deviation";
    }else if (filter == "median"){
      filter.val <- apply(int.mat, 2, median, na.rm=T);
      nm <- "median";
    }else{ # iqr
      filter.val <- apply(int.mat, 2, IQR, na.rm=T);
      nm <- "Interquartile Range";
    }
    
    # get the rank of the filtered variables
    rk <- rank(-filter.val, ties.method='first');   # ties kept in input order: a random tie-break kept a different feature set on every run of the same data
    
    
    if(feat.num < 250){ # reduce 5%
      remain <- rk < feat.num*0.95;
      msg <- paste(msg, "Further feature filtering based on", nm, "(bottom 5% by rank, ", feat.num, "features before filtering). A total of ",sum(!remain), "features were removed.");
    }else if(feat.num < 500){ # reduce 10%
      remain <- rk < feat.num*0.9;
      msg <- paste(msg, "Further feature filtering based on", nm, "(bottom 10% by rank, ", feat.num, "features before filtering). A total of ",sum(!remain), "features were removed.");
    }else if(feat.num < 1000){ # reduce 25%
      remain <- rk < feat.num*0.75;
      msg <- paste(msg, "Further feature filtering based on", nm, "(bottom 25% by rank, ", feat.num, "features before filtering). A total of ",sum(!remain), "features were removed.");
    }else{ # reduce 40%, if still over 5000, then only use top 5000
      remain <- rk < feat.num*0.6;
      msg <- paste(msg, "Further feature filtering based on", nm, "(bottom 40% by rank, ", feat.num, "features before filtering). A total of ", sum(!remain), "features were removed.");

      if(sum(remain) > 5000){
        remain <- rk < 5000;
        msg <- paste(msg, paste("Reduced further to the top", 5000, "features based on", nm,""));
      }
    }
    
  }
  
  # save a copy for user 
  #fast.write.csv(cbind(filter=filter.val, t(int.mat)), file=paste0("data_prefilter_", filter, ".csv"));
  
  
  filt.res=int.mat[, remain]
  mbSetObj$dataSet$metabolomics$filt.data <- t(filt.res); 
  current.proc$met$data.proc<<-t(filt.res)
  shadow_save(mbSetObj$dataSet$metabolomics$filt.data, file="metabo.filt.data.qs"); # save an copy
  current.msg <<- msg
  mbSetObj$dataSet$metabolomics$filt.msg <- current.msg;
  return(.set.mbSetObj(mbSetObj));
  
}


#'Function to update samples
#'@description This function prunes samples to be included 
#'for downstream analysis.
#'@param mbSetObj Input the name of the mbSetObj.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
UpdateSampleItems <- function(mbSetObj){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  dataName <- mbSetObj$dataSet$name;
  module.type <- mbSetObj$module.type;
  
  if(!exists("smpl.nm.vec")){
    AddErrMsg("Cannot find the current sample names!");
    return(0);
  }
  
  # read from saved original copy
  data.proc.orig  <- ov_qs_read("data.proc.orig");
  proc.phyobj.orig <- ov_qs_read("proc.phyobj.orig");
  hit.inx <- colnames(data.proc.orig) %in% smpl.nm.vec;
  
  #preserving the rownames
  # read from saved prefilt copy
  prefilt.data <- readDataQs("data.prefilt", module.type, dataName);
  tax_nm <- rownames(prefilt.data);
  data.proc <- readDataQs("data.proc", module.type, dataName);
  modi_data <- data.proc[,hit.inx];
  prefilt.data <- modi_data;
  
  #doesn't need to change the names object
  rownames(prefilt.data) <- tax_nm;
  #getting unmatched sample names
  unmhit.indx <- which(hit.inx==FALSE);
  allnm <- colnames(data.proc.orig);
  mbSetObj$dataSet$remsam <- allnm[unmhit.indx];
 
  mbSetObj$dataSet$proc.phyobj <- prune_samples(colnames(prefilt.data),proc.phyobj.orig);
  saveDataQs(prefilt.data, "data.prefilt", module.type, dataName)
  current.msg <<- "Successfully updated the sample items!";
  
  # need to update metadata info after removing samples
  my.meta <- sample_data(mbSetObj$dataSet$proc.phyobj)
  disc.inx <- GetDiscreteInx(my.meta);
  
  if(sum(disc.inx) == 0){
    mbSetObj$poor.replicate <- TRUE;
  }else{
    mbSetObj$poor.replicate <- FALSE;
  }
  
  mbSetObj$dataSet$sample_data <- my.meta

  return(.set.mbSetObj(mbSetObj));

}

#'Update samples at the upload stage
#'@description Subsets the uploaded data to the samples named in smpl.nm.vec,
#'keeping a full copy so excluded samples can be added back. Applies to the
#'abundance table, the sample metadata and, when present, the paired
#'metabolomics table. The sanity check should be re-run afterwards so all
#'derived summaries reflect the new sample set.
#'@param mbSetObj Input the name of the mbSetObj.
#'@export
UpdateUploadedSampleItems <- function(mbSetObj){

  mbSetObj <- .get.mbSetObj(mbSetObj);

  if(!exists("smpl.nm.vec")){
    AddErrMsg("Cannot find the sample names to keep!");
    return(0);
  }

  # Full copies made on first use are the add-back universe. Later pipeline
  # steps mutate several of these in place (the taxonomy table is renamed and
  # pruned when the phyloseq object is built; the sample metadata is converted
  # to a phyloseq sample_data), so every apply restores from these copies and
  # the pipeline re-derives everything from a clean state.
  if(is.null(mbSetObj$dataSet$data.full)){
    mbSetObj$dataSet$data.full <- mbSetObj$dataSet$data.orig;
    sd <- mbSetObj$dataSet$sample_data;
    if(inherits(sd, "sample_data")){ sd <- as(sd, "data.frame"); }
    mbSetObj$dataSet$sample_data.full <- sd;
    if(!is.null(mbSetObj$dataSet$metabolomics$data.orig)){
      mbSetObj$dataSet$metabolomics$data.full <- mbSetObj$dataSet$metabolomics$data.orig;
    }
    if(!is.null(mbSetObj$dataSet$taxa_table)){
      mbSetObj$dataSet$taxa_table.full <- mbSetObj$dataSet$taxa_table;
    }
    if(!is.null(current.proc$mic$data.proc)){
      current.proc$mic$data.proc.full <<- current.proc$mic$data.proc;
    }
  }

  keep <- intersect(colnames(mbSetObj$dataSet$data.full), smpl.nm.vec);
  if(length(keep) < 3){
    AddErrMsg("At least three samples must remain for analysis.");
    return(0);
  }

  mbSetObj$dataSet$data.orig <- mbSetObj$dataSet$data.full[, keep, drop=FALSE];

  sd.full <- mbSetObj$dataSet$sample_data.full;
  mbSetObj$dataSet$sample_data <- sd.full[rownames(sd.full) %in% keep, , drop=FALSE];

  if(!is.null(mbSetObj$dataSet$metabolomics$data.full)){
    met.keep <- intersect(colnames(mbSetObj$dataSet$metabolomics$data.full), keep);
    if(length(met.keep) < 3){
      AddErrMsg("At least three samples must remain in the metabolomics data.");
      return(0);
    }
    mbSetObj$dataSet$metabolomics$data.orig <- mbSetObj$dataSet$metabolomics$data.full[, met.keep, drop=FALSE];
  }

  # Restore the pristine taxonomy table: building the phyloseq object renames
  # feature IDs (e.g. ASV sequences) and prunes rows in place, so a later
  # re-build against re-subset raw data must start from the original table.
  if(!is.null(mbSetObj$dataSet$taxa_table.full)){
    mbSetObj$dataSet$taxa_table <- mbSetObj$dataSet$taxa_table.full;
  }

  # Keep the in-memory working copy aligned with the kept samples.
  if(!is.null(current.proc$mic$data.proc.full)){
    cp <- current.proc$mic$data.proc.full;
    ck <- intersect(colnames(cp), keep);
    current.proc$mic$data.proc <<- cp[, ck, drop=FALSE];
  }

  # Remove derived artifacts written for the previous sample set; the next
  # processing pass rebuilds all of them from the updated inputs.
  for(f in c("phyloseq_prenorm_objs.qs", "phyloseq_objs.qs", "prescale.phyobj.qs",
             "metabo.prenorm.qs", "metabo.complete.norm.qs", "metabo.row.norm.qs",
             "metabo.filt.data.qs")){
    if(file.exists(f)) unlink(f);
    fa <- sub("\\.qs$", ".arrow", f);
    if(file.exists(fa)) unlink(fa);
  }

  excluded <- setdiff(colnames(mbSetObj$dataSet$data.full), keep);
  mbSetObj$dataSet$remsam <- excluded;
  current.msg <<- paste0(length(keep), " samples kept; ", length(excluded), " excluded.");

  return(.set.mbSetObj(mbSetObj));
}

#'Function to perform normalization
#'@description This function performs normalization on the uploaded
#'data.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param rare.opt Character, "rarewi" to rarefy the data and 
#'"none" to not.
#'@param scale.opt Character, input the name of the data scaling option.
#'"colsum" for total sum scaling, "CSS" for cumulative sum scaling,
#' "upperquartile" for upper-quartile normalization, and "none" to none.
#'@param transform.opt Character, input the name of the data transformation
#'to be applied. "rle" for relative log expression, "TMM" for trimmed mean of 
#'M-values, "clr" for centered log ratio, and "none" for none.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'@import edgeR
#'@import metagenomeSeq
PerformNormalization <- function(mbSetObj, rare.opt, scale.opt, transform.opt,isAutoScale=F, rareDepth=NULL){

  mbSetObj <- .get.mbSetObj(mbSetObj);
  dataName <- mbSetObj$dataSet$name;
  module.type <- mbSetObj$module.type;
  data <- readDataQs("filt.data.orig", module.type, dataName);
  saveDataQs(mbSetObj$dataSet$proc.phyobj, "orig.phyobj", module.type, dataName);  
  # now proc.phyobj is now filtered data
  tax_nm <- rownames(data);
  msg <- NULL;
  
  #rarefying (should?) affect filt.data in addition to norm 
  
  if(rare.opt != "none"){
    data <- ValidateRarefactionData(data)
    if(is.null(data)) return(0)
    data <- PerformRarefaction(mbSetObj, data, rare.opt,rareDepth);
    if(is.null(data)){
       return(0)
     }
    tax_nm <- rownames(data);
    msg <- c(msg, paste("Performed data rarefaction."));
    
    ###### note, rarefying (should?) affect filt.data in addition to norm
    # PerformRarefaction returns the otu_table itself (not a phyloseq object), so no @otu_table
    mbSetObj$dataSet$filt.data <- data;
    mbSetObj$dataSet$filt.rarefied <- TRUE;
  }else{
    # an earlier run of this step rarefied filt.data; this run does not, so put the filtered counts back
    if(isTRUE(mbSetObj$dataSet$filt.rarefied)) mbSetObj$dataSet$filt.data <- data;
    mbSetObj$dataSet$filt.rarefied <- FALSE;
    msg <- c(msg, paste("No data rarefaction was performed."));
  }
  
  # create phyloseq obj - preserve phylogenetic tree if present
  mbSetObj$dataSet$sample_data$sample_id <- rownames(mbSetObj$dataSet$sample_data);
  sample_table <- sample_data(mbSetObj$dataSet$sample_data, errorIfNULL=TRUE);
  orig.phyobj <- readDataQs("orig.phyobj", module.type, dataName);
  orig.tree <- access(orig.phyobj, "phy_tree", errorIfNULL = FALSE);
  # orig.phyobj is what an earlier run of this step left, with its tree already pruned to that run's taxa; the tree as uploaded is in proc.phyobj.orig
  first.obj <- readDataQs("proc.phyobj.orig", module.type, dataName);
  first.tree <- if(is.null(first.obj)) NULL else access(first.obj, "phy_tree", errorIfNULL = FALSE);
  if(!is.null(first.tree) && sum(rownames(data) %in% first.tree$tip.label) >= sum(rownames(data) %in% orig.tree$tip.label)){
    orig.tree <- first.tree;
  }
  if(!is.null(orig.tree)) {
    # prune tree to match surviving taxa after filtering/rarefaction
    current.taxa <- taxa_names(otu_table(data, taxa_are_rows = TRUE));
    tree.tips <- orig.tree$tip.label;
    tips.to.keep <- tree.tips[tree.tips %in% current.taxa];
    if(length(tips.to.keep) >= 2) {
      pruned.tree <- ape::keep.tip(orig.tree, tips.to.keep);
      mbSetObj$dataSet$proc.phyobj <- merge_phyloseq(otu_table(data,taxa_are_rows =TRUE), sample_table, mbSetObj$dataSet$taxa_table, pruned.tree);
    } else {
      mbSetObj$dataSet$proc.phyobj <- merge_phyloseq(otu_table(data,taxa_are_rows =TRUE), sample_table, mbSetObj$dataSet$taxa_table);
    }
  } else {
    mbSetObj$dataSet$proc.phyobj <- merge_phyloseq(otu_table(data,taxa_are_rows =TRUE), sample_table, mbSetObj$dataSet$taxa_table);
  }
  
  
  #make hierarchies
  if(mbSetObj$module.type=="sdp" | mbSetObj$micDataType=="ko"){
    ranks <- "OTU"
  }else{
    ranks <- c(GetMetaTaxaInfo(mbSetObj), "OTU")
    ranks <- unique(ranks)
  } 
  
  # start with lowest
  data.list <- list()
  data.list$merged_obj <- vector(length = length(ranks), "list")
  data.list$count_tables <- vector(length = length(ranks), "list")
  names(data.list$count_tables) <- names(data.list$merged_obj) <- ranks
  
  for(i in 1:length(ranks)){
    phyloseq.obj <- UtilMakePhyloseqObjs(mbSetObj, ranks[i])
    data.list$merged_obj[[i]] <- phyloseq.obj
    count.table <- UtilMakeCountTables(phyloseq.obj, ranks[i])
    data.list$count_tables[[i]] <- count.table
  }
  
  ##### The prenorm object is the filter result of the raw counts and also affected by the rarefy option 
  ### Note the counts table have different row numbers with the merged_obj as the otus without taxonomy assignment at a certain level will be merged in the count table.
  saveDataQs(data.list, "phyloseq_prenorm_objs.qs", module.type, dataName);  
  
  
  for(i in 1:length(ranks)){
    
    data <- data.list$count_tables[[i]]
    if(scale.opt != "none"){
      if(scale.opt=="colsum"){
        data <- sweep(data, 2, colSums(data), FUN="/")
        #data <- data*10000000;
        data <- data*1000000;
        if(i==1){
          msg <- c(msg, paste("Performed ```total sum scaling``` normalization."));
        }
      }else if(scale.opt=="upperquartile"){
        # edgeR quarantined — isolate calcNormFactors in subprocess. The table is the counts scaled by each sample's
        # effective library size (edgeR::cpm with the factors): the counts plus one were returned with the factors
        # left unused, so "upper quartile normalization" changed nothing.
        otuUQ <- rsclient_isolated_exec(
          func_body = function(input_data) {
            require(edgeR)
            x <- input_data$counts + 1
            y <- edgeR::DGEList(counts = x, remove.zeros = TRUE)
            edgeR::cpm(edgeR::calcNormFactors(y, method = input_data$method))
          },
          input_data = list(counts = data, method = "upperquartile"),
          packages = c("edgeR", "qs2"), timeout = 120, output_type = "qs2"
        )
        if (is.list(otuUQ) && isFALSE(otuUQ$success)) { AddErrMsg(otuUQ$message); return(0) }
        data <- as.matrix(otuUQ);
        if(i==1){
          msg <- c(msg, paste("Performed ```upper quartile``` normalization"));
        }
      }else if(scale.opt=="CSS"){
        # metagenomeSeq quarantined — isolate in subprocess
        css_result <- rsclient_isolated_exec(
          func_body = function(input_data) {
            require(metagenomeSeq)
            data1 <- as(input_data$counts, "matrix")
            dataMR <- metagenomeSeq::newMRexperiment(data1)
            dataMR <- metagenomeSeq::cumNorm(dataMR, p = metagenomeSeq::cumNormStat(dataMR))
            metagenomeSeq::MRcounts(dataMR, norm = TRUE)
          },
          input_data = list(counts = data),
          packages = c("metagenomeSeq", "qs2"), timeout = 120, output_type = "qs2"
        )
        if (is.list(css_result) && isFALSE(css_result$success)) { AddErrMsg(css_result$message); return(0) }
        data <- css_result
        if(i==1){
          msg <- c(msg, paste("Performed ```cumulative sum scaling``` normalization"));
        }
      }else{
        if(scale.opt!="auto" & i==1){
          print(paste("Unknown scaling parameter:", scale.opt));
        }
      }
    }else{
      if(i==1){
        msg <- c(msg, paste("No data scaling was performed."));
      }
    }
    
    if(transform.opt != "none"){
      if(transform.opt %in% c("rle", "TMM")){
        # edgeR quarantined — isolate calcNormFactors in subprocess. The table is the counts scaled by each sample's
        # effective library size (edgeR::cpm with the factors): the counts plus one were returned with the factors
        # left unused, so "TMM normalization" changed nothing.
        edger_method <- if (transform.opt == "rle") "RLE" else "TMM"
        otuNorm <- rsclient_isolated_exec(
          func_body = function(input_data) {
            require(edgeR)
            x <- input_data$counts + 1
            y <- edgeR::DGEList(counts = x, remove.zeros = TRUE)
            edgeR::cpm(edgeR::calcNormFactors(y, method = input_data$method))
          },
          input_data = list(counts = data, method = edger_method),
          packages = c("edgeR", "qs2"), timeout = 120, output_type = "qs2"
        )
        if (is.list(otuNorm) && isFALSE(otuNorm$success)) { AddErrMsg(otuNorm$message); return(0) }
        data <- as.matrix(otuNorm);
        if(i==1){
          msg <- c(msg, paste0("Performed ```", edger_method, "``` Normalization"));
        }
      }else if(transform.opt=="clr"){
        data <- apply(data, 2, clr_transform);
        if(i==1){        
          msg <- "Performed ```centered-log-ratio (CLR)``` normalization."
        }
      }else{
        if(scale.opt!="auto" & i==1){
          print(paste("Unknown scaling parameter:", transform.opt));
        }
      }
    }else{
      if(i==1){        
        msg <- c(msg, paste("No data transformation was performed."));
      }
    }
    data.list$count_tables[[i]] <- data
    
    if(ranks[i]=="OTU"){
      otu.tab <- otu_table(data,taxa_are_rows =TRUE);
      data.list$merged_obj[[i]] <- merge_phyloseq(otu.tab, sample_data(data.list$merged_obj[[i]]), mbSetObj$dataSet$taxa_table);
    }else{
      otu.tab <- otu_table(data,taxa_are_rows =TRUE);
      tax.tab <- tax_table(data.list$merged_obj[[i]])
      nm <- as.character(tax.tab[,ranks[i]])
      nm[is.na(nm)|nm==""|nm==" "] <- "Not_Assigned";
      rownames(tax.tab) <- nm
      tax.tab <- tax.tab[!(duplicated(nm)),] 
      tax.tab[which(rownames(tax.tab)=="Not_Assigned"),] <- NA
      data.list$merged_obj[[i]] <- merge_phyloseq(otu.tab, sample_data(data.list$merged_obj[[i]]), tax.tab);
    }
  }
  
  #using the OTU level for plotting when first initialize
  mbSetObj$dataSet$norm.phyobj <- data.list$merged_obj[["OTU"]];
  mbSetObj$dataSet$norm.msg <- msg;
  
  ### prepare for mmp module
  ## -----------------------------------------------------------------------
  ## MMP DATA FLOW NOTE (for future development):
  ##
  ## current.proc$mic$data.proc / current.proc$met$data.proc:
  ##   - Always holds the LATEST processed state of the data
  ##   - After filtering: holds filtered data
  ##   - After normalization: overwritten with normalized data
  ##   - After autoScale (Update button): overwritten with normalized+autoScaled data
  ##   - All MMP integration methods (CompareMic/Met, Procrustes, DIABLO,
  ##     correlation heatmap, etc.) read from data.proc
  ##
  ## current.proc$mic$data.norm.orig / current.proc$met$data.norm.orig:
  ##   - Immutable copy of normalized data (set once during normalization)
  ##   - Used as source for autoScale toggle: checked -> AutoScale(norm.orig),
  ##     unchecked -> restore from norm.orig
  ##
  ## current.proc$mic$data.norm / current.proc$met$data.norm:
  ##   - Tracks data.proc after normalization (used by PCA/Density plots)
  ##
  ## Filtered data is preserved separately in:
  ##   - mbSetObj$dataSet$filt.data (microbiome) / filt.data.orig on disk
  ##   - mbSetObj$dataSet$metabolomics$filt.data / metabo.filt.data.qs on disk
  ##   - phyloseq_prenorm_objs.qs (pre-normalization count tables at all levels)
  ##
  ## NOTE: MDP module uses data.proc differently — it holds filtered data
  ##   for ecological analyses. Do NOT change MDP data flow.
  ## -----------------------------------------------------------------------
  if(exists("current.proc")){
    shadow_save(data.list,"prescale.phyobj.qs")
    norm.otu <- data.list$count_tables[["OTU"]]
    # data.norm.orig keeps the (non-negative) library-normalized counts as the
    # pre-auto-scale baseline (used for the "Before" density panel and as the
    # restore source for the auto-scale toggle). When "auto" scaling is
    # requested the integration/plot view (data.norm / data.proc) holds the
    # per-feature standardized (z-score) values, while the phyloseq merged
    # object built above stays library-normalized so the count-based ecological
    # methods are unaffected. Features are rows, so standardize row-wise.
    current.proc$mic$data.norm.orig <<- norm.otu
    # Auto-scale (per-feature z-score) when scale.opt=="auto" OR the isAutoScale
    # flag is set true. The flag lets a caller library-normalize (e.g. colsum /
    # total-sum scaling) AND auto-scale on top — e.g. MMP integration, so the
    # microbiome layer is standardized like the metabolite layer's AutoNorm.
    # norm.otu stays the (non-negative) library-norm baseline in data.norm.orig;
    # data.norm / data.proc hold the standardized values for plots + integration.
    if(scale.opt == "auto" || tolower(as.character(isAutoScale)) %in% c("true", "t")){
      scaled.otu <- t(apply(norm.otu, 1, AutoNorm))
      dimnames(scaled.otu) <- dimnames(norm.otu)
      scaled.otu[!is.finite(scaled.otu)] <- 0   # constant features (sd 0) -> NaN
      current.proc$mic$data.norm <<- scaled.otu
      current.proc$mic$data.proc <<- scaled.otu
      msg <- c(msg, "Performed ```auto-scaling``` (per-feature standardization).")
    } else {
      current.proc$mic$data.norm <<- norm.otu
      current.proc$mic$data.proc <<- norm.otu
    }
  }
  ### Normalized object for each taxonomy level
  saveDataQs(data.list, "phyloseq_objs.qs", module.type, dataName);
  current.msg <<- msg;
  mbSetObj$dataSet$norm.msg <- paste(msg, collapse=" ");
  return(.set.mbSetObj(mbSetObj));
}

#'Function to perform normalization on metabolomics data
#'@description This function performs normalization on the uploaded metabolomics
#'data.
#@param rowNorm Select the option for row-wise normalization, "QuantileNorm" for Quantile Normalization, 
#'"SumNorm" for Normalization to constant sum, 
#'"MedianNorm" for Normalization to sample median, and 
#'@param transNorm Select option to transform the data, "LogNorm" for Log Normalization,
#'and "CrNorm" for Cubic Root Transformation. 
#'@param scaleNorm Select option for scaling the data, "MeanCenter" for Mean Centering,
#'"AutoNorm" for Autoscaling, "ParetoNorm" for Pareto Scaling, amd "RangeNorm" for Range Scaling.
#'@param ref Input the name of the reference sample or the reference feature, use " " around the name.  
#'@param ratio This option is only for biomarker analysis.
#'@param ratioNum Relevant only for biomarker analysis.  
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'@import edgeR
#'@import metagenomeSeq
PerformMetaboNormalization <- function(mbSetObj, rowNorm, transNorm, scaleNorm, ...){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  data <-t(mbSetObj$dataSet$metabolomics$filt.data);
  # Save pre-normalization metabolomics data for before/after comparison
  shadow_save(t(data), file="metabo.prenorm.qs");

  msg <- "";
  
  colNames <- colnames(data);
  rowNames <- rownames(data);
  
  # row-wise normalization
  if(rowNorm=="QuantileNorm"){
    
    data<-t(preprocessCore::normalize.quantiles(t(data), copy=FALSE));
    # this can introduce constant variables if a variable is 
    # at the same rank across all samples (replaced by its average across all)
    varCol <- apply(data, 2, var, na.rm=T);
    constCol <- (varCol == 0 | is.na(varCol));
    constNum <- sum(constCol, na.rm=T);
    if(constNum > 0){
      print(paste("After quantile normalization", constNum, "features with a constant value were found and deleted."));
      data <- data[,!constCol, drop=FALSE];
      colNames <- colnames(data);
      rowNames <- rownames(data);
    }
    rownm<-"Quantile Normalization";
  }else if(rowNorm=="SumNorm"){
    # OPTIMIZED: Vectorized row normalization instead of t(apply())
    # Avoid double transpose and apply() overhead
    row_sums <- rowSums(data, na.rm=T);
    data <- 1000 * data / row_sums;
    rownm<-"Normalization to constant sum";
  }else if(rowNorm=="MedianNorm"){
    # OPTIMIZED: Vectorized row normalization instead of t(apply())
    # Use sweep() for efficient row-wise division
    row_medians <- apply(data, 1, median, na.rm=T);
    data <- sweep(data, 1, row_medians, FUN="/");
    rownm<-"Normalization to sample median";
  }else{
    # nothing to do
    rownm<-"N/A";
  }
  
  if(rownm!="N/A"){
    msg <- paste(rownm,"performed.")
    
  }
  # use apply will lose dimension info (i.e. row names and colnames)
  rownames(data)<-rowNames;
  colnames(data)<-colNames;
  
  # record row-normed data for fold change analysis (b/c not applicable for mean-centered data)
  row.norm <- as.data.frame(CleanData(data, T, T)); #moved below ratio 
  shadow_save(row.norm, file="metabo.row.norm.qs");
  # transformation
  # may not be able to deal with 0 or negative values
  if(transNorm=='LogNorm'){
    min.val <- min(abs(data[data!=0]))/10;
    data<-apply(data, 2, LogNorm, min.val);
    transnm<-"Log10 Normalization";
  }else if(transNorm=='SrNorm'){
    min.val <- min(abs(data[data!=0]))/10;
    data<-apply(data, 2, SquareRootNorm, min.val);
    transnm<-"Square Root Transformation";
  }else if(transNorm=='CrNorm'){
    norm.data <- abs(data)^(1/3);
    norm.data[data<0] <- - norm.data[data<0];
    data <- norm.data;
    transnm<-"Cubic Root Transformation";
  }else{
    transnm<-"N/A";
  }
  
  if(transnm!="N/A"){
    msg <- paste(msg,paste(transnm,"performed."))
    
  }
  # scaling
  if(scaleNorm=='MeanCenter'){
    data<-apply(data, 2, function(x){
      x - mean(x);
    });
    scalenm<-"Mean Centering";
  }else if(scaleNorm=='AutoNorm'){
    data<-apply(data, 2, function(x){
      (x - mean(x))/sd(x, na.rm=T);
    });
    scalenm<-"Autoscaling";
  }else if(scaleNorm=='ParetoNorm'){
    data<-apply(data, 2, function(x){
      (x - mean(x))/sqrt(sd(x, na.rm=T));
    });
    scalenm<-"Pareto Scaling";
  }else if(scaleNorm=='RangeNorm'){
    data<-apply(data, 2, function(x){
      if(max(x) == min(x)){
        x;
      }else{
        (x - mean(x))/(max(x)-min(x));
      }
    });
    scalenm<-"Range Scaling";
  }else{
    scalenm<-"N/A";
  }
  
  if(scalenm!="N/A"){
    msg <- paste(msg,paste(scalenm,"performed."))
    
  }
  # note after using "apply" function, all the attribute lost, need to add back
  rownames(data)<-rowNames;
  colnames(data)<-colNames;
  
  # need to do some sanity check, for log there may be Inf values introduced
  data <- CleanData(data, T, F);
  
  
  mbSetObj$dataSet$metabolomics$norm.data <- t(as.data.frame(data)); ## feature in row and sample in column
  
  shadow_save( mbSetObj$dataSet$metabolomics$norm.data, file="metabo.complete.norm.qs");

  ## See MMP DATA FLOW NOTE in PerformNormalization above
  current.proc$met$data.norm.orig <<- t(as.data.frame(data))
  current.proc$met$data.norm <<- t(as.data.frame(data))
  current.proc$met$data.proc <<- t(as.data.frame(data))
  
  mbSetObj$dataSet$metabolomics$rownorm.method <- rownm;
  mbSetObj$dataSet$metabolomics$trans.method <- transnm;
  mbSetObj$dataSet$metabolomics$scale.method <- scalenm;
  
  #using this object for plotting
  if(rownm=="N/A" & transnm=="N/A" & scalenm=="N/A"){
    current.msg <<- "No normalization was performed";
  }else{
    current.msg <<-msg
  }
  
  mbSetObj$dataSet$metabolomics$norm.msg <- current.msg;
  
  return(.set.mbSetObj(mbSetObj));
}

#'Get function to obtain the library scale for rarefraction
GetLibscale <- function(mbSetObj){
  if (!"methods" %in% loadedNamespaces()) {
    suppressMessages(library(methods))
  }
  mbSetObj <- .get.mbSetObj(mbSetObj);
  dataName <- mbSetObj$dataSet$name;
  module.type <- mbSetObj$module.type;
  data <- readDataQs("filt.data.orig", module.type, dataName);
  data <- data.matrix(data);
  tax_nm<-rownames(data);
  data <- round(data);
  
  # create phyloseq obj
  otu.tab<-otu_table(data,taxa_are_rows =TRUE);
  taxa_names(otu.tab)<-tax_nm;
  
  mbSetObj$dataSet$sample_data$sample_id<-rownames(mbSetObj$dataSet$sample_data);
  sample_table<-sample_data(mbSetObj$dataSet$sample_data, errorIfNULL=TRUE);
  phy.obj<-merge_phyloseq(otu.tab,sample_table);
 return(c(min(sample_sums(phy.obj)),quantile(sample_sums(phy.obj) ,0.75)))

}



#'Utility function to perform rarefraction (used by PerformNormalization)
#'@description This function performs rarefraction on the uploaded
#'data.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param data Input the data.
#'@param rare.opt Input the option for rarefying the microbiome data.
#'"rarewi" to rarefy with replacement to the minimum library depth and 
#'"rarewo" to rarefy without replacemet to the minimum library depth.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
PerformRarefaction <- function(mbSetObj, data, rare.opt,rareDepth=NULL){
  mbSetObj <- .get.mbSetObj(mbSetObj);

  data <- data.matrix(data);
  tax_nm<-rownames(data);
  # data must be count data (not contain fractions)
  data <- round(data);
  
  if(is.null(rareDepth)){
    rare.opt <- "rarewi"; # use default
  }

  # create phyloseq obj
  otu.tab<-otu_table(data,taxa_are_rows =TRUE);
  taxa_names(otu.tab)<-tax_nm;
  
  mbSetObj$dataSet$sample_data$sample_id<-rownames(mbSetObj$dataSet$sample_data);
  sample_table<-sample_data(mbSetObj$dataSet$sample_data, errorIfNULL=TRUE);
  phy.obj<-merge_phyloseq(otu.tab,sample_table);
  msg<-NULL;
  
  # first doing rarefaction, this is on integer or count data
  if(rare.opt=="rarewi"){
  
  phy.obj <- tryCatch({
        # Your function call
    # NOTE: no return() here. return() inside a tryCatch BODY returns from the ENCLOSING
    # function, so this exited PerformRarefaction with a phyloseq object and never reached
    # the otu_table(phy.obj) conversion at the end. The block's value is assigned to
    # phy.obj, which is what the code below expects.
        rarefy_even_depth(phy.obj, replace=TRUE,rngseed = T)
    }, error = function(e) {
        # Custom error handling
        err.vec <<- e$message
        # Return NULL or some other value indicating failure
        return(NULL)
    }
  )
  if(is.null(phy.obj)){
    return(NULL)
  }else{
    msg <- c(msg, paste("Rarefy with replacement to minimum library depth."));
  }
 
}else if(rare.opt=="rarewo"){ # this is not shown on web due to computational issue

  phy.obj <- tryCatch({
    # Your function call
    # NOTE: no return() here. return() inside a tryCatch BODY returns from the ENCLOSING
    # function, so this exited PerformRarefaction with a phyloseq object and never reached
    # the otu_table(phy.obj) conversion at the end. The block's value is assigned to
    # phy.obj, which is what the code below expects.
    rarefy_even_depth(phy.obj, replace=FALSE,rngseed = T)
  }, error = function(e) {
    # Custom error handling
    err.vec <<- e$message
    # Return NULL or some other value indicating failure
    return(NULL)
  }
  )
  if(is.null(phy.obj)){
    return(NULL)
  }else{
    msg <- c(msg, paste("Rarefaction without replacement to minimum library depth."));
  }
  
}else if(rare.opt=="rareto"){
  print(max((sample_sums(phy.obj))))

  if(max((sample_sums(phy.obj)))<rareDepth){
     AddErrMsg("The specified library depth exceeds that of all samples! Please provide a suitable depth value for rarefaction!")
     return(NULL)
  }
  phy.obj <- tryCatch({
    # Your function call
    # NOTE: no return() here. return() inside a tryCatch BODY returns from the ENCLOSING
    # function, so this exited PerformRarefaction with a phyloseq object and never reached
    # the otu_table(phy.obj) conversion at the end. The block's value is assigned to
    # phy.obj, which is what the code below expects.
    rarefy_even_depth(phy.obj, sample.size = rareDepth,replace=TRUE,rngseed = T)
  }, error = function(e) {
    # Custom error handling
    err.vec <<- e$message
    # Return NULL or some other value indicating failure
    return(NULL)
  }
  )
  if(is.null(phy.obj)){
    return(NULL)
  }else{
    msg <- c(msg, paste("Rarefy with replacement to selected library depth."));
  }

}
  msg <- paste(msg, collapse=" ");
  #print(msg);
  cleanMem();
  otu.tab <- otu_table(phy.obj);
  return(otu.tab);
}

#'Function to plot rarefraction curves
#'@description This function plots rarefraction curves from the uploaded
#'data for both sample-wise or group-wise
#'@param mbSetObj Input the name of the mbSetObj.
#'@param graphName Input the name of the plot.
#'@param variable Input the experimental factor.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'@import vegan

PlotRareCurve <- function(mbSetObj, graphName, variable){

  mbSetObj <- .get.mbSetObj(mbSetObj);
  set.seed(13789);

  # Build the phyloseq object the rest of this function has always assumed `data` to be. It used to
  # do data.matrix(filt.data) and then call otu_table(data) and sample_data(data) on the result,
  # which cannot work for any class filt.data takes: a phyloseq dies in data.matrix() ("no method
  # for coercing this S4 class to a vector"), a plain matrix dies in otu_table() ("argument
  # taxa_are_rows is missing, with no default"), and an otu_table dies in sample_data() ("sam_data
  # slot is empty"). So the rarefaction curve could not be drawn at all. This is the construction
  # the box-plot path uses (general_anal.R:472): counts as uploaded, taxa in rows, the sample table
  # from proc.phyobj. taxa_names is set from filt.data afterwards, as the other callers do.
  counts <- .counts.or.as.uploaded(mbSetObj, mbSetObj$dataSet$filt.data);
  data <- merge_phyloseq(otu_table(counts, taxa_are_rows = TRUE),
                         sample_data(mbSetObj$dataSet$proc.phyobj, errorIfNULL = TRUE));
  taxa_names(data) <- rownames(mbSetObj$dataSet$filt.data);
  # as(x, "matrix"), not as.matrix(): otu_table extends matrix, so as.matrix() hands back the S4
  # object, and vegan::rarecurve below indexes it with a logical (x[x > 0]) and fails with
  # "(subscript) logical subscript too long".
  rarefaction_curve_data <- as(otu_table(data), "matrix");

  #sample-wise
  subsmpl=50;

  if (ncol(rarefaction_curve_data)>subsmpl) {
    ss  = sample(ncol(rarefaction_curve_data), subsmpl);
    rarefaction_curve_data = rarefaction_curve_data[,ss,drop=FALSE];
    #retaining the column names
    data<-prune_samples(colnames(rarefaction_curve_data),data);
  }

  # `colors` and `cls.lbls` below are matched to the columns of rarefaction_curve_data positionally,
  # and neither merge_phyloseq nor prune_samples (which keeps the object's own sample order, not the
  # order of the names handed to it) promises that order, so align the metadata to the matrix here.
  sam_data<-sample_data(data)[colnames(rarefaction_curve_data), ];
  raremax <- min(rowSums(t(rarefaction_curve_data)));

  #getting colors
  grp.num <- length(levels(as.factor(sam_data[[variable]])));

  if(grp.num<9){
    dist.cols <- 1:grp.num + 1;
    lvs <- levels(as.factor(sam_data[[variable]]));
    colors <- vector(mode="character", length=length(as.factor(sam_data[[variable]])));

    for(i in 1:length(lvs)){
      colors[as.factor(sam_data[[variable]]) == lvs[i]] <- dist.cols[i];
    }
  }else{
    colors<-"blue";
  }

  # Pre-compute group-level data (lightweight, no quarantined packages)
  plot.data <- rarefaction_curve_data;
  cls.lbls <- as.factor(sam_data[[variable]]);
  grp.lvls <- levels(cls.lbls);
  grp.num.grp <- length(grp.lvls);
  grp.data <- list();

  for(lvl in grp.lvls){
    grp.data[[lvl]] <- rowSums(plot.data[, cls.lbls == lvl, drop = FALSE])
  }

  raremax.grp <- min(unlist(lapply(grp.data, sum)));
  grp.data <- data.frame(grp.data,check.names=FALSE);
  dist.cols.grp <- 1:grp.num.grp + 1;

  # rarecurve requires vegan — isolate in subprocess
  tryCatch({
    rsclient_isolated_exec(
      func_body = function(input_data) {
        require(vegan)
        Cairo::Cairo(file = input_data$graphName, unit = "in", dpi = 96,
                     width = 12.5, height = 6.7, type = "png", bg = "white")
        # Sample-level rarecurve
        vegan::rarecurve(t(input_data$rc_data), step = 20, sample = input_data$raremax,
                         col = input_data$colors, cex = 0.6,
                         xlab = "Sequencing depth", ylab = "Observed Species")
        if (!is.null(input_data$lvs)) {
          legend("bottomright", input_data$lvs,
                 lty = rep(1, input_data$grp_num), col = input_data$dist_cols)
        }
        # Group-level rarecurve
        vegan::rarecurve(t(input_data$grp_data), step = 20, sample = input_data$raremax_grp,
                         col = input_data$dist_cols_grp, lwd = 2, cex = 1.5,
                         xlab = "Sequencing depth", ylab = "Observed Species")
        legend("bottomright", input_data$grp_lvls,
               lty = rep(1, input_data$grp_num_grp), col = input_data$dist_cols_grp)
        dev.off()
        return(TRUE)
      },
      input_data = list(
        graphName = graphName, rc_data = rarefaction_curve_data,
        raremax = raremax, colors = colors,
        lvs = if (exists("lvs")) lvs else NULL,
        grp_num = grp.num, dist_cols = if (exists("dist.cols")) dist.cols else NULL,
        grp_data = grp.data, raremax_grp = raremax.grp,
        dist_cols_grp = dist.cols.grp, grp_lvls = grp.lvls, grp_num_grp = grp.num.grp
      ),
      packages = c("vegan", "Cairo", "qs2"),
      timeout = 180,
      output_type = "qs"
    )
  }, error = function(e) {
    AddErrMsg(paste("PlotRareCurve failed:", e$message))
    return(0)
  })

  return(.set.mbSetObj(mbSetObj))
}

#'Function to plot library size 
#'@description This function creates a plot summarizing the library
#'size of microbiome dataset.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param imgName Character, input the name
#'of the plot.
#'@param format Character, input the preferred
#'format of the plot. By default it is set to "png".
#'@param dpi Numeric, input the dots per inch. By default
#'it is set to 72.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
PlotLibSizeView <- function(mbSetObj, origImgName="",format="png", dpi=default.dpi, dataName="", interactive=F){

  mbSetObj <- .get.mbSetObj(mbSetObj)
  library(ggplot2)
  library(dplyr)
  
  if(dataName != ""){
    ind <- TRUE
  } else {
    dataName <- mbSetObj$dataSet$name
    ind <- FALSE
  }
  
  module.type <- mbSetObj$module.type
  colLegendNm="";
  if(all(c(mbSetObj$module.type == "meta", !ind))){
    sums.list <- list()
    datanm.list <- list()
    for(i in 1:length(mbSetObj$dataSets)){
      dataName <- mbSetObj$dataSets[[i]]$name
      data.proc <- readDataQs("data.proc", module.type, dataName)
      data_bef <- data.matrix(data.proc)
      smpl.sums <- colSums(data_bef)
      names(smpl.sums) <- colnames(data_bef)
      smpl.sums <- sort(smpl.sums)
      sums.list[[i]] <- smpl.sums
      datanm.list[[i]] <- rep(dataName,length(smpl.sums)) 
    }
    smpl.sums <- unlist(sums.list);
    col.vec <- unlist(datanm.list);
    colLegendNm = "Dataset";
  
  } else {
    data.proc <- readDataQs("data.proc", module.type, dataName)
    data_bef <- data.matrix(data.proc)
    smpl.sums <- colSums(data_bef)
    names(smpl.sums) <- colnames(data_bef)
    smpl.sums <- sort(smpl.sums)

    # Defensive handling of sample_data which may be S4 class or data.frame
    sample_df <- mbSetObj$dataSet$sample_data
    if (!is.data.frame(sample_df)) {
      # Convert S4 or other class to data.frame
      sample_df <- tryCatch({
        as.data.frame(sample_df, stringsAsFactors = FALSE)
      }, error = function(e) {
        # If conversion fails, create a fallback with sample names
        data.frame(Group = rep("Sample", length(smpl.sums)), row.names = names(smpl.sums))
      })
    }

    # Safe subsetting with defensive checks
    matched_idx <- match(names(smpl.sums), rownames(sample_df))
    if (any(is.na(matched_idx))) {
      # Fallback if rownames don't match
      col.vec <- rep("Sample", length(smpl.sums))
    } else if (ncol(sample_df) >= 1) {
      col.vec <- as.vector(sample_df[matched_idx, 1])
    } else {
      col.vec <- rep("Sample", length(smpl.sums))
    }
    colLegendNm = "Group";
  
  }
  
  # save the full lib size 
  fast.write(cbind(Size=smpl.sums), file="norm_libsizes.csv");
  
  # Create a data frame for ggplot
  if(is.data.frame(col.vec)) col.vec <- as.character(col.vec[[colnames(col.vec)]]);
  multi <- colLegendNm == "Dataset";
  library_size_data <- data.frame(Sample = names(smpl.sums), LibrarySize = as.numeric(smpl.sums), group = as.character(col.vec),
                                  dataset = if(multi) as.character(col.vec) else "", stringsAsFactors = FALSE);
  # each dataset keeps its own order: samples ranked by library size within their dataset (or within the one dataset)
  library_size_data <- library_size_data[order(match(library_size_data$dataset, unique(library_size_data$dataset)), library_size_data$LibrarySize), ];
  library_size_data$Rank <- stats::ave(library_size_data$LibrarySize, library_size_data$dataset, FUN = seq_along);
  rownames(library_size_data) <- NULL;
  is.count <- all(abs(library_size_data$LibrarySize - round(library_size_data$LibrarySize)) < 1e-6);
  ylab <- if(is.count) "Reads per sample" else "Total abundance per sample";
  legend <- if(multi) "" else {
    sd0 <- mbSetObj$dataSet$sample_data; if(!is.null(sd0) && length(colnames(sd0))) colnames(sd0)[1] else "Group"
  };

  # the page shows the figure in an 850 px panel: up to three dataset panels per row, more rows for more datasets
  num_panels <- length(unique(library_size_data$dataset));
  width <- 820;
  height <- if(multi) 330 * ceiling(num_panels / 3) + 70 else 400
  
  # The plot data is what DrawLibSizeView reads: the library size and group of each sample, and the figure's size.
  imgName <- paste0(origImgName, ".", format)
  pd <- list(library_size_data = library_size_data, width = width, height = height, multi = multi, ylab = ylab, legend = legend);
  DrawLibSizeView(pd, origImgName, format, dpi);
  .ov_plot_data(imgName, pd, "DrawLibSizeView", list(imgName = origImgName, format = format, dpi = dpi));
  
  mbSetObj$imgSet$lib.size <- imgName;
  
  mean_line <- stats::median(library_size_data$LibrarySize)
  annotation_offset <- 0.05 * (max(library_size_data$LibrarySize) - min(library_size_data$LibrarySize))
  
  # Split the data by group
  grouped_data <- split(library_size_data, library_size_data$group)
  
  # Map each group to a color
  unique_groups <- unique(library_size_data$group)
  colors <- RColorBrewer::brewer.pal(length(unique_groups), "Paired")
  color_mapping <- setNames(colors, unique_groups)
  x_values <- seq_along(library_size_data$Sample);
  library_size_data$x_values <- x_values 
  
  # Create a trace for each group
  traces <- lapply(names(grouped_data), function(group) {
    data_group <- library_size_data[library_size_data$group == group, ]
    tooltips <- paste("Sample:", data_group$Sample, "<br>Library Size:", data_group$LibrarySize)
    
    list(
      x = data_group$x_values,
      y = data_group$LibrarySize,
      type = 'scatter',
      mode = 'markers',
      name = group, # This will be the legend entry
      marker = list(
        size = 10,
        line = list(color = 'white', width = 0.8),
        color = color_mapping[group]
      ),
      text = tooltips,
      hoverinfo = 'text'
    )
  })
  
  # Convert data to JSON for Plotly
  plot_data <- list(
    data=traces,
    layout = list(
      title = 'Library Size Overview',
      xaxis = list(title = 'Sample'),
      yaxis = list(title = ylab),
      shapes = if(multi) list() else list(
        list(
          type = 'line',
          x0 = 0,  # Start at the left edge of the plot area
          y0 = mean_line,  # The y-value at which the line is placed
          x1 = 1,  # End at the right edge of the plot area
          y1 = mean_line,  # Same y-value to keep the line horizontal
          line = list(
            color = 'blue',  # Line color
            width = 3  # Line width
          ),
          xref = 'paper',  # Use the 'paper' reference for the x-axis
          yref = 'y'  # Use the y-axis data reference for the y-axis
        )
      ),
      annotations = if(multi) list() else list(
        list(
          x = 1,
          y = mean_line + annotation_offset,
          xref = 'paper',
          yref = 'y',
          text = paste('Median:', signif(mean_line, 4)),
          showarrow = FALSE,
          font = list(family = 'Arial', size = 12, color = 'black')
        )
      )
    )
  )
  
  jsonFileName <- paste0(origImgName, ".json")
  json.obj <- rjson::toJSON(plot_data );
  sink(jsonFileName);
  cat(json.obj);
  sink();
  
  if(interactive){
    library(plotly);
    tooltips <- paste("Sample: ", library_size_data$Sample, "\nSize:", library_size_data$LibrarySize)
    annotation_offset <- 50 # Adjust as needed
    
    fig <- plot_ly() %>%
      add_trace(data = plot_data$data[[1]], 
                x = ~x, 
                y = ~y, 
                type = 'scatter', 
                mode = 'markers', 
                marker = list(size = 10, line = list(color = 'white', width = 0.8)),
                text = ~text, 
                hoverinfo = 'text', 
                name = ~name)
    
    # Iteratively add the other traces
    if (length(plot_data$data) > 1) {
      for (i in 2:length(plot_data$data)) {
        fig <- fig %>%
          add_trace(data = plot_data$data[[i]], 
                    x = ~x, 
                    y = ~y, 
                    type = 'scatter', 
                    mode = 'markers', 
                    marker = list(size = 10, line = list(color = 'white', width = 0.8)),
                    text = ~text, 
                    hoverinfo = 'text', 
                    name = ~name)
      }
    }
    
    fig <- fig %>% layout(
      title = plot_data$data$layout$title,
      xaxis = plot_data$layout$xaxis,
      yaxis = plot_data$layout$yaxis,
      shapes = plot_data$layout$shapes,
      annotations = plot_data$annotations,
      height = 400,
      note = "proc"
    )
    
    return(fig);
  }else{
    return(.set.mbSetObj(mbSetObj))
  }
}

# Draws the normalized library-size plot from its plot data alone (pd: library_size_data (Sample, LibrarySize, group), width, height).
DrawLibSizeView <- function(pd, imgName = "", format = "png", dpi = default.dpi){
  d <- pd$library_size_data;
  multi <- isTRUE(pd$multi);
  if(is.null(d$Rank)) d$Rank <- rank(d$LibrarySize, ties.method = "first");
  if(is.null(d$dataset)) d$dataset <- "";
  ylab <- if(is.null(pd$ylab)) "Library size" else pd$ylab;
  med <- stats::aggregate(LibrarySize ~ dataset, data = d, FUN = stats::median);
  imgName <- paste0(imgName, ".", format)
  g <- ggplot(d, aes(x = Rank, y = LibrarySize)) +
    geom_hline(data = med, aes(yintercept = LibrarySize), colour = "grey40", linetype = "dashed") +
    labs(x = "Samples, ordered by library size", y = ylab,
         caption = if(multi) "Dashed line: median of each dataset" else "Dashed line: median") +
    scale_y_continuous(labels = function(v) format(v, big.mark = ",", scientific = FALSE, trim = TRUE)) +
    theme_bw() + theme(legend.text = element_text(size = 12), legend.title = element_text(size = 12),
                       panel.grid.minor = element_blank());
  g <- if(multi) g + geom_point(colour = "steelblue", size = 1.6) + facet_wrap(~ dataset, ncol = min(3, length(unique(pd$library_size_data$dataset))), scales = "free") else
    g + geom_point(aes(colour = group), size = 1.8) + labs(colour = if(is.null(pd$legend)) "" else pd$legend);
  per.panel <- max(table(d$dataset));
  if(per.panel <= 40 && !multi){
    g <- g + scale_x_continuous(breaks = d$Rank, labels = d$Sample) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8));
  }else{
    g <- g + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank());
  }
  if(imgName != ""){
    Cairo::Cairo(file=imgName, unit="in", dpi=dpi, width=pd$width/72, height=pd$height/72, type=format, bg="white");
    print(g);
    dev.off();
  }
  return(invisible(g))
}

#'Plot PCA plot for multi-omics samples
#'@description 
#'@param imgNm name of the image to output
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'


PlotPCAView <- function(imgName, format="png", dpi=default.dpi, init=0){
  require("ggsci")

  img.base <- imgName;
  imgName = paste(imgName,".", format, sep="");

  panels <- list()
  pca.list <- list()
  pct <- list()

  metaFile <- ov_qs_read("data.sample_data")
  Factor <- metaFile[,1]

  .make_pca_plot <- function(x, xlabel, ylabel, title){
    x <- na.omit(x)
    # Remove zero-variance features to avoid prcomp scale error
    vars <- apply(x, 1, var, na.rm=TRUE)
    x <- x[vars > 0, , drop=FALSE]
    pca <- prcomp(t(x), center=T, scale=T)
    imp.pca <- summary(pca)$importance
    xl <- paste0("PC1 (", 100*round(imp.pca[2,1], 3), "%)")
    yl <- paste0("PC2 (", 100*round(imp.pca[2,2], 3), "%)")
    pca.res <- as.data.frame(pca$x[,c(1,2)])
    pca.res$Conditions <- Factor
    list(scores = pca.res, xl = xl, yl = yl, title = title)
  }

  datasets <- list(
    list(name="Microbiome", proc=if(!is.null(current.proc$mic$data.norm)) current.proc$mic$data.norm else current.proc$mic$data.proc, raw_file="phyloseq_prenorm_objs.qs", raw_key="OTU"),
    list(name="Metabolomics", proc=if(!is.null(current.proc$met$data.norm)) current.proc$met$data.norm else current.proc$met$data.proc, raw_file="metabo.prenorm.qs", raw_key=NULL)
  )

  idx <- 1
  for(ds in datasets){
    x.after <- data.matrix(ds$proc)
    # Remove zero-variance features
    vars.after <- apply(x.after, 1, var, na.rm=TRUE)
    x.after <- x.after[vars.after > 0, , drop=FALSE]

    # Save 3D PCA data (for after normalization - used by scatter viewer)
    pca.full <- prcomp(t(na.omit(x.after)), center=T, scale=T)
    imp.pca <- summary(pca.full)$importance
    pos.xyz <- as.data.frame(data.frame(x=pca.full$x[,1], y=pca.full$x[,2], z=pca.full$x[,3]))
    pos.xyz <- unitAutoScale(pos.xyz)
    loading.pos.xyz <- as.data.frame(pca.full$rotation[,c(1:3)])
    loading <- unitAutoScale(loading.pos.xyz)
    rownames(loading) <- rownames(pca.full$rotation)
    nm <- paste0("pca_", ds$name)
    pca.list[[nm]][["score"]] <- pos.xyz * 1000
    pca.list[[nm]][["loading"]] <- loading * 1000
    pct[[nm]] <- unname(round(imp.pca[2,],3))[c(1:3)]*100

    # Before normalization/autoScale - use pre-normalization file if available,
    # then fall back to data.norm.orig (pre-autoScale baseline), then x.after
    if(!is.null(ds$raw_key) && file.exists(ds$raw_file)){
      raw.data <- shadow_qread(ds$raw_file)
      if(is.list(raw.data) && !is.null(raw.data$count_tables)){
        x.before <- data.matrix(raw.data$count_tables[[ds$raw_key]])
      } else {
        x.before <- data.matrix(raw.data)
      }
    } else if(is.null(ds$raw_key) && file.exists(ds$raw_file)){
      x.before <- data.matrix(shadow_qread(ds$raw_file))
    } else if(ds$name == "Microbiome" && !is.null(current.proc$mic$data.norm.orig)){
      x.before <- data.matrix(current.proc$mic$data.norm.orig)
    } else if(ds$name == "Metabolomics" && !is.null(current.proc$met$data.norm.orig)){
      x.before <- data.matrix(current.proc$met$data.norm.orig)
    } else {
      x.before <- x.after
    }
    ds.label <- if(ds$name == "Microbiome" && exists(".mmp_mic_label")) .mmp_mic_label(.get.mbSetObj(NA)) else ds$name
    panels[[idx]] <- .make_pca_plot(x.before, "", "", paste0(ds.label, " (Before)"))
    idx <- idx + 1

    # After normalization (right)
    panels[[idx]] <- .make_pca_plot(x.after, "", "", paste0(ds.label, " (After)"))
    idx <- idx + 1
  }

  pca.list$pct2 <- pct
  shadow_save(pca.list, file="pca.scatter.qs")

  # The plot data is what DrawPCAView reads: the scores of each of the four panels, their axis labels and titles.
  pd <- list(panels = panels);
  DrawPCAView(pd, img.base, format);
  .ov_plot_data(imgName, pd, "DrawPCAView", list(imgName = img.base, format = format));
  return(1)

}

# Draws the before/after PCA overview (four panels) from its plot data alone (pd: panels, a list of (scores, xl, yl, title)).
DrawPCAView <- function(pd, imgName, format="png"){
  require("ggsci")
  imgName = paste(imgName,".", format, sep="");
  fig.list <- lapply(pd$panels, function(x){
    ggplot(x$scores, aes(x=PC1, y=PC2, color=Conditions)) +
      geom_point(size=3, alpha=0.7) +
      scale_color_npg() +
      xlab(x$xl) + ylab(x$yl) + ggtitle(x$title) +
      theme_bw() +
      theme(plot.title=element_text(size=11, face="bold"))
  })
  # ggpubr quarantined — ggarrange in subprocess
  rsclient_isolated_exec(
    func_body = function(d) {
      require(ggpubr)
      Cairo::Cairo(file = d$imgName, width = 14, height = 12, type = d$format, bg = "white", unit = "in", dpi = 96)
      p1 <- ggpubr::ggarrange(d$figs[[1]], d$figs[[2]], d$figs[[3]], d$figs[[4]],
                               ncol = 2, nrow = 2, common.legend = TRUE, legend = "bottom")
      print(p1)
      dev.off()
    },
    input_data = list(imgName = imgName, format = format, figs = fig.list),
    packages = c("ggpubr", "Cairo", "qs2"), timeout = 120, output_type = "qs2"
  )
  return(invisible(NULL))
}


PlotDensityView <- function(imgName, format="png",  init=0, autoScale=T,dpi=default.dpi){

  img.base <- imgName;
  imgName = paste(imgName,".", format, sep="");
  merged.df <- data.frame()

  # Build data for before (filtered) and after (normalized/autoScaled) for both omics
  datasets <- list(
    list(name="Microbiome", proc=if(!is.null(current.proc$mic$data.norm)) current.proc$mic$data.norm else current.proc$mic$data.proc),
    list(name="Metabolomics", proc=if(!is.null(current.proc$met$data.norm)) current.proc$met$data.norm else current.proc$met$data.proc)
  )

  for(ds in datasets){
    # After normalization (current state)
    dat.after <- data.matrix(ds$proc)
    st <- stack(as.data.frame(dat.after))
    st$type <- ds$name
    st$stage <- "After Normalization"
    merged.df <- rbind(merged.df, st)

    # Before normalization/autoScale - use pre-normalization file if available,
    # then fall back to data.norm.orig (pre-autoScale baseline), then dat.after
    {
      if(ds$name == "Microbiome" && file.exists("phyloseq_prenorm_objs.qs")){
        raw.data <- shadow_qread("phyloseq_prenorm_objs.qs")$count_tables[["OTU"]]
      } else if(ds$name == "Metabolomics" && file.exists("metabo.prenorm.qs")){
        raw.data <- shadow_qread("metabo.prenorm.qs")
      } else if(ds$name == "Microbiome" && !is.null(current.proc$mic$data.norm.orig)){
        raw.data <- current.proc$mic$data.norm.orig
      } else if(ds$name == "Metabolomics" && !is.null(current.proc$met$data.norm.orig)){
        raw.data <- current.proc$met$data.norm.orig
      } else {
        raw.data <- dat.after
      }
      dat.before <- data.matrix(raw.data)
      st2 <- stack(as.data.frame(dat.before))
      st2$type <- ds$name
      st2$stage <- "Before Normalization"
      merged.df <- rbind(merged.df, st2)
    }
  }

  merged.df <- merged.df[is.finite(merged.df$values), ]
  merged.df$ind <- paste0(merged.df$ind, "_", merged.df$type, "_", merged.df$stage)
  merged.df$type <- factor(merged.df$type, levels=c("Microbiome", "Metabolomics"))

  # Always 4 panels: Before/After x Microbiome/Metabolomics
  merged.df$stage <- factor(merged.df$stage, levels=c("Before Normalization", "After Normalization"))
  merged.df$panel <- paste0(merged.df$type, " (", gsub(" Normalization", "", merged.df$stage), ")")
  merged.df$panel <- factor(merged.df$panel, levels=c(
    "Microbiome (Before)", "Microbiome (After)",
    "Metabolomics (Before)", "Metabolomics (After)"))
  if(exists(".mmp_mic_label")){
    levels(merged.df$panel) <- sub("^Microbiome", .mmp_mic_label(.get.mbSetObj(NA)), levels(merged.df$panel))
  }

  # The plot data is what DrawDensityView reads: every value of the four panels (Before/After x Microbiome/Metabolomics).
  pd <- list(df = merged.df[, c("values", "ind", "panel")]);
  DrawDensityView(pd, img.base, format, dpi);
  .ov_plot_data(imgName, pd, "DrawDensityView", list(imgName = img.base, format = format, dpi = dpi));

  return(1)
}

# Draws the before/after density plot from its plot data alone (pd: df (values, ind, panel)).
DrawDensityView <- function(pd, imgName, format="png", dpi=default.dpi){
  imgName = paste(imgName,".", format, sep="");
  merged.df <- pd$df;
  Cairo::Cairo(file=imgName, width=10, height=8, type=format, bg="white", dpi=dpi, unit="in");
  g <- ggplot(merged.df, aes(x=values)) +
    geom_line(aes(group=ind), stat="density", alpha=0.1, color="#E64B35B2") +
    geom_line(stat="density", alpha=0.7, linewidth=1.5, color="#E64B35B2") +
    facet_wrap(~panel, scales="free", ncol=2, nrow=2) +
    labs(x="Value", y="Density") +
    theme_bw() +
    theme(strip.text=element_text(size=11, face="bold"))
  print(g)
  dev.off();
  return(invisible(NULL))
}



################################################
###########Phyloseq object creation#############
################################################

#'Function to recreate phyloseq object
#'@description This function recreates the phyloseq object.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param type Input the format of the uploaded files. "text" for 
#'.txt or .csv files, "biom" for .biom, and "mothur" for mothur files.
#'@param taxa_type Input the taxonomy labels. "SILVA" for SILVA taxonomy,
#'"Greengenes" for Greengenes taxonomy, "QIIME" for QIIME taxonomy,
#'"GreengenesID" for Greengenes OTU IDs, and "Others/Not_specific" for others.
#'@param taxalabel Logical, T if taxonomy labels were already included in
#'the OTU table and F if not.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'@import phyloseq
CreatePhyloseqObj<-function(mbSetObj, type, taxa_type, taxalabel,isNormInput){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  dataName <- mbSetObj$dataSet$name;
  module.type <- mbSetObj$module.type;
  suppressMessages(library(splitstackshape));
   data.proc <- readDataQs("data.proc", module.type, dataName);
   # do some sanity check here on sample and feature names
  smpl.nms <- colnames(data.proc);
  taxa.nms <- row.names(data.proc);
  # check for uniqueness of dimension name
  if(length(unique(smpl.nms))!=length(smpl.nms)){
    dup.nms <- paste(smpl.nms[duplicated(smpl.nms)], collapse="; ");
    AddErrMsg(paste(c("Duplicate sample names are not allowed:"), dup.nms, collapse=" "));
    return(0);
  }
  
  # check for uniqueness of taxon names for metagenomic data only
  if(mbSetObj$module.type == "sdp" | mbSetObj$micDataType =="ko"){
    if(length(unique(taxa.nms))!=length(taxa.nms)){
      dup.tax.nms <- paste(taxa.nms[duplicated(taxa.nms)], collapse="; ");
      AddErrMsg(paste(c("Duplicate taxon names are not allowed:"), dup.tax.nms, collapse=" "));
      return(0);
    }
  }else{
    # for ASV data, replace sequences with ASV1, ASV2 ....
    # check is avegage name length is > 75
    nm.ln <- sum(nchar(taxa.nms)/length(taxa.nms));
    if(nm.ln > 75){
      mbSetObj$is.ASV <-TRUE;
    }
  }
  # now check for special characters in the data labels
  if(sum(is.na(iconv(smpl.nms)))>0){
    na.inx <- is.na(iconv(smpl.nms));
    nms <- paste(smpl.nms[na.inx], collapse="; ");
    AddErrMsg(paste("No special letters (i.e. Latin, Greek) are allowed in sample names:", nms, collapse=" "));
    return(0);
  }
  
  var.nms <- rownames(data.proc);
  
  if(sum(is.na(iconv(var.nms)))>0){
    na.inx <- is.na(iconv(var.nms));
    nms <- paste(var.nms[na.inx], collapse="; ");
    AddErrMsg(paste("No special letters (i.e. Latin, Greek) are allowed in feature or taxa names:", nms, collapse=" "));
    return(0);
  }
  #standard name to be used
  classi.lvl<- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species");
  if(any(c(mbSetObj$module.type == "mdp", mbSetObj$micDataType =="otu", mbSetObj$module.type == "ppd", mbSetObj$module.type == "meta"))){ 
    if(type=="text"){
      # prepare data for phyloseq visualization.
      # if features names are present in specific taxonomy format (greengenes or silva).
      if(taxalabel=="T"){ #taxa labels present and need to be parsed in OTU table
        feat_nm <- rownames(data.proc);
        mbSetObj$dataSet$feat_nm <- feat_nm;
        
        if(!(is.null(mbSetObj$dataSet$sglTax))){
          idxsgl <- match(toupper(mbSetObj$dataSet$sglTax),toupper(classi.lvl))
          feat_nm<-data.frame(mbSetObj$dataSet$feat_nm,check.names=FALSE);
          names(feat_nm)<-classi.lvl[idxsgl];
          #sanity check: no of sample of both abundance and metadata should match.
          taxmat<-as.matrix(feat_nm);
          rownames(taxmat)<-c(1:nrow(taxmat));
          
          taxa_table <- tax_table(taxmat);
          taxa_names(taxa_table)<-rownames(taxmat);
          
        }else{
          
          
          if(taxa_type=="SILVA" || taxa_type=="RDP"){

            suppressMessages(library(splitstackshape));
            feat_nm<-data.frame(mbSetObj$dataSet$feat_nm,check.names=FALSE);
            names(feat_nm)<-"Rank";
            taxonomy<-splitstackshape::cSplit(feat_nm,"Rank",";");
            taxonomy<-.fit.lineage.ranks(as.data.frame(taxonomy));
            if(is.null(taxonomy)){ return(0); }
            taxmat= data.frame(matrix(NA, ncol = 7, nrow = nrow(taxonomy)),check.names=FALSE);
            colnames(taxmat) <- classi.lvl;
            taxmat[,1:ncol(taxonomy)]<-taxonomy;
            taxmat<-taxmat[colSums(!is.na(taxmat))>0];
            taxmat<-as.matrix(taxmat);
            rownames(taxmat)<-c(1:nrow(taxmat));
            #phyloseq taxonomy object
            taxa_table <- tax_table(taxmat);
            taxa_names(taxa_table)<-rownames(taxmat);
          }else if(any(c(taxa_type=="Greengenes", taxa_type=="QIIME"))){
            my.parser<-lapply(feat_nm, parse_taxonomy_qiime); # note, this functions will remove empty strings, replace with NA!?
            taxa_table<-build_tax_table(my.parser);
            
            if(taxa_type=="Greengenes"){
              #additional columns are added(starting with Rank1 etc; has to be removed)
              indx<-grep("^Rank",colnames(taxa_table));
              # need to test if still columns left (could be that users specified wrong tax format)
              if(ncol(taxa_table) == length(indx)){
                AddErrMsg("Error parsing Greengenes Taxonomy Labels - you may try <b>Greengenes OTU ID</b> or <b>Not Specific /Other</b> in data upload.");
                return(0);
              }
              if(length(indx) > 0){
                taxa_table<-taxa_table[,-indx];
              }
              #if all taxa ranks of an taxa are NA with pase_taxonomy_qiime function #covert to Not_assigned
              ind<-which(apply(taxa_table,1, function(x)all(is.na(x)))==TRUE);
              taxa_table[ind,]<-rep("Not_Assigned",ncol(taxa_table));
            }
            taxa_names(taxa_table)<-c(1:nrow(taxa_table));
          }else if(any(c(taxa_type=="GreengenesID", taxa_type=="Others/Not_specific"))){
            #print("here")

            # need to parse Taxonomy still!
            suppressMessages(library(splitstackshape));               
            
            feat_nm <- data.frame(mbSetObj$dataSet$feat_nm,check.names=FALSE);
            feat_nm <- data.frame(apply(feat_nm, 1, function(x) gsub(";\\s;", ";", x)),check.names=FALSE) # remove empty taxa
            names(feat_nm) <- "Rank";
            taxonomy <- splitstackshape::cSplit(feat_nm,"Rank",";");
            taxmat <- data.frame(matrix(NA, ncol = 7, nrow = nrow(taxonomy)),check.names=FALSE);
            colnames(taxmat) <- classi.lvl;
            taxmat[,1:ncol(taxonomy)] <- taxonomy;
            taxmat <- taxmat[colSums(!is.na(taxmat))>0]; 
            taxmat <- as.matrix(taxmat);
            rownames(taxmat) <- c(1:nrow(taxmat));
            #phyloseq taxonomy object
            taxa_table <- tax_table(taxmat);
            taxa_names(taxa_table) <- rownames(taxmat);
          }
          
          
        }
     
        # making unique id for each OTU consist of lowest taxonomy level present followed by row number
        tmat <- as(tax_table(taxa_table), "matrix")
        rowLn <- nrow(tmat);
        colLn <- ncol(tmat);
        num.mat <- matrix(0, nrow=rowLn, ncol=colLn);
        
        for(i in 1:colLn){
          num.mat[,i] <- rep(i, rowLn);
        }
        
        na.inx <- is.na(tmat);
        blank.inx <- which(tmat==""|tmat=="__")
        num.mat[na.inx] <- 0;
        num.mat[blank.inx] <- 0;
        maxInx <- apply(num.mat, 1, max);
        gd.coords <- cbind(1:rowLn, maxInx);
        gd.nms <- tmat[gd.coords];
        mynames <- make.unique(gd.nms, sep="_");
 
        
        if(length(mynames) != nrow(tmat)){
          AddErrMsg(paste("Errors with the taxonomy table! Please check if there are any names with all NA."));
          return(0);
        }
        taxa_names(taxa_table)<-mynames;
        feat_nm<-NULL;
        mbSetObj$dataSet$taxa_table<-taxa_table;
      }else{
        #sanity check: features name of taxonomy table should match feature names in OTU abundance table,
        # Only features in filtered OTU tables are selected additional are removed.
        taxa_table <- mbSetObj$dataSet$taxa_table;
        
        indx<-match(rownames(data.proc), rownames(taxa_table));
        if(sum(is.na(indx)) > 0){
          na.nms <- rownames(data.proc)[is.na(indx)];
          if(length(na.nms)>10){
            na.nms <- na.nms[1:10];
          }
          AddErrMsg(paste("The following names cannot be found in your taxonomy table (showing 10 max):", paste(na.nms, collapse="; ")));
          return(0);
        }
        
        # let's address ASV sequence ID here
        if(mbSetObj$is.ASV){
          # do the conversion and save 
          new.nms <- paste("ASV", 1:length(taxa.nms), sep="_");
          master.nms <- cbind("NewID"=new.nms, "OriginalID"=taxa.nms);
          fast.write(master.nms, file="ASV_ID_mapping.csv");
          mbSetObj$dataSet$master.nms = master.nms;
          # update the taxa and sample
          names(new.nms) <- taxa.nms;
          rownames(data.proc) <- new.nms[rownames(data.proc)];
          rownames(taxa_table) <- new.nms[rownames(taxa_table)];
          
          # update tree file if uploaded
          if(mbSetObj$tree.uploaded & mbSetObj$dataSet$tree_tip==1){
            pg_tree <- ov_qs_read("tree.qs");
            pg_tree$tip.label <- new.nms[pg_tree$tip.label];
            shadow_save(pg_tree, "tree.qs");
          }
        }
        nm<-colnames(taxa_table);
        taxa_table<-as.matrix(taxa_table[indx,]);
        colnames(taxa_table)<-nm;
        #converting taxonomy file(data frame) to phyloseq taxonomy object;keeping the taxonomy names as it is.
        mbSetObj$dataSet$taxa_table<-tax_table(taxa_table);
        taxa_nms <- rownames(taxa_table)
        
        if(length(unique(taxa_nms))!=length(taxa_nms)){
          dup.tax.nms <- paste(taxa_nms[duplicated(taxa_nms)], collapse="; ");
          AddErrMsg(paste(c("Duplicate taxon names are not allowed:"), dup.tax.nms, collapse=" "));
          return(0);
        }
        taxa_names(mbSetObj$dataSet$taxa_table)<-rownames(taxa_table);
      }
      # creating phyloseq object
      # the values as uploaded (only whole numbers are rounded, which changes none): as.integer truncated a table not
      # uploaded as Normalized data, so relative abundances became 0 and 2.9999999999 became 2
      data.proc <- .counts.or.as.uploaded(mbSetObj, data.proc);
       data.proc<-otu_table(data.proc,taxa_are_rows =TRUE);
      taxa_names(data.proc)<-taxa_names(mbSetObj$dataSet$taxa_table);
      # removing constant column and making standard names
      ind<-apply(mbSetObj$dataSet$taxa_table[,1], 2, function(x) which(x %in% c("Root", "root")));
      
      if(length(ind)>0){
        mbSetObj$dataSet$taxa_table<-mbSetObj$dataSet$taxa_table[,-1];
        #dataSet$taxa_table<-dataSet$taxa_table #newnew
      }
      
      # removing first KINGDOM OR DOMAIN column
      indx<-apply(mbSetObj$dataSet$taxa_table[,1], 2, function(x) which(x %in% c("k__Fungi", "Fungi", "k__Viruses", "Viruses","k_Bacteria",
                                                                                 "Bacteria", "Archaea", "k__Bacteria", "k__Archea", 
                                                                                 "D_0__Bacteria", "D_0__Archea", "d__Bacteria")));
      
      if(length(indx)>0){
        mbSetObj$dataSet$taxa_table<-mbSetObj$dataSet$taxa_table[,-1];
      }
      classi.lvl<- c("Phylum", "Class", "Order", "Family", "Genus", "Species");
      colnames(mbSetObj$dataSet$taxa_table)<-.rank_names_by_position(mbSetObj$dataSet$taxa_table, classi.lvl); 
      #sanity check: no of sample of both abundance and metadata should match.
      indx<-match(colnames(data.proc), rownames(mbSetObj$dataSet$sample_data));
     
      if(all(is.na(indx))){
        AddErrMsg("Please make sure that sample names and their number are same in metadata and OTU abundance files.");
        return(0);
      }else{
        mbSetObj$dataSet$sample_data<-mbSetObj$dataSet$sample_data[indx, ,drop=FALSE];
      }
 
      mbSetObj$dataSet$sample_data<-sample_data(mbSetObj$dataSet$sample_data, errorIfNULL=TRUE);
      #cleaning up the names#deleting [] if present; and substituting (space,.,/ with underscore(_))
      if(!all(validUTF8(mbSetObj$dataSet$taxa_table))){
         AddErrMsg("Unexpected symbol was detected in your taxonomy table, please make sure you have upload the table in correct format!");
        return(0);
       }
      mbSetObj$dataSet$taxa_table<- gsub("[[:space:]./_-]", "_",mbSetObj$dataSet$taxa_table);
      mbSetObj$dataSet$taxa_table<- gsub("\\[|\\]","",mbSetObj$dataSet$taxa_table);
      mbSetObj$dataSet$taxa_table[which(mbSetObj$dataSet$taxa_table==''|grepl("_$",mbSetObj$dataSet$taxa_table))]=NA;
      
      if(taxalabel=="T"){# for mapping to the database in mmp module
        if("Species" %in% colnames( mbSetObj$dataSet$taxa_table)){
          sps = data.frame(mbSetObj$dataSet$taxa_table@.Data[,c('Genus','Species')])
          if(grepl("^g__",sps[1,"Genus"])){
            sps$Species = gsub("^s__","",sps$Species)
            if(all(!grepl(" ",sps$Species)) & all(!grepl("_",sps$Species))){
              sps$Genus =gsub("^g__","",sps$Genus)
              idxsp = which(!is.na(sps$Genus) & !is.na(sps$Species) & sps$Genus!="" & sps$Species!="")
              sps$Species[idxsp] = paste0("s__",sps$Genus[idxsp],"_",sps$Species[idxsp])
            }
          }else if(grepl("^g_",sps[1,"Genus"])){
            sps$Species = gsub("^s_","",sps$Species)
            if(all(!grepl(" ",sps$Species)) & all(!grepl("_",sps$Species))){
              sps$Genus =gsub("^g_","",sps$Genus)
              idxsp = which(!is.na(sps$Genus) & !is.na(sps$Species) & sps$Genus!="" & sps$Species!="")
              sps$Species[idxsp] = paste0("s__",sps$Genus[idxsp],"_",sps$Species[idxsp])
            }
          }else if(grepl("^g_0__",sps[1,"Genus"])){
            sps$Species = gsub("^s_0__","",sps$Species)
            if(all(!grepl(" ",sps$Species)) & all(!grepl("_",sps$Species))){
              sps$Genus =gsub("^g_0__","",sps$Genus)
              idxsp = which(!is.na(sps$Genus) & !is.na(sps$Species) & sps$Genus!="" & sps$Species!="")
              sps$Species[idxsp] = paste0("s_0__",sps$Genus[idxsp],"_",sps$Species[idxsp])
            }
          }else{
            if(all(!grepl(" ",sps$Species)) & all(!grepl("_",sps$Species))){
              idxsp = which(!is.na(sps$Genus) & !is.na(sps$Species) & sps$Genus!="" & sps$Species!="")
              sps$Species[idxsp] = paste0(sps$Genus[idxsp],"_",sps$Species[idxsp])
            }
          }
          mbSetObj$dataSet$taxa_table@.Data[,'Species']  <- sps$Species
        }
        
      }
      #sometimes after removal of such special characters rownames beacame non unique; so make it unique
      mynames1<- gsub("[[:space:]./_-]", "_",taxa_names(mbSetObj$dataSet$taxa_table));
      mynames1<- gsub("\\[|\\]","",mynames1);
      
      if(length(unique(mynames1))< length(taxa_names(mbSetObj$dataSet$taxa_table))){
        mynames1 <- make.unique(mynames1, sep="_");
      }
      
      #after cleaning, names might now be NA
      missing.inx <- which(is.na(mynames1))
      missing_vector <- paste0("New_OTU", seq_along(missing.inx))
      mynames1[missing.inx] <- missing_vector
      
    } else if(any(c(type == "biom", type == "mothur"))){
      # creating phyloseq object
      feat_nm<-rownames(data.proc);
      # the values as uploaded, as above
      data.proc <- .counts.or.as.uploaded(mbSetObj, data.proc);
      data.proc<-otu_table(data.proc,taxa_are_rows =TRUE);
      taxa_names(data.proc)<-feat_nm;
      #sanity check: features name of taxonomy table should match feature names in OTU abundance table,Only features in filtered OTU tables are selected additional are removed.
      indx<-match(taxa_names(data.proc),taxa_names(mbSetObj$dataSet$taxa_table));
      
      if(all(is.na(indx))){
        AddErrMsg("Please make sure that features name of the taxonomy table match the feature names in the OTU abundance table.");
        return(0);
      }
      
      mbSetObj$dataSet$taxa_table<-mbSetObj$dataSet$taxa_table[indx,];
      
      # removing constant column (root) if present otherwise just kingdom column from taxonomy table
      ind<-apply(mbSetObj$dataSet$taxa_table[,1], 2, function(x) which(x %in% c("Root", "root")));
      
      if(length(ind)>0){
        mbSetObj$dataSet$taxa_table<-mbSetObj$dataSet$taxa_table[,-1];
        #dataSet$taxa_table<-dataSet$taxa_table #newnew
      }
      
      # removing first KINGDOM OR DOMAIN column
      indx<-apply(mbSetObj$dataSet$taxa_table[,1], 2, function(x) which(x %in% c("k__Fungi", "Fungi", "k__Viruses", "Viruses", "k_Bacteria",
                                                                                 "Bacteria","Archaea","k__Bacteria","k__Archea", 
                                                                                 "D_0__Bacteria","D_0__Archea", "d__Bacteria")));
      
      if(length(indx)>0){
        mbSetObj$dataSet$taxa_table<-mbSetObj$dataSet$taxa_table[,-1];
      }
      
      classi.lvl<- c("Phylum", "Class", "Order", "Family", "Genus", "Species"); 
      colnames(mbSetObj$dataSet$taxa_table)<-.rank_names_by_position(mbSetObj$dataSet$taxa_table, classi.lvl);
      #sanity check: no of sample of both abundance and metadata should match.
      indx<-match(colnames(data.proc), rownames(mbSetObj$dataSet$sample_data));
      
      if(all(is.na(indx))){
        AddErrMsg("Please make sure that sample names and their number are the same in metadata and OTU abundance files.");
        return(0);
      }else{
        mbSetObj$dataSet$sample_data<-mbSetObj$dataSet$sample_data[indx, ,drop=FALSE];
      }
      
      #cleaning up the names#deleting [] if present; and substituting (space,.,/ with underscore(_))
      mbSetObj$dataSet$taxa_table <- gsub("[[:space:]./_-]", "_",mbSetObj$dataSet$taxa_table);
      mbSetObj$dataSet$taxa_table<- gsub("\\[|\\]","",mbSetObj$dataSet$taxa_table);
      mbSetObj$dataSet$taxa_table[which(mbSetObj$dataSet$taxa_table==''|grepl("_$",mbSetObj$dataSet$taxa_table))]=NA;
      #sometimes after removal of such special characters rownames beacame non unique; so make it unique
      mynames1 <- gsub("[[:space:]./_-]", "_",taxa_names(mbSetObj$dataSet$taxa_table));
      mynames1<-gsub("\\[|\\]","",mynames1);
      
      if(length(unique(mynames1))< length(taxa_names(mbSetObj$dataSet$taxa_table))){
        mynames1 <- make.unique(mynames1, sep="_");
      }
      
      #after cleaning, names might now be NA
      missing.inx <- which(is.na(mynames1))
      missing_vector <- paste0("New_OTU", seq_along(missing.inx))
      mynames1[missing.inx] <- missing_vector
    }
    taxa_names(mbSetObj$dataSet$taxa_table)<-taxa_names(data.proc)<-mynames1;
    mbSetObj$dataSet$sample_data<-sample_data(mbSetObj$dataSet$sample_data, errorIfNULL = TRUE);
    sd_names <- sample_names(mbSetObj$dataSet$sample_data)
    name.match.inx <- sd_names %in% smpl.nms
    
    if(sum(as.numeric(name.match.inx)) == 0){
      AddErrMsg("Issues with sample names in your files! Make sure names are not purely numeric (i.e. 1, 2, 3).");
      return(0);
    }
     data.proc <- data.proc[!grepl("^__",rownames(data.proc)),]
    proc.tree <- NULL;
    if(mbSetObj$tree.uploaded) {
      proc.tree <- tryCatch({
        tr <- ov_qs_read("tree.qs");
        common.tips <- intersect(tr$tip.label, taxa_names(data.proc));
        if(length(common.tips) >= 2) ape::keep.tip(tr, common.tips) else NULL
      }, error = function(e) NULL);
    }
    if(!is.null(proc.tree)) {
      mbSetObj$dataSet$proc.phyobj <- merge_phyloseq(data.proc, mbSetObj$dataSet$sample_data, mbSetObj$dataSet$taxa_table, proc.tree);
    } else {
      mbSetObj$dataSet$proc.phyobj <- merge_phyloseq(data.proc, mbSetObj$dataSet$sample_data, mbSetObj$dataSet$taxa_table);
    }
    
    if(length(rank_names(mbSetObj$dataSet$proc.phyobj)) > 7){
      tax_table(mbSetObj$dataSet$proc.phyobj) <- tax_table(mbSetObj$dataSet$proc.phyobj)[, 1:7]
    }
    #also using unique names for our further data
    prefilt.data <- readDataQs("data.prefilt", module.type, dataName);
    rownames(prefilt.data)<-taxa_names(mbSetObj$dataSet$taxa_table);
  
    prefilt.data <- prefilt.data[!grepl("^__",rownames(prefilt.data)),]
    saveDataQs(prefilt.data, "data.prefilt", module.type, dataName);
    
  }else if(mbSetObj$module.type == "sdp"| mbSetObj$micDataType =="ko"){
    #constructing phyloseq object for aplha diversity.
    data.proc<-otu_table(data.proc, taxa_are_rows = TRUE);
    taxa_names(data.proc)<-rownames(data.proc);
    
    #sanity check: sample names of both abundance and metadata should match.
    smpl_var<-colnames(mbSetObj$dataSet$sample_data);
    indx<-match(colnames(data.proc), rownames(mbSetObj$dataSet$sample_data));
    
    if(all(is.na(indx))){
      AddErrMsg("Please make sure that sample names are matched between both files.");
      return(0);
    }
    mbSetObj$dataSet$sample_data<-sample_data(mbSetObj$dataSet$sample_data, errorIfNULL=TRUE);
    mbSetObj$dataSet$proc.phyobj <- merge_phyloseq(data.proc, mbSetObj$dataSet$sample_data);
  }
  mbSetObj$dataSet$proc.phyobj@tax_table <- mbSetObj$dataSet$proc.phyobj@tax_table[,!is.na(colnames(mbSetObj$dataSet$proc.phyobj@tax_table))]
  saveDataQs(mbSetObj$dataSet$proc.phyobj, "proc.phyobj.orig", module.type, dataName);
  #do some data cleaning
  mbSetObj$dataSet$data.prefilt <- NULL;
  mbSetObj$dataSet$taxa_type <- taxa_type;
  
  if(module.type == "meta"){
    mbSetObj$dataSet$proc.phyobj <- mbSetObj$dataSet$proc.phyobj;
    mbSetObj$dataSet$norm.phyobj <-mbSetObj$dataSet$proc.phyobj;
  }
 
  return(.set.mbSetObj(mbSetObj));
}


###########################################################################
## Function to make the fake objects for normalized input ##
###########################################################################
### This function is used to create fake objects for
### normalized input to make sure all the function can work properly

CreateFakeFile <- function(mbSetObj,isNormalized="true",isNormalizedMet,module.type){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  
  if(isNormalized=="false" & isNormalizedMet=="false"){
    
    AddErrMsg("Please make sure your data has been normalized properly!");
    return(0)
    
  }
  # The table the filter step would start from (data.prefilt, saved by CreatePhyloseqObj with the
  # names of the taxonomy table), not the upload as read: lineage rows merged or renamed there no
  # longer match data.orig, and every analysis that pairs filt.data with proc.phyobj failed on it.
  prefilt <- tryCatch(readDataQs("data.prefilt", mbSetObj$module.type, mbSetObj$dataSet$name), error = function(e) NULL);
  mbSetObj$dataSet$filt.data <- if(is.null(prefilt)) mbSetObj$dataSet$data.orig else as.matrix(prefilt);
  mbSetObj$dataSet$filt.msg <- "No data filtering has been performed since the input data has been transformed."
  
  mbSetObj$dataSet$norm.phyobj <- mbSetObj$dataSet$proc.phyobj
  mbSetObj$dataSet$norm.msg <- "No normalization has been performed since the input data has been transformed."
  
  #make hierarchies
  if(mbSetObj$module.type=="sdp" | mbSetObj$micDataType=="ko"){
    ranks <- "OTU"
  }else if(mbSetObj$module.type=="meta"){ #temporary
    ranks <- "OTU"
  }else{
    ranks <- c(GetMetaTaxaInfo(mbSetObj), "OTU")
    ranks <- unique(ranks)
  } 
  
  
  data.list <- list()
  data.list$merged_obj <- vector(length = length(ranks), "list")
  data.list$count_tables <- vector(length = length(ranks), "list")
  names(data.list$count_tables) <- names(data.list$merged_obj) <- ranks
  
  for(i in 1:length(ranks)){
    phyloseq.obj <- UtilMakePhyloseqObjs(mbSetObj, ranks[i])
    data.list$merged_obj[[i]] <- phyloseq.obj
    count.table <- UtilMakeCountTables(phyloseq.obj, ranks[i])
    data.list$count_tables[[i]] <- count.table
  }
  
  if(exists("current.proc")){
    shadow_save(data.list,"prescale.phyobj.qs")
    
    current.proc$mic$data.proc<<- data.list$count_tables[["OTU"]]
    
  }
  mbSetObj$dataSet$sample_data$sample_id <- rownames(mbSetObj$dataSet$sample_data);
  
  saveDataQs(data.list, "phyloseq_prenorm_objs.qs",module.type, mbSetObj$dataSet$name);  
  saveDataQs(data.list, "phyloseq_objs.qs",module.type, mbSetObj$dataSet$name);  
  
  return(.set.mbSetObj(mbSetObj));
}


###########################################
## Utilty function to perform edgeR norm ##
###########################################
edgeRnorm = function(x,method){
  # Enforce orientation.
  # See if adding a single observation, 1,
  # everywhere (so not zeros) prevents errors
  # without needing to borrow and modify
  # calcNormFactors (and its dependent functions)
  # It did. This fixed all problems.
  # Can the 1 be reduced to something smaller and still work?
  x = x + 1;
  # Now turn into a DGEList
  y = DGEList(counts=x, remove.zeros=TRUE);
  # Perform edgeR-encoded normalization, using the specified method (...)
  z = edgeR::calcNormFactors(y, method=method);
  # A check that we didn't divide by zero inside `calcNormFactors`
  if( !all(is.finite(z$samples$norm.factors)) ){
    AddErrMsg(paste("Something wrong with edgeR::calcNormFactors on this data, non-finite $norm.factors."));
    return(0);
  }
  return(z)
}


###########################################
##################Scale##################
###########################################
scale_rows = function(x){
  m = apply(x, 1, mean, na.rm = T)
  s = apply(x, 1, sd, na.rm = T)
  return((x - m) / s)
}
scale_mat = function(mat, scale){
  if(!(scale %in% c("none", "row", "column"))){
    stop("scale argument shoud take values: 'none', 'row' or 'column'")
  }
  mat = switch(scale, none = mat, row = scale_rows(mat), column = t(scale_rows(t(mat))))
  return(mat)
}

GetExtendRange<-function(vec, unit=10){
  var.max <- max(vec, na.rm=T);
  var.min <- min(vec, na.rm=T);
  exts <- (var.max - var.min)/unit;
  c(var.min-exts, var.max+exts);
}

unitAutoScale <- function(df){
  df <- as.data.frame(df)
  row.nms <- rownames(df);
  col.nms <- colnames(df);
  df<-apply(df, 2, AutoNorm);
  rownames(df) <- row.nms;
  colnames(df) <- col.nms;
  maxVal <- max(abs(df))
  df<- df/maxVal
  return(df)
}
AutoNorm<-function(x){
  (x - mean(x))/sd(x, na.rm=T);
}

#######################################################################
###Help function for processing metabolomics data##################
#######################################################################

# Limit of detection (1/5 of min for each var)
.replace.by.lod <- function(x){
  lod <- min(x[x>0], na.rm=T)/5;
  x[x==0|is.na(x)] <- lod;
  return(x);
}

ReplaceMissingByLoD <- function(int.mat=data.proc){
  int.mat <- as.matrix(int.mat);
  
  rowNms <- rownames(int.mat);
  colNms <- colnames(int.mat);
  int.mat <- apply(int.mat, 2, .replace.by.lod);
  rownames(int.mat) <- rowNms;
  colnames(int.mat) <- colNms;
  return (int.mat);
}


#'Perform data cleaning
#'@description Cleans data and removes -Inf, Inf, NA, negative and 0s.
#'@param bdata Input data to clean
#'@param removeNA Logical, T to remove NAs, F to not. 
#'@param removeNeg Logical, T to remove negative numbers, F to not. 
#'@param removeConst Logical, T to remove samples/features with 0s, F to not. 
#'@author Jeff Xia\email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT License
#'

CleanData <-function(bdata, removeNA=T, removeNeg=T, removeConst=T){
  
  if(sum(bdata==Inf, na.rm=TRUE)>0){
    inx <- bdata == Inf;
    bdata[inx] <- NA;
    bdata[inx] <- max(bdata, na.rm=T)*2
  }
  if(sum(bdata==-Inf, na.rm=TRUE)>0){
    inx <- bdata == -Inf;
    bdata[inx] <- NA;
    bdata[inx] <- min(bdata, na.rm=T)/2
  }
  if(removeNA){
    if(sum(is.na(bdata))>0){
      bdata[is.na(bdata)] <- min(bdata, na.rm=T)/2
    }
  }
  if(removeNeg){
    if(sum(as.numeric(bdata<=0)) > 0){
      inx <- bdata <= 0;
      bdata[inx] <- NA;
      bdata[inx] <- min(bdata, na.rm=T)/2
    }
  }
  if(removeConst){
    varCol <- apply(data.frame(bdata), 2, var, na.rm=T); # getting an error of dim(X) must have a positive length, fixed by data.frame
    constCol <- (varCol == 0 | is.na(varCol));
    constNum <- sum(constCol, na.rm=T);
    if(constNum > 0){
      bdata <- data.frame(bdata[,!constCol, drop=FALSE], check.names = F); # got an error of incorrect number of dimensions, added drop=FALSE to avoid vector conversion
    }
  }
  bdata;
}

LogNorm<-function(x, min.val){
  log10((x + sqrt(x^2 + min.val^2))/2)
}


# square root, tolerant to negative values
SquareRootNorm<-function(x, min.val){
  ((x + sqrt(x^2 + min.val^2))/2)^(1/2);
}

###########################################
##################Getters##################
###########################################

GetSamplNames<-function(dataName, module.type){
  prefilt.data <- readDataQs("data.prefilt", module.type, dataName);
  return(colnames(prefilt.data));
}

GetSampleNamesaftNorm<-function(mbSetObj, dataName){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  if(mbSetObj$module.type == "meta"){
    if(dataName != ""){
      data <- readDataset(dataName);
    }else{
      data <- ov_qs_read("merged.data.raw.qs");
      data <- subsetPhyloseqByDataset(mbSetObj, data);
    }
    return(sample_names(data));
  }else{
    return(sample_names(mbSetObj$dataSet$norm.phyobj));
  }
}


# A lineage read into the seven ranks (Kingdom ... Species) must have at most seven levels: an eighth was read into the ranks from the left,
# so every rank moved by one (Phylum held "Bacteria", Genus held the family, Species the genus) and the taxa shown were not the organisms in
# the file (a GTDB/NCBI profile written "Bacteria;Bacteria;Bacillota_A;...", 20 Oct 2026). Unprefixed names carry no rank, so the extra level is
# recognised from the data and dropped: a leading root ("Root", "cellular organisms"); a level that only repeats the one before it, or says
# "unclassified" for most taxa; an NCBI kingdom under the domain (Bacillati, Pseudomonadati, ... since 2024: the "Kingdom" column holds the
# domain); a trailing strain level whose names extend the species' (MetaPhlAn t__, SGBs). A lineage still deeper than seven is refused with the
# reason rather than read shifted. Returns the levels to read, or NULL after AddErrMsg.
# NCBI Taxonomy's kingdoms (2024), the rank it added between domain and phylum, in lower case.
.ncbi.kingdoms <- c("bacillati", "pseudomonadati", "fusobacteriati", "thermotogati", "thermoproteati", "methanobacteriati", "nanobdellati",
                    "promethearchaeati", "fungi", "metazoa", "viridiplantae", "heunggongvirae", "orthornavirae", "pararnavirae", "bamfordvirae",
                    "shotokuvirae", "loebvirae", "sangervirae", "trapavirae", "helvetiavirae")
.fit.lineage.ranks <- function(taxonomy){
  low <- function(x){ x <- tolower(trimws(as.character(x))); x[is.na(x)] <- ""; x }
  while(ncol(taxonomy) > 7){
    n <- ncol(taxonomy); dropped <- FALSE;
    first <- low(taxonomy[[1]]);
    if(mean(first %in% c("root", "cellular organisms", "")) > 0.9){
      taxonomy <- taxonomy[, -1, drop = FALSE]; next;
    }
    for(j in 2:n){
      cur <- low(taxonomy[[j]]); prev <- low(taxonomy[[j - 1]]);
      if(mean(cur == prev | cur %in% c("unclassified", "")) > 0.9){
        taxonomy <- taxonomy[, -j, drop = FALSE]; dropped <- TRUE; break;
      }
    }
    if(!dropped){
      second <- low(taxonomy[[2]]);
      if(mean(second %in% .ncbi.kingdoms | second %in% c("unclassified", "")) > 0.9){
        taxonomy <- taxonomy[, -2, drop = FALSE]; dropped <- TRUE;
      }
    }
    if(!dropped){
      last <- low(taxonomy[[n]]); before <- low(taxonomy[[n - 1]]);
      # the level before must itself be a species (s__, or a binomial): a species name also extends its genus name
      species.before <- grepl("^s__", before) | grepl("[a-z][ _][a-z]", sub("^[a-z]__", "", before));
      strain <- grepl("^t__", last) | grepl("sgb", last) | (species.before & startsWith(last, before) & last != before) | last == "";
      if(mean(strain) > 0.9){
        taxonomy <- taxonomy[, -n, drop = FALSE]; dropped <- TRUE;
      }
    }
    if(!dropped){
      AddErrMsg(paste0("The taxonomy in the feature names has ", n, " levels, and seven ranks are read (Kingdom, Phylum, Class, Order, Family, ",
                       "Genus, Species). Remove the extra level so that each name reads Kingdom;Phylum;Class;Order;Family;Genus;Species."));
      return(NULL);
    }
  }
  taxonomy
}

# The upload's "Normalized data" option as stored by Read16SAbundData: the page passes it as the text "true"/"false" (or T/F), so it is read
# here, once, for every check that asks.
.is.normalized.input <- function(mbSetObj){
  v <- mbSetObj$dataSet$is.normalized;
  if(is.null(v) || !length(v)) return(FALSE);
  isTRUE(as.logical(v[1])) || toupper(as.character(v[1])) %in% c("TRUE", "T");
}

# Rank names for a taxonomy table read by position (Phylum first). A table that names its taxa at ONE level with species
# names - "Bifidobacterium adolescentis" or "s__Bifidobacterium_adolescentis", as a MetaPhlAn species table read by its
# names - is a Species table, not a Phylum one (its figures and results were labelled Phylum). Any other shape keeps
# the positional names.
.rank_names_by_position <- function(taxa_table, classi.lvl) {
  n <- ncol(taxa_table)
  if (n == 1) {
    v <- as.character(as.matrix(taxa_table)[, 1])
    v <- v[!is.na(v) & nzchar(v)]
    binomial <- grepl("^s__", v) | grepl("^\\[?[A-Z][a-z]+\\]?[ _][a-z][a-z.-]+", v)
    if (length(v) > 0 && mean(binomial) >= 0.8) return("Species")
  }
  classi.lvl[1:n]
}
