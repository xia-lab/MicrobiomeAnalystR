##################################################
## R script for MicrobiomeAnalyst
## Description: comparative analysis methods for microbiome data
## Author: Jeff Xia, jeff.xia@mcgill.ca
###################################################

#######################################
########### Random Forest #############
#######################################

#'Performs Random Forest Analysis
#'@description This functions performs the Random Forest (RF) analysis.
#'@param mbSetObj Input the name of the mbSetObj. By default,
#'the name should be mbSet.
#'@param treeNum Numeric, input the number of trees to grow.
#'@param tryNum Numeric, input the number of predictors to try.
#'@param randomOn Randomness setting. 1 is on, 0 is off.
#'@param variable Character, input the experimental factor for classification.
#'@param taxrank Character, input the taxonomic level to perform
#'classification. For instance, "OTU-level" to use OTUs.
#'@param datatype Character, "16S" if performing RF on 16S rRNA
#'marker gene data and "metageno" if performing RF on shotgun metagenomic data.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'@import randomForest
RF.Anal <- function(mbSetObj, treeNum, tryNum, randomOn, variable, taxrank, impMeasure="MeanDecreaseAccuracy"){

  suppressMessages(library(randomForest));

  mbSetObj <- .get.mbSetObj(mbSetObj);

  # set up random numbers
  if(is.null(mbSetObj$analSet$random.seeds)){
    mbSetObj$analSet$random.seeds <- GetRandomNumbers();
    mbSetObj$analSet$cur.inx <- 0;
    mbSetObj$analSet$rn.seed <- mbSetObj$analSet$random.seeds[1];
  }

  if(randomOn == -1){
    rn.sd <- 123456;
  }else if(randomOn == 0){ # keep current
    rn.sd <- mbSetObj$analSet$rn.seed;
  }else{ # random on
    cur.inx <- mbSetObj$analSet$cur.inx + 1;
    rn.sd <- mbSetObj$analSet$random.seeds[cur.inx];
    mbSetObj$analSet$cur.inx <- cur.inx;
  }

  set.seed(rn.sd);
  # save the seed
  mbSetObj$analSet$rn.seed <- rn.sd;

  if(mbSetObj$module.type=="sdp"){
    taxrank<-"OTU";
    data <- mbSetObj$dataSet$norm.phyobj;
    data1 <- as.data.frame(t(otu_table(data)),check.names=FALSE);
  }else{
    if(!exists("phyloseq_objs")){
      phyloseq_objs <- ov_qs_read("phyloseq_objs.qs")
    }

    if(taxrank=="OTU"){
      data1 <- t(phyloseq_objs$count_tables$OTU)
    }else{
      taxrank.inx <- which(names(phyloseq_objs$count_tables) %in% taxrank)
      data1 <- t(phyloseq_objs$count_tables[[taxrank.inx]])
    }
  }

  meta.info <- sample_data(mbSetObj$dataSet$norm.phyobj)
  if(length(meta.vec.rf) == 0){
    sel.meta.vecs <- "NA"
  }else{
    sel.meta.vecs <- meta.info[, meta.vec.rf]
  }

  data1 <- data1[match(rownames(meta.info), rownames(data1)), ] # make sure the metadata and metabolites have the same row order
  if(length(meta.vec.rf) >0) {
    data1 <- cbind(sel.meta.vecs, data1);
    colnames(data1)[1:length(meta.vec.rf)] <- meta.vec.rf;
  }

  data.impfeat <<- data1;
  cls <- as.factor(sample_data(mbSetObj$dataSet$norm.phyobj)[[variable]]);
  variable <<- variable;
  rf_out <- randomForest(data1, cls, ntree = treeNum, mtry = tryNum, importance = TRUE, proximity = TRUE);

  # validate importance measure
  if(!impMeasure %in% c("MeanDecreaseAccuracy", "MeanDecreaseGini")){
    impMeasure <- "MeanDecreaseAccuracy";
  }
  rf.imp.measure <<- impMeasure;

  # set up named sig table for display using selected measure
  impmat <- rf_out$importance;
  impmat <- impmat[rev(order(impmat[,impMeasure])),]
  sigmat <- impmat[,impMeasure, drop=F];
  sigmat <- signif(sigmat, 5);
  fast.write(sigmat,file="randomforests_sigfeatures.csv");

  box_data <- as.data.frame(data1,check.names=FALSE);
  box_data$class <- cls;

  mbSetObj$analSet$boxdata <- box_data;

  mbSetObj$analSet$cls <- cls;
  mbSetObj$analSet$rf <- rf_out;
  mbSetObj$analSet$rf.sigmat <- sigmat;

  # Safe-Handshake: Arrow save with verification
  tryCatch({
    conf_mat <- signif(rf_out$confusion, 3);
    ExportResultMatArrow(conf_mat, "rf_confusion_mat");
  }, error = function(e) {
    warning(paste("Arrow save failed for rf_confusion_mat:", e$message));
  });

  return(.set.mbSetObj(mbSetObj))
}

#'Plot Random Forest Classification
#'@description This functions plots the classification of samples
#'from the Random Forest analysis.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param feature Numeric, input the number of important features. 
#'This is more for RF.VIP to make the sizes of the plot consistent.
#'@param imgName Character, input the name of the plot.
#'@param format Character, by default the plot is .png format.
#'@param dpi The dots per inch. Numeric, by default it is set to 72.
#'@param width Width of the plot. Numeric, by default it is set to NA.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
PlotRF.Classify<-function(mbSetObj, feature, imgName, format="png", dpi=default.dpi, width=NA){

  mbSetObj <- .get.mbSetObj(mbSetObj);

  img.base <- imgName;
  imgName = paste(imgName,".", format, sep="");

  mbSetObj$imgSet$rf.cls <- imgName;

  # The plot data is what DrawRF.Classify reads: the forest's error curves, not the forest.
  rf <- mbSetObj$analSet$rf;
  pd <- list(rf = list(type = rf$type, err.rate = rf$err.rate, ntree = rf$ntree, test = rf$test),
             cls.lbl = levels(mbSetObj$analSet$cls));
  DrawRF.Classify(pd, img.base, format, dpi);
  .ov_plot_data(imgName, pd, "DrawRF.Classify", list(imgName = img.base, format = format, dpi = dpi));
  return(.set.mbSetObj(mbSetObj))
}

# Draws the Random Forest error-rate plot from its plot data alone (pd: rf (type, err.rate, ntree, test), cls.lbl).
DrawRF.Classify<-function(pd, imgName, format="png", dpi=default.dpi){

  imgName = paste(imgName,".", format, sep="");

  w <- 8;
  h <- 6;

  requireNamespace("randomForest", quietly = TRUE);   # plot() of a forest is randomForest's method
  rf <- structure(pd$rf, class = "randomForest");

  Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");
  par(mar=c(4,4,3,2));
  cols <- grDevices::rainbow(length(pd$cls.lbl)+1);
  plot(rf, main="Random Forest Classification", col=cols);
  legend("topright", legend = c("Overall", pd$cls.lbl), lty=2, lwd=1, col=cols);
  dev.off();
  return(invisible(NULL))
}

#'Plot variable importance ranked by MeanDecreaseAccuracy
#'@description This functions plot variable importance ranked by MeanDecreaseAccuracy
#'from the random forest analysis.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param feature Numeric, input the number of important features. 
#'This is more for RF.VIP to make the sizes of the plot consistent.
#'@param imgName Character, input the name of the plot.
#'@param format Character, by default the plot is .png format.
#'@param dpi The dots per inch. Numeric, by default it is set to 72.
#'@param width Width of the plot. Numeric, by default it is set to NA.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
PlotRF.VIP<-function(mbSetObj, feature, imgName, format="png", dpi=default.dpi, width=NA){

  mbSetObj <- .get.mbSetObj(mbSetObj);

  img.base <- imgName;
  imgName = paste(imgName, ".", format, sep="");
  mbSetObj$imgSet$rf.imp <- imgName;

  # Use selected importance measure (default to MeanDecreaseAccuracy)
  impMeasure <- if(exists("rf.imp.measure")) rf.imp.measure else "MeanDecreaseAccuracy"
  vip.score <- rev(sort(mbSetObj$analSet$rf$importance[,impMeasure]));
  cls <- as.factor(sample_data(mbSetObj$dataSet$norm.phyobj)[[variable]]);
  cls.len <- length(levels(cls));

  xlbl <- gsub("MeanDecrease", "Mean Decrease ", impMeasure)

  # The plot data is what DrawRF.VIP reads: the top features, their per-group means and the number of groups.
  pd <- list(imp = .ImpVarData(mbSetObj, vip.score, xlbl, feature), cls.len = cls.len);
  DrawRF.VIP(pd, img.base, format, dpi, width);
  .ov_plot_data(imgName, pd, "DrawRF.VIP", list(imgName = img.base, format = format, dpi = dpi, width = width));
  return(.set.mbSetObj(mbSetObj))
}

# Draws the Random Forest variable-importance plot from its plot data alone (pd: imp (see .ImpVarData), cls.len).
DrawRF.VIP<-function(pd, imgName, format="png", dpi=default.dpi, width=NA){

  imgName = paste(imgName, ".", format, sep="");

  if(is.na(width)){
    w <- 9;
  }else if(width == 0){
    w <- 8;
  }else{
    w <- width;
  }
  h <- w-1; # margin is big

  # re-adjust width based on group size
  rt.mrg <- pd$cls.len + 3;
  w <- w + rt.mrg/72; # convert to inch

  Cairo::Cairo(file = imgName,  unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");
  op <- par(mar=c(5,7,3,rt.mrg)); # update right side margin with the number of class
  DrawImpVar(pd$imp);
  par(op);
  dev.off();
  return(invisible(NULL))
}

#'Helper function to plot variable importance (for RF and LEfSe)
#'@description This functions plots the variable importance 
#'@param mbSetObj Input the name of the mbSetObj.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
PlotImpVar <- function(mbSetObj, imp.vec, xlbl, feature, color.BW=FALSE){
  DrawImpVar(.ImpVarData(mbSetObj, imp.vec, xlbl, feature, color.BW));
}

# What the important-variable plot reads: the top `feature` scores (ascending, for display), the per-class trimmed means of
# those features (one row per feature, one column per class) and the labels.
.ImpVarData <- function(mbSetObj, imp.vec, xlbl, feature, color.BW=FALSE){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  cls <- as.factor(mbSetObj$analSet$cls);
  cls.lbl <- levels(cls);
  cls.len <- length(levels(cls));
  
  feat.num = feature;
  if(feat.num <= 0){
    feat.num = 15;
  }
  
  if(feat.num > length(imp.vec)){
    feat.num <- length(imp.vec);
  }
  
  # first get the top subset
  imp.vec <- rev(sort(imp.vec))[1:feat.num];
  
  # reverser the order for display
  imp.vec <- sort(imp.vec);
  
  # as data should already be normalized, use mean/median should be the same
  # mns is a list contains means of all vars at each level
  # conver the list into a matrix with each row contains var averages across different lvls
  data1 <- data.impfeat;
  mns <- by(data1[, names(imp.vec)], cls,
            function(x){ # inner function note, by send a subset of dataframe
              apply(x, 2, mean, trim=0.1)
            });
  mns <- t(matrix(unlist(mns), ncol=feat.num, byrow=TRUE));
  
  vip.nms <- names(imp.vec);
  names(imp.vec) <- NULL;
  
  list(imp.vec = imp.vec, mns = mns, vip.nms = vip.nms, cls.lbl = cls.lbl, xlbl = xlbl, feat.num = feat.num, color.BW = color.BW);
}

# Draws the important-variable plot (dot chart plus per-class heat key) on the open device from the data of .ImpVarData.
DrawImpVar <- function(imp){
  imp.vec <- imp$imp.vec; mns <- imp$mns; vip.nms <- imp$vip.nms; cls.lbl <- imp$cls.lbl;
  xlbl <- imp$xlbl; feat.num <- imp$feat.num; color.BW <- imp$color.BW;
  
  # modified for B/W color
  dotcolor <- ifelse(color.BW, "darkgrey", "#585855");
  # The left margin (in lines, as the callers set it) fits the longest name: their 7 lines held ~11 characters, "Gammaproteobacteria" was cut.
  # Names take at most a third of the width (a wider margin fails the plot: "figure margins too large"); a longer one ends in "..." (owner, 26 Nov 2026).
  nm.w <- function(s) strwidth(s, units = "inches", cex = 1.1);
  max.w <- par("din")[1] / 3 - 2 * par("csi");
  for (i in which(nm.w(vip.nms) > max.w)) {
    s <- vip.nms[i];
    while (nchar(s) > 1 && nm.w(paste0(s, "...")) > max.w) s <- substr(s, 1, nchar(s) - 1);
    vip.nms[i] <- paste0(s, "...");
  }
  mar <- par("mar");
  mar[2] <- max(mar[2], max(nm.w(vip.nms)) / par("csi") + 2);
  par(mar = mar);
  dotchart(imp.vec, bg=dotcolor, xlab= xlbl, cex=1.35);
  
  mtext(side=2, at=1:feat.num, vip.nms, las=2, line=1, cex=1.1)
  
  axis.lims <- par("usr"); # x1, x2, y1 ,y2
  
  # get character width
  shift <- 2*par("cxy")[1];
  lgd.x <- axis.lims[2] + shift;
  
  x <- rep(lgd.x, feat.num);
  y <- 1:feat.num;
  par(xpd=T);
  
  nc <- ncol(mns);
  
  # modified for B/W color
  colorpalette <- ifelse(color.BW, "Greys", "RdYlBu");
  col <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(10, colorpalette))(nc); # set colors for each class
  if(color.BW) col <- rev(col);
  
  # calculate background
  bg <- matrix("", nrow(mns), nc);
  for (m in 1:nrow(mns)){
    bg[m,] <- (col[nc:1])[rank(mns[m,])];
  }
 
  
  for (n in 1:ncol(mns)){
    points(x,y, bty="n", pch=22, bg=bg[,n], cex=3);
    # now add label
    text(x[1], axis.lims[4], cls.lbl[n], srt=45, adj=c(0.2,0.5), cex=1.1);
    # shift x, note, this is good for current size
    x <- x + shift/1.25;
  }
  
  # now add color key, padding with more intermediate colors for contiuous band
  col <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(25, colorpalette))(50)
  
  if(color.BW) col <- rev(col);
  
  nc <- length(col);
  x <- rep(x[1] + shift, nc);
  
  shifty <- (axis.lims[4]-axis.lims[3])/3;
  starty <- axis.lims[3] + shifty;
  endy <- axis.lims[3] + 2*shifty;
  y <- seq(from = starty, to = endy, length = nc);
  
  points(x,y, bty="n", pch=15, col=rev(col), cex=2);
  
  text(x[1], endy+shifty/8, "High", cex=1.1);
  text(x[1], starty-shifty/8, "Low", cex=1.1);

}

#######################################
###########Univariate Analysis ########
#######################################

#'Main function to perform classical univariate analysis.
#'@description This functions performs classical univariate analysis
#' on the normalized microbiome data.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param variable Character, input the name of the experimental factor.
#'@param p.lvl Numeric, input the adjusted p-value cutoff.
#'@param datatype Character, input whether the data is marker gene
#'data ("16S") or metagenomic data ("metageno").
#'@param shotgunid If 16S, it is set to "NA".
#'@param taxrank Character, input the taxonomic level to perform
#'univariate analysis.
#'@param statOpt Character, input "nonpar" to use non-paramentric tests including
#'Mann-Whitney for two-group comparisons or Kruskall-Wallis for multiple group comparisons. 
#'Input "tt" to use parametric tests including T-tests for two-group comparisons and ANOVA
#'for multiple group comparisons.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'@import MASS

PerformUnivarTest <- function(mbSetObj=NA, variable, p.lvl=0.05, shotgunid=NA, taxrank, statOpt,comp1,comp2, fc.thresh=0){

  mbSetObj <- .get.mbSetObj(mbSetObj);
  
  #rather than whole name from taxonomy just last name.
  cls <- as.factor(sample_data(mbSetObj$dataSet$norm.phyobj)[[variable]]);
  lvl <- length(levels(cls));
  
  if(mbSetObj$module.type=="sdp"){
    taxrank<-"OTU";
    data <- mbSetObj$dataSet$norm.phyobj;
    data1 <- as.data.frame(t(otu_table(data)),check.names=FALSE);
  }else{
    if(!exists("phyloseq_objs")){
      phyloseq_objs <- ov_qs_read("phyloseq_objs.qs")
    }
    data = phyloseq_objs[["merged_obj"]][[taxrank]]
    if(taxrank=="OTU"){
      data1 <- t(phyloseq_objs$count_tables$OTU)
    }else{
      taxrank.inx <- which(names(phyloseq_objs$count_tables) %in% taxrank)
      data1 <- t(phyloseq_objs$count_tables[[taxrank.inx]])
    } 
  }
  
  isNonPar <- statOpt=="nonpar"
  if(ncol(data1) > 1000 & !isNonPar){
    resTable <- PerformFastUnivTests(data1, cls);
  }else{
    resTable <- PerformUnivTests(cls, data1, nonpar=isNonPar);
  }
  
  rownames(resTable) <- colnames(data1);
  colnames(resTable) <- c("Statistics","Pvalues");
  resTable <- data.frame(resTable,check.names=FALSE);
  resTable$FDR <- p.adjust(resTable$Pvalues,method ="fdr");
  ord.inx <- order(resTable$Pvalues);
  resTable <- resTable[ord.inx, , drop=FALSE];
  resTable <- signif(resTable, digits = 5);
  resTable <- resTable[complete.cases(resTable), ];
  resTable <- resTable[,c(2,3,1)];
  fast.write(resTable, file="univar_test_output.csv");

  #getting log2fc from edgeR
  if(!is.null(mbSetObj$analSet$rnaseq$resTable.edger.all) && isTRUE(mbSetObj[["analSet"]][["var.type"]]== variable) && isTRUE(mbSetObj[["analSet"]][["rnaseq.taxalvl"]]==taxrank)){
  edger_df <- mbSetObj$analSet$rnaseq$resTable.edger.all
  resTable_logFC <- edger_df[match(rownames(resTable), rownames(edger_df)), 'log2FC']
  resTable_logCPM <- edger_df[match(rownames(resTable), rownames(edger_df)), 'logCPM']
  resTable <- data.frame(log2FC = resTable_logFC, resTable,logCPM=resTable_logCPM)
  }else{
  claslbl <- as.factor(sample_data(mbSetObj$dataSet$norm.phyobj)[[variable]])
  dge <- phyloseq_to_edgeR(data, variable)
  if(comp1 %in% claslbl && comp2 %in% claslbl ){
    et <- edgeR::exactTest(dge, c(comp1,comp2))
   }else{
    et <- edgeR::exactTest(dge)
  }
  tt <- edgeR::topTags(et, n=nrow(dge$table), adjust.method="BH", sort.by="PValue")
   res <- tt@.Data[[1]]
  # The direction of the test: the log2 ratio of the two groups' mean abundances in the table it tested (comp2 over comp1), with half the
  # smallest non-zero value as pseudo-count. edgeR's exact test on that already normalized table normalized it again (RLE factors from 0.009
  # to 14 on a 16S example) and gave taxa less abundant in comp2 a positive fold change.
  pair <- if(comp1 %in% claslbl && comp2 %in% claslbl) c(comp1, comp2) else levels(claslbl)[1:2]
  ab <- as.matrix(data1)[, rownames(resTable), drop=FALSE]
  pc <- min(ab[ab > 0], na.rm=TRUE) / 2
  resTable_logFC <- log2((colMeans(ab[cls == pair[2], , drop=FALSE]) + pc) / (colMeans(ab[cls == pair[1], , drop=FALSE]) + pc))
  resTable_logCPM <- res[match(rownames(resTable), rownames(res)), 'logCPM']
  resTable <- data.frame(log2FC = resTable_logFC, resTable,logCPM=resTable_logCPM)

  }

  # the number of GROUPS (lvl): length(cls) is the number of samples, so every two-group table lost its fold change and its threshold
  if(lvl > 2){
  sigHits <- (resTable$FDR < p.lvl );
  resTable$log2FC = NULL;
  }else{
    sigHits <- (resTable$FDR < p.lvl & abs(resTable$log2FC) > fc.thresh);
}

  resTable <- resTable[order(-sigHits, resTable$Pvalues), ]
  de.Num <- sum(sigHits);
  
  if(de.Num == 0){
    current.msg <<- "No significant features were identified using the given p value cutoff.";
  }else{
    current.msg <<- paste("A total of", de.Num, "significant features were identified!");
  }

 
  
  if(nrow(resTable) > 500){
    resTable <- resTable[1:500, ];
  }
  
  #only getting the names of DE features
  diff_ft <<- rownames(resTable)[1:de.Num];
  sigfeat <- rownames(resTable);
  
  #for individual box plot, filtered data instead of normalizated data will be used.
  #following process is just for box plot.
  ##############################################
  taxrank_boxplot <- taxrank;
  claslbl_boxplot <- as.factor(sample_data(mbSetObj$dataSet$norm.phyobj)[[variable]]);
  # build phyloslim obj in fly
  filt.dataphy <- mbSetObj$dataSet$filt.data;
  filt.dataphy <- .counts.or.as.uploaded(mbSetObj, filt.dataphy);
  filt.dataphy <- otu_table(filt.dataphy, taxa_are_rows =TRUE);
  sample_table_boxplot <- sample_data(mbSetObj$dataSet$proc.phyobj, errorIfNULL=TRUE);
  filt.dataphy <- merge_phyloseq(filt.dataphy, sample_table_boxplot);
  taxa_names(filt.dataphy) <- rownames(mbSetObj$dataSet$filt.data);
  data_boxplot <- filt.dataphy;

  if(mbSetObj$module.type=="mdp"){
    mbSetObj$dataSet$taxa_table <- tax_table(mbSetObj$dataSet$proc.phyobj);
    data_boxplot <- merge_phyloseq(data_boxplot, mbSetObj$dataSet$taxa_table);
  }

  #using by default names for shotgun data
  if(mbSetObj$module.type=="sdp"){
    taxrank_boxplot<-"OTU";
  }
  
  if(taxrank_boxplot!="OTU"){
    #merging at taxonomy levels
    data_boxplot <- fast_tax_glom_mem(data_boxplot, taxrank_boxplot);
    if(is.null(data_boxplot)){
      AddErrMsg("Errors in projecting to the selected taxanomy level!");
      return(0);
    }
    
    nm_boxplot <- tax_table(data_boxplot)[,taxrank_boxplot];
    nm_boxplot <- as.character(nm_boxplot);
    #converting NA values to unassigned
    nm_boxplot[is.na(nm_boxplot)] <- "Not_Assigned";
    data1_boxplot <- as.matrix(otu_table(data_boxplot));
    rownames(data1_boxplot) <- nm_boxplot;

    #all NA club together
    data1_boxplot <- rowsum(as.matrix(data1_boxplot), rownames(data1_boxplot));
    data1_boxplot <- otu_table(data1_boxplot,taxa_are_rows=T);
    data_boxplot <- merge_phyloseq(data1_boxplot, sample_data(data_boxplot));
  }
  
  nm_boxplot <- taxa_names(data_boxplot);
  dat3t_boxplot <- as.data.frame(t(otu_table(data_boxplot)),check.names=FALSE);
  colnames(dat3t_boxplot) <- nm_boxplot; 


  #individual boxplot for features
  box_data <- data.frame(dat3t_boxplot,check.names=FALSE);
  box_data$class <- claslbl_boxplot;
  mbSetObj$analSet$boxdata <- box_data;
  fast.write(t(box_data), "uni_abund_data.csv")

  mbSetObj$analSet$anal.type <- "tt";
  mbSetObj$analSet$var.type <- variable;
  mbSetObj$analSet$sig.count <- de.Num;
  mbSetObj$analSet$id.type <- shotgunid;
  mbSetObj$analSet$univar$resTable <- mbSetObj$analSet$resTable <- resTable;
  mbSetObj$analSet$univar.taxalvl <- taxrank;

  # record parameters
  mbSetObj$paramSet$univar <- list(
        exp.factor = variable,
        anal.type = "t-tests",
        method = statOpt,
        taxalvl = taxrank,
        p.lvl = p.lvl,
        fc.thresh= fc.thresh
    );


  return(.set.mbSetObj(mbSetObj));
}

#######################################
###########MetagenomeSeq ##############
#######################################

#'Main function to perform metagenome seq analysis
#'@description This functions performs metagenome seq analysis on the microbiome data.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param variable Character, input the name of the experimental factor.
#'@param p.lvl Numeric, input the adjusted p-value cutoff.
#'@param datatype Character, input whether the data is marker gene
#'data ("16S") or metagenomic data ("metageno").
#'@param shotgunid Only valid for SDP module, set to "NA".
#'@param taxrank Character, input the taxonomic level to perform
#'univariate analysis.
#'@param model Character, input the name of the statistical
#'model to fit the data. Use "zigfit" for zero-inflated Gaussian fit
#'and "ffm" for the fitFeatureModel.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'@import metagenomeSeq

PerformMetagenomeSeqAnal<-function(mbSetObj, variable, p.lvl, shotgunid, taxrank, model,comp1,comp2, fc.thresh=0){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  current.msg<<-"null"
  if(.is.normalized.input(mbSetObj)){
    AddErrMsg(.counts.only.msg("metagenomeSeq"));
    return(0);
  }
 
  sample_table <- sample_data(mbSetObj$dataSet$norm.phyobj, errorIfNULL=TRUE);
  filt.dataphy <- mbSetObj$dataSet$filt.data;
  if(model=="ffm"){
 sample_table <- sample_table[which(sample_table[[variable]] %in% c(comp1,comp2)),]
  filt.dataphy <- filt.dataphy[,colnames(filt.dataphy) %in% rownames(sample_table)]
  }
 
  filt.dataphy <- .counts.or.as.uploaded(mbSetObj, filt.dataphy);
  filt.dataphy <- otu_table(filt.dataphy,taxa_are_rows =TRUE);

  filt.dataphy <- merge_phyloseq(filt.dataphy, sample_table);
  taxa_names(filt.dataphy) <- rownames(mbSetObj$dataSet$filt.data);
  data <- filt.dataphy;
  
  #data<-dataSet$norm.phyobj;
  cls <- as.factor(sample_data(data)[[variable]]);
  lvl <- length(levels(cls));

  if(mbSetObj$module.type=="mdp"){
    mbSetObj$dataSet$taxa_table <- tax_table(mbSetObj$dataSet$proc.phyobj);
    data <- merge_phyloseq(data, mbSetObj$dataSet$taxa_table);
  }else{ #using by default names for shotgun data
    taxrank <- "OTU";
    data0 <- mbSetObj$dataSet$norm.phyobj;
  }
  if(taxrank!="OTU"){
    #merging at taxonomy levels
    data <- fast_tax_glom_mem(data, taxrank);
    if(is.null(data)){
      AddErrMsg("Errors in projecting to the selected taxanomy level!");
      return(0);
    }
    nm <- as.character(tax_table(data)[,taxrank]);
    #converting NA values to unassigned
    nm[is.na(nm)] <- "Not_Assigned";
    data1 <- as.matrix(otu_table(data));
    rownames(data1) <- nm;
    #all NA club together
    data1 <- rowsum(as.matrix(data1), rownames(data1));
    data1 <- otu_table(data1, taxa_are_rows=T);
    data <- merge_phyloseq(data1, sample_data(data));
    nm <- taxa_names(data);
  }
  tree_data <<- data;
 
  data <- phyloseq_to_metagenomeSeq(data);

  # metagenomeSeq quarantined — isolate cumNorm + model fitting + result extraction
  mgs_result <- rsclient_isolated_exec(
    func_body = function(input_data) {
      require(metagenomeSeq)
      require(Biobase)
      data <- input_data$data
      variable <- input_data$variable
      model <- input_data$model
      n_cls_levels <- input_data$n_cls_levels

      data <- metagenomeSeq::cumNorm(data, p = metagenomeSeq::cumNormStat(data))
      # comp1 is the reference, as in the edgeR, DESeq2 and LinDA paths: the first level is the model's baseline, so
      # logFC is comp2 relative to comp1. A bare factor falls alphabetical, and the sign followed the names of the groups.
      grp <- as.character(Biobase::phenoData(data)@data[, variable])
      comp1 <- input_data$comp1; comp2 <- input_data$comp2
      grp <- if (isTRUE(comp1 %in% grp) && isTRUE(comp2 %in% grp) && !identical(comp1, comp2)) {
        factor(grp, levels = c(comp1, comp2, setdiff(sort(unique(grp)), c(comp1, comp2))))
      } else factor(grp)
      mod <- model.matrix(~grp)

      fit <- NULL
      err_msg <- NULL

      if (model == "zigfit") {
        tryCatch({
          fit <- metagenomeSeq::fitZig(data, mod)
        }, warning = function(w) {},
        error = function(e) {
          err_msg <<- "fitZig model failed to fit to your data! Consider a different model or further filtering your dataset!"
        })
      } else {
        if (n_cls_levels > 2) {
          err_msg <- "More than two groups present in your experimental factor. This model can only be used with two groups."
        } else {
          tryCatch({
            fit <- withCallingHandlers(
              expr = metagenomeSeq::fitFeatureModel(data, mod),
              warning = function(w) invokeRestart("muffleWarning")
            )
          }, error = function(e) {
            err_msg <<- "fitFeatureModel model failed to fit to your data! Consider a different model or further filtering your dataset!"
          })
        }
      }

      if (is.null(fit)) {
        return(list(success = FALSE, err_msg = err_msg))
      }

      x <- metagenomeSeq::MRfulltable(fit, number = nrow(Biobase::assayData(data)$counts))
      x <- x[!is.na(rownames(x)), ]
      rownames(x) <- gsub(":1", "", x = rownames(x), fixed = TRUE)
      x$OTUnames <- as.character(rownames(x))

      # Extract MRcounts for boxplot data
      box_counts <- metagenomeSeq::MRcounts(data)
      pdata_col <- Biobase::pData(data)[, variable]

      # Check for taxonomy
      has_tax <- !is.null(tryCatch(tax_table(data, errorIfNULL = FALSE), error = function(e) NULL))
      tax_df <- NULL
      if (has_tax) {
        tax_df <- data.frame(tax_table(data), check.names = FALSE)
        tax_df$OTUnames <- as.character(rownames(tax_df))
      }

      return(list(success = TRUE, x = x, box_counts = box_counts,
                  pdata_col = pdata_col, tax_df = tax_df))
    },
    input_data = list(data = data, variable = variable, model = model,
                      n_cls_levels = length(levels(cls)), comp1 = comp1, comp2 = comp2),
    packages = c("metagenomeSeq", "Biobase", "phyloseq", "qs2"),
    timeout = 300,
    output_type = "qs"
  )

  if (is.list(mgs_result) && isFALSE(mgs_result$success)) {
    AddErrMsg(if (!is.null(mgs_result$err_msg)) mgs_result$err_msg else if (!is.null(mgs_result$message)) mgs_result$message else "metagenomeSeq analysis failed")
    return(0)
  }

  x <- mgs_result$x
  if (!is.null(mgs_result$tax_df)) {
    res <- merge(x, mgs_result$tax_df, by = "OTUnames")
  } else {
    res <- x
  }
 
  if(model=="ffm"){
    resTable <- res[,c("pvalues","adjPvalues","logFC")];
    resTable <- signif(resTable[,c(3,1,2)], digits = 5);
    colnames(resTable) <- c("logFC","Pvalues","FDR");
  }else{
    resTable <-res[,c("pvalues","adjPvalues")];
    resTable <- signif(resTable[,1:2], digits = 5);
    colnames(resTable) <- c("Pvalues","FDR");
  }
 
  #getting log2fc from edgeR
  if(!is.null(mbSetObj$analSet$rnaseq$resTable.edger.all) && isTRUE(mbSetObj[["analSet"]][["var.type"]]== variable) && isTRUE(mbSetObj[["analSet"]][["rnaseq.taxalvl"]]==taxrank)){
  edger_df <- mbSetObj$analSet$rnaseq$resTable.edger.all
     if(model=="ffm"){
  resTable_logFC <- edger_df[match(rownames(resTable), rownames(edger_df)), 'log2FC']
  resTable_logCPM <- edger_df[match(rownames(resTable), rownames(edger_df)), 'logCPM']
  resTable <- data.frame(log2FC = resTable_logFC, resTable,logCPM=resTable_logCPM)
  resTable$Pvalues[is.na( resTable$Pvalues)] = resTable$FDR[is.na( resTable$Pvalues)] <-1
}else{
  resTable_logCPM <- edger_df[match(rownames(resTable), rownames(edger_df)), 'logCPM']
  resTable <- data.frame(resTable,logCPM=resTable_logCPM)

}
 
  }else{
  claslbl <- as.factor(sample_data(mbSetObj$dataSet$norm.phyobj)[[variable]])
  
  dge <- phyloseq_to_edgeR(tree_data, variable)
  # edgeR quarantined — isolate exactTest + topTags in subprocess
  res <- rsclient_isolated_exec(
    func_body = function(input_data) {
      require(edgeR)
      dge <- input_data$dge
      comp1 <- input_data$comp1
      comp2 <- input_data$comp2
      claslbl <- input_data$claslbl
      if (comp1 %in% claslbl && comp2 %in% claslbl) {
        et <- edgeR::exactTest(dge, c(comp1, comp2))
      } else {
        et <- edgeR::exactTest(dge)
      }
      tt <- edgeR::topTags(et, n = nrow(dge$table), adjust.method = "BH", sort.by = "PValue")
      data.frame(tt@.Data[[1]], check.names = FALSE)
    },
    input_data = list(dge = dge, comp1 = comp1, comp2 = comp2, claslbl = as.character(claslbl)),
    packages = c("edgeR", "qs2"),
    timeout = 180,
    output_type = "qs"
  )
  if (is.list(res) && isFALSE(res$success)) { AddErrMsg(res$message); return(0) }

  if(model=="ffm"){
   resTable_logFC <- res[match(rownames(resTable), rownames(res)), 'logFC']
  resTable_logCPM <- res[match(rownames(resTable), rownames(res)), 'logCPM']
 resTable <- data.frame(log2FC = resTable_logFC, resTable,logCPM=resTable_logCPM)
}else{
  resTable_logCPM <- res[match(rownames(resTable), rownames(res)), 'logCPM']
 resTable <- data.frame(resTable,logCPM=resTable_logCPM)
}
 }
 
    if(model=="ffm"){
  sigHits <- (resTable$FDR < p.lvl & abs(resTable$log2FC) > fc.thresh);
   }else{
  sigHits <- (resTable$FDR < p.lvl );
  }
  resTable <- resTable[order(-sigHits, resTable$Pvalues), , drop=FALSE]
  de.Num <- length(which(sigHits));
  if(de.Num == 0){
    current.msg <<- paste( "No significant features were identified using the given p value cutoff. Please change the cutoff limit.");
  }else{
    current.msg <<- paste("A total of", de.Num, "significant features were identified!")
  }

  fast.write(resTable, file="metageno_de_output.csv");
  
  if(nrow(resTable) > 500){
    resTable <- resTable[1:500, ];
  }
   mbSetObj$analSet$metagenoseq$resTable <- mbSetObj$analSet$resTable <- data.frame(resTable,check.names=FALSE);
  
  #only getting the names of DE features
  diff_ft <<- rownames(resTable)[1:de.Num];
  sigfeat <- rownames(resTable);
  
  #prepare individual boxplot (MRcounts + pData already extracted from subprocess)
  #each significant taxon's own counts, taken by its name: the result table is sorted, the counts are in the data's order
  box_data <- mgs_result$box_counts;
  box_data <- box_data[sigfeat[sigfeat %in% rownames(box_data)], , drop = FALSE];

  #samples in rows
  box_data <- t(box_data);
  box_data <- data.frame(box_data,check.names=FALSE);

  claslbl <- mgs_result$pdata_col;
  box_data$class <- unlist(claslbl);

  mbSetObj$analSet$boxdata <- box_data;
  mbSetObj$analSet$sig.count <- de.Num;
  mbSetObj$analSet$anal.type <- "metagseq";
  mbSetObj$analSet$var.type <- variable;
  mbSetObj$analSet$metageno.taxalvl <- taxrank;
  mbSetObj$analSet$id.type <- shotgunid;
  # record parameters
  mbSetObj$paramSet$metagenoseq <- list(
        exp.factor = variable,
        anal.type = "metagseq",
        method = model,
        taxalvl = taxrank,
        p.lvl = p.lvl,
        fc.thresh = fc.thresh
    );

  
  return(.set.mbSetObj(mbSetObj));
}

####################################
##############LEfSe ################
####################################

#'Main function to perform LEfSe analysis
#'@description This functions performs LEfSe analysis on the microbiome data.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param p.lvl Numeric, input the adjusted p-value cutoff.
#'@param lda.lvl Numeric, input the Log LDA score cutoff.
#'@param variable Character, input the name of the experimental factor.
#'@param isfunc Logical, default set to "F".
#'@param datatype Character, input whether the data is marker gene
#'data ("16S") or metagenomic data ("metageno").
#'@param shotgunid Only valid for SDP module, set to "NA".
#'@param taxrank Character, input the taxonomic level to perform
#'univariate analysis.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'@import MASS

# Kruskal-Wallis p-value of every column of dat against the classes, computed together: the same statistic,
# tie correction and chi-squared p-value as kruskal.test, identical values, a few times faster than one
# kruskal.test per column. A table with missing values takes kruskal.test column by column (it drops them).
.kruskal.pvalues <- function(dat, cls){
  if(anyNA(dat)){
    return(apply(dat, 2, function(x) kruskal.test(x, cls)$p.value));
  }
  cls <- factor(cls); n <- nrow(dat); k <- nlevels(cls);
  r <- apply(dat, 2, rank);
  if(is.null(dim(r))) r <- matrix(r, nrow = n);
  rs <- rowsum(r, cls, reorder = TRUE);
  ng <- as.vector(table(cls));
  stat <- colSums(rs^2 / ng);
  ties <- apply(dat, 2, function(x){ t <- rle(sort(x))$lengths; sum(t^3 - t) });
  stat <- ((12 * stat / (n * (n + 1)) - 3 * (n + 1)) / (1 - ties / (n^3 - n)));
  p <- pchisq(stat, k - 1, lower.tail = FALSE);
  names(p) <- colnames(dat);
  p
}

PerformLefseAnal <- function(mbSetObj, p.lvl, pvalOpt="fdr", lda.lvl, variable, isfunc, shotgunid, taxrank){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  suppressMessages(library(MASS));

  claslbl <<- as.factor(sample_data(mbSetObj$dataSet$norm.phyobj)[[variable]]);

  if(mbSetObj$module.type=="sdp"){
    taxrank<-"OTU";
    data <- mbSetObj$dataSet$norm.phyobj;
    dat3t <- as.data.frame(t(otu_table(data)),check.names=FALSE);
  }else{
    if(!exists("phyloseq_objs")){
      phyloseq_objs <- ov_qs_read("phyloseq_objs.qs")
    }
    if(taxrank=="OTU"){
      dat3t <- t(phyloseq_objs$count_tables$OTU)
    }else{
      taxrank.inx <- which(names(phyloseq_objs$count_tables) %in% taxrank)
      dat3t <- t(phyloseq_objs$count_tables[[taxrank.inx]])
    } 
  }
  data.impfeat_lefse <<- dat3t;
  lda.scale <- .lefse.lda.scale(mbSetObj, dat3t);
  
  set.seed(56290);
  #KW rank sum test
  rawpvalues <- .kruskal.pvalues(dat3t, claslbl);
  ord.inx <- order(rawpvalues);
  rawpvalues <- rawpvalues[ord.inx];
  clapvalues <- p.adjust(rawpvalues, method ="fdr");
  dat3t <- dat3t[,ord.inx];
  
  if(length(rawpvalues) > 500){
    rawpvalues <- rawpvalues[1:500];
    clapvalues <- clapvalues[1:500];
    dat3t <- dat3t[,1:500];
  };
  
  wil_datadf <- as.data.frame(dat3t,check.names=FALSE);
  
  #if no subclass within classes then no wilcoxon rank sum test  
  #Linear Discriminant analysis (LDA)
  lda.datadf <- if(is.null(lda.scale)) wil_datadf else as.data.frame(as.matrix(dat3t) * lda.scale, check.names=FALSE);
  ldares <- lda(claslbl~ .,data = lda.datadf);
  ldamean <- as.data.frame(t(ldares$means),check.names=FALSE);
  class_no <<- length(unique(claslbl));
  if(class_no==2){
  ldamean$LDAscore <- sign(ldamean[,1]-ldamean[,2])*signif(log10(1+abs(ldamean[,1]-ldamean[,2])/2),digits=3);
  }else{
   ldamean$max <- apply(ldamean[,1:class_no],1,max);
  ldamean$min <- apply(ldamean[,1:class_no],1,min);
  ldamean$LDAscore <- signif(log10(1+abs(ldamean$max-ldamean$min)/2),digits=3);
  }
  ldamean$Pvalues <- signif(rawpvalues,digits=5);
  ldamean$FDR <- signif(clapvalues,digits=5);
  resTable <- ldamean;

  # it seems lda add ` around names containing dash "-", need to strip this off
  rawNms <- rownames(resTable);
  rownames(resTable) <- gsub("`", '', rawNms);

  # Significance is the AND of two filters (p-value AND |LDAscore|), but the
  # table was previously sorted by p-value alone. The Java front-end highlights
  # the first sig.count rows as "significant", so when the LDA cutoff excludes
  # a top-p feature the orange ended up on the wrong row. Compute the mask
  # once and use it both to count AND to order — sig features come first, so
  # positional highlighting in the UI matches the actual sig set.
  if(pvalOpt == "raw"){
    sig_mask <- rawpvalues <= p.lvl & abs(ldamean$LDAscore) >= lda.lvl
  }else{
    sig_mask <- clapvalues <= p.lvl & abs(ldamean$LDAscore) >= lda.lvl
  }
  de.Num <- sum(sig_mask)

  if(de.Num == 0){
    current.msg <<- "No significant features were identified with given criteria.";
  }else{
    current.msg <<- paste("A total of", de.Num, "significant features with given criteria.")
  }

  # sort: sig features first (by p-value asc, |LDA| desc within),
  # then non-sig (same secondary order)
  ord.inx <- order(!sig_mask, resTable$Pvalues, -abs(resTable$LDAscore));
  resTable <- resTable[ord.inx, ,drop=FALSE];
  #p-values column to appear first; then FDR and then others
  resTable <- resTable[,c(ncol(resTable),1:(ncol(resTable)-1))];
  resTable <- resTable[,c(ncol(resTable),1:(ncol(resTable)-1))];

  # need to control digits
  resTable <- signif(resTable, 5);

  # diff_ft is now exactly the first de.Num rows after the sig-first sort
  diff_ft <<- if (de.Num > 0) rownames(resTable)[seq_len(de.Num)] else character(0)

  resTable$max <- resTable$min <- NULL;
  #if only two groups are present in sample variable
  cls.lbls <- levels(claslbl);
  grp.dat <- resTable[, cls.lbls];
  res.cls <- as.character(apply(grp.dat, 1, function(x){cls.lbls[which.max(x)]}));

  fast.write(resTable, file="lefse_de_output.csv");
  mbSetObj$analSet$lefse$resTable <- mbSetObj$analSet$resTable <- resTable;
  
  #subset dataset for bar plot visualization (LDA Score)
  ldabar <- as.data.frame(rownames(resTable),check.names=FALSE);
  ldabar[,2] <- resTable$LDAscore;
  ldabar[,3] <- res.cls;
  if(pvalOpt == "raw"){
    ldabar[,4] <- resTable$Pvalues;
    ldabar.sub <- subset(ldabar, (abs(ldabar[,2]) > lda.lvl & ldabar[,4] < p.lvl));
  }else{
    ldabar[,4] <- resTable$FDR;
    ldabar.sub <- subset(ldabar, (abs(ldabar[,2]) > lda.lvl & ldabar[,4] < p.lvl));
  }
  
  #visualizing top features based on LDA score
  # use all features for plotting (top N), regardless of significance
  ldabar <<- ldabar[,-4];
  
  #preparing data for indvidual box plot
  sigfeat <<- rownames(resTable);
  taxrank <<- taxrank;
  box_data <- as.data.frame(wil_datadf[, sigfeat],check.names=FALSE);
  colnames(box_data) <- sigfeat;
  box_data$class <- claslbl;
  
  mbSetObj$analSet$boxdata <- box_data;
  mbSetObj$analSet$sig.count <- de.Num;
  mbSetObj$analSet$anal.type <- "lefse";
  mbSetObj$analSet$lefse.taxalvl <- taxrank;
  mbSetObj$analSet$id.type <- shotgunid;
  mbSetObj$analSet$meta <- variable;
  
  # record parameters
  
  mbSetObj$paramSet$lefse <- list(
        taxalvl = taxrank,
        p.val = p.lvl,
        p.type = pvalOpt,
        lda.lvl = lda.lvl,
        factor = variable
   );

  return(.set.mbSetObj(mbSetObj));
}

#'Plot LEfSe summary
#'@description This functions graphically summarizes the LEfSe results
#'in a VIP plot.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param ldaFeature Numeric, input the number of top
#'features to include in the plot.
#'@param layoutOptlf Character, input "dot" to create the VIP plot 
#'and "bar" to create the bar graph.
#'@param imgName Character, input the name
#'of the plot.
#'@param format Character, input the preferred
#'format of the plot. By default it is set to "png".
#'@param width Numeric, input the width of the plot. By
#'default it is set to NA.
#'@param dpi Numeric, input the dots per inch. By default
#'it is set to 72.
#'@param colOpt Character, "default", "viridis",
#'"cividis", or "plasma".
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
PlotLEfSeSummary <- function(mbSetObj, ldaFeature, layoutOptlf, imgName, format="png", width = NA, dpi=default.dpi, colOpt="default") {
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  set.seed(280561493);
  
  img.base <- imgName;
  imgName = paste(imgName, ".", format, sep="");
  mbSetObj$analSet$lefse_plot <- imgName;

  # Only reference the global ldabar (set by PerformLefseAnal) after confirming
  # it exists; reading it unconditionally raised "object 'ldabar' not found" and
  # aborted the step whenever LEfSe yielded no features or did not complete.
  if (!exists("ldabar") || is.null(ldabar) || nrow(ldabar) == 0) {
    suppressPackageStartupMessages(library(ggplot2))
    Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=7, height=7, type=format, bg="white");
    empty <- ggplot() +
      theme_void() +
      annotate("text", x = 0, y = 0, label = "No LEfSe features passed the filters.", size = 5) +
      xlim(-1, 1) + ylim(-1, 1)
    print(empty)
    dev.off();
    return(.set.mbSetObj(mbSetObj))
  }
  
  ldabar <-  ldabar[order(-abs(ldabar[[2]])), ];

  if(ldaFeature < nrow(ldabar)) {
    ldabar <- ldabar[1:ldaFeature,];
  };
  vip.score <- ldabar[[2]];
  names(vip.score) <- ldabar[[1]];
  
    sample_table <- sample_data(mbSetObj$dataSet$proc.phyobj, errorIfNULL=TRUE);
    meta <- mbSetObj$analSet$meta
    cls.len <- length(levels(as.factor(sample_table[[meta]])));

  # The plot data is what DrawLEfSeSummary reads: the ranked LDA scores, and for the dot layout the abundances of those
  # features per class -- not the session.
  pd <- .ImpVarLEfSeData(mbSetObj, vip.score, layoutOptlf, meta, ldabar);
  pd$cls.len <- cls.len;
  DrawLEfSeSummary(pd, img.base, format, width, dpi);
  .ov_plot_data(imgName, pd, "DrawLEfSeSummary", list(imgName = img.base, format = format, width = width, dpi = dpi),
                export = list(lefse = ldabar));
  return(.set.mbSetObj(mbSetObj))
}

# Draws the LEfSe summary (dot or bar layout) from its plot data alone (pd: see .ImpVarLEfSeData, plus cls.len).
DrawLEfSeSummary <- function(pd, imgName, format="png", width = NA, dpi=default.dpi) {
  imgName = paste(imgName, ".", format, sep="");
  vip.score <- pd$vip.score;
  cls.len <- pd$cls.len;
  layoutOptlf <- pd$layout;

  if(is.na(width)){
    
    if(cls.len <= 4){
      w <- 9.25;
    }else if(cls.len < 6){
      w <- 10.25;
    }else if(cls.len < 8){
      w <- 11.25;
    }else if(cls.len < 10){
      w <- 12.25;
    }else if(cls.len < 12){
      w <- 13.25;
    }else{
      w <- 12;
    }
    
    if(length(vip.score) < 5 ){
      h <- 6;
    } else if (length(vip.score) < 10){
      h <- length(vip.score)/1.3;
    } else if (length(vip.score) < 15){
      h <- length(vip.score)/1.6;
    } else if (length(vip.score) < 20){
      h <- length(vip.score)/1.8;
    } else if (length(vip.score) < 25){
      h <- length(vip.score)/2;
    } else if (length(vip.score) < 30){
      h <- length(vip.score)/2.2;
    } else if (length(vip.score) < 40){
      h <- length(vip.score)/2.5;
    } else {
      h <- length(vip.score)/4.5;
    };
  }else if(width == 0){
    w <- 8;
  }else{
    w <- width;
  }
  
  # re-adjust width based on group size to accomodate miniheatmap
  if(layoutOptlf == "dot") {
       rt.mrg <- cls.len + 3;
       w <- w + rt.mrg/72; # convert to inch
       Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");
       op <- par(mar=c(5,7,3,rt.mrg)); # update right side margin with the number of class
   }else{
       Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");
   }
   DrawImpVarLEfSe(pd);
   dev.off();
   return(invisible(NULL))
}

#'Plot LEfSe summary
#'@description This functions graphically summarizes the LEfSe results
#'using a bargraph.
#'@param mbSetObj Input the name of the mbSetObj.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export

PlotImpVarLEfSe <- function(mbSetObj, imp.vec, layoutOptlf, meta, colOpt="default", color.BW=FALSE){
  DrawImpVarLEfSe(.ImpVarLEfSeData(mbSetObj, imp.vec, layoutOptlf, meta, ldabar, color.BW));
}

# What the LEfSe summary reads: for the dot layout the important-variable data (see .ImpVarData) of the top features, with the
# per-class trimmed means of the abundances they were scored on; for the bar layout the ranked LDA table (ldabar).
.ImpVarLEfSeData <- function(mbSetObj, imp.vec, layoutOptlf, meta, ldabar, color.BW=FALSE){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  pd <- list(layout = layoutOptlf, vip.score = imp.vec, ldabar = ldabar);
  if(layoutOptlf == "dot") {
    
    sample_table <- sample_data(mbSetObj$dataSet$proc.phyobj, errorIfNULL=TRUE);
    
    feat.num <- length(imp.vec);
    
    # first get the top subset
    imp.vec <- rev(sort(imp.vec))[1:feat.num];
    
    # reverser the order for display
    imp.vec <- sort(imp.vec);
    
    # as data should already be normalized, use mean/median should be the same
    # mns is a list contains means of all vars at each level
    # conver the list into a matrix with each row contains var averages across different lvls
    data1 <- data.impfeat_lefse;
    mns <- by(data1[, names(imp.vec)], 
              sample_table[[meta]],
              function(x){ # inner function note, by send a subset of dataframe
                apply(x, 2, mean, trim=0.1)
              });
    mns <- t(matrix(unlist(mns), ncol=feat.num, byrow=TRUE));
    
    vip.nms <- names(imp.vec);
    vip.clean.nms <- CleanTaxaNames(mbSetObj, vip.nms)
    names(imp.vec) <- NULL;
    
    cls.lbl <- levels(as.factor(sample_table[[meta]]));
    pd$imp <- list(imp.vec = imp.vec, mns = mns, vip.nms = vip.clean.nms, cls.lbl = cls.lbl, xlbl = "LDA score",
                   feat.num = feat.num, color.BW = color.BW);
  }
  pd
}

# Draws the LEfSe summary on the open device from the data of .ImpVarLEfSeData.
DrawImpVarLEfSe <- function(pd){
  
  if(pd$layout == "dot") {
    
    DrawImpVar(pd$imp);
    
  } else {
    
    ldabar <- pd$ldabar;
    ldabar <-  ldabar[order(-abs(ldabar[[2]])), ];
    feat.num <- length(pd$vip.score);
    if(feat.num > nrow(ldabar)){
      ldabar <- ldabar;
    }else{
      ldabar <- ldabar[1:feat.num, ];
    }
    
    # trim levels for ASV
    levels(ldabar[,1]) <- strtrim(levels(ldabar[,1]), 15)
    box<- ggplot(ldabar, aes(x=reorder(ldabar[,1],ldabar[,2]), y=ldabar[,2], fill=ldabar[,3]))+ 
      geom_bar(stat="identity",width=0.8) + coord_flip() + labs(y="LDA score", x="Features", fill="Class") + 
      theme_bw() + scale_fill_brewer(palette="Set1") + 
      theme(axis.title=element_text(size=14), axis.text=element_text(size=12), legend.text = element_text(size=12));
    print(box);
  }
}



#######################################
###########EdgeR/DESeq2################
#######################################

#'Main function to perform RNAseq analysis
#'@description This functions performs RNAseq analysis on the microbiome data.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param opts Character, input "EdgeR" to use the edgeR algorithm and
#'"DESeq2" to use the DESeq2 algorithm.
#'@param p.lvl Numeric, input the adjusted p-value cutoff.
#'@param variable Character, input the experimental factor.
#'@param datatype Character, input "16S" if the data is marker gene
#'data and "metageno" if it is metagenomic data.
#'@param shotgunid Only valid for SDP module, set to "NA".
#'@param taxrank Character, input the taxonomic level
#'to use for RNAseq analysis.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'@import DESeq2

PerformRNAseqDE<-function(mbSetObj, opts, p.lvl, variable, shotgunid, taxrank, fc.thresh=0, comp1=1, comp2=2){

  if(.is.normalized.input(.get.mbSetObj(mbSetObj))){
    AddErrMsg(.counts.only.msg(opts));
    return(0);
  }
  if(opts=="DESeq2"){
    res <- .run.deseq(mbSetObj, opts, p.lvl, variable, shotgunid, taxrank, fc.thresh, comp1, comp2);
  }else{
    data <- .prepare_rnaseq(mbSetObj, opts, p.lvl, variable, shotgunid, taxrank, fc.thresh, comp1, comp2)
    res <- .perform_edger(variable, data, p.lvl, fc.thresh, comp1, comp2)
  }
  # Hand the real outcome back: a hard-coded 1 made the page re-render the PREVIOUS result table
  # (and its message) whenever DESeq2 bailed out, so changing the comparison or taxonomy level
  # appeared to do nothing.
  return(res)
}

.run.deseq<-function(mbSetObj, opts, p.lvl, variable, shotgunid, taxrank, fc.thresh=0, comp1=1, comp2=2){
  data <- .prepare_rnaseq(mbSetObj, opts, p.lvl, variable, shotgunid, taxrank, fc.thresh, comp1, comp2)
  # The table is analysed as uploaded, never rounded: DESeq2 takes whole numbers only, so a table of other values is refused here
  # with the reason (DESeq2's own message, "some values in assay are not integers", does not say what to do).
  if(!.is.whole(as(otu_table(data), "matrix"))){
    AddErrMsg(paste0("DESeq2 models read counts, and this table has values that are not whole numbers (relative abundances, RPK or other ",
                     "scaled values), which are analysed as uploaded. Use edgeR, LinDA, the t-test or the Wilcoxon rank-sum test instead."));
    return(0);
  }
  mbSetObj = .get.mbSetObj(mbSetObj);
  claslbl <- as.factor(sample_data(mbSetObj$dataSet$norm.phyobj)[[variable]]);
  if(length(claslbl) > 120){
    AddErrMsg("Only EdgeR is supported for sample size over 120.");
    return(0);
  }

  bridge_in <- paste0(tempdir(), "/bridge_", paste0(sample(letters,6,replace=TRUE), collapse=""), "_in.qs")
  bridge_out <- sub("_in.qs", "_out.qs", bridge_in)
  # Blocking factor, resolved in THIS process: the analysis runs in a microservice subprocess,
  # which does not inherit the parent's options or globals, so it must travel in the payload.
  # "NA" (the default when no block role is assigned) keeps the formula exactly as before.
  blockCol <- tryCatch({
    if (exists("ov_meta_block_arg"))
      ov_meta_block_arg(colnames(sample_data(mbSetObj$dataSet$norm.phyobj)))
    else "NA"
  }, error = function(e) "NA")
  if (!identical(blockCol, "NA") && identical(blockCol, variable)) blockCol <- "NA"

  ov_qs_save(list(data=data, variable=variable, claslbl=as.character(claslbl),
                  comp1=comp1, comp2=comp2, block=blockCol), bridge_in, preset = "fast")
  on.exit(unlink(c(bridge_in, bridge_out)), add = TRUE)

  run_func_via_microservice(
    func = function(wd, bridge_in, bridge_out) {
      setwd(wd)
      library(phyloseq)
      library(DESeq2)
      input <- ov_qs_read(bridge_in)
      # ~ block + variable puts the blocking factor first so the variable of interest stays the
      # last term, which is what results()/the contrast below expect.
      blk <- input$block
      my.formula <- if (!is.null(blk) && !identical(blk, "NA") && nzchar(blk))
        as.formula(paste("~", blk, "+", input$variable))
      else
        as.formula(paste("~", input$variable))
      diagdds <- phyloseq_to_deseq2(input$data, my.formula)
      geoMeans <- apply(counts(diagdds), 1,
                        function(x, na.rm=TRUE){exp(sum(log(x[x > 0]), na.rm=na.rm) / length(x))})
      diagdds <- estimateSizeFactors(diagdds, geoMeans = geoMeans)
      diagdds <- DESeq(diagdds, test="Wald", fitType="parametric")

      if(input$comp1 %in% input$claslbl && input$comp2 %in% input$claslbl){
        # comp2 FIRST. DESeq2's contrast is c(factor, numerator, denominator), so passing
        # (comp1, comp2) made the REFERENCE the numerator and reported log2FC as ref over
        # comparison -- the opposite of edgeR on the same pick, which takes pair[1] as the
        # baseline (exactTest(dge, c(comp1, comp2)) -> comp over ref), and the opposite of
        # LinDA. All three label the column "log2FC" and are reachable from the same method
        # dropdown, so switching method inverted every fold change while the chosen
        # comparison stayed put.
        res <- results(diagdds, independentFiltering = FALSE, cooksCutoff = Inf,
                       contrast=c(input$variable, input$comp2, input$comp1))
      }else{
        res <- results(diagdds, independentFiltering = FALSE, cooksCutoff = Inf)
      }
      result <- data.frame(res[,c("log2FoldChange","lfcSE","pvalue","padj")], check.names=FALSE)
      ov_qs_save(result, bridge_out, preset = "fast")
    },
    args = list(wd = getwd(), bridge_in = bridge_in, bridge_out = bridge_out),
    timeout_sec = 300
  )

  resTable <- if (file.exists(bridge_out)) ov_qs_read(bridge_out) else NULL
  if (is.null(resTable)) {
    AddErrMsg("DESeq2 failed to produce results for this comparison.");
    return(0);
  }

  # Process results (what .save.deseq.res did)
  dat3t <- mbSetObj$analSet$rnaseq$data.rnaseq
  p.lvl <- mbSetObj$analSet$rnaseq.plvl
  fc.thresh <- mbSetObj$analSet$rnaseq.fcthresh

  resTable <- signif(data.matrix(resTable), digits=5)
  colnames(resTable) <- c("log2FC","lfcSE","Pvalues","FDR")
  mbSetObj$analSet$anal.type <- "deseq"

  resTable <- as.data.frame(resTable, check.names=FALSE)
  sigHits <- resTable$FDR < p.lvl & abs(resTable$log2FC) > fc.thresh
  de.Num <- length(which(sigHits))
  if(de.Num == 0){
    current.msg <<- "No significant features were identified using the given p value cutoff."
  }else{
    current.msg <<- paste("A total of", de.Num, "significant features were identified!")
  }
  print(current.msg)

  ord.inx <- order(-sigHits, resTable$Pvalues)
  resTable <- resTable[ord.inx, , drop=FALSE]

  if(mbSetObj[["module.type"]]=="sdp"){
    ko_names <- doGene2KONameMapping(rownames(resTable))
    output <- cbind(name=ko_names, resTable)
    mbSetObj$analSet$rnaseq$resTableNames <- mbSetObj$analSet$resTable <- ko_names
    fast.write(output, file="rnaseq_de.csv")
  }else{
    fast.write(resTable, file="rnaseq_de.csv")
  }

  if(nrow(resTable) > 500) resTable <- resTable[1:500, ]

  mbSetObj$analSet$rnaseq$resTable <- mbSetObj$analSet$resTable <- as.data.frame(resTable, check.names=FALSE)
  # resTable is already sig-first sorted (order(-sigHits, Pvalues)), so the
  # first de.Num rows are the sig set. Old code indexed rownames with the
  # pre-sort sigHits, which mis-named features after the reorder.
  diff_ft <<- rownames(resTable)[seq_len(min(de.Num, nrow(resTable)))]
  box_data <- as.data.frame(dat3t, check.names=FALSE)
  box_data$class <- claslbl
  mbSetObj$analSet$boxdata <- box_data
  mbSetObj$analSet$sig.count <- de.Num
  tree_data <<- data
  .set.mbSetObj(mbSetObj)
  return(1)
}

.prepare_rnaseq<-function(mbSetObj, opts, p.lvl, variable, shotgunid, taxrank, fc.thresh=0, comp1=1, comp2=2){

  mbSetObj <-.get.mbSetObj(mbSetObj);

  taxrank <<- taxrank;
  # build phyloslim obj in fly

  filt.dataphy <- mbSetObj$dataSet$filt.data;
  filt.dataphy <- .counts.or.as.uploaded(mbSetObj, filt.dataphy);
  filt.dataphy <- otu_table(filt.dataphy, taxa_are_rows =TRUE);
  sample_table <- sample_data(mbSetObj$dataSet$proc.phyobj, errorIfNULL=TRUE);
  filt.dataphy <- merge_phyloseq(filt.dataphy, sample_table);
  taxa_names(filt.dataphy) <- rownames(mbSetObj$dataSet$filt.data);
  data <- filt.dataphy;
  
  if(mbSetObj$module.type=="mdp"){
    mbSetObj$dataSet$taxa_table <- tax_table(mbSetObj$dataSet$proc.phyobj);
    data <- merge_phyloseq(data, mbSetObj$dataSet$taxa_table);
  }else{
    data <- data;
  }
  
  #using by default names for shotgun data
  if(mbSetObj$module.type=="sdp"){
    taxrank<-"OTU";
  }
  
  if(taxrank=="OTU"){
    data <- data;
    nm <- taxa_names(data);
  }else{
    #merging at taxonomy levels
    data <- fast_tax_glom_mem(data, taxrank);
    if(is.null(data)){
      AddErrMsg("Errors in projecting to the selected taxanomy level!");
      return(0);
    }
    nm <- as.character(tax_table(data)[,taxrank]);
    #converting NA values to unassigned
    nm[is.na(nm)] <- "Not_Assigned";
    data1 <- as.matrix(otu_table(data));
    rownames(data1) <- nm;

    #all NA club together
    data1 <- rowsum(as.matrix(data1), rownames(data1));
    data1 <- otu_table(data1,taxa_are_rows=T);
    data <- merge_phyloseq(data1, sample_data(data));
    nm <- taxa_names(data);
  }

  dat3t <- as.data.frame(t(otu_table(data)),check.names=FALSE);
  colnames(dat3t) <- nm;
  
  mbSetObj$analSet$rnaseq$data.rnaseq <- dat3t
  mbSetObj$analSet$var.type <- variable;
  mbSetObj$analSet$id.type <- shotgunid;
  mbSetObj$analSet$rnaseq.taxalvl <- taxrank;
  mbSetObj$analSet$rnaseq.meth <- opts;
  mbSetObj$analSet$rnaseq.plvl <- p.lvl
  mbSetObj$analSet$rnaseq.fcthresh <- fc.thresh

  # record parameters
  mbSetObj$paramSet$rnaseq <- list(
        exp.factor = variable,
        anal.type = "rnaseq",
        method = opts,
        taxalvl = taxrank,
        p.lvl = p.lvl,
        fc.thresh = fc.thresh,
        comp1 = comp1,
        comp2 = comp2
    );
  .set.mbSetObj(mbSetObj)
  return(data)
}

.perform_edger <- function(variable, data, p.lvl=0.05, fc.thresh=0, comp1="", comp2="") {
  #save.image("edger.RData");
  mbSetObj <- .get.mbSetObj(mbSetObj)
  dat3t <- mbSetObj$analSet$rnaseq$data.rnaseq
  claslbl <- as.factor(sample_data(mbSetObj$dataSet$norm.phyobj)[[variable]])

  # Using filtered data, RLE normalization within it
  dge <- phyloseq_to_edgeR(data, variable)
  if(comp1 %in% claslbl && comp2 %in% claslbl ){
  et <- edgeR::exactTest(dge, c(comp1,comp2))
  }else{
  et <- edgeR::exactTest(dge)
  }
  tt <- edgeR::topTags(et, n=nrow(dge$table), adjust.method="BH", sort.by="PValue")
  res <- tt@.Data[[1]]
  sigHits <-res$FDR < p.lvl & abs(res$logFC) > fc.thresh;
  de.Num <- sum(sigHits);
 
  if (de.Num == 0) {
    current.msg <<- "No significant features were identified using the given p value cutoff."
  } else {
    current.msg <<- paste("A total of", de.Num, "significant features were identified!")
  }

  resTable <- res[, c("logFC", "logCPM", "PValue", "FDR")]
  resTable <- signif(data.matrix(resTable), digits = 5)
  colnames(resTable) <- c("log2FC", "logCPM", "Pvalues", "FDR")
  mbSetObj$analSet$anal.type <- "edgr"

  resTable <- as.data.frame(resTable, check.names=FALSE)
  ord.inx <- order(-sigHits, resTable$Pvalues);
  resTable <- resTable[ord.inx, , drop=FALSE]
  if(mbSetObj[["module.type"]]=="sdp"){
  ko_names <- doGene2KONameMapping(rownames(resTable));
  output <- cbind(name=ko_names, resTable)
  mbSetObj$analSet$rnaseq$resTableNames <- mbSetObj$analSet$resTable <- ko_names;
  mbSetObj$analSet$rnaseq$resTable.edger.all <- output
  fast.write(output, file="rnaseq_de.csv")
  }else{
  mbSetObj$analSet$rnaseq$resTable.edger.all <- resTable
  fast.write(resTable, file="rnaseq_de.csv")

 }
  
 if (nrow(resTable) > 500) {
    resTable <- resTable[1:500, ]
  }

  mbSetObj$analSet$rnaseq$resTable <- mbSetObj$analSet$resTable <- as.data.frame(resTable, check.names=FALSE)
  
  # Only getting the names of DE features
  diff_ft <<- rownames(resTable)[which(resTable$FDR < p.lvl & abs(resTable$log2FC) > fc.thresh)]
  taxrank <<- taxrank  

  # Individual boxplot for features
  sigfeat <- diff_ft  # Use the DE features identified
  box_data <- as.data.frame(dat3t, check.names=FALSE)
  #colnames(box_data) <- sigfeat
  box_data$class <- claslbl

  mbSetObj$analSet$boxdata <- box_data
  mbSetObj$analSet$sig.count <- de.Num

  tree_data <<- data
  .set.mbSetObj(mbSetObj)

  return(1)
}

########################################################
########### LinDA (Linear DA) ##########################

.linda_winsor <- function(Y, quan, type = 'count') {
  if(type == 'proportion') {   # as LinDA: proportions are capped as they are, never rounded
    cut <- apply(Y, 1, quantile, quan)
    Cut <- matrix(rep(cut, ncol(Y)), nrow(Y))
    ind <- Y > Cut
    Y[ind] <- Cut[ind]
    return(Y)
  }
  N <- colSums(Y)
  P <- t(t(Y) / N)
  cut <- apply(P, 1, quantile, quan)
  Cut <- matrix(rep(cut, ncol(Y)), nrow(Y))
  ind <- P > Cut
  P[ind] <- Cut[ind]
  Y <- round(t(t(P) * N))
  return(Y)
}

# Core LinDA algorithm with fixed-effect and mixed-effect support
# Based on: Zhou et al. LinDA: Linear Models for Differential Abundance
# Analysis of Microbiome Compositional Data. Genome Biology 23:95, 2022.
.linda_core <- function(otu.tab, meta, formula, type = 'count',
                        adaptive = TRUE, imputation = FALSE, pseudo.cnt = 0.5, corr.cut = 0.1,
                        p.adj.method = 'BH', alpha = 0.05,
                        prev.cut = 0, lib.cut = 1, winsor.quan = NULL) {

  if(any(is.na(otu.tab))) stop('The OTU table contains NAs!')

  allvars <- all.vars(as.formula(formula))
  Z <- as.data.frame(meta[, allvars, drop = FALSE])

  # Detect random effects
  random.effect <- grepl('\\(', formula)

  # Preprocessing: filter samples and taxa
  keep.sam <- which(colSums(otu.tab) >= lib.cut & rowSums(is.na(Z)) == 0)
  Y <- otu.tab[, keep.sam, drop = FALSE]
  Z <- as.data.frame(Z[keep.sam, , drop = FALSE])
  names(Z) <- allvars

  n <- ncol(Y)
  keep.tax <- which(rowSums(Y > 0) / n >= prev.cut)
  Y <- Y[keep.tax, , drop = FALSE]
  m <- nrow(Y)

  if(any(colSums(Y) == 0)) {
    ind <- which(colSums(Y) > 0)
    Y <- Y[, ind, drop = FALSE]
    Z <- as.data.frame(Z[ind, , drop = FALSE])
    names(Z) <- allvars
    keep.sam <- keep.sam[ind]
    n <- ncol(Y)
  }

  # Scale numeric variables
  ind <- sapply(1:ncol(Z), function(i) is.numeric(Z[, i]))
  if(any(ind)) Z[, ind] <- scale(Z[, ind])

  if(!is.null(winsor.quan)) Y <- .linda_winsor(Y, winsor.quan, type)
  if(type == 'proportion') {   # a taxon all zero (absent, or capped to 0) has no smallest non-zero value to impute from
    nz <- rowSums(Y > 0) > 0
    Y <- Y[nz, , drop = FALSE]; keep.tax <- keep.tax[nz]; m <- nrow(Y)
  }

  taxa.name <- if(is.null(rownames(otu.tab))) (1:nrow(otu.tab))[keep.tax] else rownames(otu.tab)[keep.tax]
  samp.name <- if(is.null(rownames(meta))) (1:nrow(meta))[keep.sam] else rownames(meta)[keep.sam]

  # Handle zeros
  if(type == 'count') {
    if(any(Y == 0)) {
      N <- colSums(Y)
      if(adaptive) {
        logN <- log(N)
        if(random.effect) {
          tmp <- lmerTest::lmer(as.formula(paste0('logN', formula)), Z)
        } else {
          tmp <- lm(as.formula(paste0('logN', formula)), Z)
        }
        corr.pval <- coef(summary(tmp))[-1, "Pr(>|t|)"]
        if(any(corr.pval <= corr.cut)) {
          imputation <- TRUE
        } else {
          imputation <- FALSE
        }
      }
      if(imputation) {
        N.mat <- matrix(rep(N, m), nrow = m, byrow = TRUE)
        N.mat[Y > 0] <- 0
        tmp <- N[max.col(N.mat)]
        Y <- Y + N.mat / tmp
      } else {
        Y <- Y + pseudo.cnt
      }
    }
  } else if(type == 'proportion') {
    # LinDA's own handling of proportions: a zero becomes half the taxon's smallest non-zero value.
    if(any(Y == 0)) {
      Y <- t(apply(Y, 1, function(y) { y[y == 0] <- 0.5 * min(y[y != 0]); y }))
    }
  }

  # CLR transformation
  logY <- log2(Y)
  W <- t(logY) - colMeans(logY)

  # Fit models
  oldw <- getOption('warn')
  options(warn = -1)

  if(!random.effect) {
    suppressMessages(fit <- lm(as.formula(paste0('W', formula)), Z))
    res <- do.call(rbind, coef(summary(fit)))
    d <- ncol(model.matrix(fit))
    df <- rep(n - d, m)
  } else {
    # Mixed-effect: fit per-taxon lmer
    suppressMessages({
      tmp <- lapply(1:m, function(i) {
        w <- W[, i]
        fit <- lmerTest::lmer(as.formula(paste0('w', formula)), Z)
        coef(summary(fit))
      })
    })
    res <- do.call(rbind, tmp)
  }

  options(warn = oldw)

  # Intercept processing for baseMean
  res.intc <- res[which(rownames(res) == '(Intercept)'), , drop = FALSE]
  rownames(res.intc) <- NULL

  oldw <- getOption('warn')
  options(warn = -1)
  suppressMessages(bias.intc <- modeest::mlv(sqrt(n) * res.intc[, 1],
                                             method = 'meanshift', kernel = 'gaussian') / sqrt(n))
  options(warn = oldw)
  baseMean <- 2 ^ (res.intc[, 1] - bias.intc)
  baseMean <- baseMean / sum(baseMean) * 1e6

  # Process each variable
  variables <- unique(rownames(res))[-1]
  output <- list()
  bias <- rep(NA, length(variables))

  for(i in seq_along(variables)) {
    x <- variables[i]
    res.voi <- res[which(rownames(res) == x), , drop = FALSE]
    rownames(res.voi) <- NULL

    if(random.effect) {
      df <- res.voi[, 3]
    }

    log2FoldChange <- res.voi[, 1]
    lfcSE <- res.voi[, 2]

    oldw <- getOption('warn')
    options(warn = -1)
    suppressMessages(bias[i] <- modeest::mlv(sqrt(n) * log2FoldChange,
                                             method = 'meanshift', kernel = 'gaussian') / sqrt(n))
    options(warn = oldw)
    log2FoldChange <- log2FoldChange - bias[i]
    stat <- log2FoldChange / lfcSE
    pvalue <- 2 * pt(-abs(stat), df)
    padj <- p.adjust(pvalue, method = p.adj.method)
    reject <- padj <= alpha

    output[[i]] <- data.frame(baseMean = baseMean, log2FoldChange = log2FoldChange,
                              lfcSE = lfcSE, stat = stat, pvalue = pvalue,
                              padj = padj, reject = reject, df = df,
                              row.names = taxa.name, check.names = FALSE)
  }
  names(output) <- variables

  rownames(Y) <- taxa.name
  colnames(Y) <- samp.name
  rownames(Z) <- samp.name

  return(list(variables = variables, bias = bias, output = output))
}

#'Perform LinDA for covariate-adjusted differential abundance analysis
#'@description LinDA uses centered log2-ratio transformation with bias correction
#'on linear (or mixed-effect) models. Supports covariates and blocking factors.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param analysis.var Primary metadata variable.
#'@param is.norm Whether data is already normalized.
#'@param comp Comparison group.
#'@param ref Reference group.
#'@param block Blocking factor (random effect). "NA" if none.
#'@param taxrank Taxonomic level.
#'@param imgNm Image name for visualization.
#'@param thresh Adjusted p-value cutoff.
#'@export
# Shared preparation for the covariate-analysis compositional methods (LinDA, ANCOM-BC2):
# count table at the requested level, aligned metadata, covariates, comparison subset.
.cov_da_prepare <- function(mbSetObj, analysis.var, is.norm, comp, ref, block, taxrank) {
  if(!exists('adj.vec')) {
    adj.bool <- FALSE
    adj.vars <- character(0)
  } else {
    adj.vars <- adj.vec
    adj.bool <- length(adj.vars) > 0 && !all(adj.vars == "")
    if(!adj.bool) adj.vars <- character(0)
  }
  mbSetObj$analSet$adj.bool <- adj.bool
  mbSetObj$analSet$block <- block

  if(mbSetObj$module.type == "sdp") {
    taxrank <- "OTU"
  }
  if(is.norm == "false") {
    phyloseq_objs <- ov_qs_read("phyloseq_prenorm_objs.qs")
  } else {
    phyloseq_objs <- ov_qs_read("phyloseq_objs.qs")
  }
  if(taxrank == "OTU") {
    input.data <- as.data.frame(phyloseq_objs$count_tables$OTU)
  } else {
    taxrank.inx <- which(names(phyloseq_objs$count_tables) %in% taxrank)
    input.data <- as.data.frame(phyloseq_objs$count_tables[[taxrank.inx]])
  }

  meta.nms <- colnames(mbSetObj$dataSet$sample_data)
  input.meta <- as.data.frame(mbSetObj$dataSet$sample_data@.Data)
  colnames(input.meta) <- meta.nms
  rownames(input.meta) <- input.meta$sample_id

  common.samples <- intersect(colnames(input.data), rownames(input.meta))
  input.data <- input.data[, common.samples, drop = FALSE]
  input.meta <- input.meta[common.samples, , drop = FALSE]

  fixed.effects <- if(adj.bool) c(analysis.var, adj.vars) else analysis.var
  fixed.types <- mbSetObj$dataSet$meta.types[names(mbSetObj$dataSet$meta.types) %in% fixed.effects]
  analysis.type <- fixed.types[analysis.var]
  mbSetObj$analSet$analysis.type <- analysis.type

  # For discrete primary variable, subset to comparison groups and set reference
  if(analysis.type == "disc") {
    input.meta[[analysis.var]] <- factor(input.meta[[analysis.var]])
    if(!is.null(ref) && ref != "NA" && !is.null(comp) && comp != "NA") {
      keep <- input.meta[[analysis.var]] %in% c(comp, ref)
      input.data <- input.data[, keep, drop = FALSE]
      input.meta <- input.meta[keep, , drop = FALSE]
      input.meta[[analysis.var]] <- factor(input.meta[[analysis.var]], levels = c(ref, comp))
    }
  }
  for(v in fixed.effects) {
    if(v %in% names(fixed.types) && fixed.types[v] == "disc") {
      input.meta[[v]] <- factor(input.meta[[v]])
    }
  }
  if(block != "NA") {
    input.meta[[block]] <- factor(input.meta[[block]])
  }
  list(mbSetObj = mbSetObj, input.data = input.data, input.meta = input.meta, fixed.effects = fixed.effects,
       analysis.type = analysis.type, adj.bool = adj.bool, adj.vars = adj.vars, taxrank = taxrank)
}

# Shared result handling for the covariate-analysis compositional methods: `adj` and `noadj` are
# data.frames with columns log2FoldChange, lfcSE, pvalue, padj (rownames = features).
.cov_da_finish <- function(prep, adj.output, noadj.output, model, fitted.terms, analysis.var, is.norm,
                           comp, ref, block, imgNm, thresh) {
  mbSetObj <- prep$mbSetObj
  input.data <- prep$input.data; input.meta <- prep$input.meta
  eff.nm <- if(prep$analysis.type == "disc") "Log2FC" else "Coefficient"
  mk <- function(o, se.nm) {
    d <- data.frame(signif(o$log2FoldChange, 3), signif(o$lfcSE, 3), signif(o$pvalue, 3), signif(o$padj, 3),
                    row.names = rownames(o), check.names = FALSE)
    colnames(d) <- c(eff.nm, se.nm, "P-value", "FDR")
    d
  }
  res <- mk(adj.output, "St.Error")
  res.noadj <- mk(noadj.output, if(prep$analysis.type == "disc") "St. Error" else "St.Error")

  # Write CSV (full output, unsorted as produced)
  fast.write(res, file = "multifac_output.csv")

  # Significance + sig-first sort so the front-end's positional highlight
  # ("first sig.count rows") matches the actual significant set.
  sig_mask <- !is.na(res$FDR) & res$FDR < thresh
  ord.inx <- order(!sig_mask, res$`P-value`)
  res <- res[ord.inx, , drop=FALSE]
  res.noadj <- res.noadj[match(rownames(res), rownames(res.noadj)), , drop=FALSE]
  sigfeat <- rownames(res)[seq_len(sum(sig_mask))]
  sig.count <- length(sigfeat)
  if(sig.count == 0) {
    current.msg <<- "No significant features were identified using the given p value cutoff."
  } else {
    current.msg <<- paste("A total of", sig.count, "significant features were identified!")
  }

  # Boxplot data
  claslbl <- as.factor(input.meta[[analysis.var]])
  nm <- rownames(input.data)
  dat3t <- as.data.frame(t(input.data), check.names = FALSE)
  colnames(dat3t) <- nm
  box_data <- dat3t
  box_data$class <- claslbl
  box_data$norm <- is.norm

  # Adjusted vs unadjusted comparison (for visualization JSON)
  adj.mat <- res[, c("P-value", "FDR")]
  noadj.mat <- res.noadj[, c("P-value", "FDR")]
  colnames(adj.mat) <- c("pval.adj", "fdr.adj")
  colnames(noadj.mat) <- c("pval.no", "fdr.no")
  both.mat <- merge(adj.mat, noadj.mat, by = "row.names")
  both.mat$pval.adj <- -log10(both.mat$pval.adj)
  both.mat$fdr.adj <- -log10(both.mat$fdr.adj)
  both.mat$pval.no <- -log10(both.mat$pval.no)
  both.mat$fdr.no <- -log10(both.mat$fdr.no)
  rownames(both.mat) <- both.mat[, 1]

  jsonNm <- gsub(".png", ".json", imgNm)
  jsonObj <- RJSONIO::toJSON(both.mat)
  sink(jsonNm)
  cat(jsonObj)
  sink()

  # Store results matching PostProcessMaaslin structure
  mbSetObj$analSet$cov.mat <- both.mat
  mbSetObj$analSet$multiboxdata <- box_data
  mbSetObj$analSet$sig.count <- sig.count
  mbSetObj$analSet$cov <- list()
  # the coefficients the fit reported, for the section text: read the fit, not the request
  mbSetObj$analSet$cov$fitted.terms <- fitted.terms
  mbSetObj$analSet$cov$resTable <- mbSetObj$analSet$resTable <- res
  mbSetObj$analSet$maas.resnoadj <- res.noadj

  mbSetObj$paramSet$cov <- list(
    primaryMeta = analysis.var,
    covariates = if(prep$adj.bool) prep$adj.vars else "NA",
    block = block,
    taxrank = prep$taxrank,
    model = model,
    comparison = comp,
    reference = ref,
    p.lvl = thresh
  )
  .set.mbSetObj(mbSetObj)
  return(1)
}

PerformLinDA <- function(mbSetObj, analysis.var, is.norm = "false",
                         comp = NULL, ref = NULL, block = "NA",
                         taxrank = "NA", imgNm = "NA", thresh = 0.05) {

  mbSetObj <- .get.mbSetObj(mbSetObj)
  thresh <- as.numeric(thresh)
  prep <- .cov_da_prepare(mbSetObj, analysis.var, is.norm, comp, ref, block, taxrank)
  lin.in <- .linda.input(mbSetObj)
  input.data <- prep$input.data; input.meta <- prep$input.meta

  # Build LinDA formula
  formula.parts <- prep$fixed.effects
  if(block != "NA") {
    formula.str <- paste0("~", paste(formula.parts, collapse = "+"), "+(1|", block, ")")
  } else {
    formula.str <- paste0("~", paste(formula.parts, collapse = "+"))
  }

  # Run LinDA (adjusted)
  linda.res <- .linda_core(input.data, input.meta, formula = formula.str,
                           prev.cut = 0, type = lin.in$type, lib.cut = lin.in$lib.cut, winsor.quan = 0.97)

  # Find the variable corresponding to the primary metadata
  # For discrete variables, LinDA creates coefficients like "varNameLevel"
  all.vars.out <- linda.res$variables
  if(prep$analysis.type == "disc" && !is.null(comp) && comp != "NA") {
    var.match <- grep(paste0("^", analysis.var), all.vars.out, value = TRUE)[1]
  } else {
    var.match <- all.vars.out[1]
  }
  adj.output <- linda.res$output[[var.match]]

  # Run LinDA (unadjusted) for comparison plot if covariates/blocking exist
  if(prep$adj.bool || block != "NA") {
    formula.noadj <- paste0("~", analysis.var)
    linda.noadj <- .linda_core(input.data, input.meta, formula = formula.noadj,
                               prev.cut = 0, type = lin.in$type, lib.cut = lin.in$lib.cut, winsor.quan = 0.97)
    noadj.var <- grep(paste0("^", analysis.var), linda.noadj$variables, value = TRUE)[1]
    noadj.output <- linda.noadj$output[[noadj.var]]
  } else {
    noadj.output <- adj.output
  }

  .cov_da_finish(prep, adj.output, noadj.output, "LinDA", linda.res$variables, analysis.var, is.norm,
                 comp, ref, block, imgNm, thresh)
}

#'Covariate-adjusted ANCOM-BC2 differential abundance analysis
#'@description Same interface and outputs as PerformLinDA, fitted with ANCOMBC::ancombc2
#'(fixed effects = primary variable + covariates, blocking factor as a random intercept).
#'@export
PerformANCOMBC2 <- function(mbSetObj, analysis.var, is.norm = "false",
                            comp = NULL, ref = NULL, block = "NA",
                            taxrank = "NA", imgNm = "NA", thresh = 0.05) {

  mbSetObj <- .get.mbSetObj(mbSetObj)
  thresh <- as.numeric(thresh)
  prep <- .cov_da_prepare(mbSetObj, analysis.var, is.norm, comp, ref, block, taxrank)
  input.data <- prep$input.data; input.meta <- prep$input.meta

  fix.formula <- paste(prep$fixed.effects, collapse = " + ")
  rand.formula <- if(block != "NA") paste0("(1|", block, ")") else NULL
  grp <- if(prep$analysis.type == "disc") analysis.var else NULL

  abc <- .ancombc2_core(input.data, input.meta, fix.formula, rand.formula, group = grp, alpha = thresh)
  if(is.null(abc)) return(0)
  adj.output <- .ancombc2_coef(abc$res, analysis.var, prep$analysis.type)
  if(is.null(adj.output)) { AddErrMsg("ANCOM-BC2 did not return a coefficient for the primary variable."); return(0) }

  if(prep$adj.bool || block != "NA") {
    abc.noadj <- .ancombc2_core(input.data, input.meta, analysis.var, NULL, group = grp, alpha = thresh)
    if(is.null(abc.noadj)) return(0)
    noadj.output <- .ancombc2_coef(abc.noadj$res, analysis.var, prep$analysis.type)
  } else {
    noadj.output <- adj.output
  }

  .cov_da_finish(prep, adj.output, noadj.output, "ANCOM-BC2", abc$variables, analysis.var, is.norm,
                 comp, ref, block, imgNm, thresh)
}

########################################################
########### ANCOM-BC2 ##################################

# ANCOMBC::ancombc2 run in a fresh subprocess (heavy dependencies: CVXR, lme4, doRNG), the same
# quarantine used for edgeR. Returns list(res, res_global, variables) or NULL after AddErrMsg.
# The pseudo-count sensitivity analysis the authors recommend multiplies the run time (x2 for fixed
# effects, x10+ with a random effect), so it is on for fixed-effect models up to 1500 features and
# off otherwise; the q-values reported are ancombc2's BH-adjusted p-values either way.
.ancombc2_core <- function(otu.tab, meta, fix_formula, rand_formula = NULL, group = NULL,
                           global = FALSE, alpha = 0.05, prv.cut = 0, lib.cut = 1, pseudo_sens = NULL) {
  # installed-check without loading: requireNamespace() would attach ANCOMBC and its dependencies to
  # this Rserve worker, although the fit itself runs in the subprocess below
  if(!nzchar(system.file(package = "ANCOMBC"))) {
    AddErrMsg("The ANCOMBC package is not installed on this server.")
    return(NULL)
  }
  if(is.null(pseudo_sens)) pseudo_sens <- is.null(rand_formula) && nrow(otu.tab) <= 1500
  # drop samples with missing values in any model variable (fixed effects and the random-effect grouping)
  model.vars <- unique(c(all.vars(as.formula(paste("~", fix_formula))),
                         if(!is.null(rand_formula)) gsub("^\\(1\\||\\)$", "", rand_formula)))
  keep <- complete.cases(meta[, model.vars, drop = FALSE])
  # Hand ancombc2 a genuine base matrix. phyloseq's otu_table IS a matrix subclass, so as.matrix()
  # and round() are both no-ops on one and the S4 class survives; ANCOMBC 2.10's data_sanity_check
  # accepts anything that inherits "matrix" and passes the table straight through to
  # .get_struc_zero, which indexes a row expecting a plain numeric vector
  # (present_table[i, ] -> split() -> x[i]) and dies with "subscript out of bounds". Because the app
  # sets struc_zero = !is.null(group), that fires on every grouped comparison. .uni_da_prepare's
  # shotgun branch builds data1 as as.matrix(otu_table(norm.phyobj)), which is exactly that no-op,
  # so this is a live path and not a hypothetical one. as(x, "matrix") is the coercion that really
  # strips the class - the spelling general_io.R:741 already uses - and leaves a base matrix, a
  # data.frame or a plain matrix input untouched.
  Y <- otu.tab[, keep, drop = FALSE]
  if(isS4(Y)) Y <- methods::as(Y, "matrix")
  Y <- round(as.matrix(Y))
  Z <- meta[keep, , drop = FALSE]
  # ancombc2 drops a single-column meta_data to a vector and then reports the variable as missing;
  # a second (unused) column keeps it a data.frame
  Z$.ov_sample_id <- rownames(Z)
  result <- rsclient_isolated_exec(
    func_body = function(input_data) {
      suppressPackageStartupMessages(require(ANCOMBC))
      r <- suppressWarnings(suppressMessages(ancombc2(
        data = input_data$Y, taxa_are_rows = TRUE, meta_data = input_data$meta,
        fix_formula = input_data$fix, rand_formula = input_data$rand, p_adj_method = "BH",
        prv_cut = input_data$prv, lib_cut = input_data$lib, group = input_data$group,
        struc_zero = !is.null(input_data$group), alpha = input_data$alpha, n_cl = 1, verbose = FALSE,
        global = input_data$global, pairwise = FALSE, dunnet = FALSE, trend = FALSE,
        pseudo_sens = input_data$sens)))
      list(res = as.data.frame(r$res), res_global = if(input_data$global) as.data.frame(r$res_global) else NULL)
    },
    input_data = list(Y = Y, meta = Z, fix = fix_formula, rand = rand_formula, group = group, global = global,
                      sens = pseudo_sens, alpha = alpha, prv = prv.cut, lib = lib.cut),
    packages = c("ANCOMBC", "qs2"), timeout = 3600, output_type = "qs2", allow_fallback = FALSE)
  if (is.list(result) && isFALSE(result$success)) { AddErrMsg(paste("ANCOM-BC2 failed:", result$message)); return(NULL) }
  result$variables <- sub("^lfc_", "", grep("^lfc_", colnames(result$res), value = TRUE))
  result$variables <- setdiff(result$variables, "(Intercept)")
  result
}

# Coefficient block of ancombc2 output for the primary variable (first level contrast for a factor),
# in the column layout .cov_da_finish / the univariate table expect. lfc is on the natural-log scale
# in ANCOM-BC2 and is converted to log2.
.ancombc2_coef <- function(res, variable, analysis.type = "disc") {
  cand <- grep(paste0("^lfc_", variable), colnames(res), value = TRUE)
  if(!length(cand)) return(NULL)
  v <- sub("^lfc_", "", cand[1])
  data.frame(log2FoldChange = res[[paste0("lfc_", v)]] / log(2),
             lfcSE = res[[paste0("se_", v)]] / log(2),
             stat = res[[paste0("W_", v)]],
             pvalue = res[[paste0("p_", v)]],
             padj = res[[paste0("q_", v)]],
             row.names = res$taxon, check.names = FALSE)
}

#'Single-factor LinDA differential abundance test
#'@description Wraps .linda_core for use on the Single-factor (UnivariateTests)
#'page. Two-group factors return per-coefficient log2FC + p-value; multi-group
#'factors return an omnibus F-test p-value (no log2FC) so points render as
#'circles, matching the t-test/ANOVA convention.
#'@export
#'@param ref.grp,comp.grp Optional group pair. When both name levels of \code{variable}, the factor
#'is built with \code{ref.grp} first so the reported log2 fold change is comp.grp relative to
#'ref.grp. Without them the levels fall in alphabetical order and the sign follows that instead of
#'the comparison the user asked for. Only affects the two-group branch; the multi-group branch is an
#'omnibus F-test and has no direction.
# Shared preparation for the single-factor compositional methods (LinDA, ANCOM-BC2): count table at
# the requested level and the group factor, ordered so the fold change is comp.grp relative to ref.grp.
.uni_da_prepare <- function(mbSetObj, variable, taxrank, ref.grp = NA, comp.grp = NA) {
  # LinDA and ANCOM-BC2 model read counts: they take the table before the normalization (the filtered counts, as the
  # multivariable LinDA does), never the normalized one, where LinDA's pseudo-count of 0.5 stood for a millionth of a
  # sample and inflated the fold change of every taxon absent from some samples. A table uploaded as normalized data has
  # no counts and is taken as it is.
  counts <- if(.is.normalized.input(mbSetObj)) NULL else readDataQs("phyloseq_prenorm_objs.qs", mbSetObj$module.type, mbSetObj$dataSet$name)
  if(mbSetObj$module.type == "sdp") {
    taxrank <- "OTU"
    # as(x, "matrix"), NOT as.matrix(), on the norm.phyobj fallback: otu_table extends matrix, so
    # as.matrix() returns the S4 object unchanged and the class leaks into whatever consumes data1
    # here - LinDA and ANCOM-BC2, which cannot index it. count_tables already holds genuine
    # matrices (general_io.R:741). Same numbers either way; only the class differs.
    data1 <- if(!is.null(counts)) as.matrix(counts$count_tables$OTU) else as(otu_table(mbSetObj$dataSet$norm.phyobj), "matrix")
  } else {
    if(!is.null(counts)) {
      phyloseq_objs <- counts
    } else if(!exists("phyloseq_objs")) {
      phyloseq_objs <- ov_qs_read("phyloseq_objs.qs")
    }
    if(taxrank == "OTU") {
      data1 <- as.matrix(phyloseq_objs$count_tables$OTU)
    } else {
      taxrank.inx <- which(names(phyloseq_objs$count_tables) %in% taxrank)
      data1 <- as.matrix(phyloseq_objs$count_tables[[taxrank.inx]])
    }
  }
  # as(..., "data.frame"), NOT as.data.frame(): phyloseq's sample_data keeps its
  # S4-backed class through as.data.frame, so meta_df[rows, var] returns another
  # sample_data and factor()/order() die with "cannot xtfrm data frames".
  meta_df <- as(sample_data(mbSetObj$dataSet$norm.phyobj), "data.frame")
  cls <- factor(meta_df[colnames(data1), variable])
  # Order the levels by the requested pair so the reported log2 fold change is comp.grp relative to
  # ref.grp. A bare factor() leaves them alphabetical, which decided the SIGN of every fold change by
  # spelling: "HC vs COVID" and "COVID vs HC" both reported COVID relative to HC. Applied only when
  # both names really are levels here, so an unrecognised or absent pair keeps the previous ordering.
  if(!is.na(ref.grp) && !is.na(comp.grp) && nzchar(ref.grp) && nzchar(comp.grp) &&
     ref.grp != comp.grp && all(c(ref.grp, comp.grp) %in% levels(cls))) {
    cls <- factor(cls, levels = c(ref.grp, comp.grp, setdiff(levels(cls), c(ref.grp, comp.grp))))
  }
  meta_lin <- data.frame(grp = cls)
  colnames(meta_lin) <- variable
  rownames(meta_lin) <- colnames(data1)
  list(data1 = data1, meta_df = meta_df, meta_lin = meta_lin, cls = cls, taxrank = taxrank)
}

# Shared result handling for the single-factor compositional methods: sorts, writes the CSV,
# builds the box-plot data and records the analysis under analSet[[method]] / paramSet[[method]].
.uni_da_finish <- function(mbSetObj, resTable, sigHits, feats, prep, method, label, variable,
                           shotgunid, p.lvl, fc.thresh, lvl, block = "NA") {
  taxrank <- prep$taxrank
  resTable <- resTable[complete.cases(resTable), , drop = FALSE]
  sigHits  <- sigHits[match(rownames(resTable), feats)]
  ord.inx  <- order(!sigHits, resTable$Pvalues)
  resTable <- resTable[ord.inx, , drop = FALSE]
  de.Num   <- sum(sigHits, na.rm = TRUE)

  if(de.Num == 0) {
    current.msg <<- "No significant features were identified using the given p value cutoff."
  } else {
    current.msg <<- paste("A total of", de.Num, "significant features were identified!")
  }

  fast.write(resTable, file = "univar_test_output.csv")
  if(nrow(resTable) > 500) resTable <- resTable[1:500, , drop = FALSE]

  # Boxplot data — mirrors PerformUnivarTest preparation
  taxrank_boxplot <- if(mbSetObj$module.type == "sdp") "OTU" else taxrank
  filt.dataphy <- mbSetObj$dataSet$filt.data
  filt.dataphy <- .counts.or.as.uploaded(mbSetObj, filt.dataphy)
  filt.dataphy <- otu_table(filt.dataphy, taxa_are_rows = TRUE)
  sample_table_boxplot <- sample_data(mbSetObj$dataSet$proc.phyobj, errorIfNULL = TRUE)
  filt.dataphy <- merge_phyloseq(filt.dataphy, sample_table_boxplot)
  taxa_names(filt.dataphy) <- rownames(mbSetObj$dataSet$filt.data)
  data_boxplot <- filt.dataphy
  if(mbSetObj$module.type == "mdp") {
    mbSetObj$dataSet$taxa_table <- tax_table(mbSetObj$dataSet$proc.phyobj)
    data_boxplot <- merge_phyloseq(data_boxplot, mbSetObj$dataSet$taxa_table)
  }
  if(taxrank_boxplot != "OTU") {
    data_boxplot <- fast_tax_glom_mem(data_boxplot, taxrank_boxplot)
    if(is.null(data_boxplot)) {
      AddErrMsg("Errors in projecting to the selected taxanomy level!")
      return(0)
    }
    nm_boxplot <- as.character(tax_table(data_boxplot)[, taxrank_boxplot])
    nm_boxplot[is.na(nm_boxplot)] <- "Not_Assigned"
    d1b <- as.matrix(otu_table(data_boxplot))
    rownames(d1b) <- nm_boxplot
    d1b <- rowsum(d1b, rownames(d1b))
    data_boxplot <- merge_phyloseq(otu_table(d1b, taxa_are_rows = TRUE), sample_data(data_boxplot))
  }
  dat3t_boxplot <- as.data.frame(t(otu_table(data_boxplot)), check.names = FALSE)
  colnames(dat3t_boxplot) <- taxa_names(data_boxplot)
  box_data <- data.frame(dat3t_boxplot, check.names = FALSE)
  box_data$class <- factor(prep$meta_df[rownames(box_data), variable])
  mbSetObj$analSet$boxdata <- box_data
  fast.write(t(box_data), "uni_abund_data.csv")

  diff_ft <<- rownames(resTable)[seq_len(de.Num)]

  mbSetObj$analSet$anal.type <- method
  mbSetObj$analSet$var.type <- variable
  mbSetObj$analSet$sig.count <- de.Num
  mbSetObj$analSet$id.type <- shotgunid
  mbSetObj$analSet[[method]]$resTable <- mbSetObj$analSet$resTable <- resTable
  mbSetObj$analSet[[paste0(method, ".taxalvl")]] <- taxrank

  mbSetObj$paramSet[[method]] <- list(
    exp.factor = variable,
    anal.type  = label,
    method     = method,
    taxalvl    = taxrank,
    p.lvl      = p.lvl,
    fc.thresh  = fc.thresh,
    multigroup = (lvl > 2),
    block      = block
  )
  return(.set.mbSetObj(mbSetObj))
}

#'Single-factor LinDA differential abundance test
#'@description Bias-corrected linear models on the CLR of read counts. `block` names a column of the sample sheet whose
#'samples belong together (the repeated samples of one subject, the two samples of a pair): it enters the model as a random
#'intercept, `~ variable + (1|block)`, so that samples of one subject are not counted as independent. "NA" (the default)
#'fits `~ variable`, as before. A column that is not in the sheet, is the factor itself, or holds no repeated value is not
#'used; the column used is recorded in paramSet$linda$block ("NA" when none).
#'With more than two groups the omnibus test is the F test of the groups in a model that has the block as a term.
PerformLinDAUni <- function(mbSetObj=NA, variable, p.lvl=0.05, shotgunid=NA, taxrank, fc.thresh=0,
                            ref.grp=NA, comp.grp=NA, block="NA") {
  mbSetObj <- .get.mbSetObj(mbSetObj)
  p.lvl <- as.numeric(p.lvl)
  fc.thresh <- as.numeric(fc.thresh)
  prep <- .uni_da_prepare(mbSetObj, variable, taxrank, ref.grp, comp.grp)
  data1 <- prep$data1; meta_lin <- prep$meta_lin
  lin.in <- .linda.input(mbSetObj)
  lvl <- nlevels(prep$cls)
  if(lvl < 2) {
    AddErrMsg("LinDA requires at least 2 groups in the experimental factor.")
    return(0)
  }

  # Samples of one subject are not independent: a block column enters as a random intercept.
  block <- as.character(block)[1]
  if(is.na(block) || !nzchar(block) || block == "NA" || block == variable || !(block %in% colnames(prep$meta_df))) {
    block <- "NA"
  } else {
    b.val <- as.character(prep$meta_df[colnames(data1), block])
    if(!any(duplicated(b.val[!is.na(b.val)]))) block <- "NA" else meta_lin[[block]] <- factor(b.val)
  }
  b.term <- if(block == "NA") "" else paste0("+(1|", if(make.names(block) == block) block else paste0("`", block, "`"), ")")

  linda.res <- .linda_core(data1, meta_lin, formula = paste0("~", variable, b.term),
                           prev.cut = 0, type = lin.in$type, lib.cut = lin.in$lib.cut, winsor.quan = 0.97)
  vars_out <- linda.res$variables
  feats <- rownames(linda.res$output[[vars_out[1]]])
  baseMean <- linda.res$output[[vars_out[1]]]$baseMean

  if(lvl == 2) {
    out_i <- linda.res$output[[vars_out[1]]]
    resTable <- data.frame(
      log2FC     = signif(out_i$log2FoldChange, 5),
      Statistics = signif(out_i$stat, 5),
      Pvalues    = signif(out_i$pvalue, 5),
      FDR        = signif(out_i$padj, 5),
      logCPM     = signif(log2(baseMean + 1), 5),
      row.names  = feats,
      check.names = FALSE
    )
    sigHits <- !is.na(resTable$FDR) & resTable$FDR < p.lvl & abs(resTable$log2FC) > fc.thresh
  } else {
    # Multi-group omnibus: refit lm on the same CLR-transformed W per feature
    Y <- data1[feats, intersect(colnames(data1), rownames(meta_lin)), drop = FALSE]
    if(any(Y == 0)) Y <- Y + 0.5
    logY <- log2(Y)
    W <- t(logY) - colMeans(logY)
    grp <- meta_lin[colnames(Y), variable]
    blk <- if(block == "NA") NULL else meta_lin[colnames(Y), block]
    fmat <- do.call(rbind, lapply(seq_len(ncol(W)), function(i) {
      if(!is.null(blk)) {
        # the F test of the groups once the samples of one block are held together
        a <- tryCatch(stats::anova(lm(W[, i] ~ blk + grp)), error = function(e) NULL)
        return(if(is.null(a) || !("grp" %in% rownames(a))) c(NA_real_, NA_real_) else c(a["grp", "F value"], a["grp", "Pr(>F)"]))
      }
      fit <- lm(W[, i] ~ grp)
      fs <- summary(fit)$fstatistic
      if(is.null(fs)) c(NA_real_, NA_real_) else c(unname(fs[1]),
        pf(fs[1], fs[2], fs[3], lower.tail = FALSE))
    }))
    f.stats <- fmat[, 1]; f.pvals <- fmat[, 2]
    fdr <- p.adjust(f.pvals, method = "BH")
    resTable <- data.frame(
      Statistics = signif(f.stats, 5),
      Pvalues    = signif(f.pvals, 5),
      FDR        = signif(fdr, 5),
      logCPM     = signif(log2(baseMean + 1), 5),
      row.names  = feats,
      check.names = FALSE
    )
    sigHits <- !is.na(resTable$FDR) & resTable$FDR < p.lvl
  }
  .uni_da_finish(mbSetObj, resTable, sigHits, feats, prep, "linda", "LinDA", variable, shotgunid, p.lvl, fc.thresh, lvl, block = block)
}

#'Single-factor ANCOM-BC2 differential abundance test
#'@description Same interface and outputs as PerformLinDAUni, fitted with ANCOMBC::ancombc2.
#'Two-group factors report the bias-corrected log2 fold change of comp.grp relative to ref.grp;
#'multi-group factors report ANCOM-BC2's global test (W statistic, no fold change).
#'@export
PerformANCOMBC2Uni <- function(mbSetObj=NA, variable, p.lvl=0.05, shotgunid=NA, taxrank, fc.thresh=0,
                               ref.grp=NA, comp.grp=NA) {
  mbSetObj <- .get.mbSetObj(mbSetObj)
  p.lvl <- as.numeric(p.lvl)
  fc.thresh <- as.numeric(fc.thresh)
  prep <- .uni_da_prepare(mbSetObj, variable, taxrank, ref.grp, comp.grp)
  data1 <- prep$data1; meta_lin <- prep$meta_lin
  lvl <- nlevels(prep$cls)
  if(lvl < 2) {
    AddErrMsg("ANCOM-BC2 requires at least 2 groups in the experimental factor.")
    return(0)
  }

  abc <- .ancombc2_core(data1, meta_lin, fix_formula = variable, group = variable, global = (lvl > 2), alpha = p.lvl)
  if(is.null(abc)) return(0)
  # library-size-normalised mean abundance for the logCPM column (ANCOM-BC2 has no baseMean)
  cpm <- t(t(data1) / pmax(colSums(data1), 1)) * 1e6
  baseMean <- rowMeans(cpm)[abc$res$taxon]

  if(lvl == 2) {
    out_i <- .ancombc2_coef(abc$res, variable)
    feats <- rownames(out_i)
    resTable <- data.frame(
      log2FC     = signif(out_i$log2FoldChange, 5),
      Statistics = signif(out_i$stat, 5),
      Pvalues    = signif(out_i$pvalue, 5),
      FDR        = signif(out_i$padj, 5),
      logCPM     = signif(log2(baseMean[feats] + 1), 5),
      row.names  = feats,
      check.names = FALSE
    )
    sigHits <- !is.na(resTable$FDR) & resTable$FDR < p.lvl & abs(resTable$log2FC) > fc.thresh
  } else {
    g <- abc$res_global
    feats <- g$taxon
    resTable <- data.frame(
      Statistics = signif(g$W, 5),
      Pvalues    = signif(g$p_val, 5),
      FDR        = signif(g$q_val, 5),
      logCPM     = signif(log2(baseMean[feats] + 1), 5),
      row.names  = feats,
      check.names = FALSE
    )
    sigHits <- !is.na(resTable$FDR) & resTable$FDR < p.lvl
  }
  .uni_da_finish(mbSetObj, resTable, sigHits, feats, prep, "ancombc2", "ANCOM-BC2", variable, shotgunid, p.lvl, fc.thresh, lvl)
}

########################################################
###########)Permanova_Pairwise##########################
########################################################
###adopted from ecole package https://rdrr.io/github/phytomosaic/ecole/
.permanova_pairwise <- function(x,
                                 grp,
                                 permutations = 999,
                                 method = 'bray',
                                 padj = 'fdr', ...) {
  # vegan quarantined — isolate vegdist + adonis2 in subprocess
  out <- rsclient_isolated_exec(
    func_body = function(input_data) {
      require(vegan)
      x <- input_data$x
      f <- input_data$grp
      permutations <- input_data$permutations
      method <- input_data$method
      padj <- input_data$padj

      if (!all(table(f) > 1)) warning('factor has singletons! perhaps lump them?')

      if (!inherits(x, 'dist')) {
        D <- vegan::vegdist(x, method = method)
      } else {
        D <- x
      }

      f <- as.factor(f)
      co <- combn(levels(f), 2)
      nco <- ncol(co)
      pairs <- character(nco)
      F.Model <- numeric(nco)
      R2 <- numeric(nco)
      p.value <- numeric(nco)

      for (j in 1:nco) {
        pair_idx <- which(f %in% co[, j])
        Dij <- as.dist(as.matrix(D)[pair_idx, pair_idx])
        fij <- data.frame(g = factor(f[pair_idx]))
        a <- vegan::adonis2(Dij ~ g, data = fij, permutations = permutations)
        pairs[j] <- paste(co[1, j], 'vs', co[2, j])
        F.Model[j] <- a$F[1]
        R2[j] <- a$R2[1]
        p.value[j] <- a$`Pr(>F)`[1]
      }

      out <- data.frame(pairs = pairs, F.Model = F.Model, R2 = R2, pval = p.value, stringsAsFactors = FALSE)
      out$p.adj <- p.adjust(out$pval, method = padj)
      return(out)
    },
    input_data = list(x = x, grp = grp, permutations = permutations,
                      method = method, padj = padj),
    packages = c("vegan", "qs2"),
    timeout = 300,
    output_type = "qs"
  )
  if (is.list(out) && isFALSE(out$success)) { AddErrMsg(out$message); return(0) }
  return(out)
}


########################################################
###########Correlation Analysis (Pattern Hunter)########
########################################################

#'Main function to calculate correlation of all other feature to a given feature name
#'@description This functions calculate correlation of all other feature to a given feature name.
#'This is used in the Pattern Search analysis.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param dist.name Input the distance measure. Input "pearson" for 
#'Pearson R, "spearman" for Spearman rank correlation, and "kendall"
#'for Kendall rank correlation.
#'@param taxrank Character, input the taxonomic level to use.
#'@param taxa If the pattern is defined by using a specific taxon, input the name
#'of that taxa here.
#'@param variable Input the name of the experimental factor.
#'@param datatype If the data is marker gene, input "16S". If the
#'data is metagenomic, use "metageno".
#'@param shotfeat Only valid for SDP module, set to "null".
#'@param shotgunid Only valid for SDP module, set to "NA".
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export

FeatureCorrelation <- function(mbSetObj, dist.name, taxrank, feat){
   
  mbSetObj <- .get.mbSetObj(mbSetObj);
 
  mbSetObj$dataSet$proc.phyobj@tax_table <- mbSetObj$dataSet$proc.phyobj@tax_table[,!is.na(colnames(mbSetObj$dataSet$proc.phyobj@tax_table))]
  mbSetObj$dataSet$norm.phyobj@tax_table <- mbSetObj$dataSet$norm.phyobj@tax_table[,!is.na(colnames(mbSetObj$dataSet$norm.phyobj@tax_table))]
 
  if(mbSetObj$module.type=="mdp"){
    mbSetObj$dataSet$taxa_table <- tax_table(mbSetObj$dataSet$proc.phyobj);
    data <- merge_phyloseq(data, mbSetObj$dataSet$taxa_table);
    if(taxrank=="OTU"){
      taxa_table <- tax_table(mbSetObj$dataSet$proc.phyobj);
      data <- merge_phyloseq(mbSetObj$dataSet$norm.phyobj, taxa_table);
      data1 <- as.matrix(otu_table(data));
    }else{
      taxa_table <- tax_table(mbSetObj$dataSet$proc.phyobj);
      data <- merge_phyloseq(mbSetObj$dataSet$norm.phyobj, taxa_table);
      #merging at taxonomy levels
      data <- fast_tax_glom_mem(data, taxrank);
      if(is.null(data)){
        AddErrMsg("Errors in projecting to the selected taxanomy level!");
        return(0);
      }
      
      nm <- as.character(tax_table(data)[,taxrank]);
      #converting NA values to unassigned
      nm[is.na(nm)] <- "Not_Assigned";
      data1 <- as.matrix(otu_table(data));
      rownames(data1) <- nm;
      #all NA club together - optimized with rowsum (20-50x faster)
      data1 <- rowsum(data1, rownames(data1));
    }
  }else{
    data <- mbSetObj$dataSet$norm.phyobj;
    taxrank <- "OTU";
    data1 <- as.matrix(otu_table(data));
  }
  
  if(feat %in% rownames(data1)){
    feat_data <- as.numeric(data1[feat,]);
  }else{
    AddErrMsg("Cannot find the given feature name in the data!");
    return(0);
  }
  
  data1 <- t(data1);
  shadow_save(data1, "match_data.qs")
  #making boxplot data
  
  sample_table <- sample_data(mbSetObj$dataSet$proc.phyobj, errorIfNULL=TRUE);
  variable <- colnames(sample_table)[1];
  clslbl <- as.factor(sample_data(mbSetObj$dataSet$norm.phyobj)[[variable]]);
  boxdata <- as.data.frame(data1,check.names=FALSE);
  boxdata$class <- clslbl;
  mbSetObj$analSet$boxdata <- boxdata;
 
  if(dist.name == "sparcc"){
    
    permNum <- 100
    pvalCutoff <- 1 
    corrCutoff <- 0
    
    if(.on.public.web){
      sparcc_results <- RunFastSpar_mem(mbSetObj, taxrank, permNum, pvalCutoff, corrCutoff, "network", "feat")
    }else{
      sparcc_results <- RunFastSpar(mbSetObj, taxrank, permNum, pvalCutoff, corrCutoff, "network", "feat")
    }
    cbtempl.results <- sparcc_results[which(sparcc_results$Taxon1==feat), 2:4]
    fdr.col <- p.adjust(cbtempl.results[,3], "fdr");
    rownames(cbtempl.results) <- cbtempl.results[,1]
    
    cor.res <- signif(cbind(cbtempl.results[,-1], fdr.col),5)
    ord.inx <- order(cor.res[,2])
    sig.mat <- cor.res[ord.inx,]
    colnames(sig.mat) <- c("Correlation", "P-Value", "FDR");
  }else{
    cbtempl.results <- apply(data1, 2, template.match, feat_data, dist.name);
    cor.res <- t(cbtempl.results);
    fdr.col <- p.adjust(cor.res[,3], "fdr");
    cor.res <- cbind(cor.res, fdr.col);
    colnames(cor.res) <- c("Correlation", "T-Stat", "P-Value", "FDR");
    ord.inx <- order(cor.res[,3])
    sig.mat <-signif(cor.res[ord.inx,],5);
  } 
  fileName <- "correlation_feature.csv";
  fast.write(sig.mat,file=fileName);
  mbSetObj$analSet$resTable <- as.data.frame(sig.mat,check.names=FALSE);
  #removing Inf values from table
  is.na(mbSetObj$analSet$resTable) <- sapply(mbSetObj$analSet$resTable, is.infinite);
  mbSetObj$analSet$resTable[is.na(mbSetObj$analSet$resTable)]<-0;
  mbSetObj$analSet$resTable.cor<-mbSetObj$analSet$resTable;

  mbSetObj$analSet$pattern <- feat;
  mbSetObj$analSet$taxrank <- taxrank;
  mbSetObj$analSet$feat.corr <- TRUE;
  
  sig.nm <<- fileName;
  mbSetObj$analSet$cor.mat <- sig.mat;
  mbSetObj$analSet$corph.taxalvl <- taxrank;
  mbSetObj$analSet$corph.meth <- dist.name;
  mbSetObj$analSet$sig.count <- 0; # note, not a DE analysis here
  
  return(.set.mbSetObj(mbSetObj));
  
}

#'Plot Pattern Search
#'@description This functions plots a bargraph of the
#' correlation between a specific taxon to other taxa in the Pattern
#' Search analysis.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param imgName Character, input the name
#'of the plot.
#'@param format Character, input the preferred
#'format of the plot. By default it is set to "png".
#'@param width Numeric, input the width of the plot. By
#'default it is set to NA.
#'@param dpi Numeric, input the dots per inch. By default
#'it is set to 72.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
PlotCorr <- function(mbSetObj, imgName, format="png", dpi=default.dpi,appendnm, width=NA){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  
  variable <- mbSetObj$analSet$pattern.var;
  data <- ov_qs_read("match_data.qs")
  sample_table <- sample_data(mbSetObj$dataSet$proc.phyobj, errorIfNULL=TRUE);
  
  if(is.null(variable)){
    variable <- colnames(sample_table)[1];
  }
  
  cor.res <- mbSetObj$analSet$cor.mat;
  pattern <- mbSetObj$analSet$pattern;
  title <- paste(mbSetObj$analSet$taxrank, "correlated with", pattern);
  
  if(nrow(cor.res) > 25){
    cor.res <- cor.res[1:26, ];
  }
  
  # first get most signficant ones (p value)
  ord.inx <- order(cor.res[,3]);
  cor.res <- cor.res[ord.inx, ];
  # then order by their direction (correlation)
  ord.inx <- order(cor.res[,1]);
  
  if(sum(cor.res[,1] > 0) == 0){ # all negative correlation
    ord.inx <- rev(ord.inx);
  }
  
  cor.res <- cor.res[ord.inx, ];
  # need to remove pattern feature from corr matrix (always 1)
  if(mbSetObj$analSet$feat.corr & mbSetObj$analSet$corph.meth != "sparcc"){
    match.inx <- match(pattern, rownames(cor.res))
    cor.res <- cor.res[-match.inx,]
  }else{
    if(nrow(cor.res) > 25){
      cor.res <- cor.res[-(nrow(cor.res)),]
    }
  }


  
  title <- paste("Top",nrow(cor.res), tolower(mbSetObj$analSet$taxrank), "correlated with", pattern);
  img.base <- imgName;
  imgName = paste(imgName, ".", format, sep="");
  mbSetObj$imgSet$cor.ph <- imgName;
  
  cls.len <- length(levels(as.factor(sample_table[[variable]])));
  
  # for heatmap
  mns <- by(data[, rownames(cor.res)], 
            sample_table[[variable]],
            # sample_table[["SampleType"]],
            function(x){ # inner function note, by send a subset of dataframe
              apply(x, 2, mean, trim=0.1)
            });
  mns <- t(matrix(unlist(mns), ncol=nrow(cor.res), byrow=TRUE));
  
  feat.nms <- substr(rownames(cor.res), 1, 20);
  rownames(cor.res) <- NULL;
  cls.lbl <- levels(as.factor(sample_table[[variable]]));
  
  # The plot data is what DrawCorr reads: the top correlations, the per-group means of those features and the labels.
  pd <- list(cor.res = cor.res, mns = mns, feat.nms = feat.nms, cls.lbl = cls.lbl, cls.len = cls.len, title = title);
  DrawCorr(pd, img.base, format, dpi, width);
  .ov_plot_data(imgName, pd, "DrawCorr", list(imgName = img.base, format = format, dpi = dpi, width = width));
  
  return(.set.mbSetObj(mbSetObj))
}

# Draws the pattern-search correlation plot from its plot data alone (pd: cor.res, mns, feat.nms, cls.lbl, cls.len, title).
DrawCorr <- function(pd, imgName, format="png", dpi=default.dpi, width=NA){
  
  cor.res <- pd$cor.res; mns <- pd$mns; feat.nms <- pd$feat.nms; cls.lbl <- pd$cls.lbl; cls.len <- pd$cls.len; title <- pd$title;
  imgName = paste(imgName, ".", format, sep="");
  
  if(is.na(width)){
    h <- w <- 10
  }else if(width == 0){
    h <- w <- 10
  }else{
    w <- width;
    h <- w/0.85
  }
  
  if(cls.len == 2){
    rt.mrg <- 7.75;
  }else if(cls.len == 3){
    rt.mrg <- 8.75;
    w <- w + 1
  }else if(cls.len == 4){
    rt.mrg <- 9.75;
    w <- w + 1.5
  }else if(cls.len == 5){
    rt.mrg <- 10.75;
    w <- w + 2
  }else if(cls.len == 6){
    rt.mrg <- 11.75;
    w <- w + 2.5
  }else{
    rt.mrg <- 12;
    w <- w + 3
  }
  
  Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=w, height=h, type=format, bg="white");
  
  op <- par(mar=c(5, 10, 3, rt.mrg));
  
  feat.num <- length(feat.nms)
  
  cols <- case_when(
    cor.res > 0.75 ~ "#d47273",
    cor.res > 0.5 & cor.res < 0.75 ~ "#dd9091",
    cor.res > 0.25 & cor.res < 0.5 ~ "#e6aeaf",
    cor.res > 0 & cor.res < 0.25 ~ "#f0cccd",
    cor.res < 0 & cor.res > -0.25 ~ "#ccdef0",
    cor.res > -0.25 ~ "#ccdef0",
    cor.res > -0.5 ~ "#aecbe6",
    cor.res > -0.75 ~ "#90b7dd",
    TRUE ~ "#72a4d4"
  )
  
  dotchart(cor.res[,1], pch="", xlim=c(-1,1), xlab="Correlation Coefficients", main=title, cex = 1.05);
  mtext(side=2, at=1:feat.num, feat.nms, las=2, line=1, cex=1.05)
  barplot(cor.res[,1], space=c(0.5, rep(0, nrow(cor.res)-1)), xlim=c(-1,1), xaxt="n", col = cols, add=T,horiz=T);
  
  axis.lims <- par("usr"); # x1, x2, y1 ,y2
  
  # get character width
  shift <- 2*par("cxy")[1];
  lgd.x <- axis.lims[2] + shift;
  
  x <- rep(lgd.x, feat.num);
  y <- 1:feat.num;
  par(xpd=T);
  nc <- ncol(mns);
  
  col <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(10, "RdYlBu"))(nc); # set colors for each class
  
  # calculate background
  bg <- matrix("", nrow(mns), nc);
  for (m in 1:nrow(mns)){
    bg[m,] <- (col[nc:1])[rank(mns[m,])];
  }
  
  for (n in 1:ncol(mns)){
    points(x,y, bty="n", pch=22, bg=bg[,n], cex=3);
    # now add label
    text(x[1], axis.lims[4], cls.lbl[n], srt=45, adj=c(0.2, 0.2), cex=1.05);
    # shift x, note, this is good for current size
    x <- x + shift/1.05;
  }
  
  # now add color key, padding with more intermediate colors for contiuous band
  col <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(25, "RdYlBu"))(50)
  
  nc <- length(col);
  x <- rep(x[1] + shift, nc);
  
  shifty <- (axis.lims[4]-axis.lims[3])/3;
  starty <- axis.lims[3] + shifty;
  endy <- axis.lims[3] + 2*shifty;
  y <- seq(from = starty, to = endy, length = nc);
  
  points(x,y, bty="n", pch=15, col=rev(col), cex=2);
  
  text(x[1], endy+shifty/8, "High", cex=1.05);
  text(x[1], starty-shifty/8, "Low", cex=1.05);
  
  par(op)
  dev.off();
  
  return(invisible(NULL))
}

#'Match Patterns Function
#'@description This functions matches patterns (when
#'the defined pattern is set to a predefined profile or custom
#'profile) in the Pattern Search analysis.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param dist.name Input the distance measure. Input "pearson" for 
#'Pearson R, "spearman" for Spearman rank correlation, "kendall"
#'for Kendall rank correlation and "sparcc" for SparCC.
#'@param pattern Character, input the specified pattern.
#'@param taxrank Character, input the taxonomic level to use.
#'@param taxa If the pattern is defined by using a specific taxon, input the name
#'of that taxa here.
#'@param variable Input the name of the experimental factor.
#'@param datatype If the data is marker gene, input "16S". If the
#'data is metagenomic, use "metageno".
#'@param shotfeat Only valid for SDP module, set to "null".
#'@param shotgunid Only valid for SDP module, set to "NA".
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export


Match.Pattern <- function(mbSetObj, dist.name="pearson", pattern=NULL, taxrank, variable, appendname){

  mbSetObj <- .get.mbSetObj(mbSetObj);

  if(pattern %in% names(mbSetObj$dataSet$sample_data)){
    new.template = as.numeric(sample_data(mbSetObj$dataSet$norm.phyobj)[[pattern]])
  }else{
    if(!.on.public.web){
      clslbl <- sample_data(mbSetObj$dataSet$norm.phyobj)[[variable]];
    }
    
    clslbl <- as.factor(clslbl);
    if(is.null(pattern)){
      pattern <- paste(1:length(levels(clslbl)), collapse="-");
    }
    
    templ <- as.numeric(ClearStrings(strsplit(pattern, "-")[[1]]));

    if (all(na.omit(templ) == na.omit(templ)[1])) {
      AddErrMsg("Cannot calculate correlation on constant values!")
      return(0)
    }

    
    new.template <- vector(mode="numeric", length=length(clslbl))
    # expand to match each levels in the analSet$cls
    all.lvls <- levels(clslbl);

    if(length(templ)!=length(all.lvls)){
      AddErrMsg("Wrong template - must the same length as the group number!");
      return(0);
    }
    
    for(i in 1:length(templ)){
      hit.inx <- clslbl == all.lvls[i]
      new.template[hit.inx] = templ[i];
    }
 
  }
 
  if(mbSetObj$module.type=="mdp"){
    if(!exists("phyloseq_objs")){
      phyloseq_objs <- ov_qs_read("phyloseq_objs.qs")
    }
    
    if(taxrank=="OTU"){
      data <- phyloseq_objs$count_tables$OTU
    }else{
      
      data <- phyloseq_objs$merged_obj[[taxrank]]
      if(is.null(data)){
        AddErrMsg("Errors in projecting to the selected taxanomy level!");
        return(0);
      }
      
      taxrank.inx <- which(names(phyloseq_objs$count_tables) %in% taxrank)
      nm <- as.character(tax_table(data)[,taxrank]);
      nm.idx = match(rownames(phyloseq_objs$count_tables[[taxrank.inx]]),nm);
      y <- which(is.na(nm)==TRUE);
      
      #converting NA values to unassigned
      
      nm[y] <- "Not_Assigned";
      data1 <- as.matrix(otu_table(data));
      
      if(appendname=="T"){
        
        all_nm <- colnames(tax_table(data));
        hg_nmindx <- which(all_nm==taxrank)-1;
        
        if(hg_nmindx!=0){
          nma <- as.character(tax_table(data)[,hg_nmindx]);
          y1 <- which(is.na(nma)==TRUE);
          nma[y1] <- "Not_Assigned";
          nm <- paste0(nma,"_",nm);
          ind <- which(nm=="Not_Assigned_Not_Assigned");
          nm[ind] <- "Not_Assigned";
          nm <- gsub("_Not_Assigned", "",nm, perl = TRUE);
        }

        idx.table =  data.frame(original = rownames(phyloseq_objs$count_tables[[taxrank.inx]]),
                                taxPrepend = nm[nm.idx],stringsAsFactors = F)
        idx.table$taxPrepend[is.na(idx.table$taxPrepend)] <-  'Not_Assigned'
        data <- phyloseq_objs$count_tables[[taxrank.inx]]
        rownames(data) <- idx.table$taxPrepend
      }else{
        data <- phyloseq_objs$count_tables[[taxrank.inx]]
      }
      
    }
  }else{
    taxrank <- "OTU";
    data <- as.matrix(otu_table(mbSetObj$dataSet$norm.phyobj));
  }

  data <- t(data);
  shadow_save(data, "match_data.qs")
 
  clslbl <- as.factor(sample_data(mbSetObj$dataSet$norm.phyobj)[[variable]]);
  boxdata <- as.data.frame(data,check.names=FALSE);
  boxdata$class <- clslbl;
  mbSetObj$analSet$boxdata <- boxdata; 

  if(dist.name == "sparcc"){
    
    pattern.data <- cbind(data, new.template)
    shadow_save(t(pattern.data), "pattern_data.qs")
    permNum <- 100
    pvalCutoff <- 1 
    corrCutoff <- 0
    
    if(.on.public.web){
      sparcc_results <- RunFastSpar_mem(mbSetObj, taxrank, permNum, pvalCutoff, corrCutoff, "network", "pattern")
    }else{
      sparcc_results <- RunFastSpar(mbSetObj, taxrank, permNum, pvalCutoff, corrCutoff, "network", "pattern")
    }
    
    cbtempl.results <- sparcc_results[which(sparcc_results$Taxon1=="new.template"), 2:4]
    fdr.col <- p.adjust(cbtempl.results[,3], "fdr");
    rownames(cbtempl.results) <- cbtempl.results[,1]
    cor.res <- signif(cbind(cbtempl.results[,-1], fdr.col),5)
    ord.inx <- order(cor.res[,2])
    sig.mat <- cor.res[ord.inx,]
    colnames(sig.mat) <- c("Correlation", "P-Value", "FDR");
    
  }else if(dist.name %in% c("spearman", "kendall", "pearson")){
    cbtempl.results <- apply(data, 2, template.match, new.template, dist.name);
    cor.res <- t(cbtempl.results);
    fdr.col <- p.adjust(cor.res[,3], "fdr");
    cor.res <- cbind(cor.res, fdr.col);
    colnames(cor.res) <- c("Correlation", "T-Stat", "P-Value", "FDR");
    ord.inx <- order(cor.res[,3]);
    sig.mat <- signif(cor.res[ord.inx,],5);
  }else{
    AddErrMsg("Distance measure invalid!")
  }

  fileName <- "correlation_feature.csv";
  fast.write(sig.mat, file=fileName);
  mbSetObj$analSet$resTable <- as.data.frame(sig.mat,check.names=FALSE);
  #removing Inf values from table
  is.na(mbSetObj$analSet$resTable) <- sapply(mbSetObj$analSet$resTable, is.infinite);
  mbSetObj$analSet$resTable[is.na(mbSetObj$analSet$resTable)]<-0;
  
  if(mbSetObj$module.type=="sdp"){
    mbSetObj$analSet$pattern<-pattern;
  }else{
    mbSetObj$analSet$pattern<-pattern;
    mbSetObj$analSet$taxrank<-taxrank;
  }
  
  sig.nm <<- fileName;
  mbSetObj$analSet$corph.meth <- dist.name;
  mbSetObj$analSet$feat.corr <- FALSE;
  mbSetObj$analSet$cor.mat<-sig.mat;
  mbSetObj$analSet$pattern.var <- variable
  
  return(.set.mbSetObj(mbSetObj));
}

## plots for multi-factor linear model
# IMPORTANT NOTE: data must be log transformed, and ideally TSS scaled as well (follow Maaslin defaults).
# There is no way of ensuring this from current tool design. User must choose either TSS or LOG, or they could choose none for both. 
# We could take original data, but then it is not filtered and Maaslin takes a long time to run.
# Best case: have filtered but raw data, and enforce both TSS and LOG in this function
# filt.data.orig <- ov_qs_read("filt.data.orig")@.Data %>% as.data.frame() <- this is what we want for OTU. Trying to find something similar for other taxa.
# See note on general_io.R -> "JE note" etc. Filtered, unnormalized tables do not exist other than OTU. Not sure if this is correct.
ProcessMaaslin <- function(
    mbSetObj,
    analysis.var,
    is.norm = "false",
    comp = NULL,
    ref = NULL,
    block = "NA",
    taxrank = "NA",
    model="LM",
    imgNm = "NA",
    thresh = 0.05){

  if(.on.public.web){
    # make this lazy load
    if(!exists(".perform.my.maaslin")){
      .load.scripts.on.demand("utils_maaslin.Rc");    
    }
  }
  .perform.my.maaslin(mbSetObj,analysis.var,is.norm,comp, ref, block, taxrank,model,imgNm, thresh);
}
setMaaslinModel <- function(model){
print("model")
model<<-model
}
###################
## Transformation #
###################
transformFeatures = function(features, transformation) {
  if (transformation == 'LOG')     {
    features <- apply(features, 2, LOG)
  }
  return(features)
}


##################
## Normalization #
##################

normalizeFeatures = function(features, normalization) { 
  if (normalization == 'TSS')
  {
    features <- TSSnorm(features)
  }
  
  if (normalization == 'NONE')
  {
    features <- features
  }
 
  return(features)
}

######################
## TSS Normalization #
######################

# Apply TSS Normalization To A Dataset

TSSnorm = function(features) {
  # Convert to Matrix from Data Frame
  features_norm = as.matrix(features)
  dd <- colnames(features_norm)
  
  # TSS Normalizing the Data — vegan quarantined, isolate decostand
  features_TSS <- rsclient_isolated_exec(
    func_body = function(input_data) {
      require(vegan)
      vegan::decostand(
        input_data$features_norm,
        method = "total",
        MARGIN = 1,
        na.rm = TRUE)
    },
    input_data = list(features_norm = features_norm),
    packages = c("vegan", "qs2"),
    timeout = 180,
    output_type = "qs"
  )
  if (is.list(features_TSS) && isFALSE(features_TSS$success)) { AddErrMsg(features_TSS$message); return(0) }

  # Convert back to data frame
  features_TSS <- as.data.frame(features_TSS)
  
  # Rename the True Positive Features - Same Format as Before
  colnames(features_TSS) <- dd
  
  
  # Return
  return(features_TSS)
}


######################
# Log Transformation #
######################

# Log Transformation
LOG <- function(x) {
  y <- replace(x, x == 0, min(x[x>0]) / 2)
  return(log2(y))
}

###################################
########## Util Functions #########
###################################

# use memoise tech to avoid repeating
RunFastSpar_mem <- function(mbSetObj, taxrank, permNum, pvalCutoff, corrCutoff, output="network", opt="corr"){
  if(!exists("fastsparr_mem")){
    require("memoise");
    fastsparr_mem <<- memoise(RunFastSpar); 
  }
  
  res <- fastsparr_mem(mbSetObj, taxrank, permNum, pvalCutoff, corrCutoff, output=output, opt=opt);
  return(res);
}

#'Function to call FastSpar
#'@description This function runs the fastspar 
#'@param mbSetObj Input the name of the mbSetObj.
#'@import igraph 
#'@export
RunFastSpar <- function(mbSetObj, taxrank, permNum, pvalCutoff, corrCutoff, output="network", opt="corr"){
  
    if(!exists("my.fast.spar")){
        .load.scripts.on.demand("utils_fastspar.Rc");    
    }
    return(my.fast.spar(mbSetObj, taxrank, permNum, pvalCutoff, corrCutoff, output, opt));
}

# Set of functions to perform cor.test
PearsonCorrFunc <- function(var1, var2, data){
  result <- cor.test(data[,var1], data[,var2])
  data.frame(var1, var2, result[c("estimate", "p.value", "statistic", "method")], stringsAsFactors = FALSE,check.names=FALSE)
}

SpearmanCorrFunc <- function(var1, var2, data){
  result <- cor.test(data[,var1], data[,var2], method = "spearman", exact = FALSE)
  data.frame(var1, var2, result[c("estimate", "p.value", "statistic", "method")], stringsAsFactors = FALSE,check.names=FALSE)
}

KendallCorrFunc <- function(var1, var2, data){
  result <- cor.test(data[,var1], data[,var2], method = "kendall", exact = FALSE)
  data.frame(var1, var2, result[c("estimate", "p.value", "statistic", "method")], stringsAsFactors = FALSE,check.names=FALSE)
}

#'Function to generate templates
#'@description This functions generate templates
#'@param mbSetObj Input the name of the mbSetObj.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export

GenerateTemplates <- function(mbSetObj, variable){

  mbSetObj <- .get.mbSetObj(mbSetObj);
  #print(variable)
  clslbl <- as.factor(sample_data(mbSetObj$dataSet$norm.phyobj)[[variable]]);
  level.len <- length(levels(clslbl));
  # only specify 4: increasing, decreasing, mid high, mid low, constant
  incs <- 1:level.len;
  desc <- level.len:1;
  
  if(level.len > 2){
    # use ceiling, so that the peak will be right for even length
    mid.pos <- ceiling((level.len+1)/2);
    mid.high <- c(1:mid.pos, seq(mid.pos-1,by=-1,length.out=level.len-mid.pos));
    mid.low <- c(mid.pos:1, seq(2, length.out=level.len-mid.pos));
    res <- rbind(incs, desc, mid.high, mid.low); # add the constant one
  }else{
    res <- rbind(incs, desc);
  }
  
  # turn into string
  res <- apply(res, 1, paste, collapse="-");
  # add the legends
  res <- c(paste(levels(clslbl), collapse="-"), res);
  clslbl<<-clslbl;
  return(res);
}

# helper function
# calculate geometric means prior to estimate size factors
gm_mean = function(x, na.rm=TRUE){
  exp(sum(log(x[x > 0]), na.rm=na.rm) / length(x))
}

# helper function
phyloseq_to_edgeR = function(physeq, group, method="RLE", ...){

  # Enforce orientation.
  if( !taxa_are_rows(physeq) ){ physeq <- t(physeq) }
  x = as(otu_table(physeq), "matrix")
  # Add one to protect against overflow, log(0) issues.
  x = x + 1
  # Check `group` argument
  if( identical(all.equal(length(group), 1), TRUE) & nsamples(physeq) > 1 ){
    # Assume that group was a sample variable name (must be categorical)
    group = get_variable(physeq, group)
  }
  # Define gene annotations (`genes`) as tax_table
  taxonomy = tax_table(physeq, errorIfNULL=FALSE)
  if( !is.null(taxonomy) ){
    taxonomy = data.frame(as(taxonomy, "matrix"),check.names=FALSE);
  }
  
  # edgeR quarantined — isolate DGEList + calcNormFactors + dispersion in subprocess
  result <- rsclient_isolated_exec(
    func_body = function(input_data) {
      require(edgeR)
      y <- edgeR::DGEList(counts = input_data$x, group = input_data$group,
                          genes = input_data$taxonomy, remove.zeros = TRUE)
      z <- edgeR::calcNormFactors(y, method = "RLE")
      edgeR::estimateTagwiseDisp(edgeR::estimateCommonDisp(z))
    },
    input_data = list(x = x, group = group, taxonomy = taxonomy),
    packages = c("edgeR", "qs2"),
    timeout = 180,
    output_type = "qs"
  )
  if (is.list(result) && isFALSE(result$success)) { AddErrMsg(result$message); return(0) }
  return(result)
}

phyloseq_to_metagenomeSeq = function (physeq, ...) 
{
  if (!taxa_are_rows(physeq)) {
    physeq <- t(physeq)
  }
  countData = round(as(otu_table(physeq), "matrix"), digits = 0)
  if (!is.null(sample_data(physeq, FALSE))) {
    ADF = Biobase::AnnotatedDataFrame(data.frame(sample_data(physeq),check.names=FALSE));
  }else {
    ADF = NULL;
  }
  taxonomy = tax_table(physeq, errorIfNULL=FALSE);
  if (!is.null(taxonomy)) {
    TDF = Biobase::AnnotatedDataFrame(data.frame(OTUname = taxa_names(physeq), data.frame(as(taxonomy, "matrix")), row.names = taxa_names(physeq),check.names=FALSE))
    #  data.frame(tax_table(physeq)@.Data), row.names = taxa_names(physeq)))
    #  data.frame(tax_table(physeq)), row.names = taxa_names(physeq))) ## bugs with tax_table
  }else {
    TDF = Biobase::AnnotatedDataFrame(data.frame(OTUname = taxa_names(physeq), row.names = taxa_names(physeq),check.names=FALSE));
  }
  # metagenomeSeq quarantined — isolate newMRexperiment + cumNorm in subprocess
  mrobj <- rsclient_isolated_exec(
    func_body = function(input_data) {
      require(metagenomeSeq)
      require(Biobase)
      mrobj <- metagenomeSeq::newMRexperiment(counts = input_data$countData,
                                              phenoData = input_data$ADF,
                                              featureData = input_data$TDF)
      if (sum(colSums(input_data$countData > 0) > 1) < ncol(input_data$countData)) {
        p <- suppressMessages(metagenomeSeq::cumNormStat(mrobj))
      } else {
        p <- suppressMessages(metagenomeSeq::cumNormStatFast(mrobj))
      }
      mrobj <- metagenomeSeq::cumNorm(mrobj, p = p)
      return(mrobj)
    },
    input_data = list(countData = countData, ADF = ADF, TDF = TDF),
    packages = c("metagenomeSeq", "Biobase", "qs2"),
    timeout = 180,
    output_type = "qs"
  )
  if (is.list(mrobj) && isFALSE(mrobj$success)) { AddErrMsg(mrobj$message); return(0) }
  return(mrobj)
}

# Helper function
# Run template on all the high region effect genes
template.match <- function(x, template, dist.name) {
  k<-cor.test(x,template, method=dist.name);
  c(k$estimate, k$stat, k$p.value)
}

# Helper function for volcano plot
GetTopInx <- function (vec, n, dec = T) {
  inx <- order(vec, decreasing = dec)[1:n];
  vec <- rep(F, length = length(vec));
  vec[inx] <- T;
  return(vec);
}

####################################
############ Get Funs ##############
####################################

GetMDI <- function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  return(mbSetObj$analSet$mdi)
}

#'Getter function
#'@description This function retrieves table from mbSetObj.
#'@param mbSetObj Input the name of the mbSetObj.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
GetSigTable.UNIVAR<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  GetSigTable(mbSetObj$analSet$univar$resTable, "Univariate analysis");
}


GetSigTable.Corr<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  GetSigTable(mbSetObj$analSet$cor.mat, "Pattern search using correlation analysis");
}


GetSigTable.METAGENOSEQ<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);  
  GetSigTable(mbSetObj$analSet$metagenoseq$resTable, "metagenomeSeq");
}


GetSigTable.RNASeq<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);  
  GetSigTable(mbSetObj$analSet$rnaseq$resTable, "RNAseq method");
}


GetSigTable.LEFSE<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);  
  GetSigTable(mbSetObj$analSet$lefse$resTable, "LEfSe");
}


GetRFConf.Table<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);  
  suppressMessages(library(xtable));
  print(xtable::xtable(mbSetObj$analSet$rf$confusion, caption="Random Forest Classification Performance"), size="\\scriptsize");
}


GetMapTable<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);  
  suppressMessages(library(xtable));
  print(xtable::xtable(mbSetObj$analSet$mapTable, caption="Result from Taxa Name Mapping"),
        tabular.environment = "longtable", caption.placement="top", size="\\scriptsize");
}

####
#### WEB UTILS
####

# get the OOB error for the last signif
GetRFOOB<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  errors = mbSetObj$analSet$rf$err.rate;
  nrow = dim(errors)[1];
  signif(errors[nrow, 1],3);
}

# significance measure, double[][]
GetRFSigMat<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  sig_mat <- CleanNumber(mbSetObj$analSet$rf.sigmat);

  # Safe-Handshake: Arrow save with verification
  tryCatch({
    ExportResultMatArrow(sig_mat, "rf_sig_mat");
  }, error = function(e) {
    warning(paste("Arrow save failed for rf_sig_mat:", e$message));
  });

  return(sig_mat);
}

GetRFSigRowNames<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  return(rownames(mbSetObj$analSet$rf.sigmat));
}

GetRFSigColNames<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  return(colnames(mbSetObj$analSet$rf.sigmat));
}

# return double[][] confusion matrix
GetRFConfMat<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  conf_mat <- signif(mbSetObj$analSet$rf$confusion, 3);

  # Safe-Handshake: Arrow save with verification
  tryCatch({
    ExportResultMatArrow(conf_mat, "rf_confusion_mat");
  }, error = function(e) {
    warning(paste("Arrow save failed for rf_confusion_mat:", e$message));
  });

  return(conf_mat);
}

GetRFConfRowNames<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  return(rownames(mbSetObj$analSet$rf$confusion));
}

GetRFConfColNames<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  return(colnames(mbSetObj$analSet$rf$confusion));
}

GetSigTable.MMPMic<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  GetSigTable(mbSetObj$analSet$resTable, "MaasLin");
}

GetSigTable.MMPMet<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  GetSigTable(mbSetObj$dataSet$metabolomics$resTable, "Limma");
}

GetMMPMicTable<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);  
  suppressMessages(library(xtable));
  print(xtable::xtable(mbSetObj$analSet$mic.map, caption="Result from Taxa Name Mapping"),
        tabular.environment = "longtable", caption.placement="top", size="\\scriptsize");
}


GetMMPMetTable<-function(mbSetObj){
  mbSetObj <- .get.mbSetObj(mbSetObj);  
  suppressMessages(library(xtable));
  print(xtable::xtable(mbSetObj$analSet$met.map, caption="Result from Metabolite Name Mapping"),
        tabular.environment = "longtable", caption.placement="top", size="\\scriptsize");
}

GenerateCompJson <- function(mbSetObj = NA, fileName, format,type, mode = 1, taxlvl, parent = "Phylum", sigLevel = 0.05, fcLevel = 0) {
  library(RColorBrewer)
  library("dplyr");
  
  sigLevel <- as.numeric(sigLevel)
  fcLevel <- as.numeric(fcLevel)
  mbSetObj <- .get.mbSetObj(mbSetObj)
  resList <- "";
  if (type %in% c("tt", "nonpar")) {
    resTable <- mbSetObj$analSet$univar$resTable
    resTable$id <- rownames(resTable)
    resList <- list(data = resTable, param = mbSetObj$paramSet$univar)
    mbSetObj$imgSet$uni.manhattan <- gsub("json",format,fileName);
    mbSetObj$imgSet$uni.manhattan.plotly <- gsub("json","rda",fileName);
    mbSetObj$imgSet$uni.manhattan.json <- fileName;
  } else if (type %in% c("zigfit", "ffm")) {
    resTable <- mbSetObj$analSet$metagenoseq$resTable
    resTable$id <- rownames(resTable)
    resList <- list(data = resTable, param = mbSetObj$paramSet$metagenoseq)
    mbSetObj$imgSet$metagenome.manhattan <- gsub("json",format,fileName);
    mbSetObj$imgSet$metagenome.manhattan.plotly <- gsub("json","rda",fileName);
    mbSetObj$imgSet$metagenome.manhattan.json <- fileName;
  } else if (type %in% c("EdgeR", "DESeq2")) {
    resTable <- mbSetObj$analSet$rnaseq$resTable
    resTable$id <- rownames(resTable)
    resList <- list(data = resTable, param = mbSetObj$paramSet$rnaseq)
    mbSetObj$imgSet$rnaseq.manhattan <- gsub("json",format,fileName);
    mbSetObj$imgSet$rnaseq.manhattan.plotly <- gsub("json","rda",fileName);
    mbSetObj$imgSet$rnaseq.manhattan.json <- fileName;
  } else if (type %in% c("linda", "ancombc2")) {
    resTable <- mbSetObj$analSet[[type]]$resTable
    resTable$id <- rownames(resTable)
    resList <- list(data = resTable, param = mbSetObj$paramSet[[type]])
    mbSetObj$imgSet[[paste0(type, ".manhattan")]] <- gsub("json",format,fileName);
    mbSetObj$imgSet[[paste0(type, ".manhattan.plotly")]] <- gsub("json","rda",fileName);
    mbSetObj$imgSet[[paste0(type, ".manhattan.json")]] <- fileName;
  }
  
  if(mbSetObj[["module.type"]]=="mdp"){
    
    tax_table <- data.frame(mbSetObj[["dataSet"]][["proc.phyobj"]]@tax_table)
    
    if (taxlvl == "OTU") {
      resTable[["parent"]] <- tax_table[[parent]][match(resTable$id, rownames(tax_table))]
    } else {
      resTable[["parent"]] <- tax_table[[parent]][match(resTable$id, tax_table[[taxlvl]])]
    }
    resTable[["parent"]][is.na(resTable[["parent"]])] <- "Not_Assigned"
    
    
    resTable <- resTable %>%
      group_by(parent) %>%
      group_modify(~ .x %>%
                     mutate(len = if (n() > 3) {
                       sample(1:(n() %/% 3), size = n(), replace = TRUE)
                     } else {
                       seq_len(n())
                     }))
    
    don <- data.frame(resTable %>%
                        group_by(parent) %>%
                        summarise(chr_len = max(len)) %>%
                        mutate(tot = cumsum(chr_len) - chr_len) %>%
                        #select(-chr_len) %>%
                        left_join(resTable, ., by = c("parent" = "parent")) %>%
                        arrange(parent, len) %>%
                        mutate(BPcum = len + tot))
    #print(type)
    if (type %in% c("EdgeR", "DESeq2", "ffm") || (type %in% c("linda", "ancombc2") && "log2FC" %in% names(don))) {
      don$shape <- ifelse(don$log2FC > 0, "triangle-up", "triangle-down")
      don$shape[don$FDR > sigLevel | abs(don$log2FC) < fcLevel] <- "circle"
      resList$param$multigroup <- FALSE
    } else {
      resList$param$multigroup <- TRUE
      don$shape <- "circle"
    }

    # Check if there are unique parents before creating colors
    unique_parents <- unique(resTable$parent)
    if(length(unique_parents) > 0) {
      colors <- setNames(colorRampPalette(brewer.pal(8, "Set1"))(length(unique_parents)), unique_parents)
      don$color <- unname(colors[match(don$parent, names(colors))])
    } else {
      # If no unique parents, assign a default color
      don$color <- "#808080"
    }
    if("log2FC" %in% names(don)){
don$color[don$FDR > sigLevel | abs(don$log2FC ) <fcLevel] <- "#808080"
  }else{
don$color[don$FDR > sigLevel] <- "#808080"
}
    
    if(is.null(don$logCPM)){
      don$size <- 10.5;
    }else{
      don$size <- 7 + (don$logCPM - min(don$logCPM)) * 7 / (max(don$logCPM) - min(don$logCPM))
    }
    axisdf <- don %>%
      group_by(parent) %>%
      summarize(
        center = (max(BPcum) + min(BPcum)) / 2,
        start = min(BPcum) - 0.5, end = max(BPcum) + 0.5
      )
    resList$data <- don
    resList$axisdf <- axisdf
    resList$param$parent <- parent
    
    feat_no <- length(unique(don$parent));
    
    h<-6
    if(feat_no < 10){
      h <- 6;
    } else if (feat_no < 20){
      h <- h+1;
    } else if (feat_no < 50){
      h <- h+2;
    } else if (feat_no < 100){
      h <- h+2;
    } else {
      h <- 10;
    }
    w <- h + 4;
  
    don$text = apply(don,1,function(x){
 paste("Feature ID: ", x["id"], 
              "<br>P-value: ", format(x["Pvalues"], scientific = TRUE),
              "<br>FDR: ", format(x["FDR"], scientific = TRUE),
  "<br>Parent: ", format(x["parent"], scientific = TRUE))
})
 
    fileName2 = gsub("json",format,fileName)
    if(!is.null(don$logCPM) && "logCPM" %in% names(don)) {
     p <- ggplot(don, aes(x=BPcum, y=-log10(Pvalues), size=logCPM, color=color)) +
       geom_point(aes(shape=shape, text = text), alpha=1) +
       scale_size_continuous(range = c(0.5, 3))
   
   } else {
     p <- ggplot(don, aes(x=BPcum, y=-log10(Pvalues), color=color)) +
       geom_point(aes(shape=shape), size=3, alpha=1)
   }

    
    if (mode == 2) {
      axisdf$color <- scales::alpha(unname(colors[match(axisdf$parent, names(colors))]), 0.1)
      
      areadf <- lapply(1:nrow(axisdf), function(x) {
        info <- list(
          x = c(axisdf$start[x], axisdf$start[x], axisdf$end[x], axisdf$end[x], axisdf$start[x]),
          y = c(0, ceiling(max(-log10(resTable$Pvalues))), ceiling(max(-log10(resTable$Pvalues))), 0, 0),
          mode = "line",
          fill = "toself",
          fillcolor = axisdf$color[x],
          line = list(
            color = "rgba(255,255,255,0.1)",
            width = 0,
            dash = "solid"
          ),
          showlegend = F,
          name = axisdf$parent[x],
          legendgroup = axisdf$parent[x],
          hoverinfo = "none"
        )
        return(info)
      })
      resList$areadf <- areadf
      p <- p+geom_rect(data=axisdf, aes(NULL,NULL,xmin=start,xmax=end,fill=as.factor(parent)),
                       ymin=0,ymax=Inf, colour="white", size=0, alpha=0.1)
    }
    # Identify top 10 features with lowest p-values
    don_sorted <- don[order(don$Pvalues), ]
    top10_features <- don_sorted[1:min(10, nrow(don_sorted)), ]

    p<- p+scale_x_continuous( label = axisdf$parent, breaks= axisdf$center ) +
      scale_y_continuous(expand = c(0, 0) ) +
      theme_bw() +
      theme(axis.text.x = element_text(angle=90,hjust =0.5,vjust = 0.5,size=6))+
      labs(x = "") +
      theme(
        legend.position="none",
        panel.border = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank()
      ) +
      ggrepel::geom_text_repel(data = top10_features,
                               aes(x = BPcum, y = -log10(Pvalues), label = id),
                               size = 2.5,
                               box.padding = 0.5,
                               point.padding = 0.3,
                               segment.size = 0.3,
                               segment.color = "grey50",
                               max.overlaps = 15,
                               min.segment.length = 0,
                               inherit.aes = FALSE)
    .save.plot.light("p", gsub("json","rda",fileName));
    Cairo::Cairo(file = fileName2, width = w, height = h,unit="in", type = format, bg = "white", dpi = 200)
    
    
    plot(p)
    dev.off()
    
  }
  

  # JSON serialization with timeout protection to prevent hangs
  json.obj <- tryCatch({
    print("GenerateCompJson: Starting JSON serialization...");

    # Check size of resList
    resList_size_mb <- object.size(resList) / 1024^2;
    print(paste("GenerateCompJson: resList size:", round(resList_size_mb, 2), "MB"));

    if(resList_size_mb > 100) {
      warning("GenerateCompJson: resList is very large (", round(resList_size_mb, 2), "MB). JSON serialization may be slow.");
    }

    # Set 60-second timeout for JSON serialization
    setTimeLimit(cpu = Inf, elapsed = 60, transient = TRUE);

    result <- rjson::toJSON(resList);
    print("GenerateCompJson: JSON serialization completed successfully");
    result
  }, error = function(e) {
    # Check if timeout
    if(grepl("reached elapsed time limit", e$message, ignore.case = TRUE)) {
      stop("GenerateCompJson: JSON serialization timed out after 60 seconds. Dataset may be too large.");
    } else {
      stop("GenerateCompJson: JSON serialization failed: ", e$message);
    }
  }, finally = {
    # Always reset time limit
    tryCatch(setTimeLimit(cpu = Inf, elapsed = Inf, transient = FALSE), error = function(e){});
  });

  sink(fileName)
  cat(json.obj)
  sink()
  
   # Generate a descriptive text summarizing the analysis
  #analysis_description <- paste0(
  #  "A comparative statistical analysis was performed using the '", type, 
  #  "' method to identify differentially abundant features at the '", taxlvl, 
  #  "' taxonomic level. The significance threshold was set at a p-value of ", 
  #  sigLevel, " with an adjusted false discovery rate (FDR) cutoff. ",
  #  "Additionally, a fold change threshold of ", fcLevel, 
  #  " was applied to filter features based on their relative abundance differences."
  #)

  analysis_description <- paste0(
   "Differentially abundant features identified by <b>", type, "</b> method at the <b>", taxlvl, 
                    "</b> taxonomic level using adjusted p-value cutoff: <b>", 
                    sigLevel, "</b> and fold change cutoff: <b>", fcLevel, "</b>.");

  # Store the description in mbSetObj for later reference
  mbSetObj$analSet$comp.desc <- analysis_description

  .set.mbSetObj(mbSetObj)
  return(1);  # Return success for Java
}


PlotlyCompRes <- function(mbSetObj = NA, type="", fileName="") {
  #save.image("comp.res");
  library(htmlwidgets)
  library(plotly)

  mbSetObj <- .get.mbSetObj(mbSetObj)
  if (type %in% c("univ")) {
    resTable <- mbSetObj$analSet$univar$resTable
    params <- mbSetObj$paramSet$univar
  } else if (type %in% c("metagenome")) {
    resTable <- mbSetObj$analSet$metagenoseq$resTable
    params <- mbSetObj$paramSet$metagenoseq
  } else { 
    resTable <- mbSetObj$analSet$rnaseq$resTable
    params <- mbSetObj$paramSet$rnaseq
  }
  p.lvl <- params$p.lvl
  fc.thresh <- params$fc.thresh

  resTable$id <- rownames(resTable)
  raw_data <- resTable
  
  if ("log2FC" %in% names(raw_data)) {

    p <- plot_ly(
      data = raw_data, 
      x = ~log2FC, 
      y = -log10(raw_data$Pvalues), 
      type = 'scatter',
      mode = 'markers',
      marker = list(
        color = mapply(getColor, raw_data$FDR, raw_data$log2FC, p.lvl, fc.thresh), # getColor function should be defined
        size=mapply(getSizeForPValue, raw_data$FDR, p.lvl),
        line = list(color = 'white', width = 0.8)
      ),
      text = ~paste("Feature ID: ", id, 
                    "<br>P-value: ", format(Pvalues, scientific = TRUE),
                    "<br>FDR: ", format(FDR, scientific = TRUE)),
      hoverinfo = 'text',
      label= ~id
    )
  layout <- list(
    xaxis = list(title = "log2FC"),
    yaxis = list(title = '-log10(FDR)')
  )

  } else {
    p <- plot_ly(
      data = raw_data, 
      x = seq_along(raw_data$id),
      y = ~-log10(FDR),
      type = 'scatter',
      mode = 'markers',
      marker = list(
        color = mapply(getColorForPValue, raw_data$FDR, p.lvl), # getColorForPValue function should be defined
        size = mapply(getSizeForPValue, raw_data$FDR, p.lvl),
        line = list(color = 'white', width = 0.8)
      ),
      text = ~paste("Feature ID: ", id, 
                    "<br>P-value: ", format(Pvalues, scientific = TRUE),
                    "<br>FDR: ", format(FDR, scientific = TRUE)),
      hoverinfo = 'text',
      label= ~id
    )
  layout <- list(
    xaxis = list(title = "Features"),
    yaxis = list(title = '-log10(FDR)')
  )
  
  }
  
  p <- p %>% layout(layout);
  p <- p %>% onRender("
  function(el, x) {
    el.on('plotly_click', function(data) {
        var pointIndex = data.points[0].pointIndex;
        console.log(data.points[0].data.label)
        parent.window.document.getElementById('form1:selectedVarInput').value = data.points[0].data.label[pointIndex];
        parent.window.plotFeature();
    });
  }
");
  return(p)
}



getColor <- function(pValue, log2fc, pval.thresh, log2fcThreshold) {
  pValueThreshold <- pval.thresh# Replace with the actual way to access this value in R
  
  if (pValue < pValueThreshold && abs(log2fc) > log2fcThreshold) {
    if (log2fc > 0) {
      return('red') # Interpolate red for positive log2fc
    } else {
      return('blue') # Interpolate blue for negative log2fc
    }
  } else {
    return('grey') # Non-significant
  }
}

getColorForPValue <- function(val, pval.thresh) {
  if (abs(val) >= pval.thresh) {
    return('grey') # Non-significant
  } else {
    return('blue') # Significant (simplified example)
  }
}

getSizeForPValue <- function(val, pval.thresh) {
  if (abs(val) >= pval.thresh) {
    return(5) # Non-significant
  } else {
    return(10) # Significant (simplified example)
  }
}

PlotCompRes <- function(mbSetObj = NA, type = "", imgName = "") {
  library(ggplot2)
  library(Cairo)  # For high-quality image output
  
  # Process the data similar to the original function
  mbSetObj <- .get.mbSetObj(mbSetObj)  # Assuming this is a function defined elsewhere
  fileName <- paste0(imgName, ".png");
  if (type %in% c("univ")) {
    resTable <- mbSetObj$analSet$univar$resTable
    params <- mbSetObj$paramSet$univar
    mbSetObj$imgSet$univar.plot <- fileName;
  } else if (type %in% c("metagenome")) {
    resTable <- mbSetObj$analSet$metagenoseq$resTable
    params <- mbSetObj$paramSet$metagenoseq
    mbSetObj$imgSet$metagenoseq.plot <- fileName;
  } else { 
    resTable <- mbSetObj$analSet$rnaseq$resTable
    params <- mbSetObj$paramSet$rnaseq
    mbSetObj$imgSet$rnaseq.plot <- fileName;
  }
  
  p.lvl <- params$p.lvl
  fc.thresh <- params$fc.thresh
  
  resTable$id <- rownames(resTable)
  raw_data <- resTable
  
  # Define color and size mapping based on your getColor and getSizeForPValue functions
  raw_data$color <- mapply(getColor, raw_data$FDR, raw_data$log2FC, MoreArgs = list(p.lvl, fc.thresh))
  raw_data$size <- mapply(getSizeForPValue, raw_data$FDR, MoreArgs = list(p.lvl))

  # Identify top 10 features with lowest p-values for labeling
  raw_data_sorted <- raw_data[order(raw_data$Pvalues), ]
  top10_features <- raw_data_sorted[1:min(10, nrow(raw_data_sorted)), ]

  # Create the ggplot object based on the type of data
  if ("log2FC" %in% names(raw_data)) {
    p <- ggplot(raw_data, aes(x = log2FC, y = -log10(Pvalues), color = color, size = size)) +
      geom_point(alpha = 0.6) +
      scale_size_continuous(range = c(1, 10)) +
      scale_color_identity() +
      labs(x = "log2FC", y = "-log10(P-value)") +
      theme_minimal() +
      theme(axis.title = element_text(size = 14),
            axis.text = element_text(size = 12)) +
      ggrepel::geom_text_repel(data = top10_features,
                               aes(x = log2FC, y = -log10(Pvalues), label = id),
                               size = 4,
                               box.padding = 0.5,
                               point.padding = 0.3,
                               segment.size = 0.3,
                               segment.color = "grey50",
                               max.overlaps = 15,
                               min.segment.length = 0,
                               inherit.aes = FALSE)
  } else {
    p <- ggplot(raw_data, aes(x = seq_along(id), y = -log10(FDR), color = color, size = size)) +
      geom_point(alpha = 0.6) +
      scale_size_continuous(range = c(1, 10)) +
      scale_color_identity() +
      labs(x = "Feature Index", y = "-log10(FDR)") +
      theme_minimal() +
      theme(axis.title = element_text(size = 14),
            axis.text = element_text(size = 12)) +
      ggrepel::geom_text_repel(data = top10_features,
                               aes(x = match(id, raw_data$id), y = -log10(FDR), label = id),
                               size = 4,
                               box.padding = 0.5,
                               point.padding = 0.3,
                               segment.size = 0.3,
                               segment.color = "grey50",
                               max.overlaps = 15,
                               min.segment.length = 0,
                               inherit.aes = FALSE)
  }
  
  # Save the plot using Cairo for high quality output
  if (fileName != "") {
    Cairo::Cairo(file = fileName, unit = "in", dpi = 96, width = 13.9, height = 11.1, type = "png", bg = "white")
    print(p)
    dev.off()
  } else {
    print(p)
  }
  .set.mbSetObj(mbSetObj)
  return(mbSetObj)
}


#univ/metagenome/rnaseq/lefse/maaslin/list/global
SetKeggProjectionType <- function(mbSetObj=NA, type){
    mbSetObj <- .get.mbSetObj(mbSetObj);
    mbSetObj$paramSet$koProj.type <- type;
    return(.set.mbSetObj(mbSetObj));
}

SetKEGGNetVisOpt <- function(mbSetObj, nm){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  mbSetObj$analSet$keggnet$background <- nm;
  return(.set.mbSetObj(mbSetObj));
}

# Whole numbers, allowing for the floating-point error of our own computing (3.0000000000000004 after a sum).
.is.whole <- function(dat){
  !any(abs(dat - round(dat)) > 1e-8, na.rm = TRUE)
}

# The table as uploaded: values are never rounded, scaled or truncated, whether the table holds counts, relative abundances
# or RPK, and whether or not it was uploaded as Normalized data. Only whole numbers are rounded, which clears the
# floating-point error of our own computing and changes no value. mbSetObj is kept for the callers.
.counts.or.as.uploaded <- function(mbSetObj, dat){
  dat <- as.matrix(dat);
  if(.is.whole(dat)) round(dat) else dat
}

.counts.only.msg <- function(method){
  paste0(method, " models read counts, and this table was uploaded as Normalized data. ",
         "Use the Wilcoxon rank-sum (non-parametric) test, the t-test or LinDA instead.")
}

# LEfSe scales every sample to a total of one million before the LDA, and the LDA score cutoff
# (2 by default) is set on that scale. A normalized upload (relative abundances sum to 1 or 100)
# is put on the same scale for the LDA score; the Kruskal-Wallis test reads the values as uploaded.
# Returns the per-sample factor, or NULL when the values are counts or are not abundances.
.lefse.lda.scale <- function(mbSetObj, dat3t){
  if(!.is.normalized.input(mbSetObj)) return(NULL);
  m <- as.matrix(dat3t);
  if(any(!is.finite(m)) || any(m < 0)) return(NULL);
  lib <- rowSums(m);
  if(any(lib <= 0)) return(NULL);
  1e6 / lib
}

# LinDA reads a table uploaded as Normalized data as proportions (its type = "proportion"): a pseudo-count
# of 0.5 swamps values below 1, and the library-size cut of 1 drops samples whose fractions sum to 0.9999.
.linda.input <- function(mbSetObj){
  if(.is.normalized.input(.get.mbSetObj(mbSetObj))) list(type = "proportion", lib.cut = 0) else list(type = "count", lib.cut = 1)
}
