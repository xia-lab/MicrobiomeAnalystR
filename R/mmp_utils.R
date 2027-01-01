##############################################################
## R script for MicrobiomeAnalyst
## Description: Functions for microbiome metabolomics analysis
## Author: Jeff Xia, jeff.xia@mcgill.ca
################################################################



#####################################################
#############processing functions####################
#####################################################

#'Apply or remove AutoScale on normalized MMP data
#'@description Reads from data.norm.orig (immutable normalized copy),
#'applies or skips AutoScale, updates data.norm and data.proc for integration.
#'See MMP DATA FLOW NOTE in general_proc.R PerformNormalization.
#'@param mbSetObj Input the name of the mbSetObj
#'@param applyAutoScale Character "true" or "false"
#'@return mbSetObj
ApplyAutoScale <- function(mbSetObj, applyAutoScale = "true"){

  mbSetObj <- .get.mbSetObj(mbSetObj);

  # On first call, snapshot data.proc as data.norm.orig so we have an immutable source to revert to
  if(is.null(current.proc$mic$data.norm.orig) && !is.null(current.proc$mic$data.proc)){
    current.proc$mic$data.norm.orig <<- current.proc$mic$data.proc
  }
  if(is.null(current.proc$met$data.norm.orig) && !is.null(current.proc$met$data.proc)){
    current.proc$met$data.norm.orig <<- current.proc$met$data.proc
  }

  if(!is.null(current.proc$mic$data.norm.orig)){
    if(applyAutoScale == "true"){
      current.proc$mic$data.norm <<- t(AutoScale(t(current.proc$mic$data.norm.orig)))
    } else {
      current.proc$mic$data.norm <<- current.proc$mic$data.norm.orig
    }
    current.proc$mic$data.proc <<- current.proc$mic$data.norm
  }

  if(!is.null(current.proc$met$data.norm.orig)){
    if(applyAutoScale == "true"){
      current.proc$met$data.norm <<- t(AutoScale(t(current.proc$met$data.norm.orig)))
    } else {
      current.proc$met$data.norm <<- current.proc$met$data.norm.orig
    }
    current.proc$met$data.proc <<- current.proc$met$data.norm
  }

  return(.set.mbSetObj(mbSetObj));
}

CreateMMPFakeFile <- function(mbSetObj,isNormalized="true",isNormalizedMet="true",module.type){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  
  if(isNormalized=="false" & isNormalizedMet=="false"){
    
    AddErrMsg("Please make sure your data has been normalized properly!");
    return(0)
    
  }
  current.msg <<- ""
  
  if(isNormalized=="true"){
    
    mbSetObj$dataSet$filt.data <- mbSetObj$dataSet$data.orig
    mbSetObj$dataSet$filt.msg <- "No data filtering has been performed for microbiome data since it has been transformed."
    
    mbSetObj$dataSet$norm.phyobj <- mbSetObj$dataSet$proc.phyobj
    mbSetObj$dataSet$norm.msg <- "No normalization has been performed for microbiome data since it has been transformed."
    
    #make hierarchies
    
    ranks <- c(GetMetaTaxaInfo(mbSetObj), "OTU")
    ranks <- unique(ranks)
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
    
    shadow_save(data.list,"prescale.phyobj.qs")
    current.proc$mic$data.proc<<- data.list$count_tables[["OTU"]]
    
    saveDataQs(data.list, "phyloseq_prenorm_objs.qs",module.type, mbSetObj$dataSet$name);  
    saveDataQs(data.list, "phyloseq_objs.qs",module.type, mbSetObj$dataSet$name);  
    
  }
  
  if(isNormalizedMet=="true"){
    
    mbSetObj$dataSet$metabolomics$filt.data <- mbSetObj$dataSet$metabolomics$norm.data <- mbSetObj$dataSet$metabolomics$data.orig; ## feature in row and sample in column
    
    shadow_save( mbSetObj$dataSet$metabolomics$norm.data, file="metabo.complete.norm.qs");
    
    current.proc$met$data.proc<<-mbSetObj$dataSet$metabolomics$data.orig
    
    mbSetObj$dataSet$metabolomics$norm.msg <- "No normalization has been performed for metabolomics data since it has been transformed."
    
  }
  
  mbSetObj$dataSet$sample_data$sample_id <- rownames(mbSetObj$dataSet$sample_data);
  return(.set.mbSetObj(mbSetObj));
}

#####################################################
#############differential analysis###################
#####################################################
#'Perform differential analysis
#'@description This functions performs alpha diversity.
#'@param mbSetObj Input the name of the mbSetObj.
#'@param taxalvl Character, input taxonomy level
#'@param metadata Character, input the name of the experimental factor
#'to group the samples.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export

PerformDEAnalyse<- function(mbSetObj, taxalvl="Genus",netType="gem",overlay,initDE=1,
                            analysisVar="CLASS",adjustedVar,alg="limma",plvl=0.05, fc.lvl=1, selected="NA",nonpar=FALSE){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  
  require(dplyr)
  if(!exists("phyloseq_objs")){
    phyloseq_objs <- ov_qs_read("phyloseq_objs.qs")
  }
  
  plvl<<-plvl
  analysisVar<<-analysisVar
  alg<<-alg
  metdat <- mbSetObj$dataSet$metabolomics$norm.data
  sample_data <-  mbSetObj$dataSet$sample_data
  sample_type <- mbSetObj$dataSet$meta_info
  
  metdat.de <- performLimma(metdat,sample_data,sample_type,analysisVar)
  
  if(initDE=="1"){
    phyloseq_objs[["res_deAnal"]] <- vector("list",length=length(phyloseq_objs$count_tables))
    names( phyloseq_objs[["res_deAnal"]]) <- names( phyloseq_objs$count_tables)
    
    micdat <- phyloseq_objs$count_tables
    micdat.de <- lapply(micdat,function(x) performLimma(x,sample_data,sample_type,analysisVar))
    predres.met <- ov_qs_read(paste0("m2m_pred_",predDB,".qs"))
    predres.met <- lapply(predres.met,function(x) return(x$fun_prediction_met))
    predDE<- vector("list",length=length(predres.met))
    pred.dat<- vector("list",length=length(predres.met))
    if(netType=="gem" & overlay =="true"){
      if(!(file.exists(paste0("m2m_pred_",predDB,".qs")))){
        
        AddErrMsg("Cannot import the prediction result!")
      }else{
        
        for(i in 1:length( predres.met)){
          taxalvl2<- names( predres.met)[i]
          m2m_pred <-  predres.met[[taxalvl2]]
          m2m_pred <- lapply(m2m_pred,function(x) reshape2::melt(x) )
          m2m_for_de <- mapply(`[<-`, m2m_pred, 'sample', value = names(m2m_pred), SIMPLIFY = FALSE)
          m2m_for_de <- do.call(rbind,m2m_for_de)
          rownames(m2m_for_de) <- NULL
          m2m_for_de$pair <- apply(m2m_for_de[,1:2],1,function(x) paste(x,collapse = ";;"))
          tokeep <- aggregate(m2m_for_de$value,list(m2m_for_de$pair),sum) %>% filter(x!=0)
          m2m_for_de <- m2m_for_de %>% filter(pair %in% tokeep$Group.1)
          m2m_pair_dat <- reshape2::dcast(m2m_for_de,pair~sample,value.var = "value")
          pred.dat[[taxalvl2]] <- m2m_pair_dat
          #shadow_save(list(m2m_for_de=m2m_for_de,m2m_pair_dat=m2m_pair_dat),"m2m_pair_pred.qs")
          rownames(m2m_pair_dat) <- m2m_pair_dat$pair
          m2m_pair_dat$pair <- NULL
          m2m_pair_de <- performLimma(m2m_pair_dat,sample_data,sample_type,analysisVar)
          m2m_pair_de$mic <- m2m_for_de$Var1[match(rownames(m2m_pair_de),m2m_for_de$pair)]
          m2m_pair_de$met <- m2m_for_de$Var2[match(rownames(m2m_pair_de),m2m_for_de$pair)]
          predDE[[taxalvl2]]<-m2m_pair_de
          
        }
        
        shadow_save(list(pred.dat=pred.dat,predDE=predDE),"m2m_pair_de.qs")
      }
      
    }else if(netType=="kegg"){
      
    }
    
    
  }else{
    
    micdat <- phyloseq_objs$count_tables[[taxalvl]]
    micdat.de <- performLimma(micdat,sample_data,sample_type,analysisVar)
    
    if(netType=="gem" & overlay =="true" &  taxalvl != "OTU"){
      if(!(file.exists(paste0(tolower(taxalvl),"_metabolite_pred_pair.qs")))){
        
        AddErrMsg("Cannot import the prediction result!")
      }else{
        m2m_pred <- ov_qs_read(paste0(tolower(taxalvl),"_metabolite_pred_pair.qs"))
        m2m_pred <- lapply(m2m_pred,function(x) reshape2::melt(x) )
        m2m_for_de <- mapply(`[<-`, m2m_pred, 'sample', value = names(m2m_pred), SIMPLIFY = FALSE)
        m2m_for_de <- do.call(rbind,m2m_for_de)
        rownames(m2m_for_de) <- NULL
        m2m_for_de$pair <- apply(m2m_for_de[,1:2],1,function(x) paste(x,collapse = ";;"))
        tokeep <- aggregate(m2m_for_de$value,list(m2m_for_de$pair),sum) %>% filter(x!=0)
        m2m_for_de <- m2m_for_de %>% filter(pair %in% tokeep$Group.1)
        m2m_pair_dat <- reshape2::dcast(m2m_for_de,pair~sample,value.var = "value")
        shadow_save(list(m2m_for_de=m2m_for_de,m2m_pair_dat=m2m_pair_dat),"m2m_pair_pred.qs")
        rownames(m2m_pair_dat) <- m2m_pair_dat$pair
        m2m_pair_dat$pair <- NULL
        m2m_pair_de <- performLimma(m2m_pair_dat,sample_data,sample_type,analysisVar)
        m2m_pair_de$mic <- m2m_for_de$Var1[match(rownames(m2m_pair_de),m2m_for_de$pair)]
        m2m_pair_de$met <- m2m_for_de$Var2[match(rownames(m2m_pair_de),m2m_for_de$pair)]
        
        mbSetObj$analSet$m2m_pair_de <- m2m_pair_de
        shadow_save(m2m_pair_de,"m2m_pair_de.qs")
      }
      
    }
  }
  #fast.write(micdat.de, file=paste0(taxalvl,adjustedVar,"_",alg,"_Res.csv"));
  fast.write(metdat.de, file=paste0("metabolite",'_',analysisVar,"_",alg,"_Res.csv"));
  
  phyloseq_objs$res_deAnal <- micdat.de
  mbSetObj$dataSet$metabolomics$res_deAnal <- metdat.de
  shadow_save(phyloseq_objs,"phyloseq_objs.qs")
  return(.set.mbSetObj(mbSetObj))
}


PerformPairDEAnalyse <- function(mbSetObj, taxalvl, analysisVar,alg="limma",plvl=1, selected="NA",nonpar=FALSE){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  require(dplyr)
  if(!exists("phyloseq_objs")){
    phyloseq_objs <- ov_qs_read("phyloseq_objs.qs")
  }
  
  if(taxalvl=="null" | is.null(taxalvl)){
    if(!is.null(current.proc$taxalvl)){

      taxalvl = current.proc$taxalvl
    }else{
      taxalvl=names(phyloseq_objs$count_tables)[length(phyloseq_objs$count_tables)-1]
    }
    
  }
  
  analysisVar <- current.proc$meta_para$analysis.var
  
  #if(analysisVar=="null" | is.null(analysisVar)){
  # analysisVar = names(current.proc$sample)[1]
  # }
  sample_data <-  mbSetObj$dataSet$sample_data
  sample_type <- mbSetObj$dataSet$meta_info
  
  #tempnm <- paste0(analysisVar,"_",alg)
  predDB<- current.proc$predDB
  if(micDataType=="ko"){
    AddErrMsg("Prediction is supportive for KO abundance table! Please check your data type")
  }else{
    
    if(!(file.exists(paste0("m2m_pred_",predDB,".qs")))){
      
      AddErrMsg("Cannot import the prediction result!")
    }else{
      if(taxalvl=="all"){
        predres.met <- ov_qs_read(paste0("m2m_pred_",predDB,".qs"))
        predres.met <- lapply(predres.met,function(x) return(x$fun_prediction_met))
        
        predDE<- vector("list",length=length(predres.met))
        pred.dat<- vector("list",length=length(predres.met))
        names(predDE) <- names(pred.dat) <- names(predres.met)
        for(tax in names( predres.met)){
          m2m_pred <-  predres.met[[tax]]
          m2m_pred <- lapply(m2m_pred,function(x) reshape2::melt(x) )
          m2m_for_de <- mapply(`[<-`, m2m_pred, 'sample', value = names(m2m_pred), SIMPLIFY = FALSE)
          m2m_for_de <- do.call(rbind,m2m_for_de)
          rownames(m2m_for_de) <- NULL
          m2m_for_de$pair <- apply(m2m_for_de[,1:2],1,function(x) paste(x,collapse = ";;"))
          tokeep <- aggregate(m2m_for_de$value,list(m2m_for_de$pair),sum) %>% filter(x!=0)
          m2m_for_de <- m2m_for_de %>% filter(pair %in% tokeep$Group.1)
          m2m_pair_dat <- reshape2::dcast(m2m_for_de,pair~sample,value.var = "value")
          # m2m_pair_dat[,-1] <- t(apply(m2m_pair_dat[,-1],1,function(x) ReScale(x,0,1)))
          pred.dat[[tax]] <- m2m_pair_dat
          rownames(m2m_pair_dat) <- m2m_pair_dat$pair
          m2m_pair_dat$pair <- NULL
          m2m_pair_de <- performLimma(m2m_pair_dat,sample_data,sample_type,analysisVar)
          m2m_pair_de$mic <- m2m_for_de$Var1[match(rownames(m2m_pair_de),m2m_for_de$pair)]
          m2m_pair_de$met <- m2m_for_de$Var2[match(rownames(m2m_pair_de),m2m_for_de$pair)]
          predDE[[tax]]<-m2m_pair_de
          
        }
        m2m_pair_de <- list()
        m2m_pair_de$pred.dat <- pred.dat
        m2m_pair_de$predDE <- predDE
        shadow_save(m2m_pair_de,"m2m_pair_de.qs")
        
        
      }else{
        if(!exists("predres",current.proc)){
          predres.met <- ov_qs_read(paste0("m2m_pred_",predDB,".qs"))
          m2m_pred <- predres.met[[taxalvl]]$fun_prediction_met
        }else{
          m2m_pred <- current.proc$predres$fun_prediction_met
        }
        m2m_pred <- lapply(m2m_pred,function(x) reshape2::melt(x) )
        m2m_for_de <- mapply(`[<-`, m2m_pred, 'sample', value = names(m2m_pred), SIMPLIFY = FALSE)
        m2m_for_de <- do.call(rbind,m2m_for_de)
        rownames(m2m_for_de) <- NULL
        m2m_for_de$pair <- apply(m2m_for_de[,1:2],1,function(x) paste(x,collapse = ";;"))
        tokeep <- aggregate(m2m_for_de$value,list(m2m_for_de$pair),sum) %>% filter(x!=0)
        m2m_for_de <- m2m_for_de %>% filter(pair %in% tokeep$Group.1)
        m2m_pair_dat <- reshape2::dcast(m2m_for_de,pair~sample,value.var = "value")
        # m2m_pair_dat[,-1] <- t(apply(m2m_pair_dat[,-1],1,function(x) ReScale(x,0,1)))
        pred.dat <- m2m_pair_dat
        rownames(m2m_pair_dat) <- m2m_pair_dat$pair
        m2m_pair_dat$pair <- NULL
        m2m_pair_de <- performLimma(m2m_pair_dat,sample_data,sample_type,analysisVar)
        m2m_pair_de$mic <- m2m_for_de$Var1[match(rownames(m2m_pair_de),m2m_for_de$pair)]
        m2m_pair_de$met <- m2m_for_de$Var2[match(rownames(m2m_pair_de),m2m_for_de$pair)]
        current.proc$pred.dat <<- pred.dat
        current.proc$predDE <<- m2m_pair_de 
        fast.write(m2m_pair_de, file=paste0("prediction_differential.csv"));
      }
      
    }
    
  }
  
  return(.set.mbSetObj(mbSetObj))
  
}

resMsg <<- "";

CompareMic <- function(mbSetObj, taxalvl,initDE=1,
                       analysis.var,comp = NULL,ref = NULL,block = "NA",
                       alg="maaslin",plvl=0.05, 
                       is.norm=FALSE,selected="NA",nonpar=FALSE){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  current.proc$mic$alg<<-alg
  current.proc$mic$plvl<<-plvl
  sample_data <-  data.frame(mbSetObj$dataSet$sample_data)
  sample_type <- mbSetObj$dataSet$meta_info
  meta_type <- mbSetObj$dataSet$meta.types

  # Fail early (with the real cause) when the requested grouping factor or its two
  # comparison groups are absent from the loaded metadata — e.g. stale group
  # selections carried over from a previously-loaded dataset. Without this the
  # maaslin model silently runs on zero samples and returns an empty result table.
  grp.vec <- tryCatch(as.character(sample_data[[analysis.var]]), error = function(e) NULL)
  if (is.null(grp.vec)) {
    AddErrMsg(paste0("Grouping factor '", analysis.var, "' is not a metadata column (available: ",
                     paste(setdiff(colnames(sample_data), "sample_id"), collapse = ", "),
                     "). Re-select the experimental factor."));
    return(0);
  }
  if (sum(grp.vec %in% c(comp, ref)) == 0) {
    AddErrMsg(paste0("No samples match the selected groups '", comp, "' / '", ref,
                     "' for factor '", analysis.var, "'. Available groups: ",
                     paste(unique(grp.vec), collapse = ", "),
                     ". Re-select the two groups to compare."));
    return(0);
  }

  if (!exists('adj.vec')) {
    adj.bool = F;
  } else {
    if (length(adj.vec) > 0) {
        if(length(adj.vec)==1){
            if(adj.vec == ""){
                adj.bool = F;
            } else {
                adj.bool = T;
            }
        } else {
           adj.bool = T;
        }      
    } else {
      adj.bool = F;
    }
  }
  adj.vars <- adj.vec;
  
  
  meta.nms <- colnames(sample_data)
    library(dplyr)
  input.meta <-sample_data@.Data %>% as.data.frame()
  colnames(input.meta) <- meta.nms
  rownames(input.meta) <- input.meta$sample_id
  
  if(adj.bool){
    fixed.effects <- c(analysis.var, adj.vars)
    fixed.types <- meta_type[names(meta_type) %in% fixed.effects]
    fixed.types <- fixed.types[match(fixed.effects, names(fixed.types))]
  } else { # to do still
    fixed.effects <- analysis.var
    fixed.types <- meta_type[names(meta_type) == analysis.var]
  }
  
  analysis.type <- fixed.types[fixed.effects == analysis.var]
  disc.effects <- fixed.effects[fixed.types == "disc"]
  
  # build refs vector (may need to add for blocking too)
  if(length(disc.effects) > 0){
    if(analysis.type == "disc"){
      refs <- paste0(analysis.var, ",", ref)
      if(length(disc.effects) > 1){
        for(i in c(2:length(disc.effects))){
          ref.temp <- paste0(disc.effects[i], ",", levels(unlist(c(input.meta[,disc.effects[i]])))[1])
          refs <- c(refs, ref.temp)
        }
      }
    } else {
      refs <- c()
      if(length(disc.effects) > 1){
        for(i in c(1:length(disc.effects))){
          ref.temp <- paste0(disc.effects[i], ",", levels(unlist(c(input.meta[,disc.effects[i]])))[1])
          refs <- c(refs, ref.temp)
        }
      }
    }
  }
  
  # MaAslin does not require samples or orders to exactly match - it takes care of this
  # set normalized/transformation parameters
  if(is.norm == "false"){
    phyloseq_objs <- ov_qs_read("phyloseq_prenorm_objs.qs")
    norm.method = "TSS"
    trans.method = "LOG"
  } else {
    phyloseq_objs <- ov_qs_read("phyloseq_objs.qs")
    norm.method = "NONE"
    trans.method = "NONE"
  }
  
  current.proc$meta_para<<-list(analysis.var=analysis.var,sample_data=sample_data,
                                sample_type=sample_type, input.meta=input.meta,
                                fixed.effects=fixed.effects,analysis.type=analysis.type,
                                disc.effects=disc.effects,comp=comp,ref=ref,refs=refs,block=block,
                                norm.method=norm.method,trans.method =trans.method)
  
  if(micDataType=="ko"){
    micdat <- phyloseq_objs$count_tables[["OTU"]]
    micdat.de <- doMaAslin(micdat,plvl)
  }else{
    if(initDE=="1"|taxalvl=="all"){
      micdat <- phyloseq_objs$count_tables
      micdat.de <- lapply(micdat,function(x) doMaAslin(x,plvl))
    }else{
      micdat <- phyloseq_objs$count_tables[[taxalvl]]
      micdat.de <- doMaAslin(micdat,plvl)
    }
    
  } 
  return(micdat.de) 
}



CompareMet <- function(mbSetObj, analysisVar,alg="limma",plvl=0.05,ref, compr, selected="NA",nonpar=FALSE){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  # current.proc$sample<<-data.frame(mbSetObj$dataSet$sample_data)
  require(dplyr)

  if(analysisVar=="null" | is.null(analysisVar)){
    analysisVar = names(current.proc$meta_para$sample_data)[1]
  }
  current.proc$met$plvl<<-plvl
  current.proc$met$alg<<-alg
 
  # Coerce the phyloseq sample_data (S4) to a plain data.frame BEFORE subsetting:
  # subsetting the S4 object to zero rows throws a cryptic phyloseq validity error
  # ("Sample Data must have non-zero dimensions"). Instead, fail early with a clear
  # message naming the real cause (a factor or group labels that are not present in
  # the loaded metadata — e.g. stale group selections from a previous dataset).
  sample_data <- data.frame(mbSetObj$dataSet$sample_data, check.names = FALSE, stringsAsFactors = FALSE)
  if(!analysisVar %in% colnames(sample_data)){
    AddErrMsg(paste0("Grouping factor '", analysisVar, "' is not a metadata column (available: ",
                     paste(setdiff(colnames(sample_data), "sample_id"), collapse = ", "),
                     "). Re-select the experimental factor."));
    return(0);
  }
  grp.levels <- unique(as.character(sample_data[[analysisVar]]));
  sample_data <- sample_data[sample_data[[analysisVar]] %in% c(ref,compr), , drop = FALSE]
  if(nrow(sample_data) == 0){
    AddErrMsg(paste0("No samples match the selected groups '", ref, "' / '", compr,
                     "' for factor '", analysisVar, "'. Available groups: ",
                     paste(grp.levels, collapse = ", "),
                     ". Re-select the two groups to compare."));
    return(0);
  }
  sample_type <- mbSetObj$dataSet$meta_info
  metdat <- if(!is.null(current.proc$met$data.norm)) current.proc$met$data.norm else current.proc$met$data.proc
  # Use sample_id column if available, otherwise use rownames
  samp.ids <- if(!is.null(sample_data$sample_id)) sample_data$sample_id else rownames(sample_data)
  metdat <- metdat[, colnames(metdat) %in% samp.ids, drop=FALSE]
  metdat.de <- performLimma(metdat,sample_data,sample_type,analysisVar)

  fast.write(metdat.de, file="limma_output.csv");
  # The UI cutoff field is labelled "Adjusted p-value cutoff" — sig uses FDR,
  # not raw P_value. Sort sig-first so positional highlighting matches.
  sig_mask <- !is.na(metdat.de$FDR) & metdat.de$FDR < plvl
  ord.inx <- order(!sig_mask, metdat.de$P_value)
  metdat.de <- metdat.de[ord.inx, , drop=FALSE]
  current.proc$met$res_deAnal <<- metdat.de
  mbSetObj$dataSet$metabolomics$resTable <- metdat.de
  # Keep the contrast with the result table: current.proc is not carried into the
  # report session, so this is the only record of which groups were compared.
  mbSetObj$dataSet$metabolomics$meta <- analysisVar
  mbSetObj$dataSet$metabolomics$comp <- compr
  mbSetObj$dataSet$metabolomics$ref <- ref
  sigfeat <- rownames(metdat.de)[seq_len(sum(sig_mask))];
  sig.count <- length(sigfeat);
  if(sig.count == 0){
    current.msg <<- "No significant metabolomic features were identified using the given p value cutoff.";
  }else{
    if(metDataType=="peak"){
      current.msg <<-  paste(sig.count, "significant peaks were identified!");
    }else{
      current.msg <<- paste(sig.count, "significant metabolites were identified!");
    }
    
  }

  mbSetObj$dataSet$metabolomics$sigfeat <- sigfeat
  mbSetObj$dataSet$metabolomics$sig.count <- sig.count
  current.proc$met$sigfeat <<- sigfeat 
  resMsg<<- paste(resMsg,current.msg) 
  return(.set.mbSetObj(mbSetObj))
  
}


performLimma <-function(data,sample_data,sample_type,analysisVar){
  require(limma);
  covariates <- data.frame(sample_data)
  if(is.null(covariates$sample_id)){
    covariates$sample_id <- rownames(covariates)
  }
  
  sample_type <- lapply(sample_type, function(x) return(x[x]))
  
  for(i in 1:(ncol(covariates)-1)){ # ensure all columns are the right type
    if(names(covariates)[i] %in% names(sample_type[["disc.inx"]])){
      covariates[,i] <- covariates[,i] %>% make.names() %>% factor()
    } else {
      covariates[,i] <- covariates[,i] %>% as.character() %>% as.numeric()
    }
  }
  
  covariates <- data.frame(covariates[,-ncol(covariates),drop=F])
  
  if(!exists('adj.vec')){
    adj.bool = F;
  }else{
    if(length(adj.vec) > 0){
      adj.bool = T;
      adj.vars <- adj.vec;
      if(length(adj.vec) == 1){
        if(adj.vec == ""){
            adj.bool = F;
        }
      }
    }else{
      adj.bool = F;
    }
  }
  
  feature_table = as.matrix(data[,which(colnames(data) %in% rownames(covariates))])
  covariates <- covariates[match(colnames(feature_table), rownames(covariates)),,drop=F]
  analysis.var <- analysisVar
  analysis.type <- ifelse(analysis.var %in% names(sample_type[["disc.inx"]]),"disc","count")
  if(adj.bool){
    vars <- c(analysis.var, adj.vars)
  }else{
    vars <- analysis.var
  }
  if(analysis.type == "disc"){
    covariates[, analysis.var] <- covariates[, analysis.var] %>% make.names() %>% factor();
    grp.nms <- unique(c(current.proc$meta_para$comp,current.proc$meta_para$ref,levels(covariates[, analysis.var])))
    design <- model.matrix(formula(paste0("~ 0", paste0(" + ", vars, collapse = ""))), data =covariates );
    if(adj.bool){
      
      nms=sapply(seq(adj.vars), function(x) nms= levels(covariates[,adj.vars[x]])[-1])
      nms=sapply(seq(adj.vars), function(x) {
        if(!(is.null(levels(covariates[,adj.vars[x]])))){
          return(levels(covariates[,adj.vars[x]])[-1])
        }else{
          return(adj.vars[x])
        }
      })
      colnames(design) = c(grp.nms[order(grp.nms)],unlist(nms))
    }else{
      colnames(design) =  grp.nms[order(grp.nms)];
    }

    inx = 0;
    myargs <- list();
    for(m in 1:(length(grp.nms)-1)){
      for(n in (m+1):length(grp.nms)){
        inx <- inx + 1;
        myargs[[inx]] <- paste(grp.nms[m], "-", grp.nms[n], sep="")
      }
    }
    
    myargs[["levels"]] <- design;
    
    contrast.matrix <- do.call(ContrastsForGroups, myargs);
    fit <- lmFit(feature_table, design)
    fit <- contrasts.fit(fit, contrast.matrix);
    fit <- eBayes(fit);
    if(length(levels( covariates[, analysis.var]))==2){
      topFeatures <- topTable(fit, number = Inf);
      res = data.frame( P_value=signif(topFeatures[,"P.Value"] , digits = 3), 
                        FDR=signif(topFeatures[,"adj.P.Val"], digits = 3),
                        T.Stats=signif(topFeatures[,"t"], digits = 3),
                        Log2FC=signif(topFeatures[,"logFC"], digits = 3))
      rownames(res) <- rownames(topFeatures);

    }else{
      
      res <- data.frame(P_value=signif(fit$p.value[,1],digits = 3),
                        FDR=signif(p.adjust(fit$p.value[,1],"fdr"),digits = 3),
                        T.Stats=signif(fit$t[,1],digits = 3),
                        F.Stats=signif(fit$F,digits = 3),
                        F.Pval=signif(fit$F.p.value,digits = 3))
      rownames(res) <- rownames(fit$p.value);
      
    }
    
  } else {

    covariates[, analysis.var] <- covariates[, analysis.var] %>% as.numeric();
    design <- model.matrix(formula(paste0("~ 0", paste0(" + ", vars, collapse = ""))), data = covariates);

    # Ensure design matrix has column names (critical for limma)
    if(is.null(colnames(design)) || any(colnames(design) == "")){
      if(adj.bool){
        nms=sapply(seq(adj.vars), function(x) {
          if(!(is.null(levels(covariates[,adj.vars[x]])))){
            return(levels(covariates[,adj.vars[x]])[-1])
          }else{
            return(adj.vars[x])
          }
        })
        colnames(design) = c(analysis.var, unlist(nms))
      }else{
        colnames(design) = vars
      }
    }

    fit <- eBayes(lmFit(feature_table, design));
    rest <- topTable(fit, number = Inf, coef = analysis.var);
    # Strip the "ID" column newer limma topTable prepends when rownames(fit)
    # is non-null. Without this, the rename below targets the wrong column
    # and downstream abs(logfc.mat) crashes with "non-numeric-alike
    # variable(s) in data frame: ID".
    if (!is.null(rest$ID)) { rownames(rest) <- rest$ID; rest$ID <- NULL; }
    colnames(rest)[1] <- analysis.var;
    ### get results with no adjustment
    # design <- model.matrix(formula(paste0("~ 0", paste0(" + ", analysis.var, collapse = ""))), data = covariates);
    # fit <- eBayes(lmFit(feature_table, design));
    # topFeatures <- topTable(efit, number = Inf, adjust.method = "fdr");
  }
  if(length(which(duplicated(rownames(fit$p.value))))>0){
    current.msg<<-"Duplicate features names are not allowed! Please double check your input!"
    return()
  }else{
    rownames(fit$p.value[order(fit$p.value),,drop=F])
  } 

  res <- na.omit(res)
  res <- res[order(res[,2], decreasing=FALSE),]
  res[res == "NaN"] = 1
  return(res)
  
}


doMaAslin <- function(input.data,thresh = 0.05,adj.bool=F){
  
  require(dplyr);
  require(R.utils);
  if(.on.public.web){
    # make this lazy load
    if(!exists(".prepare.maaslin2")){
      .load.scripts.on.demand("utils_maaslin.Rc");    
    }
  }
  thresh <- as.numeric(thresh);
  input.data <- as.data.frame(input.data)
  block <- current.proc$meta_para$block
  disc.effects <- current.proc$meta_para$disc.effects
  analysis.var <- current.proc$meta_para$analysis.var
  if(block == "NA"){
    if(length(disc.effects) > 0){ # case: discrete variables, no blocking factor
      maaslin.para<<- list(input_data = input.data, 
                           input_metadata = current.proc$meta_para$input.meta, 
                           fixed_effects =  current.proc$meta_para$fixed.effects,
                           reference = current.proc$meta_para$refs,
                           max_significance = 0.05,
                           min_abundance = 0.0,
                           min_prevalence = 0.0,
                           min_variance = 0.0,
                           normalization = current.proc$meta_para$norm.method,
                           transform = current.proc$meta_para$trans.method)
      return(1)
    } else { # case: no discrete variables, no blocking factor
      maaslin.para<<- list(input_data = input.data, 
                           fixed_effects = current.proc$meta_para$fixed.effects,
                           max_significance = 0.05,
                           min_abundance = 0.0,
                           min_prevalence = 0.0,
                           min_variance = 0.0,
                           normalization = current.proc$meta_para$norm.method,
                           transform = trans.method)
      return(1)
    }
  } else { # case: discrete variables, blocking factor (blocking factor must be discrete)
    maaslin.para <<-list(check= list(input_data = input.data[1,], 
                                     input_metadata = current.proc$meta_para$input.meta, 
                                     fixed_effects = current.proc$meta_para$fixed.effects,
                                     random_effects = block,
                                     reference =current.proc$meta_para$refs,
                                     max_significance = 0.05,
                                     min_abundance = 0.0,
                                     min_prevalence = 0.0,
                                     min_variance = 0.0,
                                     normalization = current.proc$meta_para$norm.method,
                                     transform = current.proc$meta_para$trans.method),
                         test=list(input_data = input.data, 
                                   input_metadata = current.proc$meta_para$input.meta, 
                                   fixed_effects = current.proc$meta_para$fixed.effects,
                                   random_effects = block,
                                   reference = current.proc$meta_para$refs,
                                   max_significance = 0.05,
                                   min_abundance = 0.0,
                                   min_prevalence = 0.0,
                                   min_variance = 0.0,
                                   normalization = current.proc$meta_para$norm.method,
                                   transform = current.proc$meta_para$trans.method)
    )
    return(2)
    
  }
  
}



PrepareResTable <- function(mbSetObj,micDataType,taxalvl,is.norm=F){

  mbSetObj <- .get.mbSetObj(mbSetObj);
  mbSetObj$analSet$maaslin$taxalvl <- taxalvl;
  if(micDataType=="otu"){
    if(is.null(taxalvl)|taxalvl=="null"){
      taxalvl = colnames(mbSetObj$dataSet$taxa_table)[length(colnames(mbSetObj$dataSet$taxa_table))]
    }
    
    resTab = ov_qs_read("phyloseq_objs.qs")$res_deAnal[[taxalvl]]
    sigfeat <- ov_qs_read("phyloseq_objs.qs")$sigfeat[[taxalvl]]
    fileName <- paste0(taxalvl,"_maaslin_output.csv");
  }else{
    taxalvl =="OTU"
    resTab = current.proc$mic$res_deAnal
    sigfeat <- current.proc$mic$sigfeat
    fileName <- paste0("maaslin_output.csv");
  }
  
  sig.count <- length(sigfeat);
  if(sig.count == 0){
    resMsg <<- "No significant microbiome features were identified using the given p value cutoff.";
  }else{
    resMsg <<- paste("A total of", sig.count,"significant", ifelse(taxalvl=="OTU",taxalvl,tolower(taxalvl)) , "were identified, ");
  }
  
  if(is.norm){
    phylonm <- "phyloseq_objs.qs"
  }else{
    phylonm <- "phyloseq_prenorm_objs.qs"
  }
  
  input.data = ov_qs_read(phylonm)$count_tables[[taxalvl]]
  analysis.var = current.proc$meta_para$analysis.var
  # put results in mbSetObj, learn pattern of analysis set
  
  fast.write(resTab, file = fileName);
  compMicFile<<-fileName
  
  
  # process data for individual feature boxplot
  taxrank_boxplot <- taxalvl;
  claslbl_boxplot <- as.factor(sample_data(mbSetObj$dataSet$norm.phyobj)[[analysis.var]]);
  nm_boxplot <- rownames(input.data);
  dat3t_boxplot <- as.data.frame(t(input.data),check.names=FALSE);
  colnames(dat3t_boxplot) <- nm_boxplot; 
  box_data <- dat3t_boxplot;
  box_data$class <- claslbl_boxplot;
  box_data$norm <- is.norm;
  
  
  message("Result table done")
  
  mbSetObj$analSet$multiboxdata <- box_data;
  mbSetObj$analSet$sig.count <- sig.count;
  mbSetObj$analSet$resTable <- resTab;
  mbSetObj$analSet$maaslin$resTable <- resTab;
  # Keep the contrast with the result table: current.proc is not carried into the
  # report session, so this is the only record of which groups were compared.
  mbSetObj$analSet$maaslin$meta <- analysis.var;
  mbSetObj$analSet$maaslin$comp <- current.proc$meta_para$comp;
  mbSetObj$analSet$maaslin$ref <- current.proc$meta_para$ref;

  resMsg<<- paste0(resMsg,current.msg)
  return(.set.mbSetObj(mbSetObj))
}




ProcessMaaslinRes <- function(mbSetObj,taxalvl,analysis.var,thresh){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  input.data<-maaslin.para$input_data
  res <- mbSetObj$analSet$maaslin$results
  inds <- !(res$feature %in% rownames(input.data)); 
  # filter results to get only ones related to analysis var
  res <- res[res$metadata == analysis.var, ];
  
  # make res pretty
  res$coef <- signif(res$coef, digits = 3);
  res$stderr <- signif(res$stderr, digits = 3);
  res$pval <- signif(res$pval, digits = 3);
  res$qval <- signif(res$qval, digits = 3);
  if(current.proc$meta_para$analysis.type == "disc"){
    res <- res[res$value == current.proc$meta_para$comp, ];
    rownames(res) <- res$feature;
    res <- res[ ,c("coef", "stderr", "pval", "qval")];
    colnames(res) <- c("Log2FC", "St.Error", "P_value", "FDR");
  } else {
    rownames(res) <- res$feature;
    res <- res[ ,c("coef", "stderr", "pval", "qval")];
    colnames(res) <- c("Coefficient", "St.Error", "P_value", "FDR");
  }
  
  # write out/save results (full table, before any sig-first reorder)
  fileName <-paste0(taxalvl,"_maaslin_output.csv");
  fast.write(res, file = fileName);

  plvl<- current.proc$mic$plvl

  # The UI cutoff field is labelled "Adjusted p-value cutoff" — sig must use
  # FDR, not raw P_value. Sort sig-first so the front-end's positional
  # highlight ("first sig.count rows") matches the actual FDR-sig set.
  sig_mask <- !is.na(res$FDR) & res$FDR < plvl
  ord.inx <- order(!sig_mask, res$P_value)
  res <- res[ord.inx, , drop=FALSE]

  if(micDataType=="ko"){
    current.proc$mic$res_deAnal <<- res
    current.proc$mic$sigfeat <<- rownames(res)[seq_len(sum(sig_mask))]
  }else{
    phyloseq_objs <- ov_qs_read("phyloseq_objs.qs")
    phyloseq_objs$res_deAnal[[taxalvl]] <- res
    phyloseq_objs$sigfeat[[taxalvl]] <- rownames(res)[seq_len(sum(sig_mask))]
    shadow_save(phyloseq_objs,"phyloseq_objs.qs")

  }
   mbSetObj$analSet$maaslin$taxalvl <- "OTU"
  return(.set.mbSetObj(mbSetObj))
  
}

#####################################################
##################Prediction#########################
#####################################################
#####################################################


#####lib path
# A file of the MMP reference libraries (libs/mmp/): the Microbiome pack's copy when it holds one,
# <rpath>libs/mmp/<file> otherwise. rpath is read at each call, so setResourceDir() needs no
# second variable to keep in step.
.mmp.lib.path <- function(...){
  .get.mb.lib.path(paste0("mmp/", ...));
}
  

MetaboIDmap <- function(netModel,predDB,IDtype,met.vec=NA){
  
  # met.vec <- rownames(ov_qs_read("metabo.complete.norm.qs"))
  if(inputType=="table"){
    met.vec <- rownames(current.proc$met$data.proc)
  }else{
    met.vec <- met.vec
  }

  # Resolve the requested ID type before dispatching. "na" is the interface's own
  # "--- Please specify ---" placeholder, so an unset selection (or a caller that
  # forwards it) reached none of the branches below and the function then died on
  # an undefined met.map with "object 'met.map' not found". Fall back to the ID
  # type recorded for the session at upload time, and stop cleanly if neither is
  # usable.
  known.ids <- c("name", "kegg", "hmdb");
  IDtype.req <- if(length(IDtype) == 0) NA_character_ else as.character(IDtype)[1];
  IDtype <- if(is.na(IDtype.req)) NA_character_ else tolower(IDtype.req);
  if(is.na(IDtype) || !(IDtype %in% known.ids)){
    alt <- if(exists("metIDType") && length(metIDType) > 0) tolower(as.character(metIDType)[1]) else NA_character_;
    if(!is.na(alt) && alt %in% known.ids){
      message("[MetaboIDmap] ID type '", IDtype.req, "' is not a metabolite ID type - using '", alt, "' from the current session.");
      IDtype <- alt;
    }else{
      current.msg <<- "The metabolite ID type has not been specified, so metabolite IDs cannot be mapped.";
      message("[MetaboIDmap] ", current.msg);
      if(inputType == "table"){
        return(0)
      }else{
        return(data.frame(Query = character(0), Match = character(0), stringsAsFactors = FALSE))
      }
    }
  }

  met.map <- NULL;

  if(netModel=="gem"){
    if(predDB=="agora"){
      metdb <- ov_qs_read(.mmp.lib.path("agora.met.qs"))
    }else if(predDB=="embl"){
      metdb <- ov_qs_read(.mmp.lib.path("embl.met.qs"))
    }else{
      # Unknown reference model: match nothing rather than fail on an undefined metdb
      message("[MetaboIDmap] Unknown reference database '", predDB, "' - no metabolite can be matched.");
      metdb <- character(0)
    }

    if(IDtype=="name"){
      metInfo <- ov_qs_read(.mmp.lib.path("synonymGem.qs"));
      met.map <- data.frame(Query=met.vec,Match=met.vec,stringsAsFactors = F)
      met.map$Match <-  metInfo$metID[match(tolower(met.map$Query),tolower(metInfo$Name))]
      met.map <- met.map[which(met.map$Match %in% metdb),]
      map.l <- length(unique(met.map$Match))
    }else if(IDtype=="kegg"){
      metInfo <- ov_qs_read(.mmp.lib.path("gem2kegg.qs"));
      met.map <- data.frame(Query=met.vec,Match=met.vec,stringsAsFactors = F)
      met.map$Match <-  metInfo$metID[match(met.map$Query,metInfo$KEGG)]
      met.map <- met.map[which(met.map$Match %in% metdb),]
      map.l <- length(unique(met.map$KEGG))
    }else if(IDtype=="hmdb"){
      metInfo <- ov_qs_read(.mmp.lib.path("gem2hmdb.qs"));
      met.map <- data.frame(Query=met.vec,Match=met.vec,stringsAsFactors = F)
      met.map$Match <-  metInfo$metID[match(met.map$Query,metInfo$HMDB)]
      met.map <- met.map[which(met.map$Match %in% metdb),]
      map.l <- length(unique(met.map$HMDB))
    }
  }else if(netModel=="keggNet"){
    
    if(IDtype=="name"){
      metInfo <- ov_qs_read(.mmp.lib.path("general_kegg2name.qs"));
      met.map <- data.frame(Query=met.vec,Match=met.vec,stringsAsFactors = F)
      met.map$Match <-  metInfo$ID[match(tolower(met.map$Query),tolower(metInfo$Name))]
      met.map$Name <- met.map$Query
      met.map$Node <-  metInfo$id[match(met.map$Query,metInfo$Name)]
      met.map <- met.map[!(is.na(met.map$Match)),]
      map.l <- length(unique(met.map$Match))
    }else if(IDtype=="kegg"){

      metInfo <- ov_qs_read(.mmp.lib.path("general_kegg2name.qs"));
      met.map <- data.frame(Query=met.vec,Match=met.vec,Name=met.vec,stringsAsFactors = F)
      met.map$Name <-  metInfo$Name[match(met.map$Query,metInfo$ID)]
      met.map$Node <-  metInfo$node[match(met.map$Query,metInfo$ID)]
      met.map$id <-  metInfo$node[match(met.map$Query,metInfo$ID)]
      met.map <- met.map[!(is.na(met.map$Name)),]
      map.l <- length(unique(met.map$Match))
    }

  }

  if(is.null(met.map)){
    current.msg <<- paste0("Metabolite ID mapping is not available for network model '", netModel, "' with ID type '", IDtype, "'.");
    message("[MetaboIDmap] ", current.msg);
    if(inputType == "table"){
      return(0)
    }else{
      return(data.frame(Query = character(0), Match = character(0), stringsAsFactors = FALSE))
    }
  }

  if(nrow(met.map) == 0){
    current.msg <<- "None of the metabolites could be matched to the reference database.";
    message("[MetaboIDmap] ", current.msg);
  }

  if(inputType=="table"){
    shadow_save(met.map,paste0(netModel,".met.map.qs"))
    
    current.proc[[netModel]]<<-met.map
    fast.write(met.map, file=paste0(netModel,"_metabo_match_result.csv"))
    return(1)
  }else{
    return(met.map)
  }
  
}



MicIDmap <- function(netModel,predDB,taxalvl="all"){
  suppressMessages(library(stringr));
  
  if(!exists("phyloseq_objs")){
    phyloseq_objs <- ov_qs_read("phyloseq_objs.qs")
  }
  
  mic.vec <- lapply(phyloseq_objs$count_tables, function(x) return(list(rownames(x))))
  
  mic.vec[["OTU"]] <- NULL
  lvlnm <- c("phylum","class","order","family","genus","species")
  lvlidx <- match(tolower(names(mic.vec)),lvlnm)
  lvlppl <- c("p__","c__","o__","f__","g__","s__")
  lvlppl2 <- c("p_","c_","o_","f_","g_","s_")
  for(i in 1:length(mic.vec)){
    mic.vec[[i]][[2]] <- gsub(paste0("^",lvlppl[lvlidx[i]]),"",    mic.vec[[i]][[1]])
    mic.vec[[i]][[2]] <- gsub(paste0("^",lvlppl2[lvlidx[i]]),"",    mic.vec[[i]][[2]])
    mic.vec[[i]][[2]] <- str_trim(mic.vec[[i]][[2]],side="both")
    # mic.vec[[i]][[2]] <- gsub("_"," ",mic.vec[[i]][[2]])
    # mic.vec[[i]][[2]] <- gsub("\\.","",mic.vec[[i]][[2]])
  }
  
  
  if(netModel=="gem"){
    if(taxalvl=="all"){
      mic.map <- list()
      for(i in 1:length(mic.vec)){
        mic.map[[i]] <- doGemNameMatch(mic.vec[[i]],lvlidx[i],predDB)
      }
      names(mic.map)<-lvlnm[lvlidx]
      # map_num <- orig.num <-setNames(rep(0,6),lvlnm)
      # orig.num[lvlidx] <- unlist(lapply(mic.map,function(x) length(unique(x$Query))))
      # map_num[lvlidx] <- unlist(lapply(mic.map,function(x) length(which(!(is.na(x$Match))))))
      # 
    }
    
  }else if(netModel=="keggNet"){
    if(taxalvl=="default" || is.null(mic.vec[[taxalvl]])){
      taxalvl = names(mic.vec)[length(mic.vec)]
    }
    
    if(file.exists("kegg.mic.map.qs")){
      mic.map = ov_qs_read("kegg.mic.map.qs")
    }else{
      mic.map <- list()
    }
    if(is.null(mic.map[[taxalvl]]) | length(mic.map[[taxalvl]])==0){
      mic.map <- doKeggNameMatch(mic.vec[[taxalvl]],taxalvl)
      
    }
    if(any(c(is.null(mic.map), length(mic.map)==0))){
      current.msg<<-paste0("No ",taxalvl, " was found in kegg database!")
      return(0)
    }
    sig.mic <- phyloseq_objs$sigfeat[[taxalvl]]
    sig.mic <- mic.map$Match[match(sig.mic,mic.map$Query)][!is.na( mic.map$Match)]
    sig.mic<<-unlist(strsplit(sig.mic,split=";"))
    
    
    if(any(c(is.null(sig.mic), length(sig.mic)==0))){
      current.msg<<-paste0("No significant ",taxalvl, " was found in kegg database! Taxonomy level can be change on comparison analysis page!")
    }
  }
  
  
  shadow_save(mic.map,paste0(netModel,".mic.map.qs"))
  return(1)
}


doGemNameMatch <- function(qvec,l,predDB){
  
  taxMapLong <- ov_qs_read(.mmp.lib.path(predDB,"_tax.qs"))[[l]]
  names(taxMapLong)[1] <- "taxa"
  res <- data.frame(Query=qvec[[1]],Qtrans=qvec[[2]],stringsAsFactors = F)
  taxMapLong$taxa2<-  gsub("[[:space:]./_-]", "_",taxMapLong$taxa)
  taxMapLong$taxa2<-  gsub("\\[|\\]","",taxMapLong$taxa2)
  res$Match <- taxMapLong[match(tolower(res$Qtrans),tolower(taxMapLong$taxa2)),1]
  fast.write(res, paste("gem_taxa_match_result.csv"));
  return(res)
}

doKeggNameMatch <- function(qvec,taxalvl){
  taxalvl = tolower(taxalvl)
  taxalvl<<- taxalvl
  taxMapKEGG <- ov_qs_read(.mmp.lib.path("taxMapKEGG.qs"))[[taxalvl]]
  taxnms <- gsub("[[:space:]./_-]", "_",names(taxMapKEGG)[-1])
  taxnms<-  gsub("\\[|\\]","",taxnms)
  names(taxnms) <- names(taxMapKEGG)[-1]
  res <- data.frame(Query=qvec[[1]],Qtrans=qvec[[2]],stringsAsFactors = F)
  nmsidx= which(taxnms %in% res$Qtrans)
  mtchidx <-  taxMapKEGG[names(taxnms)[nmsidx]]
  mtcls <<- unique(unlist(mtchidx))
  mtchidx <- unlist(lapply(mtchidx, function(x) paste(unique(x),collapse = ";")))
  res$Match <- mtchidx[match(res$Qtrans,as.character(taxnms[names(mtchidx)]))]
  fast.write(res, paste("kegg_taxa_match_result.csv"));
  message("kegg taxonomy mapping done!")
  return(res)
}


CreatPathwayLib <- function(contain){
  #for LTS
  mbSetObj <- .get.mbSetObj(mbSet);
  if(!is.null(mbSetObj$paramSet$includeInfoFileNm)){
    includeInfoNm <- mbSetObj$paramSet$includeInfoFileNm;
  }else{
    includeInfoNm <- "includeInfo";
  }

  if(contain=="usrbac"){
    mtcls = mtcls
  }else if(contain=="sigbac"){
    mtcls = sig.mic[sig.mic!="NA"]
  }
  bacpath <- ov_qs_read(.mmp.lib.path("bacpathway.met.qs"))[mtcls]
  bacpath <- bacpath[!is.na(names(bacpath))]
  paths <- unique(unlist(lapply(bacpath,function(x) names(x))))
  
  current.lib = vector("list",length=length(paths))
  names(current.lib) = paths
  for(p in paths){
    pth = lapply(bacpath, function(x) x[[p]])
    current.lib[[p]] =unique(unlist(pth))
  }
  
  # Coerce NULL -> character(0) so rjson emits "[]" instead of "null". The
  # network JS reads this as ind.nodes and calls .indexOf() on it; null
  # crashes the page with "Cannot read properties of null".
  nodes_val <- unique(unlist(current.lib))
  if (is.null(nodes_val)) nodes_val <- character(0)
  includeInfo = list(nodes = nodes_val)
  edges.bc = ov_qs_read(.mmp.lib.path("edge.bac.qs"))
  edges  = data.frame(edge=edges.bc$id_rxn,cpd = edges.bc$met)
  edges = edges[which(edges$cpd %in% includeInfo$nodes),]
  edges = edges.bc[which(edges.bc$id_rxn %in% edges$edge),]

  includeInfo$edges = edges
  
  shadow_save(current.lib,paste0(taxalvl,".current.lib.qs"))
  
  json.mat <- rjson::toJSON(includeInfo);
  sink(paste0(includeInfoNm, ".json"));
  cat(json.mat);
  sink();
  
}



M2Mprediction<- function(model,predDB,taxalvl,psc=0.5,metType="metabolite"){
  
  if(!exists("phyloseq_objs")){
    phyloseq_objs <- ov_qs_read("prescale.phyobj.qs")
  }
  
  if(predDB=="null"| is.null(predDB) | predDB==""){
    predDB <- "agora"
  }
  current.proc$predDB <<-predDB
  
  if(is.null(taxalvl)|taxalvl=="null"){
    taxalvl=names(phyloseq_objs$count_tables)[length(phyloseq_objs$count_tables)-1]
  }
  
  if(taxalvl=="all"){
    lvlnm <-  names(phyloseq_objs$count_tables)
    lvlnm <- lvlnm[lvlnm!="OTU"]
    #taxalvls <- lvlnm[length(lvlnm)]
    predres <- vector('list',length=length(lvlnm))
    names(predres)<- lvlnm
    for(taxalvl in lvlnm){
      OTUtab <<- phyloseq_objs$count_tables[[taxalvl]]
      # Isolate each level: a level with no GEM coverage must not abort the whole
      # multi-level prediction — record 0 and continue so the covered levels render.
      predres[[taxalvl]] <- tryCatch(
        doGemPrediction(predDB,taxalvl,psc,metType),
        error = function(e){ message("GEM prediction skipped for ", taxalvl, ": ", conditionMessage(e)); 0 }
      )
    }
  }else{
    
    OTUtab <<- phyloseq_objs$count_tables[[taxalvl]]
    predres <- doGemPrediction(predDB,taxalvl,psc,metType)
    current.proc$taxalvl <<-taxalvl
    current.proc$predres<<-predres
    
  }
  # met.map <- ov_qs_read("met.map.qs")
  # predres <-predres[rownames(predres) %in% met.map$Match,]
  # mbSetObj$analSet$m2m.pred <- predres
  #mbSetObj$imgSet$m2m.pred <- imgName;
  
  shadow_save(predres,paste0("m2m_pred_",predDB,".qs"))
  
  message("Prediction completed!")
  return(1)
}

doGemPrediction <- function(predDB,taxalvl,psc=0.5,metType,matchonly=T,sigonly=T){
  #print(c(predDB,taxalvl,metType))
  require(reshape2)
  message('Loading the model database..')
  psc <- as.numeric(psc)
  taxalvl<-tolower(taxalvl) 
  tax_map <- ov_qs_read("gem.mic.map.qs")[[taxalvl]]
  tax_map <- tax_map[which(!is.na(tax_map$Match)),]
  m2m_ls <- ov_qs_read(.mmp.lib.path(predDB,".qs"))[[taxalvl]]
  names(m2m_ls)[1] <- "taxa"
  m2m_ls <- m2m_ls[which(m2m_ls$potential>=psc),]
  m2m_ls <- m2m_ls[which(m2m_ls$taxa %in% tax_map$Match),]
  m2m_ls$taxa <- tax_map$Query[match(m2m_ls$taxa,tax_map$Match)]
  
  if(metType=="metabolite"){
    met.map<- current.proc$gem
    m2m_ls <- m2m_ls[which(m2m_ls$metID %in% met.map$Match),]
    m2m_ls$metabolite <- met.map$Query[match(m2m_ls$metID,met.map$Match)]
  }
  
  m2m_db <- dcast(m2m_ls,taxa~metabolite,value.var="potential")
  
  m2m_db[is.na(m2m_db)] <- 0
  ## Filter + align the OTU table and the model matrix by SHARED taxa, matched by
  ## NAME rather than by position. The old positional check
  ## `all(rownames(OTUtab) == m2m_db$taxa)` reported "Names not match!" whenever the
  ## two carried the same taxa in a different order, and an empty intersection then
  ## fell through to apply() on a 0-row matrix and crashed
  ## ("dim(ordered) <- ns ... length of object [0]"), failing the whole prediction.
  OTUtab <- OTUtab[which(rownames(OTUtab) %in% tax_map$Query), , drop = FALSE]
  common.taxa <- intersect(rownames(OTUtab), m2m_db$taxa)
  if(length(common.taxa) == 0){
    AddErrMsg("Names not match!");
    return(0);
  }
  OTUtab <- OTUtab[common.taxa, , drop = FALSE]
  m2m_db <- m2m_db[match(common.taxa, m2m_db$taxa), , drop = FALSE]
  dbnorm <- as.matrix(m2m_db[,-1])
  OTUtab <- apply(OTUtab, 2, function(x) ReScale(rank(x),0,1) )
  fun_prediction = NULL
  fun_m2m_pair <- list()
  message('Generating metabolic profile..')
  
  rownames(dbnorm) <- m2m_db$taxa
  for(sample in 1:ncol(OTUtab)){
    fun_prediction_sample = dbnorm * as.numeric(OTUtab[,sample])
    #fun_prediction_sample <- t(preprocessCore::normalize.quantiles(t(fun_prediction_sample), copy=FALSE))
    #??zero should be back transfer??
    fun_m2m_pair[[sample]] <- fun_prediction_sample
    fun_prediction_sample = colMeans(fun_prediction_sample)
    fun_prediction_sample = fun_prediction_sample / sum(fun_prediction_sample)
    if(is.na(sum(fun_prediction_sample))) fun_prediction_sample[1:ncol(dbnorm)] = 0
    fun_prediction = cbind(fun_prediction, fun_prediction_sample)
  }
  
  message("Prediction done")
  
  names(fun_m2m_pair) <-colnames(fun_prediction) <-  colnames(OTUtab)
  fun_m2m_pair <- lapply(fun_m2m_pair, function(p){
    rownames(p)=rownames(OTUtab)
    return(p) })
  
  keep = which(rowSums(fun_prediction) > 0)
  
  if (length(keep) == 0) stop("No functional prediction possible!\nEither no nearest neighbor found or your table is empty!")
  fun_prediction_final = fun_prediction[unname(keep),]
  
  fast.write(fun_prediction_final, paste0(taxalvl,"_prediction.csv"))
  return(list(fun_prediction_sample=fun_prediction_final,fun_prediction_met=fun_m2m_pair))
  
}



###########################################################
####################Prediction && correlation heatmap######
###########################################################
###########################################################

DoM2Mcorr <- function(mic.sig,met.sig,cor.method="univariate",cor.stat="pearson",taxalvl){
  labels <- c(rownames(mic.sig),rownames(met.sig))
  nan.msg<<-"null"
  if(cor.method == "univariate"){
    require(psych)
    res <- corr.test(cbind(t(mic.sig), t(met.sig)),method=cor.stat);
    rowidx <- which(rownames(res$r) %in% rownames(mic.sig))
    colidx <- which(colnames(res$r) %in% rownames(met.sig))
    corr.mat <- res$r[rowidx,colidx];
    corr.pval <- res$p[rowidx,colidx]
    
  }else if(cor.method == "MI"){
    library(parmigene)
    res = knnmi.all(rbind(mic.sig, met.sig), k=5)
    scale = 1/max(res)
    corr.mat = res * scale
    
  }else if(cor.method=="discor"){
    library(energy)
    n_mic <- nrow(mic.sig)
    n_met <- nrow(met.sig)
    corr.mat <- matrix(data=NA, nrow=n_mic, ncol=n_met)
    corr.pval <- matrix(data=NA, nrow=n_mic, ncol=n_met)

    # Pre-transpose for faster column access
    mic.sig.t <- t(mic.sig)
    met.sig.t <- t(met.sig)

    for(row in 1:n_mic){
      mic_row <- mic.sig.t[, row]
      for(col in 1:n_met){
        corr <- energy::dcor.test(mic_row, met.sig.t[, col], R=99)
        corr.mat[row, col] <- corr$statistic
        corr.pval[row, col] <- corr$p.value
      }
    }
    colnames(corr.mat) <- colnames(corr.pval) <- rownames(met.sig)
    rownames(corr.mat) <- rownames(corr.pval) <- rownames(mic.sig)   
  }else{
    library(ppcor);
    sel.res <-  cbind(t(mic.sig), t(met.sig))
    
    res  <- tryCatch( 
      { pcor(sel.res, method=cor.stat);
      },
      error = function(error_cond){
        current.msg <<-"Fail to perform patial correlation";
      })
    
    if(!is.null(dim(res$estimate))){
      corr.mat <- res$estimate;
      corr.pval <- res$p.value;
      if(any(is.nan(corr.pval))){
        corr.pval=0
        nan.msg <<-"NaNs produced in p_value calculation using current correlation parameters! ";
        rownames(corr.mat) <-  colnames(sel.res)
        colnames(corr.mat) <- colnames(sel.res)
        rowidx <- which(rownames(corr.mat) %in% rownames(mic.sig))
        colidx <- which(colnames(corr.mat) %in% rownames(met.sig))
        corr.mat <- corr.mat[rowidx,colidx];
        
      }else{
        
        rownames(corr.mat) <- rownames(corr.pval) <- colnames(sel.res)
        colnames(corr.mat) <-colnames(corr.pval) <- colnames(sel.res)
        rowidx <- which(rownames(corr.mat) %in% rownames(mic.sig))
        colidx <- which(colnames(corr.mat) %in% rownames(met.sig))
        corr.mat <- corr.mat[rowidx,colidx];
        corr.pval <- corr.pval[rowidx,colidx]
        
      }
    }else{
      corr.mat=0
      corr.pval=0
    }
  }
  return(list(corr.mat=corr.mat,corr.pval=corr.pval));
}

performeCorrelation <- function(mbSetObj,taxalvl,initDE,cor.method="univariate",cor.stat="pearson",sign, cor.thresh=0.5,
                                corp.thresh=0.05, topN=50){
  mbSetObj <- .get.mbSetObj(mbSetObj);
 
  if(!exists("phyloseq_objs")){
    phyloseq_objs <- ov_qs_read("phyloseq_objs.qs")
  }
    micdat <- phyloseq_objs$count_tables[[taxalvl]]
  metdat <- current.proc$met$data.proc
  if(micDataType=="ko"){
    lbl.mic <-current.proc$mic$sigfeat
  }else{
    lbl.mic <- phyloseq_objs$sigfeat[[taxalvl]] 
  }
  lbl.met <- current.proc$met$sigfeat

  topN <- max(1, as.integer(topN))
  if(length(lbl.mic) > topN){lbl.mic= lbl.mic[1:topN]}
  if(length(lbl.met) > topN){lbl.met= lbl.met[1:topN]}
  
  mic.sig <- micdat[which(rownames(micdat) %in% lbl.mic),]
  met.sig <- metdat[which(rownames(metdat) %in% lbl.met),match(colnames(mic.sig),colnames(metdat)), drop = FALSE]
  res.corr <- DoM2Mcorr(mic.sig,met.sig,cor.method,cor.stat,taxalvl)
  corr.mat <- res.corr$corr.mat
  if(is.null(dim(res.corr$corr.mat))){
    corr.mat <- 0
    corr.pval <- 0
    return(0)
  }
  res.corr.filt <- doCorrelationFilt(res.corr,cor.thresh,corp.thresh,sign)
  if(is.null(dim(res.corr.filt$corr.mat))){
    corr.mat <- 0
    corr.pval <- 0
    return(0)
  }
  output.dat <- reshape2::melt(res.corr$corr.mat,value.name = "correlation")
  output.p <- reshape2::melt(res.corr$corr.pval,value.name = "pval")
  if(!is.null(output.p)&nrow(output.p)>0){
    output.dat <- merge(output.dat,output.p)
    output.dat <- output.dat[order(output.dat$pval),]
  }else{
    output.dat <- output.dat[order(abs(output.dat$correlation),decreasing = T),]
  }
  fast.write(output.dat, file=paste("correlation", "_",cor.method,"_",cor.stat,".csv", sep=""),row.names=F);
  corrNm<<-paste("correlation", "_",cor.method,"_",cor.stat,".csv", sep="")
  
  mbSetObj$analSet$corr.method <- paste0(cor.method,"_",cor.stat)
  current.proc$corr.mat <<- res.corr.filt$corr.mat
  current.proc$corr.pval <<- res.corr.filt$corr.pval
  message("correlation completed")
  return(.set.mbSetObj(mbSetObj));
}


doCorrelationFilt <- function( res.corr,cor.thresh,corp.thresh,sign){
  
  corr.mat <- res.corr$corr.mat
  corr.pval <- res.corr$corr.pval
  if(any(is.nan(corr.pval))|is.null(dim(corr.pval))){
    corr.pval=0
    nan.msg <<-"NaNs produced in p_value calculation using current correlation parameters! ";
  }else{
    keepidx1p <- apply(corr.pval,2,function(x) sum(x<corp.thresh))>0
    keepidx2p <- apply(corr.pval[,keepidx1p],1,function(x) sum(x<corp.thresh))>0
    corr.pval <- corr.pval[keepidx2p,keepidx1p]; if(length(corr.pval) ==1) { corr.pval <- matrix(corr.pval) }
    corr.mat <- corr.mat[keepidx2p,keepidx1p]
  }
  
  if(sign=="positive"){
    keepidx1 <- apply(corr.mat,2,function(x) sum(x>cor.thresh))>0
    keepidx2 <- apply(corr.mat[,keepidx1],1,function(x) sum(x>cor.thresh))>0
  }else if(sign=="negative"){
    keepidx1 <- apply(corr.mat,2,function(x) sum(x<(-cor.thresh)))>0
    keepidx2 <- apply(corr.mat[,keepidx1],1,function(x) sum(x<(-cor.thresh)))>0
  }else{
    keepidx1 <- apply(corr.mat,2,function(x) sum(abs(x)>cor.thresh))>0
    keepidx2 <- apply(corr.mat[,keepidx1],1,function(x) sum(abs(x)>cor.thresh))>0
  }
  
  corr.mat <- corr.mat[keepidx2,keepidx1]
  if(!is.null(dim(corr.pval))){
    
    corr.pval <- corr.pval[keepidx2,keepidx1]
  }
  
  return(list(corr.mat=corr.mat,corr.pval=corr.pval))
  
}


CreatM2MHeatmap<-function(mbSetObj,htMode,overlay, taxalvl, plotNm,  format="png", 
                          smplDist="euclidean", clstDist="ward.D", palette="npj",viewOpt="barraw", 
                          clustRow="T", clustCol="T", 
                          colname="T",rowname="T", fontsize_col=10, fontsize_row=10,
                          sign, cor.thresh=0.5,corp.thresh=0.05,
                          potential.thresh=0.5,predpval.thresh=0.05, topN=50,
                          var.inx=NA, border=T, width=NA, dpi=default.dpi){

  mbSetObj <- .get.mbSetObj(mbSetObj);
  suppressMessages(library(iheatmapr));
  suppressMessages(library(viridis));
  current.msg<<- NULL
  set.seed(2805614);

  #used for color pallete
  ######set up plot
  #colors for heatmap
  if(palette=="gbr"){
    colors <- grDevices::colorRampPalette(c("green", "black", "red"), space="rgb")(256);
  }else if(palette == "heat"){
    colors <- grDevices::heat.colors(256);
  }else if(palette == "topo"){
    colors <- grDevices::topo.colors(256);
  }else if(palette == "gray"){
    colors <- grDevices::colorRampPalette(c("grey90", "grey10"), space="rgb")(256);
  }else if(palette == "byr"){
    colors <- rev(grDevices::colorRampPalette(RColorBrewer::brewer.pal(10, "RdYlBu"))(256));
  }else if(palette == "viridis") {
    colors <- rev(viridis::viridis(10))
  }else if(palette == "plasma") {
    colors <- rev(viridis::plasma(10))
  }else  if(palette == "npj"){
    colors <- c("#00A087FF","white","#E64B35FF")
  }else  if(palette == "aaas"){
    colors <- c("#4DBBD5FF","white","#E64B35FF");
  }else  if(palette == "d3"){
    colors <- c("#2CA02CFF","white","#FF7F0EFF");
  }else {
    colors <- colorRampPalette(rev(brewer.pal(n = 7, name ="RdYlBu")), alpha=0.8)(100)
    #c("#0571b0","#92c5de","white","#f4a582","#ca0020");
  }
  
  plotjs = paste0(plotNm, ".json");
  plotwidget <- paste0(plotNm, ".rda")
  plotNm = paste(plotNm, ".", format, sep="");
  mbSetObj$imgSet$IntegrationHeatmap<-plotNm;
  if(htMode=="predht"){  ####using  prediction pair pval
    pred.dat <- current.proc$pred.dat
    predDE <- current.proc$predDE
    
    
    data.abd <- data.frame(mic=as.character(predDE$mic[match(pred.dat$pair,rownames(predDE))]),
                           met=as.character(predDE$met[match(pred.dat$pair,rownames(predDE))]),
                           var = rowMeans(pred.dat[,-1]),                        
                           value = predDE$P_value)
    
    data.abd <- data.abd[order(data.abd$value,-(data.abd$var)),]
    
    topN <- max(1, as.integer(topN))
    if(length(unique(data.abd$mic))>topN){
      micnms <- unique(data.abd$mic)[1:topN]
    }else{
      micnms <- unique(data.abd$mic)
    }
    
    if(length(unique(data.abd$met))>topN){
      metnms <- unique(data.abd$met)[1:topN]
    }else{
      metnms <- unique(data.abd$met)
    }
    
    data <- data.abd[which(data.abd$mic %in% micnms & data.abd$met %in% metnms),-4]
    
    data <- reshape2::dcast(data,mic~met)
    data[is.na(data)] <-0
    data.mtr <- data[,-1]
    micnms <- data$mic
    metnms <- colnames(data.mtr)
    nameHt <- "Ave.Potential"
    
    anno.mat0 <- data.abd[which(data.abd$mic %in% micnms & data.abd$met %in% metnms),-3]
    
    anno.mat0 <- anno.mat0[which(anno.mat0$value<predpval.thresh),]
    if(nrow(anno.mat0)==0){   
      current.msg <<- paste("No significant prediction was detected using current parameters!");
      
    }else{
      #anno.mat$value <- as.character(round(anno.mat$value,2))
      names(anno.mat0) <- c("Var1","Var2","value")
    }
    
    if(overlay=="true"){
      corr.mat <- current.proc$corr.mat
      corr.pval <- current.proc$corr.pval
      if(nrow(corr.mat)==0){
        current.msg <<- paste("No statistical correlation was detected using current parameters!");
      }else{
        corr.mat <- corr.mat[which(rownames(corr.mat) %in% as.character(micnms)),
                             which(colnames(corr.mat) %in% metnms)]
        anno.mat <- reshape2::melt(corr.mat,value.name = "correlation")
        anno.mat <- anno.mat[which(anno.mat$correlation>cor.thresh),]
        if(is.null(anno.mat) | nrow(anno.mat)==0){
          current.msg <<- paste("No significant statistical correlation was detected using current parameters!");          
        }else{
          if(is.null(dim(corr.pval))){            
            current.msg <<- paste("No significant statistical correlation was detected! The triangle only show the ones pass the correlation thresh hold!");            
          }else{
            corr.pval <- corr.pval[which(rownames(corr.pval) %in% as.character(micnms)),
                                   which(colnames(corr.pval) %in% metnms)]
            anno.pval <- reshape2::melt(corr.pval,value.name="pval")
            anno.pval <- anno.pval[which(anno.pval$pval<corp.thresh),]
            if(nrow(anno.pval)==0| is.null(anno.pval)){
              current.msg <<- paste("No statistical correlation pass the significance thresh hold using current parameters! The triangle show the ones pass the correlation thresh hold!");
              
            }else{
              anno.mat <- unique(dplyr::left_join(anno.mat,anno.pval))
              if(all(is.na(anno.mat$pval))){
                anno.mat$pval<- NULL
                current.msg <<- paste("No statistical correlation pass the significance thresh hold using current parameters! The triangle show the ones pass the correlation thresh hold!");
              }
            }          
          }
          anno.mat <- unique(dplyr::left_join(anno.mat0,anno.mat))
          if(all(is.na(anno.mat$correlation))){
            anno.mat$correlation<- NULL
            current.msg <<- paste("No statistical correlation was detected using current parameters");
          }
          anno.mat$size <- as.numeric(ReScale(-log(anno.mat$value),8,12))
          annols <- vector("list",length=nrow( anno.mat))
        }   
      }  
      mbSetObj$analSet$integration$corr<- cor.thresh
      mbSetObj$analSet$integration$corrPval<- corp.thresh
    }else{
      anno.mat <- anno.mat0
      anno.mat$size <- as.numeric(ReScale(-log(anno.mat$value),8,12))
      annols <- vector("list",length=nrow( anno.mat))
    }    
    mbSetObj$analSet$integration$potential<- potential.thresh
    mbSetObj$analSet$integration$predPval<- predpval.thresh
  }else if(htMode=="corrht"){ 
    data.mtr <- current.proc$corr.mat
    corr.pval <- current.proc$corr.pval
    
    if(nrow(data.mtr)==0){      
      current.msg <<- paste("No statistical correlation was detected using current parameters!");
      return(0)      
    }else{
      micnms <- rownames(data.mtr)
      metnms <- colnames(data.mtr)
      nameHt <- "Correlation"
      anno.mat0 <- reshape2::melt(data.mtr)
      if(is.null(dim(corr.pval))){
        
        current.msg <<- paste("No significant correlation was detected using current parameters!");
      }else{
        
        #### fro annotation using pval
        corr.pval <- corr.pval[which(rownames(corr.pval) %in% as.character(micnms)),
                               which(colnames(corr.pval) %in% metnms)]
        
        
        if(sign=="positive"){
          anno.mat0 <- anno.mat0[which(anno.mat0$value>cor.thresh),] 
        }else if(sign=="negative"){
          anno.mat0 <- anno.mat0[which(anno.mat0$value< (-cor.thresh)),] 
        }else{
          anno.mat0 <- anno.mat0[which(abs(anno.mat0$value)>cor.thresh),] 
        }
        
        anno.pval <- reshape2::melt(corr.pval,value.name = "pval")
        anno.pval <- anno.pval[which(anno.pval$pval<corp.thresh),]
        anno.mat <- unique(dplyr::left_join(anno.mat0,anno.pval))
        anno.mat <- anno.mat[!(is.na(anno.mat$pval)),]
        if(nrow(anno.mat)==0){
          current.msg <<- paste("No significant correlation was detected using current parameters!");          
        }else{
          anno.mat$size <- as.numeric(ReScale(-log(anno.mat$pval),8,12))
          annols <- vector("list",length=nrow( anno.mat))
        }
        
      }
      
      # anno.mat$value <- as.character(round(anno.mat$value,2))      
    }
    
    if(overlay=="true"){
      pred.de <- current.proc$predDE[,c(5,6,1)] %>% filter(P_value <predpval.thresh)
      rownames(pred.de) <- NULL
      names(pred.de)[1:2] <- names(anno.mat0)[1:2]
      if(exists("anno.mat")){
        if(nrow(anno.mat)>0){
          anno.mat <- unique(dplyr::left_join(anno.mat,pred.de))
        }else{
          anno.mat <- anno.mat0
          anno.mat <- unique(dplyr::left_join(anno.mat, pred.de))
          anno.mat <- anno.mat[!(is.na(anno.mat$P_value)), ]
        }        
      }else{
        anno.mat <- anno.mat0
        anno.mat <- unique(dplyr::left_join(anno.mat, pred.de))
        anno.mat <- anno.mat[!(is.na(anno.mat$P_value)), ]
      }
      if(nrow(anno.mat)==0){
        if(!is.null(current.msg)){
          current.msg <<- c(current.msg," No overlay prediction result was detected using current parameters!")
        }else{
          current.msg <<- paste("No overlay prediction result was detected using current parameters!");          
        }        
      }else{
        anno.mat$size <- as.numeric(ReScale(-log(anno.mat$pval),8,12))
        annols <- vector("list",length=nrow( anno.mat))
      }
      mbSetObj$analSet$integration$potential<- potential.thresh
      mbSetObj$analSet$integration$predPval<- predpval.thresh
    }
    mbSetObj$analSet$integration$corr<- cor.thresh
    mbSetObj$analSet$integration$corrPval<- corp.thresh
  }
  
  data1 <- data.mtr;
  data1sc <- as.matrix(apply(data1, 2, as.numeric))
  rownames(data1sc) <- micnms
  #data1sc <- scale_mat(data1sc, scaleOpt)
  
  fzCol <- round(as.numeric(fontsize_col), 1)
  fzRow <- round(as.numeric(fontsize_row), 1)
  map.height=nrow(data1)*30
  map.width=ncol(data1)*30
  
  #cb_grid <- setup_colorbar_grid(nrow = 100, x_start = 1.1, y_start = 0.95, x_spacing = 0.15)
  dend_row <- hclust(dist(data1sc, method = smplDist), method = clstDist)
  p <- iheatmap(data1sc,
                # colorbar_grid = cb_grid, 
                name = nameHt, x_categorical = TRUE,
                layout = list(font = list(size = 10)),
                colors = colors
  )
  
  if (clustRow == "true") {
    p <- p %>% add_row_dendro(dend_row, side = "right")
  }
  
  if (colname == "true" ){    
    p <- p %>%  add_col_labels(size = 0.1, font = list(size = fzCol))
  }
  
  if (colname == "true" ){    
    p <- p %>% add_row_labels(size = 0.1, font = list(size = fzRow), side = "left")
  }
    
  if (clustCol == "true") {
    dend_col <- hclust(dist(t(data1), method = smplDist), method = clstDist)
    p <- p %>% add_col_dendro(dend_col)
  }
   options(device = "pdf")
  as_list <- to_plotly_list(p)

  ### add the layer for  annotation
  if(exists("annols")){    
    annht <- as_list$layout$annotations
    annht <- data.frame(label=unlist(lapply(annht,function(x) x[["text"]])),
                        X= unlist(lapply(annht,function(x)  x[["x"]])),
                        Y=unlist(lapply(annht,function(x)  x[["y"]])))
    for(i in 1:nrow(anno.mat)){
      annols[[i]]$text <- "*"
      annols[[i]]$x <- annht$X[match(anno.mat$Var2[i],annht$label)]
      annols[[i]]$y <- annht$Y[match(anno.mat$Var1[i],annht$label)]
      annols[[i]][["font"]][["size"]] <- anno.mat$size[i]
      annols[[i]]$showarrow <- FALSE
    }
    
    if(htMode=="predht"&overlay=="true"){
      if(!(is.null(anno.mat$pval))){
        anno.mat$pval[is.na(anno.mat$pval)]=1
        anno.mat$size2 <- as.numeric(ReScale(-log(anno.mat$pval),10,14))
        for(i in 1:nrow(anno.mat)){
          if(anno.mat$pval[i]!=1){
            annols[[i]]$text <- "۞"
            annols[[i]][["font"]][["size"]] <- anno.mat$size2[i]
          }       
        } 
      }else{
        if(!(is.null(anno.mat$correlation))){
          anno.mat$correlation[is.na(anno.mat$correlation)]=0
          anno.mat$size2 <- as.numeric(ReScale(anno.mat$correlation,10,14))           
          for(i in 1:nrow(anno.mat)){
            if(anno.mat$correlation[i]!=0){
              annols[[i]]$text <- "۞"
              annols[[i]][["font"]][["size"]] <- anno.mat$size2[i]
            }       
          } 
        }
      }
    }
    
    if(!(is.null(anno.mat$P_value))&htMode=="corrht"&overlay=="true"){
      anno.mat$P_value[is.na(anno.mat$P_value)]=1
      anno.mat$size2 <- as.numeric(ReScale(-log(anno.mat$P_value),10,14))  
      for(i in 1:nrow(anno.mat)){
        if(anno.mat$P_value[i]!=1){
          annols[[i]]$text <- "۞"
          annols[[i]][["font"]][["size"]] <- 12
        }       
      } 
    }

    as_list$layout$annotations <- c(as_list$layout$annotations,annols)
  }
  
  overlyNum = length(which(unlist(lapply(annols,function(x) x[["text"]]=="۞"))))
  if (viewOpt != "overview") {
    as_list[["layout"]][["width"]] <- max(map.width,1000)
    as_list[["layout"]][["height"]] <- max(map.height,800)
  } else {
    as_list[["layout"]][["width"]] <- 1200
    as_list[["layout"]][["height"]] <- map.height
  }
  
  if(exists("id2nm",where=current.proc)){
    for(i in 1:ncol(data1sc)){
      
      as_list$layout$annotations[[i]]$text = unname(current.proc$id2nm[as_list$layout$annotations[[i]]$text])
    }
  }
  
  as_json <- attr(as_list, "TOJSON_FUNC")(as_list)
  as_json <- paste0("{ \"x\":", as_json, ",\"evals\": [],\"jsHooks\": []}")
  
  write(as_json, plotjs)

  # Save annotated widget — inject annotations so stars/symbols appear in report
  pwidget <- to_widget(p)
  pwidget$x$layout$annotations <- as_list$layout$annotations
  .save.plot.light("pwidget", plotwidget)

  if(is.null(current.msg)){
    current.msg<<-"null"
  }
  # storing for Report Generation
  mbSetObj$analSet$integration$heatmap <- data1sc
  mbSetObj$analSet$integration$heatmap.dist <- smplDist
  mbSetObj$analSet$integration$heatmap.clust <- clstDist
  mbSetObj$analSet$integration$taxalvl <- taxalvl
  mbSetObj$analSet$integration$overlay <- overlay
  mbSetObj$analSet$integration$htMode <- htMode
  mbSetObj$analSet$integration$sign <- sign
  mbSetObj$imgSet$heatmap_cormmp <- plotwidget

  # Store image path in reportSet based on htMode
  if(htMode == "corrht"){
    mbSetObj$imgSet$reportSet$corrht <- plotNm
  }else if(htMode == "predht"){
    mbSetObj$imgSet$reportSet$predht <- plotNm
  }

  message("heatmap done")
  .set.mbSetObj(mbSetObj)
  return(overlyNum)
}



###########################################################
####################KEGG Metabolism Network################
###########################################################
###########################################################


PrepareOTUQueryJson <- function(mbSetObj,taxalvl,contain="bac"){

  mbSetObj <- .get.mbSetObj(mbSetObj);

  if(contain=="bac"| contain=="hsabac"|contain=="all"|contain=="hsa"){
    # Check if mapping file exists, if not create it
    if(file.exists("keggNet.met.map.qs")){
      met.map <- ov_qs_read("keggNet.met.map.qs")
    } else if(!is.null(current.proc$met$name.map)){
      # Create from name.map if available and save it
      met.map <- current.proc$met$name.map
      shadow_save(met.map,"keggNet.met.map.qs")
    } else if(!is.null(current.proc$met$data.orig)){
      # For pre-mapped KEGG IDs, create a simple mapping structure
      met_ids <- rownames(current.proc$met$data.orig)
      met.map <- data.frame(
        Query = met_ids,
        Match = met_ids,
        Name = met_ids,
        Node = met_ids,
        id = met_ids,
        stringsAsFactors = FALSE
      )
      shadow_save(met.map,"keggNet.met.map.qs")
      message("[MMP] Created default mapping for pre-mapped KEGG metabolite IDs")
    } else {
      AddErrMsg("Metabolite data not found! Please ensure metabolite data was uploaded successfully.");
      return(0);
    }

    query.res <- rep(2,length(unique(met.map$id[!(is.na(met.map$id))])))
    names(query.res) <- unique(met.map$id[!(is.na(met.map$id))])
    
  }else{
    doNetpathFilt(contain)
  }
  json.mat <- rjson::toJSON(query.res);
  sink("network_query_met.json");
  cat(json.mat);
  sink();
  
  return(.set.mbSetObj(mbSetObj));
  
}



PerformTuneEnrichAnalysis <- function(mbSetObj, dataType,category, file.nm,contain="hsabac",enrich.type){
  mbSetObj <- .get.mbSetObj(mbSetObj);

  # Set enrichment key based on data type for proper storage
  if(dataType %in% c("peak", "metabolite")){
    mbSetObj$paramSet$koProj.type <- "mmp_met";
  } else if(dataType %in% c("ko", "otu")){
    mbSetObj$paramSet$koProj.type <- "mmp_mic";
  }
  .set.mbSetObj(mbSetObj);

  if(enrich.type == "hyper"){
    tryCatch({
      if(dataType=="metabolite"){
        if(.on.public.web){ PerformMetListEnrichment(NA, contain, file.nm); mbSetObj <- mbSet } else { mbSetObj <- PerformMetListEnrichment(mbSetObj, contain, file.nm) };
      }else{
        LoadKEGGKO_lib(category);
        PerformKOEnrichAnalysis_List(mbSetObj, file.nm);
        mbSetObj <- .get.mbSetObj(mbSetObj);
      }
    }, error = function(e) {
      message("[PerformTuneEnrichAnalysis] Error during hyper enrichment: ", e$message)
      AddErrMsg(paste0("Enrichment analysis failed: ", e$message))

      # Create empty result files
      json.res <- list(hits.query = list(),
                       hits.edge = list(),
                       path.ids = list(),
                       fun.pval = list(),
                       hit.num = list());
      json.mat <- rjson::toJSON(json.res);
      json.nm <- paste(file.nm, ".json", sep="");
      sink(json.nm); cat(json.mat); sink();

      resTable <- data.frame(Pathway=character(0), Size=numeric(0), Hits=numeric(0),
                            `Total Cmpd`=numeric(0), Pval=numeric(0), FDR=numeric(0),
                            check.names=FALSE);
      fast.write(resTable, file=paste(file.nm, ".csv", sep=""), row.names=F);
    })

  }else if(enrich.type =="global"){
    if(contain=="usrbac" & micDataType=="ko"){
      tuneKOmap()
      contain = "bac"
    }
    gt.result <- .run.global.tune(mbSetObj, dataType, category, file.nm, contain);

    if(dataType=="ko"){
      mbSetObj <- .finalize.global.ko.res(gt.result);
      taxalvl = "ko"
    }else if(dataType=="metabolite"){
      mbSetObj <- .finalize.global.met.res(gt.result);
    }
    
  }else if(enrich.type =="mummichog"){
    
    if(!exists("performPeakEnrich")){
      .load.scripts.on.demand("utils_peak2fun.Rc");    
    }
    mbSetObj=performPeakEnrich(lib=contain);
    mbSetObj <- .get.mbSetObj(mbSet);
  }
  print("s6")
  if(!exists("taxalvl")){taxalvl = "ko"}

  # Initialize analSet structure if not present
  mbSetObj <- .get.mbSetObj(mbSetObj)
  if(is.null(mbSetObj$analSet)){
    mbSetObj$analSet <- list()
  }
  if(is.null(mbSetObj$analSet$keggnet)){
    mbSetObj$analSet$keggnet <- list()
  }

  mbSetObj$analSet$keggnet$background <- contain
  mbSetObj$analSet$keggnet$taxalvl <- taxalvl
  return(.set.mbSetObj(mbSetObj))
}


.run.global.tune <- function(mbSetObj, dataType, category, file.nm, contain){

  mbSetObj <- .get.mbSetObj(mbSetObj);
  phenotype <- as.factor(sample_data(mbSetObj$dataSet$norm.phyobj)[[selected.meta.data]]);

  if(dataType=="metabolite"){
    if(contain=="bac"){
      current.set <- ov_qs_read(.mmp.lib.path("kegg_bac_mummichog.qs"))$pathways$cpds
    }else if(contain=="hsabac"){
      current.set <- ov_qs_read(.mmp.lib.path("kegg_hsa_bac_mummichog.qs"))$pathways$cpds
    }else if(contain=="hsa"){
      current.set <- ov_qs_read(.mmp.lib.path("kegg_hsa_mummichog.qs"))$pathways$cpds
    }else if(contain=="all"){
      current.set <- ov_qs_read(.mmp.lib.path("kegg_all_mummichog.qs"))$pathways$cpds
    }else{
      current.set <- ov_qs_read(paste0(taxalvl,".current.lib.qs"))
    }

    metmat <- t(current.proc$met$data.proc)
    met.map <- ov_qs_read("keggNet.met.map.qs")
    met.map <- met.map[!(is.na(met.map$Node)),]
    met.map$include = ifelse(met.map$Match %in% unique(unlist(current.set)),T,F)
    shadow_save(met.map,"keggNet.met.map.qs")
    colnames(metmat) <- met.map$Match[match(colnames(metmat),met.map$Query)]
    datmat <- metmat[,which(colnames(metmat)!='')]

    hits <- lapply(current.set, function(x){x[x %in% colnames(datmat)]});
    set.num <- unlist(lapply(current.set, length), use.names = FALSE);

  }else if(dataType=="ko"){
    if(contain=="bac"){
      current.set <- ov_qs_read(.mmp.lib.path("ko_set_bac.qs"))
    }else if(contain=="hsabac"){
      current.set <- ov_qs_read(.mmp.lib.path("ko_set_hsa_bac.qs"))
    }else if(contain=="hsa"){
      current.set <- ov_qs_read(.mmp.lib.path("ko_set_hsa.qs"))
    }else if(contain=="all"){
      kegg.anot <- .read.microbiomeanalyst.lib.rds("ko_pathways.rds", "ko")
      current.setlink <- kegg.anot$link;
      current.set <- kegg.anot$sets$Metabolism;
    }else{
      current.set <- ov_qs_read(.mmp.lib.path("ko_set_bac.qs"))
    }

    set2nm <- ov_qs_read(.get.mb.lib.path("mmp/set2nm.qs"))[["pathway"]];
    set.ids <- names(current.set);
    names(set.ids) <- names(current.set) <- set2nm[set.ids];
    current.setids <<- set.ids;

    datmat <- as.data.frame(t(otu_table(mbSetObj$dataSet$norm.phyobj)), check.names=FALSE);
    hits <- lapply(current.set, function(x){x[x %in% colnames(datmat)]});
    set.num <- unlist(lapply(current.set, length), use.names = FALSE);
  }

  # Pre-flight: drop pathways with no overlap to data. globaltest::gt errors
  # deep in its internals ("subscript out of bounds" on subsets[[i]]) when
  # given empty subsets, and that exception kills the whole subprocess
  # before any diagnostic can be surfaced to the front-end.
  non.empty <- lengths(hits) > 0
  hits      <- hits[non.empty]
  set.num   <- set.num[non.empty]
  if (length(hits) == 0) {
    AddErrMsg("No pathways have any features overlapping with the data; check ID mapping or library selection.")
    return(list(my.res=NA, subsets=hits, filenm=file.nm, category=category, curr.mset=current.set))
  }

  if (nlevels(droplevels(phenotype)) < 2 || min(table(phenotype)) < 2) {
    AddErrMsg("Global enrichment requires at least two phenotype groups with two or more samples each.")
    return(list(my.res=NA, subsets=hits, filenm=file.nm, category=category, curr.mset=current.set))
  }

  bridge_in <- paste0(tempdir(), "/bridge_", paste0(sample(letters,6,replace=TRUE), collapse=""), "_in.qs")
  bridge_out <- sub("_in.qs", "_out.qs", bridge_in)
  ov_qs_save(list(cls=phenotype, data=datmat, subsets=hits, set.num=set.num, hits=hits),
            bridge_in, preset = "fast")
  on.exit(unlink(c(bridge_in, bridge_out)), add = TRUE)

  run_func_via_microservice(
    func = function(wd, bridge_in, bridge_out) {
      setwd(wd)
      input <- ov_qs_read(bridge_in)
      gt.obj <- tryCatch(
        globaltest::gt(input$cls, input$data, subsets=input$subsets),
        error = function(e) {
          # Surface the original message rather than letting "subscript out
          # of bounds" propagate up as the only signal.
          stop("globaltest::gt failed: ", conditionMessage(e), call. = FALSE)
        }
      )
      gt.res <- globaltest::result(gt.obj)
      match.num <- gt.res[,5]
      if(sum(match.num>0)==0) {
        ov_qs_save(NA, bridge_out, preset = "fast")
        return(invisible(NULL))
      }
      raw.p <- gt.res[,1]
      bonf.p <- p.adjust(raw.p, "holm")
      fdr.p <- p.adjust(raw.p, "fdr")
      res.mat <- cbind(input$set.num, match.num, gt.res[,2], gt.res[,3], raw.p, bonf.p, fdr.p)
      rownames(res.mat) <- names(input$hits)
      colnames(res.mat) <- c("Size", "Hits", "Statistic Q", "Expected Q", "Pval", "Holm p", "FDR")
      hit.inx <- res.mat[,2]>0
      res.mat <- res.mat[hit.inx, ]
      ord.inx <- order(res.mat[,5])
      res.mat <- res.mat[ord.inx,]
      ov_qs_save(res.mat, bridge_out, preset = "fast")
    },
    args = list(wd = getwd(), bridge_in = bridge_in, bridge_out = bridge_out),
    timeout_sec = 300
  )

  my.res <- if (file.exists(bridge_out)) ov_qs_read(bridge_out) else NULL

  return(list(my.res=my.res, subsets=hits, filenm=file.nm, category=category, curr.mset=current.set))
}

.finalize.global.ko.res <- function(gt.result){
  mbSetObj <- .get.mbSetObj("NA");
  my.res <- gt.result$my.res
  hits <- gt.result$subsets
  file.nm <- gt.result$filenm
  curr.mset <- gt.result$curr.mset

  if(all(c(length(my.res)==1, is.na(my.res)))){
    AddErrMsg("No match was found to the selected metabolite set library!");
    return(0);
  }

  nms <- rownames(my.res);
  hits <- hits[nms];

  if(exists("moduleType") && moduleType == "mmp"){
    enr.key <- "mmp_mic";
  } else {
    enr.key <- if(!is.null(mbSetObj$paramSet$koProj.type)) mbSetObj$paramSet$koProj.type else "global";
  }
  lib.name <- if(!is.null(gt.result$category)) paste0("KEGG ", tools::toTitleCase(gt.result$category)) else "KEGG";
  if(.on.public.web){ recordEnrTable(NA, enr.key, my.res, lib.name, "Global Test", curr.mset, hits); mbSetObj <- mbSet } else { mbSetObj <- recordEnrTable(mbSetObj, enr.key, my.res, lib.name, "Global Test", curr.mset, hits) };
  mbSetObj <- Save2KEGGJSON(mbSetObj, hits, my.res, file.nm);
  return(.set.mbSetObj(mbSetObj));
}

.finalize.global.met.res <- function(gt.result){
  my.res <- gt.result$my.res
  hits <- gt.result$subsets
  file.nm <- gt.result$filenm

  if(all(c(length(my.res)==1, is.na(my.res)))){
    AddErrMsg("No match was found to the selected metabolite set library!");
    return(0);
  }

  nms <- rownames(my.res);
  hits <- hits[nms];
  resTable <- data.frame(Pathway=rownames(my.res), my.res, check.names=FALSE);
  current.msg <<- "Functional enrichment analysis was completed";
  met.map <- ov_qs_read("keggNet.met.map.qs")
  hits.met <- lapply(hits, function(x){
    x=met.map$Name[match(x,met.map$Match)]
    return(x)
  })
  hits.node <- lapply(hits, function(x){
    x=met.map$Node[match(x,met.map$Match)]
    return(x)
  })
  path.pval = resTable$Pval; if(length(path.pval) ==1) { path.pval <- matrix(path.pval) };
  hit.num = paste0(resTable$Hits,"/",resTable$Size); if(length(hit.num) ==1) { hit.num <- matrix(hit.num) };
  path.nms <- resTable$Pathway; if(length(path.nms) ==1) { path.nms <- matrix(path.nms) };
  hits.query <- convert2JsonList(hits)
  path.fdr <- resTable$FDR; if(length(path.fdr) ==1) { path.fdr <- matrix(path.fdr) };
  sig.path <- resTable$Pathway[which(resTable$FDR<0.05)];
  sig.path <- hits.node[names(hits.node) %in% sig.path]; if(length(sig.path) ==0) { sig.path <-0};
  expr.mat = current.proc$met$res_deAnal
  expr.mat$kegg = met.map$Match[match(rownames(expr.mat),met.map$Query)]
  expr.mat <- expr.mat[expr.mat$kegg %in% met.map$Match[met.map$include],]
  expr.mat <- split(expr.mat$T.Stats,expr.mat$kegg)
  json.res <- list(hits.query = hits.query,
                   path.nms = path.nms,
                   path.pval = path.pval,
                   hit.num = hit.num,
                   path.fdr = path.fdr,
                   hits.query.nm = convert2JsonList(hits.met),
                   hits.node = convert2JsonList(hits.node),
                   expr.mat=convert2JsonList(expr.mat),
                   sig.path=sig.path );

  json.mat <- RJSONIO::toJSON(json.res);
  json.nm <- paste(file.nm, ".json", sep="");
  sink(json.nm)
  cat(json.mat);
  sink();

  mbSetObj <- .get.mbSetObj(NA);
  enr.key <- if(!is.null(mbSetObj$paramSet$koProj.type)) mbSetObj$paramSet$koProj.type else "mmp_met";
  if(.on.public.web){ recordEnrTable(NA, enr.key, resTable, "KEGG", "Global Test"); mbSetObj <- mbSet } else { mbSetObj <- recordEnrTable(mbSetObj, enr.key, resTable, "KEGG", "Global Test") };

  fast.write(resTable, file=paste(file.nm, ".csv", sep=""), row.names=F);
  return(mbSetObj)
}


GetAssociationPlot <- function(type,keggid,koid,micDataType,metIDType,taxalvl,imgNm,corrMethod,corrSign,corrThresh,corrPval,topNum=10,subset="false"){
  current.msg<<-"null"
  topNum = as.numeric(topNum)
  current.proc$keggmap$corrMethod <<-corrMethod
  current.proc$keggmap$corrSign <<-corrSign
  current.proc$keggmap$corrThresh <<-corrThresh
  current.proc$keggmap$corrPval <<-corrPval
  
  if(type=="corr"){
    corrThresh <- as.numeric(corrThresh)
    corrPval <- as.numeric(corrPval)
    if(!exists("phyloseq_objs")){
      phyloseq_objs <- ov_qs_read("phyloseq_objs.qs")
    }
    if(!(keggid %in% current.proc$keggNet$Match)){
      current.msg <<- "The selected compound is not provided in your input data! Please choose the related compounds!"
      return(0)
    }
    if(metDataType == "peak"){
      qvecidx =  which(current.proc$keggNet$Match==keggid)
      adduct = current.proc$keggNet$adduct[qvecidx]
      if(length(interaction(adduct,primary_ions))>0){
        qvec = current.proc$keggNet$Query[which(current.proc$keggNet$Match==keggid)][which(adduct %in% primary_ions)]
      }else{
        qvec =  current.proc$keggNet$Query[which(current.proc$keggNet$Match==keggid)] 
      }
      print(paste0(length(qvec)," peaks related! The plots take longer time."))
    }else{
      qvec =  current.proc$keggNet$Query[which(current.proc$keggNet$Match==keggid)] 
      
    }
    
    
    current.proc$keggmap$current_qvec<<-qvec
    
    micdat <- phyloseq_objs$count_tables[[taxalvl]]
    
    metdat <- current.proc$met$data.proc[qvec,,drop=FALSE]
    if(grepl("u-",corrMethod)){
      cor.method = "univariate"
      cor.stat = gsub("u-","",corrMethod)
      
    }else if(grepl("p-",corrMethod)){
      cor.method = "partial"
      cor.stat = gsub("p-","",corrMethod)
      
    }else if(corrMethod=="discor"){
      cor.method = "discor"
      cor.stat = "discor"
    }
    
    if(nrow(micdat)>2000){
      if(micDataType=="ko"){
        keepft = rownames(current.proc$mic$res_deAnal)[1:2000]
      }else{
        keepft =phyloseq_objs$res_deAnal[[taxalvl]] [1:2000]
      }
      micdat <-  micdat[rownames( micdat) %in%keepft, ]
      
    }
    
    res.corr <- DoM2Mcorr(micdat,metdat,cor.method,cor.stat,taxalvl)
    
    if(is.null(res.corr$corr.mat)| length(res.corr$corr.mat)==1){
      corr.mat <- 0
      corr.pval <- 0
      current.msg<<-"No correlation is detected using the selected parameters! Please adjust the parameters!"
      return(0)
    }else{
      
      if(!is.matrix(res.corr$corr.mat)){
        corr.mat <- as.matrix(res.corr$corr.mat)
      }else{
        corr.mat <- res.corr$corr.mat
      }
      colnames(corr.mat) <- qvec
      corr.mat <- reshape2::melt(corr.mat,value.name = "correlation")
      
      if(!is.null(res.corr$corr.pval) & length(res.corr$corr.pval)>1){
        if(!is.matrix(res.corr$corr.pval)){
          corr.pval <- as.matrix(res.corr$corr.pval)
        }else{
          corr.pval <- res.corr$corr.pval
        }
        corr.pval <-  reshape2::melt(corr.pval,value.name = "pval")
        corr.mat$pval <- corr.pval$pval
        #  corr.mat <- corr.mat[which(corr.mat$pval < corrPval),]
      }
      fast.write(corr.mat, file=paste(imgNm, ".csv", sep=""), row.names=F);
      current.proc$keggmap$corrplot <<- corr.mat
      if(corrSign=="positive"){
        corr.mat <- corr.mat[which(corr.mat$correlation>0),]
      }else if(corrSign=="negative"){
        corr.mat <- corr.mat[which(corr.mat$correlation< 0),]  
      }
      
      library(dplyr)   # needed by the filter/group_by below in EVERY branch + the plot loop
      if(nrow(corr.mat)>0 & length(unique(corr.mat$Var2))==1){
        corr.mat <- corr.mat[1:min(topNum,nrow(corr.mat)),]
        names(corr.mat)[1:2] <- c("mic","met")
        colnm = 1
        wb=6
        hb = max(0.25*nrow(corr.mat),2.5)
        wc=7
        hc = 8
      }else if(nrow(corr.mat)>0 & length(unique(corr.mat$Var2))>1){
        names(corr.mat)[1:2] <- c("mic","met")
        corr.mat <-  corr.mat[order(corr.mat$correlation,decreasing = T),] %>% 
          group_by(met) %>%
          mutate(idx=1:length(mic)) %>% 
          filter(idx<(min(topNum,nrow(corr.mat))+1))
        colnm = 2
        wb= 8
        hb = min(0.25*nrow(corr.mat)/2,60)
        wc= 12
        hc = 3*length(qvec)
      }else{
        current.msg<<-"No correlation is detected using the selected parameters! Please adjust the parameters!"
        return(0)
      }
      ylim0 = min(min(corr.mat$correlation)-0.1,-0.1)
      ylim1 = max(corr.mat$correlation)+0.1
      
      require("Cairo");
      library(ggplot2);
      library(viridis);
      library(geomtextpath)
      
      barplot <- vector("list",length=length(qvec))
      circleplot <- vector("list",length=length(qvec))
      for(pl in 1:length(qvec)){
        plot.df <- corr.mat %>% filter(met==qvec[pl]) 
        plot.df <-   plot.df[order(abs(plot.df$correlation)),]
        plot.df$mic <- factor(plot.df$mic,levels = unique(plot.df$mic))
        plot.df$met <- factor(plot.df$met,levels = unique(plot.df$met))
        
        if("pval" %in% colnames(plot.df)){
          
          barplot[[pl]] <-  ggplot(plot.df, aes(x=mic, y=correlation,fill= pval)) + 
            scale_fill_viridis_c(option = "plasma",alpha = 0.8)+
            geom_bar(stat = "identity") + 
            ggtitle(unname(current.proc$id2nm[qvec[pl]]))+
            xlab("")+theme_minimal()+coord_flip() 
          if(length(qvec)>1){
            barplot[[pl]] <-  barplot[[pl]] +theme(legend.key.size = unit(0.45, 'cm'))
          }
          if(nrow(plot.df)>2 ){
            angle <-  90 - 360 * (1:nrow(plot.df)-0.5) /nrow(plot.df)
            plot.df$hjust<-ifelse( angle < -90, 1, 0)
            plot.df$angle<-ifelse(angle < -90, angle+180, angle) 
            plot.df$yh <- 0.05
            if(length(which(plot.df$correlation>0))>0){
              pidx <- which(plot.df$correlation>0)
              lidx <- which(plot.df$correlation>0 & nchar(as.character(plot.df$mic))>20)
              plot.df$yh[pidx] <-  max(plot.df$correlation)-nchar(as.character(plot.df$mic[pidx]))/100
              sidx <- which((plot.df$yh[pidx]-(plot.df$correlation[pidx]+0.05))>0)
              plot.df$yh[pidx[sidx]] <- plot.df$correlation[pidx[sidx]]+0.05
              plot.df$yh[lidx] <- max(plot.df$correlation)-0.2-nchar(as.character(plot.df$mic[lidx]))/100
            }
            if(pl%%2==0){
              yl=""
            }else{
              yl="correlation"
            }
            circleplot[[pl]] <-  ggplot(plot.df,aes(x=mic, y=correlation,fill= pval))+
              geom_bar(stat="identity", color="black")+
              ylim(ylim0,ylim1) + xlab("")+ylab(yl)+
              theme_minimal() + ggtitle(unname(current.proc$id2nm[qvec[pl]]))+
              geom_text(data=plot.df, aes(x=mic, y=yh, label=mic, hjust=hjust), color="black", fontface="bold",alpha=0.8, size=3, angle= plot.df$angle, inherit.aes = FALSE )+ 
              coord_polar(start = 0) +scale_fill_viridis_c(option = "plasma",alpha = 0.7)+
              theme(
                axis.text.x = element_blank(),
                # axis.text.y = element_text(hjust = -15),
                # plot.margin = margin(1, 1, 1, 1, "cm")
              )  
            if(length(qvec)>1){
              circleplot[[pl]] <-  circleplot[[pl]] + theme(legend.key.size = unit(0.4, 'cm'))
            }
          }else{
            current.msg<<-"Circle plot is not supported when associated taxa are less than 3!" 
          }
          
          
        }else{
          
          barplot[[pl]] <-  ggplot(plot.df, aes(x=mic, y=correlation,fill= correlation)) + 
            scale_fill_viridis_c(option = "plasma",alpha = 0.8)+
            geom_bar(stat = "identity") + xlab("")+ theme_minimal()+
            coord_flip() + ggtitle(unname(current.proc$id2nm[qvec[pl]]))
          
          if(nrow(plot.df)>2){
            angle <-  90 - 360 * (1:nrow(plot.df)-0.5) /nrow(plot.df)
            plot.df$hjust<-ifelse( angle < -90, 1, 0)
            plot.df$angle<-ifelse(angle < -90, angle+180, angle)
            plot.df$yh <- 0.05
            if(length(which(plot.df$correlation>0))>0){
              pidx <- which(plot.df$correlation>0)
              lidx <- which(plot.df$correlation>0 & nchar(as.character(plot.df$mic))>20)
              plot.df$yh[pidx] <-  max(plot.df$correlation)-nchar(as.character(plot.df$mic[pidx]))/100
              sidx <- which((plot.df$yh[pidx]-(plot.df$correlation[pidx]+0.05))>0)
              plot.df$yh[pidx[sidx]] <- plot.df$correlation[pidx[sidx]]+0.05
              plot.df$yh[lidx] <- max(plot.df$correlation)-0.2-nchar(as.character(plot.df$mic[lidx]))/100
            }
            circleplot[[pl]] <-  ggplot(plot.df,aes(x=mic, y=correlation,fill= correlation))+
              geom_bar(stat="identity", color="black")+
              ylim(ylim0,ylim1) + xlab("")+
              theme_minimal() +
              geom_text(data=plot.df, aes(x=mic, y=yh, label=mic, hjust=hjust), color="black", fontface="bold",alpha=0.8, size=3, angle= plot.df$angle, inherit.aes = FALSE )+ 
              coord_polar(start = 0) +scale_fill_viridis_c(option = "plasma",alpha = 0.7)+
              theme(
                axis.text.x = element_blank()
              ) + ggtitle(unname(current.proc$id2nm[qvec[pl]]))
            
          }else{
            current.msg<<-"Circle plot is not supported when associated taxa are less than 3!"
            
          }
          
        }
      }
      library(grid)
      library(gridExtra)
      library(gridGraphics);
      library(cowplot)
      imgNm.bar <- paste("barplot_",imgNm,  ".png",sep="");
      imgNm.circle <- paste("circleplot_",imgNm,  ".png",sep="");
      Cairo(file=imgNm.bar, width=wb, height=hb, type="png", bg="white", unit="in", dpi=default.dpi);
      grid.arrange(grobs =barplot, ncol=colnm)
      dev.off();
      if(exists("circleplot")){
        Cairo(file=imgNm.circle, width=wc, height=hc, type="png", bg="white", unit="in", dpi=default.dpi);
        grid.arrange(grobs =circleplot, ncol=colnm)
        dev.off();
      }
      #print("accociation plot done")
      
      # write json
      mic = corr.mat$mic; if(length(mic) ==1) { mic <- matrix(mic) };
      met = corr.mat$met; if(length(met) ==1) { met <- matrix(met) };
      correlation = corr.mat$correlation; if(length(correlation) ==1) { correlation <- matrix(correlation) };
      pval = corr.mat$pval; if(length(pval) ==1) { pval <- matrix(pval) };
      fdr <- p.adjust(corr.mat$pval, "fdr"); if(length(fdr) ==1) { fdr <- matrix(fdr) };
      
      json.res <- list(mic = mic,
                       met = met,
                       correlation = correlation,
                       pval = pval,
                       fdr = fdr);
      
      json.mat <- RJSONIO::toJSON(json.res);
      json.nm <- paste(imgNm, ".json", sep="");
      sink(json.nm)
      cat(json.mat);
      sink();
      
    }
    
  }else{
    
    if(micDataType=="otu" & !is.null(keggid)){
      if(!(exists("gem",current.proc))){
        met.map <- MetaboIDmap(netModel="gem", predDB="agora", IDtype=metIDType);
      }
      if(!exists("gem.mic.map.qs")){
        mic.map <- MicIDmap(predModel="gem",predDB="agora",taxalvl="")
      }
      
      M2Mprediction(model="gem", predDB="agora",taxalvl="all",metType=metIDType)
      current.proc$meta_para$analysis.var<<-selected.meta.data
      PerformFeatDEAnalyse(NA,taxalvl=taxalvl, 0, analysisVar=selected.meta.data, adjustedVar=NULL);
      
      PerformPairDEAnalyse(NA,taxalvl=taxalvl, overlay="T", initDE="0", analysisVar=selected.meta.data, adjustedVar=NULL);
      
      predDE <- current.proc$predDE
      qvec =  current.proc$keggNet$Query[match(keggid,current.proc$keggNet$Match)] 
      
      data.plot = predDE[which(predDE$met==qvec),c(4,5,2)]
    }else{
      
      
      PerformFeatDEAnalyse(NA,taxalvl="OTU", 0,  analysisVar=selected.meta.data, adjustedVar=NULL);
      performeCorrelation(NA,taxalvl="OTU",initDE=0)
      
    }
    
    
    if(nrow(data.plot)==0){
      return(0)
      current.msg<<-"no mtached metabolite was found"
    }
    if(nrow(data.plot)>20){
      data.plot = data.plot[1:20,]
    }
    
    data.plot$`-log(p)` = -log(data.plot$p_value)
    data.plot <- data.plot[order(data.plot$p_value,decreasing = T),]
    data.plot$mic <- factor(data.plot$mic,levels = data.plot$mic)
    
    require("Cairo");
    library(ggplot2);
    library(viridis);
    imgNm <- paste(imgNm,  ".png",sep="");
    Cairo(file=imgNm, width=5, height=5, type="png", bg="white", unit="in", dpi=default.dpi);
    p1 <- ggplot(data.plot, aes(x=mic, y=`-log(p)`,fill=`-log(p)`)) + 
      scale_fill_viridis_c(option = "plasma",alpha = 0.8)+
      geom_bar(stat = "identity") + xlab("")+
      coord_flip()
    print(p1)
    dev.off();
    
  }
  
  
  print("plot done")
  return(1)
}



UpdateAssociationPlot <- function(imgNm,topNum=10){
  current.msg<<-"null"
  topNum = as.numeric(topNum)
  corr.mat <-current.proc$keggmap$corrplot
  corrSign<-current.proc$keggmap$corrSign
  qvec <- current.proc$keggmap$current_qvec
  library(dplyr)
  if(corrSign=="positive"){
    corr.mat <- corr.mat[which(corr.mat$correlation>0),]
  }else if(corrSign=="negative"){
    corr.mat <- corr.mat[which(corr.mat$correlation< 0),]
  }
  
  if(is.null(corr.mat) | nrow(corr.mat)==0){
    current.msg<<-"Correlation failed! Please check the parameters"
    return(0)
  }
  names(corr.mat)[1:2] <- c("mic","met")
  if(nrow(corr.mat)>0 & length(unique(corr.mat$met))==1){
    corr.mat <- corr.mat[1:min(topNum,nrow(corr.mat)),]
    colnm = 1
    wb=6
    hb = max(0.25*nrow(corr.mat),2.5)
    wc=6
    hc = 7
  }else if(nrow(corr.mat)>0 & length(unique(corr.mat$met))>1){
    
    corr.mat <-  corr.mat[order(corr.mat$correlation,decreasing = T),] %>% 
      group_by(met) %>%
      mutate(idx=1:length(mic)) %>% 
      filter(idx<(min(topNum,nrow(corr.mat))+1))
    colnm = 2
    wb= 8
    hb = min(0.25*nrow(corr.mat)/2,60)
    wc= 12
    hc = 3*length(qvec)
  }else{
    current.msg<<-"No correlation is detected using the selected parameters! Please adjust the parameters!"
    return(0)
  }
  ylim0 = min(min(corr.mat$correlation)-0.1,-0.1)
  ylim1 = max(corr.mat$correlation)+0.1
  require("Cairo");
  library(ggplot2);
  library(viridis);
  library(geomtextpath)
  
  barplot <- vector("list",length=length(qvec))
  circleplot <- vector("list",length=length(qvec))
  for(pl in 1:length(qvec)){
    plot.df <- corr.mat %>% filter(met==qvec[pl]) 
    plot.df <-   plot.df[order(abs(plot.df$correlation)),]
    plot.df$mic <- factor(plot.df$mic,levels = unique(plot.df$mic))
    plot.df$met <- factor(plot.df$met,levels = unique(plot.df$met))
    
    if("pval" %in% colnames(plot.df)){
      
      barplot[[pl]] <-  ggplot(plot.df, aes(x=mic, y=correlation,fill= pval)) + 
        scale_fill_viridis_c(option = "plasma",alpha = 0.8)+
        geom_bar(stat = "identity") + 
        ggtitle(qvec[pl])+
        xlab("")+theme_minimal()+coord_flip() 
      if(length(qvec)>1){
        barplot[[pl]] <-  barplot[[pl]] +theme(legend.key.size = unit(0.45, 'cm'))
      }
      if(nrow(plot.df)>2 ){
        angle <-  90 - 360 * (1:nrow(plot.df)-0.5) /nrow(plot.df)
        plot.df$hjust<-ifelse( angle < -90, 1, 0)
        plot.df$angle<-ifelse(angle < -90, angle+180, angle) 
        plot.df$yh <- 0.05
        if(length(which(plot.df$correlation>0))>0){
          pidx <- which(plot.df$correlation>0)
          lidx <- which(plot.df$correlation>0 & nchar(as.character(plot.df$mic))>20)
          plot.df$yh[pidx] <-  max(plot.df$correlation)-nchar(as.character(plot.df$mic[pidx]))/100
          sidx <- which((plot.df$yh[pidx]-(plot.df$correlation[pidx]+0.05))>0)
          plot.df$yh[pidx[sidx]] <- plot.df$correlation[pidx[sidx]]+0.05
          plot.df$yh[lidx] <- max(plot.df$correlation)-0.2-nchar(as.character(plot.df$mic[lidx]))/100
        }
        if(pl%%2==0){
          yl=""
        }else{
          yl="correlation"
        }
        circleplot[[pl]] <-  ggplot(plot.df,aes(x=mic, y=correlation,fill= pval))+
          geom_bar(stat="identity", color="black")+
          ylim(ylim0,ylim1) + xlab("")+ylab(yl)+
          theme_minimal() +  ggtitle(qvec[pl])+
          geom_text(data=plot.df, aes(x=mic, y=yh, label=mic, hjust=hjust), color="black", fontface="bold",alpha=0.8, size=3, angle= plot.df$angle, inherit.aes = FALSE )+ 
          coord_polar(start = 0) +scale_fill_viridis_c(option = "plasma",alpha = 0.7)+
          theme(
            axis.text.x = element_blank(),
            # axis.text.y = element_text(hjust = -15),
            # plot.margin = margin(1, 1, 1, 1, "cm")
          )  
        if(length(qvec)>1){
          circleplot[[pl]] <-  circleplot[[pl]] + theme(legend.key.size = unit(0.4, 'cm'))
        }
      }else{
        current.msg<<-"Circle plot is not supported when associated taxa are less than 3!" 
      }
      
      
    }else{
      
      barplot[[pl]] <-  ggplot(plot.df, aes(x=mic, y=correlation,fill= correlation)) + 
        scale_fill_viridis_c(option = "plasma",alpha = 0.8)+
        geom_bar(stat = "identity") + xlab("")+ theme_minimal()+
        coord_flip() + ggtitle(qvec[pl])
      
      if(nrow(plot.df)>2){
        angle <-  90 - 360 * (1:nrow(plot.df)-0.5) /nrow(plot.df)
        plot.df$hjust<-ifelse( angle < -90, 1, 0)
        plot.df$angle<-ifelse(angle < -90, angle+180, angle)
        plot.df$yh <- 0.05
        if(length(which(plot.df$correlation>0))>0){
          pidx <- which(plot.df$correlation>0)
          lidx <- which(plot.df$correlation>0 & nchar(as.character(plot.df$mic))>20)
          plot.df$yh[pidx] <-  max(plot.df$correlation)-nchar(as.character(plot.df$mic[pidx]))/100
          sidx <- which((plot.df$yh[pidx]-(plot.df$correlation[pidx]+0.05))>0)
          plot.df$yh[pidx[sidx]] <- plot.df$correlation[pidx[sidx]]+0.05
          plot.df$yh[lidx] <- max(plot.df$correlation)-0.2-nchar(as.character(plot.df$mic[lidx]))/100
        }
        circleplot[[pl]] <-  ggplot(plot.df,aes(x=mic, y=correlation,fill= correlation))+
          geom_bar(stat="identity", color="black")+
          ylim(ylim0,ylim1) + xlab("")+
          theme_minimal() +
          geom_text(data=plot.df, aes(x=mic, y=yh, label=mic, hjust=hjust), color="black", fontface="bold",alpha=0.8, size=3, angle= plot.df$angle, inherit.aes = FALSE )+ 
          coord_polar(start = 0) +scale_fill_viridis_c(option = "plasma",alpha = 0.7)+
          theme(
            axis.text.x = element_blank()
          ) + ggtitle(qvec[pl])
        
      }else{
        current.msg<<-"Circle plot is not supported when associated taxa are less than 3!"
        
      }
      
    }
  }
  
  library(grid)
  library(gridExtra)
  library(gridGraphics);
  library(cowplot)
  imgNm.bar <- paste("barplot_",imgNm,  ".png",sep="");
  imgNm.circle <- paste("circleplot_",imgNm,  ".png",sep="");
  Cairo(file=imgNm.bar, width=wb, height=hb, type="png", bg="white", unit="in", dpi=default.dpi);
  grid.arrange(grobs =barplot, ncol=colnm)
  dev.off();
  if(exists("circleplot")){
    Cairo(file=imgNm.circle, width=wc, height=hc, type="png", bg="white", unit="in", dpi=default.dpi);
    grid.arrange(grobs =circleplot, ncol=colnm)
    dev.off();
  }
  print("Update accociation plot done")
  
  # write json
  mic = corr.mat$mic; if(length(mic) ==1) { mic <- matrix(mic) };
  met = corr.mat$met; if(length(met) ==1) { met <- matrix(met) };
  correlation = corr.mat$correlation; if(length(correlation) ==1) { correlation <- matrix(correlation) };
  pval = corr.mat$pval; if(length(pval) ==1) { pval <- matrix(pval) };
  fdr <- p.adjust(corr.mat$pval, "fdr"); if(length(fdr) ==1) { fdr <- matrix(fdr) };
  
  json.res <- list(mic = mic,
                   met = met,
                   correlation = correlation,
                   pval = pval,
                   fdr = fdr);
  
  json.mat <- RJSONIO::toJSON(json.res);
  json.nm <- paste(imgNm, ".json", sep="");
  sink(json.nm)
  cat(json.mat);
  sink();
  
}

tuneKOmap <- function(){
  edges.ko = ov_qs_read(.mmp.lib.path("ko.info.qs"))
  include = rownames(current.proc$mic$data.proc)
  edges.ko = edges.ko[which(edges.ko$ko %in% include),]
  includeInfo = list(edges=edges.ko)
  includeInfo$nodes = unique(edges.ko$met)
  
  json.mat <- rjson::toJSON(includeInfo);
  sink("includeInfo.json");
  cat(json.mat);
  sink();
  
}

###########################################################
####################3DScatter Plot#########################
###########################################################
###########################################################


DoDimensionReductionIntegrative <- function(mbSetObj, reductionOpt, method="globalscore", dimn,analysisVar,diabloPar=0.2, taxLevels=NULL){
  if(!exists("my.reduce.dimension")){
    .load.scripts.on.demand("utils_dimreduction.Rc");
  }
  if(analysisVar=="null"){
    analysisVar = current.proc$meta_para$analysis.var
  }
  ## taxLevels: optional character vector of taxonomy levels to integrate at
  ## (e.g. c("OTU","Species","Genus") for the workflow sweep). NULL — the
  ## default and every manual call — keeps the single-level behaviour.
  return(my.reduce.dimension(mbSetObj, reductionOpt, method,dimn, analysisVar,diabloPar, taxLevels=taxLevels));
}

GetMofaRes <- function(){
  if(!file.exists("mofa_result.qs")) return(0)
  mofa_result <- ov_qs_read("mofa_result.qs")
  tax_name <- mofa_result$tax_name
  met_features <- mofa_result$met_features
  loading_ids <- mofa_result$loading_ids

  mofa_pos <- mofa_result$pos.xyz
  mofa_loading <- mofa_result$loading.pos.xyz

  mofa_pos_xyz <- mofa_pos[, 1:min(3, ncol(mofa_pos)), drop=FALSE]
  pos.xyz <- setNames(list(mofa_pos_xyz), tax_name)

  num_factors <- ncol(mofa_loading) - 1
  loading_xyz <- mofa_loading[, 1:num_factors, drop=FALSE]
  loading.pos.xyz <- setNames(list(as.data.frame(loading_xyz)), tax_name)
  loadingNames <- setNames(list(loading_ids), tax_name)

  omics_vec <- ifelse(loading_ids %in% met_features, "metabolomics", "microbiome")
  var.exp <- mofa_result$var.exp

  sel <- if(exists("mofa.selected.factors")) mofa.selected.factors else c(1,2,3)
  misc <- setNames(list(list(
    pct2 = list(microbiome = unname(var.exp[sel, 1] * 100), metabolomics = unname(var.exp[sel, 2] * 100),
                both = unname(rowSums(var.exp[sel, , drop=FALSE]) * 100)),
    mofa_factors = sel,
    var.exp = var.exp
  )), tax_name)

  mbSetObj <- .get.mbSetObj(NA)
  newmeta <- current.proc$meta_para$sample_data

  mofa.res <- list()
  mofa.res$pos.xyz <- pos.xyz
  mofa.res$loading.pos.xyz <- loading.pos.xyz
  mofa.res$loadingNames <- loadingNames
  mofa.res$misc <- misc
  mofa.res$newmeta <- newmeta
  mofa.res$omics_vec <- omics_vec

  combined.res <- ov_qs_read("combined.res.qs")

  hit.inx <- mapply(function(x,y) match(x,y), loadingNames, combined.res$enrich_ids)
  loadingSymbols <- mapply(function(x,y) y[x], hit.inx, combined.res$enrich_ids)
  if(!is.list(loadingSymbols)){
    loadingSymbols <- setNames(list(loadingSymbols), names(loadingNames))
  }

  pos.xyz <- lapply(pos.xyz, function(x) as.data.frame(x)[,1:min(3,ncol(x)), drop=FALSE])
  pos.xyz <- lapply(pos.xyz, function(x) unitAutoScale(x))
  pos.xyz <- lapply(pos.xyz, "rownames<-", rownames(mofa_pos))
  loading.pos.xyz <- lapply(loading.pos.xyz, as.data.frame)
  loading.pos.xyz <- lapply(loading.pos.xyz, unitAutoScale)

  mofa.res$pos.xyz <- pos.xyz
  mofa.res$loading.pos.xyz <- loading.pos.xyz
  mofa.res$loadingNames <- loadingNames
  mofa.res$loading.enrich <- loadingSymbols

  shadow_save(mofa.res, "mofa.res.full.qs")
  shadow_save(mofa.res, "mofa.res.qs")

  reductionOptGlobal <<- "mofa"
  mbSetObj$analSet$dimrdc <- "mofa"
  .set.mbSetObj(mbSetObj)
  return(1)
}

ApplyMofaFactorSelection <- function(){
  if(!exists("mofa.selected.factors")) return(1)
  # Read full 5-factor data
  mofa.res <- shadow_qread("mofa.res.full.qs")
  sel <- mofa.selected.factors
  for(lvl in names(mofa.res$pos.xyz)){
    pos <- mofa.res$pos.xyz[[lvl]]
    ld <- mofa.res$loading.pos.xyz[[lvl]]
    if(max(sel) <= ncol(pos)){
      mofa.res$pos.xyz[[lvl]] <- unitAutoScale(as.data.frame(pos[, sel, drop=FALSE]))
      mofa.res$loading.pos.xyz[[lvl]] <- unitAutoScale(as.data.frame(ld[, sel, drop=FALSE]))
    }
    # Update pct2 to reflect selected factors
    var.exp <- mofa.res$misc[[lvl]]$var.exp
    mofa.res$misc[[lvl]]$pct2 <- list(
      microbiome = unname(var.exp[sel, 1] * 100),
      metabolomics = unname(var.exp[sel, 2] * 100),
      both = unname(rowSums(var.exp[sel, , drop=FALSE]) * 100)
    )
    mofa.res$misc[[lvl]]$mofa_factors <- sel
  }
  shadow_save(mofa.res, "mofa.res.qs")
  return(1)
}

doScatterJsonPair <- function(filenm,analysisVar,taxrank="genus"){
   
  if(!exists("my.json.scatter.pair")){
    .load.scripts.on.demand("utils_scatter_json.Rc");    
  }
  
  return(my.json.scatter.pair(filenm,current.proc$meta_para$analysis.var, taxrank));
}

DoStatComparisonVis <- function(filenm, alg, meta, selected, meta.vec, omicstype, taxalvl,nonpar=FALSE){
  
  mbSetObj <- .get.mbSetObj(NA);
  
  if(taxalvl=="null"|taxalvl=="NULL"|is.null(taxalvl)){
    taxalvl="OTU"
  }
  
  if(meta == "null"){
    meta = 1;
  }
  combined.res <- ov_qs_read("combined.res.qs")
  if(meta.vec == "NA"){ # process page
    #if(dataSet$name != filenm){
    dataSet <- readRDS(filenm);
    #}
  }else{
    
    if(omicstype != "NA"){
      
      if(omicstype %in% c("microbiome","mic")){
        data <-  ov_qs_read("phyloseq_objs.qs") 
        data<- data$count_tables[[taxalvl]]
        
      }else{
        data<- current.proc$met$data.proc
        
      }
      
      
    }else{
      data.mic <- current.proc$mic$data.proc
      data.met <- current.proc$met$data.proc
      
    }
  }
  
  if(meta.vec == "NA"){ # process page
    if(meta == ""){
      meta=1;
    }
    metavec = current.proc$meta_para$sample_data
    sel = unique(metavec)
  }else{
    metavec <- strsplit(meta.vec, "; ")[[1]];
    sel <- strsplit(selected, "; ")[[1]];
  }
  
  combined.res$meta$newcolumn = metavec
  metadf = combined.res$meta
  metadf = metadf[which(metadf$omics==omicstype),]
  
  
  sel_meta1 = metadf[which(metadf[,"newcolumn"] %in% sel[1]),]
  sel_meta2 = metadf[which(metadf[,"newcolumn"] %in% sel[2]),] 
  
  nms1 <- rownames(sel_meta1)
  nms2 <- rownames(sel_meta2)
  sel_meta_more_than_2 = metadf[which(metadf[,"newcolumn"] %in% sel),]
  nms <- rownames(sel_meta_more_than_2)
  sample_type <- mbSetObj$dataSet$meta_info
  
  newcol_disc <- c(T);
  names(newcol_disc) <- "newcolumn";
  newcol_cont <- c(F);
  names(newcol_cont) <- "newcolumn";
  sample_type$disc_inx <- c(sample_type$disc.inx, newcol_disc);
  sample_type$cont_inx <- c(sample_type$cont.inx, newcol_cont);
  
  if(alg=="ttest"){
    res <- PerformFastUnivTests(data,factor(metadf[,"newcolumn"]),F,F)
  }else if(alg =="kruskal"){
    res <- PerformFastUnivTests(data,factor(metadf[,"newcolumn"]),F,T)
  }else if(alg =="limma"){
    metadf[,meta] <- metadf[,"newcolumn"]
    res <- performLimma(data,metadf,sample_type,meta)
  }
  res = res[,c(1,2)]
  rownames(res) = rownames(data)
  colnames(res) = c("stat", "p_value")
  
  res = na.omit(res)
  res = res[order(res[,2], decreasing=FALSE),]
  pvals <- p.adjust(res[,"p_value"],method="BH");
  res = cbind(res, pvals)
  res = cbind(res, rownames(res))
  de = res
  de[de == "NaN"] = 1
  #print(head(de));
  pv = as.numeric(de[,"p_value"])
  pv_no_zero = pv[pv != 0]
  minval = min(pv_no_zero)
  pv[pv == 0] = minval/2
  pvals <- -log10(pv);
  colorb<- ComputeColorGradient(pvals, "black");
  sizes <- as.numeric(rescale2NewRange(-log10(pv), 15, 35));
  res = cbind(res, colorb);
  res = cbind(res, sizes);
  
  #ids <- names(dataSet$enrich_ids[order(match(combined.res$enrich_ids,rownames(res)))])
  res = cbind(res, rownames(res));
  colnames(res) = c("stat", "p_value", "p_adj", "ids", "color", "size","name");
  res= as.matrix(res)
  library(RJSONIO)
  sink(filenm);
  cat(toJSON(res));
  sink();
  
  if(meta.vec == "NA"){
    filenm = "OK";
    combined.res[[omicstype]]$comp.res = de;
    combined.res$sel.meta = meta
  }
  
  return(filenm)
}


.calNMI<-function (x, y){
  x <- as.vector(x)
  y <- as.vector(y)
  mutual.info <- (.mutualInformation(x, y)/sqrt(.entropy(x) * 
                                                  .entropy(y)))
  return(max(0, mutual.info, na.rm = TRUE))
}


###########################################################
####################list input################################
###########################################################
###########################################################


PrepareListInput<-function(mbSetObj, qvec, omic){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  mbSetObj$inputType <- "list";
  mbSetObj$micDataType <- "otu"
  lines <- unlist(strsplit(qvec, "\r|\n|\r\n")[1]);
  if(substring(lines[1],1,1)=="#"){
    lines <- lines[-1];
  }
  mbSetObj$dataSet[[omic]][["original"]] <- lines;
  inputType <<- "list"
  return(.set.mbSetObj(mbSetObj))
}

SetListInfo <-function(mbSetObj,taxalvl){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  mbSetObj$paraSet<-list()
  mbSetObj$paraSet$taxalvl <-taxalvl
  mbSetObj$paraSet$metDataType <-metDataType
  mbSetObj$paraSet$metIDType <-metIDType
  taxalvl<<-taxalvl
  return(.set.mbSetObj(mbSetObj))
}

PerformMicNameMap <- function(mbSetObj,taxalvl){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  mic.map = data.frame(Query=mbSetObj$dataSet$mic$original,agora=NA,embl=NA,kegg=NA,ncbi=NA,stringsAsFactors = F)
  taxMapLong <- ov_qs_read(.mmp.lib.path("agora_tax.qs"))[[taxalvl]]
  names(taxMapLong)[1] <- "taxa"
  
  mic.map$agora <- taxMapLong[match(mic.map$Query,taxMapLong$taxa),1]
  
  mic.map$ncbi <- taxMapLong$ncbi_id[match(mic.map$agora,taxMapLong$taxa)]
  
  taxMapLong <- ov_qs_read(.mmp.lib.path("embl_tax.qs"))[[taxalvl]]
  names(taxMapLong)[1] <- "taxa"
  mic.map$embl <- taxMapLong[match(mic.map$Query,taxMapLong$taxa),1]
  
  mic.map$ncbi[is.na(mic.map$ncbi)] <- taxMapLong$ncbi_id[match(mic.map$embl[is.na(mic.map$ncbi)],taxMapLong$taxa)]
  
  taxMapKEGG <- ov_qs_read(.mmp.lib.path("taxMapKEGG.qs"))[[taxalvl]]
  taxMapLong <- taxMapKEGG[["info"]]
  names(taxMapLong)[1] <- "taxa"
  mic.map$kegg <- taxMapLong[match(mic.map$Query,taxMapLong$taxa),1]
  
  mic.map$ncbi[is.na(mic.map$ncbi)] <- taxMapLong$id[match(mic.map$kegg[is.na(mic.map$ncbi)],taxMapLong$taxa)]
  
  mtchidx <-  taxMapKEGG[which(names(taxMapKEGG) %in% mic.map$Query)]
  mtcls <<- unique(unlist(mtchidx))
  
  fast.write(mic.map, paste("taxa_match_result.csv"));
  
  mbSetObj$analSet$mic.map = mic.map
  mbSetObj$analSet$mtcls = mtcls
  
  return(.set.mbSetObj(mbSetObj))
}


PerformMetNameMap <- function(mbSetObj,metIDType="kegg"){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  met.map = data.frame(Query=mbSetObj$dataSet$met$original,agora=NA,embl=NA,kegg=NA,stringsAsFactors = F)
  
  res = MetaboIDmap("gem","agora",metIDType,met.map$Query)
  met.map$agora_id = res$Match[match( met.map$Query,res$Query)]
  res = MetaboIDmap("gem","embl",metIDType,met.map$Query)
  met.map$embl_id = res$Match[match( met.map$Query,res$Query)]
  
  if(metIDType !='name'){
    metInfo <- ov_qs_read(.mmp.lib.path("synonymGem.qs"));
    met.map$agora = metInfo$Name[match(met.map$agora_id,metInfo$metID)]
    met.map$embl = metInfo$Name[match(met.map$embl_id,metInfo$metID)]
  }
  
  if(metIDType=="kegg"){
    met.map$kegg = met.map$Query
    metInfo <- ov_qs_read(.mmp.lib.path("general_kegg2name.qs"));
    
    met.map$name <- metInfo$Name[match(met.map$kegg,metInfo$ID)]
    met.map$node <- metInfo$node[match(met.map$kegg,metInfo$ID)]
  }else{
    res = MetaboIDmap("keggNet","kegg",metIDType,met.map$Query)
    met.map$kegg = res$Match[match( met.map$Query,res$Query)]
    met.map$name = res$Name
    met.map$node = res$Node
  }
  
  fast.write(met.map, paste("metabolite_match_result.csv"));
  
  mbSetObj$analSet$met.map = met.map
  
  return(.set.mbSetObj(mbSetObj))
}

GetMicMapCol <-function(mbSetObj, colInx){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  if(colInx==0){
    return(rownames(mbSetObj$analSet$mic.map));
  }else{
    return(mbSetObj$analSet$mic.map[,colInx]);
  }
  
}

GetMetMapCol <-function(mbSetObj, colInx){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  if(colInx==0){
    return(rownames(mbSetObj$analSet$met.map));
  }else{
    return(mbSetObj$analSet$met.map[,colInx]);
  }

}

#'KEGG ids the selected metabolic model can actually predict
#'@description A genome-scale metabolic model covers roughly a thousand metabolites, so most
#'compounds on the KEGG map fall outside it. The network used to render every compound as
#'clickable and only refuse afterwards, one node at a time. The viewer asks for this set up
#'front so it can dim the compounds it cannot answer for.
#'@export
GetGemSupportedKeggIds <- function(mbSetObj, predDB="agora"){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  met.map <- mbSetObj$analSet$met.map;
  if(is.null(met.map) || is.null(met.map$kegg) || !(predDB %in% colnames(met.map))){
    return(character(0));
  }
  ids <- met.map$kegg[which(!is.na(met.map[, predDB]))];
  ids <- unique(ids[!is.na(ids) & nzchar(ids)]);
  return(ids);
}

PerformMetListEnrichment <- function(mbSetObj, contain,file.nm){
    mbSetObj <- .get.mbSetObj(mbSetObj);
 
  if(contain=="bac"){
    current.set <- ov_qs_read(.mmp.lib.path("kegg_bac_mummichog.qs"))$pathways$cpds
    
  }else if(contain=="hsabac"){
    current.set <- ov_qs_read(.mmp.lib.path("kegg_hsa_bac_mummichog.qs"))$pathways$cpds
    
  }else if(contain=="hsa"){
    current.set <- ov_qs_read(.mmp.lib.path("kegg_hsa_mummichog.qs"))$pathways$cpds
    
  }else if(contain=="all"){
    current.set <- ov_qs_read(.mmp.lib.path("kegg_all_mummichog.qs"))$pathways$cpds
    
  }else{
    current.set <- ov_qs_read(paste0(taxalvl,".current.lib.qs"))
    
  }
   current.universe <- unique(unlist(current.set));
  met.map <- mbSetObj$analSet$met.map
  
  # prepare for the result table
  set.size <- length(current.set);
  res.mat <- matrix(0, nrow=set.size, ncol=5);
  rownames(res.mat) <- names(current.set);
  colnames(res.mat) <- c("Total", "Expected", "Hits", "Pval", "FDR");
 
  # prepare query
  ora.vec <- NULL;
  ora.vec <- met.map$kegg[!is.na(met.map$kegg)];
  
  # need to cut to the universe covered by the pathways, not all genes
  hits.inx <- ora.vec %in% current.universe;
  ora.vec <- ora.vec[hits.inx];
  #ora.nms <- ora.nms[hits.inx];
  q.size <- length(ora.vec);
 
  # get the matched query for each pathway
  hits.query <- lapply(current.set, function(x) {
    ora.vec[ora.vec%in%unlist(x)];});
  names(hits.query) <- names(current.set);
  
  hit.num <- unlist(lapply(hits.query, function(x){length(x)}), use.names=FALSE);
  
  # total unique gene number
  uniq.count <- length(current.universe);
  
  # unique gene count in each pathway
  set.size <- unlist(lapply(current.set, length));
  
  res.mat[,1] <- set.size;
  res.mat[,2] <- q.size*(set.size/uniq.count);
  res.mat[,3] <- hit.num;
  
  # use lower.tail = F for P(X>x)
  raw.pvals <- phyper(hit.num-1, set.size, uniq.count-set.size, q.size, lower.tail=F);
  res.mat[,4] <- raw.pvals;
  res.mat[,5] <- p.adjust(raw.pvals, "fdr");
  
  # now, clean up result, synchronize with hit.query
  res.mat <- res.mat[hit.num>0,,drop = F];
  hits.query <- hits.query[hit.num>0];
 
  if(nrow(res.mat)> 1){
    # order by p value
    ord.inx <- order(res.mat[,4]);
    res.mat <- signif(res.mat[ord.inx,],3);
    hits.query <- hits.query[ord.inx];
    imp.inx <- res.mat[,4] <= 0.05;
    
    if(sum(imp.inx) < 10){ # too little left, give the top ones
      topn <- ifelse(nrow(res.mat) > 10, 10, nrow(res.mat));
      res.mat <- res.mat[1:topn,];
      hits.query <- hits.query[1:topn];
    }else{
      res.mat <- res.mat[imp.inx,];
      hits.query <- hits.query[imp.inx];
      
      if(sum(imp.inx) > 120){
        # now, clean up result, synchronize with hit.query
        res.mat <- res.mat[1:120,];
        hits.query <- hits.query[1:120];
      }
    }
  }
  fast.write(res.mat, file=paste(file.nm, ".csv", sep=""), row.names=F);
 
  resTable <- data.frame(Pathway=rownames(res.mat), res.mat,check.names=FALSE);
  
  path.pval = resTable$Pval; if(length(path.pval) ==1) { path.pval <- matrix(path.pval) };
  hit.num = paste0(resTable$Hits,"/",resTable$Total); if(length(hit.num) ==1) { hit.num <- matrix(hit.num) };
  path.nms <- resTable$Pathway; if(length(path.nms) ==1) { path.nms <- matrix(path.nms) };
  path.fdr <- resTable$FDR; if(length(path.fdr) ==1) { path.fdr <- matrix(path.fdr) };
  expr.mat = setNames(rep(2,q.size),ora.vec)
  hits.met <- lapply(hits.query, function(x){
    x=met.map$name[match(x,met.map$kegg)]  
    return(x)
  })
  hits.node <- lapply(hits.query, function(x){
    x=met.map$node[match(x,met.map$kegg)]  
    return(x)
  })
  
  enr.key <- if(!is.null(mbSetObj$paramSet$koProj.type)) mbSetObj$paramSet$koProj.type else "mmp_met";
  if(.on.public.web){ recordEnrTable(NA, enr.key, resTable, "KEGG", "Overrepresentation Analysis", current.set, hits.query); mbSetObj <- mbSet } else { mbSetObj <- recordEnrTable(mbSetObj, enr.key, resTable, "KEGG", "Overrepresentation Analysis", current.set, hits.query) };
 
  json.res <- list(hits.query =convert2JsonList(hits.query),
                   path.nms = path.nms,
                   path.pval = path.pval,
                   hit.num = hit.num,
                   path.fdr = path.fdr,
                   hits.query.nm = convert2JsonList(hits.met),
                   hits.node = convert2JsonList(hits.node),
                   expr.mat=expr.mat);
  
  json.mat <-  RJSONIO::toJSON(json.res);
  json.nm <- paste(file.nm, ".json", sep="");
  sink(json.nm)
  cat(json.mat);
  sink();

  .set.mbSetObj(mbSetObj)
  return(mbSetObj);
}



M2MPredictionList<- function(mbSetObj,model,predDB,psc=0.5,metType="metabolite",taxalvl){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  
  if(predDB=="null"| is.null(predDB) | predDB==""){
    predDB <- "agora"
  }
  mbSetObj$paraSet$gemdb<-predDB
  
  require(reshape2)
  message('Loading the model database..')
  psc <- as.numeric(psc)
  taxalvl<-tolower(taxalvl) 
  
  tax_map <- mbSetObj$analSet$mic.map
  tax_map <- tax_map[which(!is.na(tax_map[,predDB])),]
  m2m_ls <- ov_qs_read(.mmp.lib.path(predDB,".qs"))[[taxalvl]]
  names(m2m_ls)[1] <- "taxa"
  m2m_ls <- m2m_ls[which(m2m_ls$potential>=psc),]
  m2m_ls <- m2m_ls[which(m2m_ls$taxa %in% tax_map[,predDB]),]
  m2m_ls$taxa <- tax_map$Query[match(m2m_ls$taxa,tax_map[,predDB])]
  
  if(metType=="metabolite"){
    met.map<-  mbSetObj$analSet$met.map
    m2m_ls <- m2m_ls[which(m2m_ls$metID %in% met.map[,paste0(predDB,"_id")]),]
    if(mbSetObj$paraSet$metIDType=="name"){
      m2m_ls$metabolite <- met.map$Query[match(m2m_ls$metID,met.map[,paste0(predDB,"_id")])]
    }
  }
  
  
  mbSetObj$analSet$predres<-m2m_ls
  shadow_save(m2m_ls,paste0("m2m_pred_",predDB,".qs"))
  mbSetObj$analSet$integration$db <- predDB;
  message("Prediction completed!")
  return(.set.mbSetObj(mbSetObj));
}




CreatM2MHeatmapList<-function(mbSetObj, plotNm,  format="png", 
                              smplDist="euclidean", clstDist="ward.D", palette="npj",viewOpt="barraw", 
                              clustRow="T", clustCol="T", 
                              colname="T",rowname="T", fontsize_col=10, fontsize_row=10,
                              potential.thresh=0.5,
                              var.inx=NA, border=T, width=NA, dpi=default.dpi){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  suppressMessages(library(iheatmapr));
  suppressMessages(library(viridis));
  current.msg<<- NULL
  set.seed(2805614);
  #used for color pallete
  ######set up plot
  #colors for heatmap
  
  if(palette=="gbr"){
    colors <- grDevices::colorRampPalette(c("green", "black", "red"), space="rgb")(256);
  }else if(palette == "heat"){
    colors <- grDevices::heat.colors(256);
  }else if(palette == "topo"){
    colors <- grDevices::topo.colors(256);
  }else if(palette == "gray"){
    colors <- grDevices::colorRampPalette(c("grey90", "grey10"), space="rgb")(256);
  }else if(palette == "byr"){
    colors <- rev(grDevices::colorRampPalette(RColorBrewer::brewer.pal(10, "RdYlBu"))(256));
  }else if(palette == "viridis") {
    colors <- rev(viridis::viridis(10))
  }else if(palette == "plasma") {
    colors <- rev(viridis::plasma(10))
  }else  if(palette == "npj"){
    colors <- c("#00A087FF","white","#E64B35FF")
  }else  if(palette == "aaas"){
    colors <- c("#4DBBD5FF","white","#E64B35FF");
  }else  if(palette == "d3"){
    colors <- c("#2CA02CFF","white","#FF7F0EFF");
  }else {
    colors <- colorRampPalette(rev(brewer.pal(n = 7, name ="RdYlBu")), alpha=0.8)(100)
    #c("#0571b0","#92c5de","white","#f4a582","#ca0020");
  }
  
  plotjs = paste0(plotNm, ".json");
  plotNm = paste(plotNm, ".", format, sep="");
  mbSetObj$imgSet$IntegrationHeatmap<-plotNm;
  ####using  prediction pair pval
  pred.dat <-mbSetObj$analSet$predres
  data.abd <- data.frame(mic=pred.dat$taxa,
                         met=pred.dat$metabolite,
                         var = pred.dat$potential)
  
  data <- data.abd[order(data.abd$var,decreasing = T),]
  
  if(nrow(data)>1000){
    thresh <- data$var[1000]
  }else{
    thresh<- potential.thresh
  }
  
  data <- reshape2::dcast(data,mic~met)
  data[is.na(data)] <-0
  data.mtr <- data[,-1]
  
  micnms <- data$mic
  metnms <- colnames(data.mtr)
  nameHt <- "Potential Score"
  
  #### fro annotation using pval
  
  data1 <- data.mtr;
  data1sc <- as.matrix(apply(data1, 2, as.numeric))
  rownames(data1sc) <- micnms
  #data1sc <- scale_mat(data1sc, scaleOpt)
  
  fzCol <- round(as.numeric(fontsize_col), 1)
  fzRow <- round(as.numeric(fontsize_row), 1)
  map.height=nrow(data1)*30
  map.width=ncol(data1)*30
  
  #cb_grid <- setup_colorbar_grid(nrow = 100, x_start = 1.1, y_start = 0.95, x_spacing = 0.15)
  dend_row <- hclust(dist(data1sc, method = smplDist), method = clstDist)
  p <- iheatmap(data1sc,
                # colorbar_grid = cb_grid, 
                name = nameHt, x_categorical = TRUE,
                layout = list(font = list(size = 10)),
                colors = colors
  )
  
  if (clustRow == "true") {
    p <- p %>% add_row_dendro(dend_row, side = "right")
  }
  
  if (colname == "true" ){
    
    p <- p %>%  add_col_labels(size = 0.1, font = list(size = fzCol))
  }
  
  if (colname == "true" ){
    
    p <- p %>% add_row_labels(size = 0.1, font = list(size = fzRow), side = "left")
  }
  
  
  if (clustCol == "true") {
    dend_col <- hclust(dist(t(data1), method = smplDist), method = clstDist)
    p <- p %>% add_col_dendro(dend_col)
  }
  
  options(device = "pdf") 
  as_list <- to_plotly_list(p)

  plotwidget <- paste0(plotNm, ".rda")
  pwidget <- to_widget(p)
  .save.plot.light("pwidget", plotwidget)
  
  if (viewOpt != "overview") {
    as_list[["layout"]][["width"]] <- max(map.width,1000)
    as_list[["layout"]][["height"]] <- max(map.height,800)
  } else {
    as_list[["layout"]][["width"]] <- 1200
    as_list[["layout"]][["height"]] <- map.height
  }
  
  
  
  as_json <- attr(as_list, "TOJSON_FUNC")(as_list)
  as_json <- paste0("{ \"x\":", as_json, ",\"evals\": [],\"jsHooks\": []}")
  
  write(as_json, plotjs)
  
  if(is.null(current.msg)){
    current.msg<<-"null"
  }
  # storing for Report Generation
  mbSetObj$analSet$integration$heatmap <- data1sc
  mbSetObj$analSet$integration$heatmap.dist <- smplDist
  mbSetObj$analSet$integration$heatmap.clust <- clstDist
  mbSetObj$analSet$integration$taxalvl <- taxalvl
  mbSetObj$analSet$integration$overlay <- "false"
  mbSetObj$analSet$integration$htMode <- "prediction"
  mbSetObj$analSet$integration$potential <- potential.thresh;
  mbSetObj$imgSet$heatmap_predmmp <- plotwidget;

  # Store image in reportSet for slide generation (list input uses predht mode)
  mbSetObj$imgSet$reportSet$predht <- plotNm

  message("heatmap done")
  return(.set.mbSetObj(mbSetObj))
}


GetPredictionPlot <- function(mbSetObj, keggid,imgNm,predDB="agora",potentialThresh=0.5,topNum=10,subset="false"){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  
  current.msg<<-"null"
  topNum = as.numeric(topNum)
  potentialThresh = as.numeric(potentialThresh)
  mic.map = mbSetObj$analSet$mic.map
  met.map = mbSetObj$analSet$met.map
  # predDB arrives from the viewer's dropdown; an unrecognised value used to reach
  # met.map[,predDB] and die on "subscript out of bounds", which the caller reports
  # as a bare failure with no message.
  if(!predDB %in% colnames(met.map)){
    current.msg <<- paste0("Unknown GEM database '", predDB, "'. Choose AGORA or EMBL.")
    return(0)
  }
  macthed_cmpd = met.map$kegg[which( !is.na(met.map[,predDB]))]
  metType = mbSetObj$paraSet$metDataType

  if(!keggid %in% met.map$kegg){
    current.msg <<- "The selected compound is not provided in your input data! Please choose the related compounds!"
    return(0)
  }else if(!keggid %in% macthed_cmpd){
    # A genome-scale metabolic model covers ~1100 metabolites, so most compounds in a
    # typical untargeted panel are outside it. Saying only "not supported" leaves the
    # user clicking node after node to find one that works -- name the compound, say
    # whether the OTHER model has it, and give the coverage for this one.
    cmpdNm <- met.map$name[match(keggid, met.map$kegg)]
    if(length(cmpdNm) == 0 || is.na(cmpdNm) || !nzchar(cmpdNm)){
      cmpdNm <- keggid
    }
    altDB <- setdiff(c("agora","embl"), predDB)
    inAlt <- length(altDB) == 1 && altDB %in% colnames(met.map) &&
             keggid %in% met.map$kegg[which(!is.na(met.map[,altDB]))]
    if(inAlt){
      current.msg <<- paste0(cmpdNm, " is not in the ", toupper(predDB),
                             " model, but it IS in ", toupper(altDB),
                             ". Switch the GEM database to ", toupper(altDB),
                             " and submit again.")
    }else{
      current.msg <<- paste0(cmpdNm, " is not covered by either genome-scale metabolic model, ",
                             "so no microbial contribution can be predicted for it. ",
                             length(unique(macthed_cmpd)), " of ", nrow(met.map),
                             " compounds in your data are in ", toupper(predDB), ".")
    }
    return(0)
  }
  
  if(metType=="metabolite"){
    
    qvec =  met.map$Query[which(met.map$kegg==keggid)] 
    
  }else{
    qvecidx =  which(current.proc$keggNet$Match==keggid)
    adduct = current.proc$keggNet$adduct[qvecidx]
    if(length(interaction(adduct,primary_ions))>0){
      qvec = current.proc$keggNet$Query[which(current.proc$keggNet$Match==keggid)][which(adduct %in% primary_ions)]
    }else{
      qvec =  current.proc$keggNet$Query[which(current.proc$keggNet$Match==keggid)] 
    }
    print(paste0(length(qvec)," peaks related! The plots take longer time."))
    
  }
  
  mbSetObj$analSet$current_qvec <- qvec
  message('Loading the model database..')
  taxalvl<-tolower(taxalvl) 
  
  tax_map <- mic.map[which(!is.na(mic.map[,predDB])),]
  m2m_ls <- ov_qs_read(.mmp.lib.path(predDB,".qs"))[[taxalvl]]
  names(m2m_ls)[1] <- "taxa"
  m2m_ls <- m2m_ls[which(m2m_ls$potential>=potentialThresh),]
  m2m_ls <- m2m_ls[which(m2m_ls$taxa %in% tax_map[,predDB]),]
  m2m_ls$taxa <- tax_map$Query[match(m2m_ls$taxa,tax_map[,predDB])]
  
  if(metType=="metabolite"){
    m2m_ls <- m2m_ls[which(m2m_ls$metID %in% met.map[which(met.map$kegg==keggid),paste0(predDB,"_id")]),]
    m2m_ls$met <- met.map$Query[match(m2m_ls$metID,met.map[,paste0(predDB,"_id")])]
    predres <- data.frame(mic = m2m_ls$taxa,met=m2m_ls$met,potentialSore=m2m_ls$potential,stringsAsFactors = F)
  }
  library(dplyr)
  if(nrow(predres)>0 & length(unique(predres$met))==1){
    predres <-  predres[order(predres$potentialSore,decreasing = T),]
    predres <- predres[1:min(topNum,nrow(predres)),]
    colnm = 1
    wb=6
    hb = max(0.25*nrow(predres),2.5)
    wc=7
    hc = 7
  }else if(nrow(predres)>0 & length(unique(predres$met))>1){
    predres <-  predres[order(predres$potentialSore,decreasing = T),] %>% 
      group_by(met) %>%
      mutate(idx=1:length(mic)) %>% 
      filter(idx<(min(topNum,nrow(corr.mat))+1))
    colnm = 2
    wb= 8
    hb = min(0.25*nrow(predres)/2,60)
    wc= 12
    hc = 3*length(qvec)
  }else{
    current.msg<<-"No prediction is detected using the selected parameters! Please adjust the parameters!"
    return(0)
  }
  ylim0 = min(min(predres$potentialSore)-0.1,-0.1)
  ylim1 = max(predres$potentialSore)+0.1
  
  
  
  require("Cairo");
  library(ggplot2);
  library(viridis);
  library(geomtextpath)
  
  barplot <- vector("list",length=length(qvec))
  circleplot <- vector("list",length=length(qvec))
  for(pl in 1:length(qvec)){
    plot.df <- predres %>% filter(met==qvec[pl]) 
    plot.df <-   plot.df[order(abs(plot.df$potentialSore)),]
    plot.df$mic <- factor(plot.df$mic,levels = unique(plot.df$mic))
    plot.df$met <- factor(plot.df$met,levels = unique(plot.df$met))
    
    barplot[[pl]] <-   ggplot(plot.df, aes(x=mic, y=potentialSore,fill= potentialSore)) + 
      scale_fill_viridis_c(option = "plasma",alpha = 0.8)+
      geom_bar(stat = "identity") + xlab("")+ ylab("Potential Sore")+ theme_minimal()+
      coord_flip() + ggtitle(qvec[pl])+labs(fill =  "Potential Sore")
    
    if(nrow(plot.df)>2){
      angle <-  90 - 360 * (1:nrow(plot.df)-0.5) /nrow(plot.df)
      plot.df$hjust<-ifelse( angle < -90, 1, 0)
      plot.df$angle<-ifelse(angle < -90, angle+180, angle)
      plot.df$yh <- 0.05
      lidx <- which(nchar(as.character(plot.df$mic))>15)
      plot.df$yh <-  max(plot.df$potentialSore)-nchar(as.character(plot.df$mic))/90
      sidx <- which((plot.df$yh-(plot.df$potentialSore+0.05))>0)
      plot.df$yh[sidx] <- plot.df$potentialSore[sidx]+0.05
      plot.df$yh[lidx] <- max(plot.df$potentialSore)-0.2-nchar(as.character(plot.df$mic[lidx]))/100 
      
      circleplot[[pl]] <-  ggplot(plot.df,aes(x=mic, y=potentialSore,fill= potentialSore))+
        geom_bar(stat="identity", color="black")+
        ylim(ylim0,ylim1) + xlab("")+ ylab("Potential Sore")+
        theme_minimal() +
        geom_text(data=plot.df, aes(x=mic, y=yh, label=mic, hjust=hjust), color="black", fontface="bold",alpha=0.8, size=3, angle= plot.df$angle, inherit.aes = FALSE )+ 
        coord_polar(start = 0) +scale_fill_viridis_c(option = "plasma",alpha = 0.7)+labs(fill =  "Potential Sore")+
        theme(
          axis.text.x = element_blank()
        ) + ggtitle(qvec[pl])
      
    }else{
      current.msg<<-"Circle plot is not supported when associated taxa are less than 3!"
      
    }
    
  }
  
  library(grid)
  library(gridExtra)
  library(gridGraphics);
  library(cowplot)
  imgNm.bar <- paste("barplot_",imgNm,  ".png",sep="");
  imgNm.circle <- paste("circleplot_",imgNm,  ".png",sep="");
  Cairo(file=imgNm.bar, width=wb, height=hb, type="png", bg="white", unit="in", dpi=default.dpi);
  grid.arrange(grobs =barplot, ncol=colnm)
  dev.off();
  if(exists("circleplot")){
    Cairo(file=imgNm.circle, width=wc, height=hc, type="png", bg="white", unit="in", dpi=default.dpi);
    grid.arrange(grobs =circleplot, ncol=colnm)
    dev.off();
  }
  print("prediction plot done")
  
  mbSetObj$analSet$current_predres <- predres
  # write json
  mic = predres$mic; if(length(mic) ==1) { mic <- matrix(mic) };
  met = predres$met; if(length(met) ==1) { met <- matrix(met) };
  potentialSore = predres$potentialSore; if(length(potentialSore) ==1) { potentialSore <- matrix(potentialSore) };
  
  json.res <- list(mic = mic,
                   met = met,
                   potentialSore = potentialSore);
  
  json.mat <- RJSONIO::toJSON(json.res);
  json.nm <- paste(imgNm, ".json", sep="");
  sink(json.nm)
  cat(json.mat);
  sink();
  return(.set.mbSetObj(mbSetObj))
}



UpdatePredictionPlot <- function(mbSetObj,imgNm,topNum=10){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  
  current.msg<<-"null"
  topNum = as.numeric(topNum)
  
  qvec <-  mbSetObj$analSet$current_qvec 
  predres <- mbSetObj$analSet$current_predres
  
  library(dplyr)
  if(nrow(predres)>0 & length(unique(predres$met))==1){
    predres <-  predres[order(predres$potentialSore,decreasing = T),]
    predres <- predres[1:min(topNum,nrow(predres)),]
    colnm = 1
    wb=6
    hb = max(0.25*nrow(predres),2.5)
    wc=7
    hc = 7
  }else if(nrow(predres)>0 & length(unique(predres$met))>1){
    predres <-  predres[order(predres$potentialSore,decreasing = T),] %>% 
      group_by(met) %>%
      mutate(idx=1:length(mic)) %>% 
      filter(idx<(min(topNum,nrow(corr.mat))+1))
    colnm = 2
    wb= 8
    hb = min(0.25*nrow(predres)/2,60)
    wc= 12
    hc = 3*length(qvec)
  }else{
    current.msg<<-"No prediction is detected using the selected parameters! Please adjust the parameters!"
    return(0)
  }
  ylim0 = min(min(predres$potentialSore)-0.1,-0.1)
  ylim1 = max(predres$potentialSore)+0.1
  
  
  
  require("Cairo");
  library(ggplot2);
  library(viridis);
  library(geomtextpath)
  
  barplot <- vector("list",length=length(qvec))
  circleplot <- vector("list",length=length(qvec))
  for(pl in 1:length(qvec)){
    plot.df <- predres %>% filter(met==qvec[pl]) 
    plot.df <-   plot.df[order(abs(plot.df$potentialSore)),]
    plot.df$mic <- factor(plot.df$mic,levels = unique(plot.df$mic))
    plot.df$met <- factor(plot.df$met,levels = unique(plot.df$met))
    
    barplot[[pl]] <-   ggplot(plot.df, aes(x=mic, y=potentialSore,fill= potentialSore)) + 
      scale_fill_viridis_c(option = "plasma",alpha = 0.8)+
      geom_bar(stat = "identity") + xlab("")+ ylab("Potential Sore")+ theme_minimal()+
      coord_flip() + ggtitle(qvec[pl])+labs(fill =  "Potential Sore")
    
    if(nrow(plot.df)>2){
      angle <-  90 - 360 * (1:nrow(plot.df)-0.5) /nrow(plot.df)
      plot.df$hjust<-ifelse( angle < -90, 1, 0)
      plot.df$angle<-ifelse(angle < -90, angle+180, angle)
      plot.df$yh <- 0.05
      lidx <- which(nchar(as.character(plot.df$mic))>15)
      plot.df$yh <-  max(plot.df$potentialSore)-nchar(as.character(plot.df$mic))/90
      sidx <- which((plot.df$yh-(plot.df$potentialSore+0.05))>0)
      plot.df$yh[sidx] <- plot.df$potentialSore[sidx]+0.05
      plot.df$yh[lidx] <- max(plot.df$potentialSore)-0.2-nchar(as.character(plot.df$mic[lidx]))/100 
      
      circleplot[[pl]] <-  ggplot(plot.df,aes(x=mic, y=potentialSore,fill= potentialSore))+
        geom_bar(stat="identity", color="black")+
        ylim(ylim0,ylim1) + xlab("")+ ylab("Potential Sore")+
        theme_minimal() +
        geom_text(data=plot.df, aes(x=mic, y=yh, label=mic, hjust=hjust), color="black", fontface="bold",alpha=0.8, size=3, angle= plot.df$angle, inherit.aes = FALSE )+ 
        coord_polar(start = 0) +scale_fill_viridis_c(option = "plasma",alpha = 0.7)+labs(fill =  "Potential Sore")+
        theme(
          axis.text.x = element_blank()
        ) + ggtitle(qvec[pl])
      
    }else{
      current.msg<<-"Circle plot is not supported when associated taxa are less than 3!"
      
    }
    
  }
  
  library(grid)
  library(gridExtra)
  library(gridGraphics);
  library(cowplot)
  imgNm.bar <- paste("barplot_",imgNm,  ".png",sep="");
  imgNm.circle <- paste("circleplot_",imgNm,  ".png",sep="");
  Cairo(file=imgNm.bar, width=wb, height=hb, type="png", bg="white", unit="in", dpi=default.dpi);
  grid.arrange(grobs =barplot, ncol=colnm)
  dev.off();
  if(exists("circleplot")){
    Cairo(file=imgNm.circle, width=wc, height=hc, type="png", bg="white", unit="in", dpi=default.dpi);
    grid.arrange(grobs =circleplot, ncol=colnm)
    dev.off();
  }
  print("prediction plot done")
  
  mbSetObj$analSet$current_predres <- predres
  # write json
  mic = predres$mic; if(length(mic) ==1) { mic <- matrix(mic) };
  met = predres$met; if(length(met) ==1) { met <- matrix(met) };
  potentialSore = predres$potentialSore; if(length(potentialSore) ==1) { potentialSore <- matrix(potentialSore) };
  
  json.res <- list(mic = mic,
                   met = met,
                   potentialSore = potentialSore);
  
  json.mat <- RJSONIO::toJSON(json.res);
  json.nm <- paste(imgNm, ".json", sep="");
  sink(json.nm)
  cat(json.mat);
  sink();
  
  return(.set.mbSetObj(mbSetObj))
}
###########################################################
####################Plots################################
###########################################################
###########################################################

PlotCorrHistogram <- function(imgNm, dpi=default.dpi, format="png"){
  dpi<-as.numeric(dpi)
  imgNm <- paste(imgNm, "dpi", dpi, ".", format, sep="");
  
  library(ggplot2)
  reductionSet <- .get.rdt.set();
  
  fig.list <- list();
  for( i in 1:2){
    if(i == 1){
      cors <- reductionSet$corr.mat.inter
      titleText <- "Between-omics correlation"
    }else{
      cors <- reductionSet$corr.mat.intra
      titleText <- "Intra-omics correlation"
    }
    cor.data <- cors[upper.tri(cors, diag = FALSE)]  # we're only interested in one of the off-diagonals, otherwise there'd be duplicates
    cor.data <- as.data.frame(cor.data)  # that's how ggplot likes it
    summary(cor.data)
    colnames(cor.data) <- "coefficient"
    coefficient.p <- function(r, n) {
      pofr <- ((1-r^2)^((n-4)/2))/beta(a = 1/2, b = (n-2)/2)
      return(pofr)
    }
    
    fig.list[[i]] <- ggplot(cors, aes(x=correlation)) + geom_histogram() +
      xlim(-1,1) +
      theme_bw()
  }
  # ggpubr quarantined — isolate ggarrange in subprocess
  rsclient_isolated_exec(
    func_body = function(d) {
      require(ggpubr)
      Cairo::Cairo(file = d$imgNm, width = 10, height = 8, unit = "in", type = "png", bg = "white", dpi = d$dpi)
      p1 <- ggpubr::ggarrange(plotlist = d$fig_list, ncol = 1, labels = c("Between-omics correlation", "Intra-omics correlation"))
      print(p1)
      dev.off()
    },
    input_data = list(imgNm = imgNm, dpi = dpi, fig_list = fig.list),
    packages = c("ggpubr", "Cairo", "qs2"), timeout = 120, output_type = "qs2"
  )

}


PlotDiagnostic <- function(imgName, dpi=default.dpi, format="png",alg, taxrank="OTU"){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  dpi <- as.numeric(dpi);
  imgNm <- paste(imgName,  ".", format, sep="");
  require("Cairo");
  if(alg %in% c("snf", "spectrum") ){
    h=8
    fig.list <- list()
  }else{
    h=8
  }
  
  if(alg != "diablo") {
    Cairo(file=imgNm, width=10, height=h, type=format,unit="in", bg="white", dpi=dpi);
  }
  if(alg == "procrustes"){
    procrustes.res <- ov_qs_read("procrustes.res.qs")
    if(length(procrustes.res$dim.res) == 1){
    res <- procrustes.res$dim.res[[1]]
    }else{
    res <- procrustes.res$dim.res[[taxrank]]
    }
    error = residuals(res[[1]])
    require("ggrepel")
    
    error.df = data.frame(Samples=names(error), Procrustes_residual=unname(error))
    
    rankres <- rank(-abs(error), ties.method = "first");
    inx.x <- which(rankres < 6);
    inx.y <- error[inx.x];
    nms <- names(error)[inx.x];
    subsetdf <- error.df[which(error.df$Samples %in% nms),]
    
    # sample names on the x axis are written vertically, at a size that fits their number (the plot is 10 in wide), so each can be read;
    # theme_bw() comes first: placed last it replaced the axis settings, and the names were drawn level, one over another
    x.size <- max(4, min(11, 0.9 * 10 * 72 / max(1, nrow(error.df))));
    p = ggplot(error.df, aes(x = Samples, y = Procrustes_residual)) + geom_col() + geom_hline(yintercept = summary(error)[c(2,3,5)])+
      theme_bw() +
      theme(text = element_text(size = 16),
            axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = x.size)) +
      ggrepel::geom_text_repel(
        data = subsetdf,
        aes(label = Samples),
        size = 5,
        box.padding = unit(0.35, "lines"),
        point.padding = unit(0.3, "lines")
      )
    print(p)
    mbSetObj$imgSet$procrustes$diagnostic <- imgNm
  }else if(alg == "diablo"){
    # perf in separate subprocess — clean environment, no prior plot state
    work_dir <- getwd()
    tryCatch({
      run_func_via_microservice(
        func = function(work_dir, imgNm) {
          setwd(work_dir)
          require(mixOmics)
          require(Cairo)
          # Read raw model (single qs, not double-saved diablo.res.qs)
          res <- ov_qs_read("diablo_model.qs")
          set.seed(123)
          # Limit ncomp for perf to max 8 to avoid timeout
          ncomp_perf <- min(res$ncomp[1], 8)
          res_perf <- res
          res_perf$ncomp <- rep(ncomp_perf, length(res$ncomp))
          # Truncate keepX to match ncomp_perf (perf requires length(keepX[[i]]) <= ncomp)
          if (!is.null(res_perf$keepX)) {
            res_perf$keepX <- lapply(res_perf$keepX, function(k) k[seq_len(min(length(k), ncomp_perf))])
          }
          if (!is.null(res_perf$keepA)) {
            res_perf$keepA <- lapply(res_perf$keepA, function(k) k[seq_len(min(length(k), ncomp_perf))])
          }
          perf.res <- mixOmics:::perf(res_perf, validation = 'Mfold', folds = 5, nrepeat = 1, dist = "max.dist", near.zero.var = TRUE)
          # perf()$choice.ncomp$WeightedVote can be NULL/non-numeric depending on the
          # mixOmics version and regression-vs-discriminant DIABLO; median() then yields
          # a non-numeric that makes round(diablo.comp) below abort the whole diagnostic
          # image (empty Diablo diagnostic tab). Fall back to the fitted ncomp so the
          # plot still renders.
          .wv <- suppressWarnings(as.numeric(perf.res$choice.ncomp$WeightedVote))
          # Remember WHETHER cross-validation actually chose, not just what it returned.
          # The fallback below is the number of components FITTED, which is a legitimate
          # thing to plot but is not a CV result -- reporting it as "Optimal Components"
          # claims a selection the test never made.
          diablo.cv.selected <- any(is.finite(.wv))
          diablo.comp <- if (diablo.cv.selected) median(.wv, na.rm = TRUE) else ncomp_perf
          # Extract error rates and plot with ggplot2
          # Note: mixOmics plot.perf uses matplot() which produces black/empty output in RSclient subprocess
          # (base graphics matplot does not render properly in Rserve-forked sessions)
          # Debug: log what perf.res contains
          er_names <- names(perf.res)
          message("[DIABLO perf] result names: ", paste(er_names, collapse=", "))
          er <- perf.res$WeightedVote.error.rate
          if (is.null(er)) er <- perf.res$error.rate
          message("[DIABLO perf] error.rate is.null=", is.null(er), " class=", class(er))
          if (!is.null(er) && is.list(er) && length(er) > 0) {
            mat <- er[[1]]
            message("[DIABLO perf] mat class=", class(mat), " dims=", paste(dim(mat), collapse="x"))
            if (is.matrix(mat)) {
              df <- data.frame(Component = as.integer(gsub("comp", "", colnames(mat))))
              for (rn in rownames(mat)) df[[rn]] <- as.numeric(mat[rn,])
            } else {
              df <- data.frame(Component = seq_along(mat), ErrorRate = as.numeric(mat))
            }
            # Save BER per component CSV for WfOutputTable. The perf matrix rows are
            # per-class error rates plus "Overall.ER"/"Overall.BER" — the balanced
            # error rate column is "Overall.BER", never plain "BER", so the old
            # fallback to column 2 silently exported the FIRST CLASS's error rate.
            ber_col <- if ("Overall.BER" %in% colnames(df)) "Overall.BER"
                       else if ("BER" %in% colnames(df)) "BER"
                       else colnames(df)[2]
            ber_df <- data.frame(Component = df$Component,
                                 BER        = round(df[[ber_col]], 4))
            utils::write.csv(ber_df, "diablo_ber_per_comp.csv", row.names = FALSE)
            # Summary table (analogous to PROTEST for Procrustes)
            opt_comp  <- if (is.finite(diablo.comp)) as.integer(round(diablo.comp)) else NA_integer_
            min_ber   <- round(min(ber_df$BER, na.rm = TRUE), 4)
            # The design matrix travels on the fitted model; `inp` does not exist in
            # this subprocess, so reading inp$design made cov_par permanently NA.
            cov_par   <- tryCatch(round(res$design[1, 2], 4), error = function(e) NA_real_)
            # The smallest component count that already reaches the lowest error. The BER
            # curve is commonly flat at its floor -- on the reference run comp 5 and comp 8
            # both hit 0.1711 -- and recommending the larger one is a needlessly complex
            # model for identical performance.
            first_min <- suppressWarnings(min(ber_df$Component[ber_df$BER <= min_ber], na.rm = TRUE))
            if (!is.finite(first_min)) first_min <- NA_integer_
            # Group sizes decide how much weight the BER can carry, so they belong beside it
            # in the table as well as on the figure.
            grp_n   <- tryCatch(as.integer(table(res$Y)), error = function(e) integer(0))
            min_grp <- if (length(grp_n) > 0) min(grp_n, na.rm = TRUE) else NA_integer_
            grp_note <- if (is.na(min_grp)) "NA"
                        else if (min_grp < 20) paste0(min_grp, " (< 20 — CV error unstable, read as indicative)")
                        else as.character(min_grp)
            sel_label <- if (isTRUE(diablo.cv.selected))
                           as.character(opt_comp)
                         else
                           paste0(opt_comp, " (not selected by CV; components fitted)")
            sum_tbl <- data.frame(
              Metric = c("Components suggested by CV",
                         "Fewest components reaching the lowest BER",
                         "Min. Balanced Error Rate (BER)",
                         "Smallest group size (n)",
                         "Covariance Parameter (design off-diagonal)",
                         "CV Folds", "CV Repeats", "Distance Criterion"),
              Value  = c(sel_label,
                         if (is.na(first_min)) "NA" else as.character(first_min),
                         min_ber, grp_note, cov_par, 5L, 1L, "max.dist"),
              stringsAsFactors = FALSE)
            utils::write.csv(sum_tbl, "diablo_ber_summary.csv", row.names = FALSE)
            # Figure caption
            # cov printed 0.00 whenever the design covariance could not be read, which is a
            # specific and meaningful modelling claim (independent blocks) rather than
            # "unknown". Say n/a.
            ber_cap <- sprintf("DIABLO BER: min = %.4f, first reached at Comp. %s  (cov = %s, max.dist, 5-fold CV) — * = %s",
                               min_ber,
                               if (is.na(first_min)) "NA" else as.character(first_min),
                               if (is.na(cov_par)) "n/a" else sprintf("%.2f", cov_par),
                               if (isTRUE(diablo.cv.selected)) "components suggested by CV" else "components fitted (CV made no selection)")
            # A balanced error rate from 5-fold CV on small groups is dominated by which
            # samples land in which fold: with a handful per class each fold holds one or two,
            # so the number moves a lot on reshuffling. Say so on the figure itself, where the
            # number is read, rather than leaving it to be taken at face value.
            if (!is.na(min_grp) && min_grp < 20) {
              ber_cap <- paste0(ber_cap, sprintf(
                "\nSMALL SAMPLE: smallest group has n = %d (< 20). With 5-fold CV each fold holds about %d of them,\nso this error rate is unstable — read it as indicative, not as a performance estimate.",
                min_grp, max(1L, as.integer(round(min_grp / 5)))))
            }
            df_long <- reshape2::melt(df, id.vars = "Component", variable.name = "Metric", value.name = "ErrorRate")
            # Mark the selected (optimal) number of components with an asterisk on the x-axis
            x_labels <- as.character(df$Component)
            if (!is.na(opt_comp)) x_labels[df$Component == opt_comp] <- paste0(opt_comp, "*")
            p <- ggplot2::ggplot(df_long, ggplot2::aes(x = Component, y = ErrorRate, color = Metric)) +
              ggplot2::geom_line(linewidth = 1.2) + ggplot2::geom_point(size = 2.5) +
              ggplot2::scale_x_continuous(breaks = df$Component, labels = x_labels) +
              ggplot2::labs(x = "Component", y = "Classification Error Rate",
                           title = "DIABLO Performance (max.dist)",
                           caption = ber_cap) +
              ggplot2::theme_bw(base_size = 14) +
              ggplot2::theme(plot.title   = ggplot2::element_text(hjust = 0.5),
                             plot.caption = ggplot2::element_text(size = 9, hjust = 0.5,
                                                                  colour = "#444444",
                                                                  margin = ggplot2::margin(t = 6)))
            Cairo(file = imgNm, width = 10, height = 7, type = "png", bg = "white", unit = "in", dpi = 96)
            print(p)
            dev.off()
            message("[DIABLO perf] plot saved to ", imgNm)
          } else {
            # No error rate data — write placeholder
            Cairo(file = imgNm, width = 10, height = 7, type = "png", bg = "white", unit = "in", dpi = 96)
            plot.new(); text(0.5, 0.5, "No cross-validation error rate data available", cex = 1.5)
            dev.off()
            message("[DIABLO perf] no error rate data, wrote placeholder")
          }
          ov_qs_save(diablo.comp, "diablo_comp.qs")
        },
        args = list(work_dir = work_dir, imgNm = imgNm),
        timeout_sec = 300
      )
      if (file.exists("diablo_comp.qs")) diablo.comp <<- ov_qs_read("diablo_comp.qs")
    }, error = function(e) { message("[PlotDiagnostic perf] ", e$message) })
    mbSetObj$imgSet$diablo$diagnostic <- imgNm
  } else if(alg == "mofa"){
    library(data.table)
    mofa.res <- ov_qs_read("mofa.res.qs")
    var.exp <- mofa.res$misc[[1]]$var.exp
    if(!is.null(var.exp)){
      df <- as.data.frame(var.exp)
      colnames(df) <- gsub("^mic$", "Microbiome", colnames(df))
      colnames(df) <- gsub("^met$", "Metabolomics", colnames(df))
      df$Factor <- rownames(df)
      if(is.null(df$Factor) || all(is.na(df$Factor))) df$Factor <- paste0("Factor", 1:nrow(df))
      df_long <- as.data.frame(data.table::melt(as.data.table(df), id.vars="Factor",
                                                 variable.name="View", value.name="Variance"))
      df_long$Variance <- df_long$Variance * 100
      df_long$Factor <- gsub("Factor", "Factor ", df_long$Factor)
      library(ggplot2)
      p <- ggplot(df_long, aes(x=Factor, y=View, fill=Variance)) +
        geom_tile(color="grey30", linewidth=0.8) +
        geom_text(aes(label=sprintf("%.2f%%", Variance)), size=3.5, color="black") +
        scale_fill_gradient(low="white", high="#C0392B", name="Var. (%)") +
        labs(x="", y="", title="Variance Explained per Factor") +
        theme_minimal(base_size=12) +
        theme(axis.text.x=element_text(angle=0, hjust=0.5), plot.title=element_text(hjust=0.5, size=13), panel.grid=element_blank())
      print(p)
    } else {
      plot.new()
      text(0.5, 0.5, "Variance explained not available", cex=1.5)
    }
    mbSetObj$imgSet$mofa$diagnostic <- imgNm
  }
  if(alg != "diablo") dev.off();
  .set.mbSetObj(mbSetObj)
  return(1);
}


PlotDiagnosticPca <- function(imgNm, dpi=default.dpi, format="png",type="diablo", taxrank="OTU"){
  tryCatch({
  mbSetObj <- .get.mbSetObj(mbSetObj);
  require("Cairo");
  library(ggplot2);
  dpi<-as.numeric(dpi)
  imgNm<- paste(imgNm, ".", format, sep="");
  fig.list <- list()
  if(type == "diablo"){
    # Image already generated during DoDimensionReductionIntegrative
    mbSetObj$imgSet$diablo$pca <- imgNm;
  }else if(type == "procrustes"){
    library(ggplot2)
    library(grid)
    procrustes.res <- ov_qs_read("procrustes.res.qs")
    if(length(procrustes.res$dim.res) == 1){
    pro.test <- procrustes.res$dim.res[[1]][[1]]
    prot     <- procrustes.res$dim.res[[1]][[2]]
    }else{
    pro.test <- procrustes.res$dim.res[[taxrank]][[1]]
    prot     <- procrustes.res$dim.res[[taxrank]][[2]]
    }
    pct <- pro.test$svd$d
    ctest <- data.frame(rda1=pro.test$Yrot[,1], rda2=pro.test$Yrot[,2], xrda1=pro.test$X[,1],
                        xrda2=pro.test$X[,2],Type=procrustes.res$newmeta[,"omics"], Conditions = procrustes.res$newmeta[,1])
    xlabel <- paste0("Component 1 ", "(" , signif(pct[1],4), ")")
    ylabel <- paste0("Component 2 ", "(" , signif(pct[2],4), ")")
    # Build PROTEST annotation: m²₁₂, r = t0 (symmetric correlation), p-value, n permutations
    prot_cap <- tryCatch({
      pval_fmt <- if (!is.null(prot$signif) && prot$signif < 0.001) "< 0.001" else
                  sprintf("%.3f", prot$signif)
      sprintf("PROTEST: m²₁₂ = %.4f,  r = %.4f,  p %s  (%d permutations)",
              prot$ss, prot$t0, pval_fmt, length(prot$t))
    }, error = function(e) NULL)

    # The plot data is what DrawProcrustesPca reads: both configurations after the rotation, the axis labels and the PROTEST caption.
    pd <- list(ctest = ctest, xlabel = xlabel, ylabel = ylabel, prot_cap = prot_cap);
    DrawProcrustesPca(pd, sub(paste0("[.]", format, "$"), "", imgNm), format, dpi);
    .ov_plot_data(imgNm, pd, "DrawProcrustesPca", list(imgNm = sub(paste0("[.]", format, "$"), "", imgNm), format = format, dpi = dpi));
    mbSetObj$imgSet$procrustes$pca <- imgNm
  } else if(type == "mofa"){
    mofa.res <- ov_qs_read("mofa.res.qs")
    pos <- mofa.res$pos.xyz[[1]]
    meta <- mofa.res$newmeta
    common_samples <- intersect(rownames(pos), rownames(meta))
    pos <- pos[common_samples, , drop=FALSE]
    var.exp <- mofa.res$misc[[1]]$var.exp
    xlab <- "Factor 1"; ylab <- "Factor 2"
    if(!is.null(var.exp)){
      xlab <- sprintf("Factor 1 (%.1f%%)", sum(var.exp[1,]) * 100)
      ylab <- sprintf("Factor 2 (%.1f%%)", if(nrow(var.exp)>=2) sum(var.exp[2,]) * 100 else 0)
    }
    df <- data.frame(F1=pos[,1], F2=if(ncol(pos)>=2) pos[,2] else 0, Conditions=meta[common_samples,1])
    Cairo(file=imgNm, unit="in", dpi=dpi, width=8, height=6, type=format, bg="white")
    p <- ggplot(df, aes(x=F1, y=F2, color=Conditions)) +
      geom_point(size=3, alpha=0.8) + stat_ellipse(level=0.95, linetype="dashed") +
      theme_bw(base_size=12) + labs(x=xlab, y=ylab, title="MOFA Sample Space")
    print(p)
    dev.off()
    mbSetObj$imgSet$mofa$pca <- imgNm
  }
  .set.mbSetObj(mbSetObj)
  }, error = function(e) { message("[PlotDiagnosticPca] error: ", e$message) })
  return(1)
}

# Draws the Procrustes superimposition plot from its plot data alone (pd: ctest, xlabel, ylabel, prot_cap).
DrawProcrustesPca <- function(pd, imgNm, format="png", dpi=default.dpi){
  require("Cairo"); library(ggplot2); library(grid)
  imgNm <- paste(imgNm, ".", format, sep="");
  ctest <- pd$ctest; prot_cap <- pd$prot_cap;
  p <- ggplot(ctest) +
    geom_point(aes(x=rda1, y=rda2, colour=Conditions, shape=Type)) +
    geom_point(aes(x=xrda1, y=xrda2, colour=Conditions, shape=Type)) +
    geom_segment(aes(x=rda1,y=rda2,xend=xrda1,yend=xrda2,colour=Conditions), alpha=0.4,arrow=arrow(length=unit(0.1,"cm"))) +
    xlab(pd$xlabel) + ylab(pd$ylabel) +
    theme_bw()
  if (!is.null(prot_cap)) p <- p + labs(caption = prot_cap) +
    theme(plot.caption = element_text(size = 9, hjust = 0.5, colour = "#444444",
                                      margin = margin(t = 6)))
  Cairo(file=imgNm, width=10, height=10, type=format, bg="white", unit="in", dpi=dpi);
  print(p)
  dev.off();
  return(invisible(NULL))
}

# MOFA cumulative R² diagnostic — variance explained accumulated across
# factors, one line per view. Called by IntegrationBean when visOpt="mofa"
# during updateDiagnostics(). var.exp is stored in mofa.res$misc[[1]]$var.exp
# as a factors × views matrix in [0,1] (or 0–100 already as %).
PlotMofaCumR2 <- function(imgName, dpi = default.dpi, format = "png") {
  tryCatch({
    mofa.res <- ov_qs_read("mofa.res.qs")
    var.exp <- mofa.res$misc[[1]]$var.exp
    if (is.null(var.exp) || nrow(var.exp) == 0) {
      message("[PlotMofaCumR2] var.exp not available — skipping")
      return(invisible(NULL))
    }
    if (max(var.exp, na.rm = TRUE) <= 1) var.exp <- var.exp * 100  # to %

    n_factor <- nrow(var.exp)
    views <- colnames(var.exp)
    if (is.null(views)) views <- paste0("View", seq_len(ncol(var.exp)))

    cum <- apply(var.exp, 2, cumsum)
    df <- data.frame(
      Factor = rep(seq_len(n_factor), times = ncol(cum)),
      View   = rep(views, each = n_factor),
      CumR2  = as.vector(cum)
    )

    dpi <- as.numeric(dpi)
    imgNm <- paste0(imgName, "_dpi", dpi, ".", format)
    library(ggplot2); require("Cairo")
    Cairo::Cairo(file = imgNm, unit = "in", dpi = dpi,
                 width = 8, height = 5, type = format, bg = "white")
    p <- ggplot(df, aes(x = Factor, y = CumR2, color = View, group = View)) +
      geom_line(linewidth = 1.1) + geom_point(size = 2) +
      scale_x_continuous(breaks = seq_len(n_factor)) +
      labs(x = "MOFA factor", y = "Cumulative R² (%)",
           title = "MOFA — cumulative variance explained per view") +
      theme_bw(base_size = 12)
    print(p)
    dev.off()

    mbSetObj <- .get.mbSetObj(NA)
    if (is.null(mbSetObj$imgSet$mofa)) mbSetObj$imgSet$mofa <- list()
    mbSetObj$imgSet$mofa$cumr2 <- imgNm
    .set.mbSetObj(mbSetObj)
  }, error = function(e) { message("[PlotMofaCumR2] error: ", e$message) })
  return(invisible(NULL))
}


PlotDiagnosticLoading <- function(imgNm, dpi=default.dpi, format="png",type="diablo",taxrank="OTU"){
  mbSetObj <- .get.mbSetObj(mbSetObj);
  require("Cairo");
  library(ggplot2)
  dpi <- as.numeric(dpi);
  imgNm <- paste(imgNm,  ".", format, sep="");
  mbSetObj$imgSet$diablo$loading <- imgNm
  if(type == "diablo"){
    # Image already generated during DoDimensionReductionIntegrative
  }
  .set.mbSetObj(mbSetObj)
  return(1)
}

#'Per-sample Procrustes residual vector lengths
#'@description The residual for a sample is the distance still separating its two configurations
#'after the optimal translation, rotation and scaling -- so it says which samples agree across
#'the two omics layers and which do not. The diagnostic figure plots these but labels only the
#'five largest; this returns the whole set, ordered worst first, so the outliers can be read off
#'and exported. Also writes procrustes_residuals.csv for download.
#'@export
GetProcrustesResidualTable <- function(taxrank="genus"){
  procrustes.res <- ov_qs_read("procrustes.res.qs");
  if(length(procrustes.res$dim.res) == 1){
    res <- procrustes.res$dim.res[[1]];
  }else if(!is.null(taxrank) && taxrank %in% names(procrustes.res$dim.res)){
    res <- procrustes.res$dim.res[[taxrank]];
  }else{
    res <- procrustes.res$dim.res[[length(procrustes.res$dim.res)]];
  }
  err <- residuals(res[[1]]);
  if(is.null(err) || length(err) == 0){
    return(data.frame(Sample=character(0), Residual=numeric(0), Rank=integer(0),
                      stringsAsFactors=FALSE));
  }
  ord <- order(err, decreasing=TRUE);
  df <- data.frame(Sample = names(err)[ord],
                   Residual = signif(unname(err)[ord], 5),
                   Rank = seq_along(err),
                   stringsAsFactors = FALSE);
  fast.write(df, "procrustes_residuals.csv", row.names=FALSE);
  return(df);
}

# Single extractor for the Procrustes summary statistics, so the panel, the report and the
# slides cannot quote different numbers for the same run.
#
# protest() runs the permutation test and res$signif IS its p-value; it used to be computed
# and dropped, with a literal 0.001 printed in its place -- the floor of a 999-permutation
# test, and wrong for any pair of datasets that do NOT align. res$scale is the Procrustes
# correlation for a protest object (it equals res$t0, sqrt(1 - ss)).
.ProcrustesStats <- function(){
  procrustes.res <- ov_qs_read("procrustes.res.qs");
  res <- procrustes.res$dim.res[[length(procrustes.res$dim.res)]][[2]];
  nperm <- if(is.null(res$permutations)) length(res$t) else res$permutations;
  list(ss = signif(res$ss, 4),
       corr = signif(res$scale, 4),
       pval = signif(res$signif, 4),
       nperm = if(length(nperm) != 1 || is.na(nperm)) NA_integer_ else as.integer(nperm));
}

#'Procrustes summary statistics as a report-ready table
#'@description The two Procrustes figures show the shape of the agreement but none of its
#'magnitude, so a reader could not tell a near-perfect concordance from a poor one. Returns
#'the three numbers that answer that: overall discrepancy, correlation, and whether the
#'alignment beats chance.
#'@export
GetProcrustesStatsTable <- function(){
  st <- tryCatch(.ProcrustesStats(), error = function(e) NULL);
  if(is.null(st)){
    return(data.frame(Statistic=character(0), Value=character(0), stringsAsFactors=FALSE));
  }
  permTxt <- if(is.na(st$nperm)) "PROTEST permutation test" else
      paste0("PROTEST permutation test, ", st$nperm, " permutations");
  data.frame(
    Statistic = c("Procrustes sum of squares (m2)",
                  "Correlation in a symmetric Procrustes rotation",
                  paste0("Significance (", permTxt, ")")),
    Value = c(format(st$ss), format(st$corr), format(st$pval)),
    stringsAsFactors = FALSE);
}

# ===================================================================================
# MMP feature importance — each method's OWN native signed loading/weight on the feature's
# dominant component: DIABLO block loading, MOFA factor weight (mixOmics defines no VIP for
# block models). Presented PER OMICS LAYER (microbiome / metabolome), top-N per layer. Read
# post-hoc from the saved model (diablo.res.qs) / MOFA weights (mofa_result.qs) — no change to
# the dim-reduction path.
# ===================================================================================

# Latent fallback (unused by the current methods, kept in step with OmicsAnalyst): a
# variance-weighted-loading VIP analog for any future method with no native scalar importance.
# Standard PLS VIP normalization (mean(VIP^2)=1). Ported from OmicsAnalyst .oa_feature_vip.
.mba_feature_vip <- function(loadings, weights){
  L <- as.matrix(loadings); storage.mode(L) <- "double"; L[is.na(L)] <- 0
  w <- as.numeric(weights); w[is.na(w) | w < 0] <- 0
  if(nrow(L) == 0L || ncol(L) == 0L || sum(w) == 0) return(rep(NA_real_, nrow(L)))
  if(length(w) != ncol(L)) w <- rep_len(w, ncol(L))
  ss <- colSums(L^2); ss[ss == 0] <- 1
  L2 <- sweep(L^2, 2, ss, "/"); wn <- w / sum(w)
  vip <- sqrt(nrow(L) * as.vector(L2 %*% wn)); names(vip) <- rownames(L); vip
}

.mba_featimp_label <- function(method) if(method %in% c("diablo", "mofa")) "Loading" else "Importance"

# A feature's importance = its SIGNED loading/weight on its dominant component (the one with the
# largest |value|) — each method's OWN native signal (DIABLO block loading, MOFA factor weight;
# mixOmics defines no VIP for block models). The sign encodes direction. Per-feature vector.
.mba_dominant_loading <- function(loadings){
  L <- as.matrix(loadings); storage.mode(L) <- "double"
  if(nrow(L) == 0L || ncol(L) == 0L) return(rep(NA_real_, nrow(L)))
  v <- apply(L, 1L, function(r){ if(all(is.na(r))) return(NA_real_); r[which.max(abs(r))] })
  names(v) <- rownames(L); v
}

# Per-feature importance data.frame (Feature, Layer, VIP), each method's OWN native signed
# loading/weight on the feature's dominant component. DIABLO: block loading (the block name IS
# the omics layer). MOFA: factor weight (get_weights). The sign encodes direction.
.mba_featimp_df <- function(method = "diablo", taxrank = NULL){
  parts <- list()
  if(identical(method, "diablo")){
    if(!file.exists("diablo.res.qs")) return(NULL)
    dm <- ov_qs_read("diablo.res.qs")$dim.res
    if(is.null(dm) || length(dm) == 0L) return(NULL)
    key <- if(!is.null(taxrank) && taxrank %in% names(dm)) taxrank else names(dm)[1]
    model <- dm[[key]]
    lyr <- c(mic = "Microbiome", met = "Metabolome")
    for(blk in setdiff(names(model$loadings), "Y")){
      L <- as.matrix(model$loadings[[blk]])
      score <- .mba_dominant_loading(L)
      layer <- if(blk %in% names(lyr)) unname(lyr[blk]) else blk
      parts[[blk]] <- data.frame(Feature = rownames(L), Layer = layer,
                                 VIP = round(as.numeric(score), 4), stringsAsFactors = FALSE)
    }
  } else {  # mofa — the feature's signed weight on its dominant factor (get_weights)
    if(!file.exists("mofa_result.qs")) return(NULL)
    mr <- ov_qs_read("mofa_result.qs")
    ml <- as.data.frame(mr$loading.pos.xyz); nf <- ncol(ml) - 1L
    if(nf < 1L) return(NULL)
    L_all <- as.matrix(ml[, seq_len(nf), drop = FALSE])
    rownames(L_all) <- as.character(mr$loading_ids)
    lyr <- ifelse(as.character(mr$loading_ids) %in% mr$met_features, "Metabolome", "Microbiome")
    for(layer in unique(lyr)){
      ii <- which(lyr == layer)
      score <- .mba_dominant_loading(L_all[ii, , drop = FALSE])
      parts[[layer]] <- data.frame(Feature = rownames(L_all)[ii], Layer = layer,
                                   VIP = round(as.numeric(score), 4), stringsAsFactors = FALSE)
    }
  }
  if(length(parts) == 0L) return(NULL)
  do.call(rbind, parts)
}

# Top-N features per layer with a within-layer rank, grouped by layer.
.mba_featimp_per_layer <- function(method = "diablo", taxrank = NULL, n = 10L){
  df <- .mba_featimp_df(method, taxrank)
  if(is.null(df) || nrow(df) == 0L) return(NULL)
  df <- df[!is.na(df$VIP), , drop = FALSE]
  if(nrow(df) == 0L) return(NULL)
  # Rank by MAGNITUDE (DIABLO's loading score is signed; the MOFA analog is non-negative).
  parts <- lapply(split(df, df$Layer), function(d){
    d <- d[order(abs(d$VIP), decreasing = TRUE), , drop = FALSE]
    d <- utils::head(d, as.integer(n)); d$LayerRank <- seq_len(nrow(d)); d
  })
  do.call(rbind, parts)
}

#'Faceted top-N feature-importance bar chart (one panel per omics layer).
#'@export
PlotMmpFeatImp <- function(imgNm, dpi=default.dpi, format="png", type="diablo", taxrank="OTU"){
  require("Cairo"); library(ggplot2)
  dpi <- as.numeric(dpi); imgFile <- paste0(imgNm, ".", format)
  top <- .mba_featimp_per_layer(type, taxrank, 10L)
  if(is.null(top)){ message("[mmp/featimp] no importance scores for ", type); return(0) }
  # The plot data is what DrawMmpFeatImp reads: the top features of each omics layer with their signed scores.
  pd <- list(top = top, type = type);
  DrawMmpFeatImp(pd, imgNm, dpi, format);
  .ov_plot_data(imgFile, pd, "DrawMmpFeatImp", list(imgNm = imgNm, dpi = dpi, format = format));
  return(1)
}

# Draws the per-layer feature-importance bars from its plot data alone (pd: top (Layer, Feature, VIP, ...), type).
DrawMmpFeatImp <- function(pd, imgNm, dpi=default.dpi, format="png"){
  require("Cairo"); library(ggplot2)
  dpi <- as.numeric(dpi); imgFile <- paste0(imgNm, ".", format)
  top <- pd$top; type <- pd$type
  is.loading <- type %in% c("diablo", "mofa")
  top <- top[order(top$Layer, abs(top$VIP)), , drop = FALSE]
  top$FeatKey <- factor(paste(top$Layer, top$Feature, sep = ":::"),
                        levels = paste(top$Layer, top$Feature, sep = ":::"))
  feat.labels <- setNames(as.character(top$Feature), as.character(top$FeatKey))
  n.layers <- length(unique(top$Layer))
  x_lab <- switch(type, diablo = "DIABLO loading (signed)", mofa = "MOFA factor weight (signed)",
                  "Importance (variance-weighted loading)")
  # Loading-based methods show the SIGNED loading/weight (bars diverge left/right = direction).
  p <- ggplot(top, aes(x = VIP, y = FeatKey, fill = Layer)) +
    geom_col(width = 0.7) +
    facet_wrap(~ Layer, scales = "free_y", ncol = 1) +
    scale_y_discrete(labels = feat.labels) +
    labs(y = "", x = x_lab,
         title = if(is.loading) "Top features by loading, per omics layer"
                 else "Top features by Importance, per omics layer") +
    theme_minimal(base_size = 13) +
    theme(plot.title = element_text(hjust = 0.5, size = 14), legend.position = "none",
          strip.text = element_text(face = "bold"), panel.grid.major.y = element_blank())
  if(is.loading) p <- p + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.4)
  Cairo::Cairo(file = imgFile, unit = "in", dpi = dpi, width = 8, height = max(5, 3.2 * n.layers),
               type = format, bg = "white")
  print(p); grDevices::dev.off()
  return(invisible(NULL))
}

# One feature-importance CSV per omics layer. Returns a NAMED char vector layer -> csv (or NULL).
.mba_export_featimp <- function(method = "diablo", taxrank = NULL, n = 15L){
  per <- .mba_featimp_per_layer(method, taxrank, n)
  if(is.null(per)) return(NULL)
  scoreCol <- .mba_featimp_label(method)
  out.paths <- character(0)
  for(ly in unique(per$Layer)){
    d <- per[per$Layer == ly, , drop = FALSE]; d <- d[order(d$LayerRank), , drop = FALSE]
    tab <- data.frame(Rank = d$LayerRank, Feature = d$Feature, check.names = FALSE, stringsAsFactors = FALSE)
    tab[[scoreCol]] <- round(d$VIP, 4)
    slug <- gsub("[^A-Za-z0-9]+", "_", ly)
    csv <- paste0("feat_importance_", method, "_", slug, ".csv")
    fast.write(tab, csv, row.names = FALSE)
    out.paths[[ly]] <- csv
  }
  if(length(out.paths) == 0L) NULL else out.paths
}

#'Delimited per-layer top-N feature-importance table for the JSF Feature Importance tab.
#'Rows joined by "||", columns by tab: LayerRank, Feature, Layer, Score. Empty when absent.
#'@export
GetMmpFeatImpTableStr <- function(type = "diablo", taxrank = "OTU", n = 10L){
  top <- tryCatch(.mba_featimp_per_layer(type, taxrank, as.integer(n)), error = function(e) NULL)
  if(is.null(top)) return("")
  rows <- paste(top$LayerRank, top$Feature, top$Layer, sprintf("%.4f", top$VIP), sep = "\t")
  paste(rows, collapse = "||")
}

GetDiagnosticSummary<- function(type){
  if(type %in% c("perturbation", "spectrum", "snf")){
    reductionSet <- .get.rdt.set();
    clustNum <- length(unique(reductionSet$clustVec))
    return(c(clustNum, signif(reductionSet$clustNmi)))
  }else if(type == "procrustes"){
    st <- .ProcrustesStats();
    return(c(st$ss, st$corr, st$pval,
             if(is.na(st$nperm)) "" else as.character(st$nperm)));
  }else{
    return(c("","") )
  }
}

#' Generate DIABLO circos plot with custom parameters (Pro only)
#' @param imgNm Image base name
#' @param cutoff Correlation cutoff for showing links (default 0.7)
#' @param featureSize Size of feature labels (default 0.25)
#' @param dpi DPI resolution
#' @param format Image format
#' @export
#' Regenerate DIABLO circos JSON with custom parameters
#' @param cutoff Correlation cutoff
#' @param maxEdges Maximum number of edges to show
#' @export
GenerateDiabloCircosJson <- function(cutoff=0.5, maxEdges=100) {
  cutoff <- as.numeric(cutoff)
  maxEdges <- as.integer(maxEdges)
  if(!is.finite(cutoff) || is.na(cutoff)) cutoff <- 0.5
  if(is.na(maxEdges) || maxEdges < 1) maxEdges <- 100
  tryCatch(
    run_func_via_microservice(
      func = function(params) {
        suppressPackageStartupMessages(library(mixOmics))
        diablo.res <- ov_qs_read(params$diablo_file)
        model <- if (length(diablo.res$dim.res) == 1) diablo.res$dim.res[[1]] else diablo.res$dim.res[[1]]
        block_names <- names(model$X)
        if(length(block_names) < 2){
          jsonlite::write_json(list(DIABLO = list()), "diablo_circos.json", auto_unbox = TRUE, pretty = FALSE)
          return(invisible(NULL))
        }

        # Adaptive feature cap to avoid dense correlation explosion on large datasets.
        # Keep enough candidates for top edges while bounding runtime.
        feat_cap <- max(100L, min(800L, as.integer(sqrt(params$maxEdges) * 40)))
        # Hard cap on correlation matrix size (features_block1 x features_block2).
        # If over this bound, we further trim both blocks to keep runtime predictable.
        max_matrix_cells <- 2e6

        prep_block <- function(x, cap) {
          x <- as.matrix(x)
          if(ncol(x) == 0) return(x)
          v <- suppressWarnings(apply(x, 2, var, na.rm = TRUE))
          v[!is.finite(v)] <- 0
          keep <- which(v > 0)
          if(length(keep) == 0) keep <- seq_len(ncol(x))
          x <- x[, keep, drop = FALSE]
          if(ncol(x) > cap){
            ord <- order(v[keep], decreasing = TRUE)
            x <- x[, ord[seq_len(cap)], drop = FALSE]
          }
          # Ensure names exist for downstream JSON
          if(is.null(colnames(x))){
            colnames(x) <- paste0("F", seq_len(ncol(x)))
          }
          x
        }

        X1 <- prep_block(model$X[[1]], feat_cap)
        X2 <- prep_block(model$X[[2]], feat_cap)
        if(ncol(X1) == 0 || ncol(X2) == 0){
          jsonlite::write_json(list(DIABLO = list()), "diablo_circos.json", auto_unbox = TRUE, pretty = FALSE)
          return(invisible(NULL))
        }

        # Enforce hard size limit by trimming lower-variance features.
        while(as.numeric(ncol(X1)) * as.numeric(ncol(X2)) > max_matrix_cells){
          if(ncol(X1) >= ncol(X2) && ncol(X1) > 100){
            v1 <- suppressWarnings(apply(X1, 2, var, na.rm = TRUE)); v1[!is.finite(v1)] <- 0
            keep1 <- order(v1, decreasing = TRUE)[seq_len(max(100L, floor(ncol(X1) * 0.8)))]
            X1 <- X1[, keep1, drop = FALSE]
          } else if(ncol(X2) > 100){
            v2 <- suppressWarnings(apply(X2, 2, var, na.rm = TRUE)); v2[!is.finite(v2)] <- 0
            keep2 <- order(v2, decreasing = TRUE)[seq_len(max(100L, floor(ncol(X2) * 0.8)))]
            X2 <- X2[, keep2, drop = FALSE]
          } else {
            break
          }
        }

        cor_cross <- suppressWarnings(cor(X1, X2, use = "pairwise.complete.obs"))
        cor_cross[!is.finite(cor_cross)] <- 0
        if(length(cor_cross) == 0){
          jsonlite::write_json(list(DIABLO = list()), "diablo_circos.json", auto_unbox = TRUE, pretty = FALSE)
          return(invisible(NULL))
        }

        sig_idx <- which(abs(cor_cross) > params$cutoff, arr.ind = TRUE)
        if (nrow(sig_idx) == 0 || nrow(sig_idx) > params$maxEdges) {
          top_n <- min(params$maxEdges, length(cor_cross))
          ord <- order(abs(cor_cross), decreasing = TRUE)
          top_idx <- ord[seq_len(top_n)]
          sig_idx <- arrayInd(top_idx, dim(cor_cross))
        }
        edges <- lapply(1:nrow(sig_idx), function(i) {
          list(source = rownames(cor_cross)[sig_idx[i,1]],
               target = colnames(cor_cross)[sig_idx[i,2]],
               corr = round(cor_cross[sig_idx[i,1], sig_idx[i,2]], 4),
               type1 = block_names[1], type2 = block_names[2],
               label1 = rownames(cor_cross)[sig_idx[i,1]],
               label2 = colnames(cor_cross)[sig_idx[i,2]])
        })
        jsonlite::write_json(list(DIABLO = edges), "diablo_circos.json", auto_unbox = TRUE, pretty = FALSE)
      },
      args = list(params = list(
        diablo_file = file.path(getwd(), "diablo.res.qs"),
        cutoff = cutoff, maxEdges = maxEdges
      )),
      timeout_sec = 120
    ),
  error = function(e) message("[GenerateDiabloCircosJson] ", e$message))
  return(1)
}

PlotDiabloCirocs <- function(imgNm, cutoff=0.5, featureSize=0.25, dpi=150, format="png") {
  dpi <- as.numeric(dpi)
  cutoff <- as.numeric(cutoff)
  img.base <- imgNm
  imgNm <- paste(imgNm, ".", format, sep="")
  work_dir <- getwd()

  # Use the same cross-block correlation data as the web circos
  json_path <- file.path(work_dir, "diablo_circos.json")
  if (!file.exists(json_path)) {
    GenerateDiabloCircosJson(cutoff)
  }

  tryCatch({
    edges <- jsonlite::read_json(json_path, simplifyVector = TRUE)$DIABLO
    if (is.null(edges) || length(edges) == 0) {
      message("[PlotDiabloCirocs] No edges in circos JSON")
    } else {
      # The plot data is what DrawDiabloCircos reads: the cross-block correlation edges.
      DrawDiabloCircos(edges, img.base, dpi, format)
      .ov_plot_data(imgNm, edges, "DrawDiabloCircos", list(imgNm = img.base, dpi = dpi, format = format))
    }
  }, error = function(e) { message("[PlotDiabloCirocs] ", e$message) })

  mbSetObj <- .get.mbSetObj(NA)
  mbSetObj$imgSet$diablo$circos <- imgNm
  .set.mbSetObj(mbSetObj)
  return(1)
}

# Draws the DIABLO circos (chord diagram of the strongest cross-block correlations) from its plot data alone (edges: source,
# target, type1, type2, corr).
DrawDiabloCircos <- function(edges, imgNm, dpi=150, format="png") {
  dpi <- as.numeric(dpi)
  imgNm <- paste(imgNm, ".", format, sep="")
  work_dir <- getwd()

  require(circlize)

  # Build sector (feature) list grouped by data type
  sources <- data.frame(name = edges$source, type = edges$type1, stringsAsFactors = FALSE)
  targets <- data.frame(name = edges$target, type = edges$type2, stringsAsFactors = FALSE)
  nodes <- unique(rbind(sources, targets))
  nodes <- nodes[order(nodes$type, nodes$name), ]

  # Assign colors by data type
  type_colors <- c("#ED7D31", "#70AD47", "#FFC000", "#9B59B6")
  type_names <- unique(nodes$type)
  sector_colors <- setNames(
    type_colors[match(nodes$type, type_names)],
    nodes$name
  )

  # Build link data frame: from, to, correlation
  link_df <- data.frame(
    from = edges$source,
    to = edges$target,
    value = abs(as.numeric(edges$corr)),
    stringsAsFactors = FALSE
  )
  link_colors <- ifelse(as.numeric(edges$corr) > 0,
                        rgb(255, 80, 80, alpha = 153, maxColorValue = 255),
                        rgb(80, 80, 255, alpha = 153, maxColorValue = 255))

  Cairo::Cairo(file = file.path(work_dir, imgNm), width = 10, height = 10,
               type = format, bg = "white", unit = "in", dpi = dpi)

  circos.clear()
  circos.par(gap.after = c(rep(1, nrow(nodes) - 1), 8), start.degree = 90)

  # Initialize sectors — each feature is a sector of equal size
  circos.initialize(factors = factor(nodes$name, levels = nodes$name),
                    xlim = c(0, 1))

  # Draw sectors with labels
  circos.track(ylim = c(0, 1), panel.fun = function(x, y) {
    sector.name <- CELL_META$sector.index
    circos.text(CELL_META$xcenter, CELL_META$ycenter,
                sector.name, facing = "clockwise", niceFacing = TRUE,
                adj = c(0, 0.5), cex = 0.6)
  }, bg.col = sector_colors, bg.border = "grey50",
  track.height = 0.05)

  # Draw links (chords) colored by correlation direction
  for (i in seq_len(nrow(link_df))) {
    circos.link(link_df$from[i], c(0.2, 0.8),
                link_df$to[i], c(0.2, 0.8),
                col = link_colors[i], border = NA)
  }

  # Add legend
  legend("bottomleft", legend = type_names, fill = type_colors[1:length(type_names)],
         title = "Data Type", bty = "n", cex = 0.9)
  legend("bottomright", legend = c("Positive", "Negative"),
         fill = c(rgb(255, 80, 80, alpha = 153, maxColorValue = 255),
                  rgb(80, 80, 255, alpha = 153, maxColorValue = 255)),
         title = "Correlation", bty = "n", cex = 0.9)

  circos.clear()
  dev.off()
  return(invisible(NULL))
}


gg_color_hue <- function(grp.num, type="green", filenm=NULL) {
  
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
    library(RJSONIO)
    sink(filenm);
    cat(toJSON(colArr));
    sink();
    return(filenm);
  }
}


###########################################################
####################Helpper functions######################
###########################################################
###########################################################

SetMMPDataType <- function(inputType,micDataType,metDataType,metIDType){
  inputType<<-inputType
  micDataType<<-micDataType
  metDataType<<-metDataType
  metIDType<<-metIDType
  
  return(1)
}

InitCurrentProc <-function(){
  current.proc<- vector("list",length=2)
  names(current.proc)<-c("mic","met")
  moduleType <<-"mmp"
  if(metIDType=="kegg"){
    metInfo <- ov_qs_read(.mmp.lib.path("general_kegg2name.qs"));
    mbSetObj <- .get.mbSetObj(mbSetObj);
    keggids <- rownames(mbSetObj$dataSet$metabolomics$data.orig)
    nms<- metInfo$Name[match(keggids, metInfo$ID)]
    current.proc$id2nm <- setNames(nms,keggids)
  }else{
    mbSetObj <- .get.mbSetObj(mbSetObj);
    nms <- rownames(mbSetObj$dataSet$metabolomics$data.orig)
    current.proc$id2nm <- setNames(nms,nms)
  }
  
  mbSetObj$inputType <- inputType;
  mbSetObj$micDataType <-micDataType;
  mbSetObj$metDataType <-metDataType;
  mbSetObj$metIDType <-metIDType;
  
  current.proc<<-current.proc
  .set.mbSetObj(mbSetObj)
  return(1)
  
}

SetPeakParameter<-function(rtOpt,mode,instrumentOpt){
  if(rtOpt=="no"){
    current.proc$mumRT <- FALSE
    current.proc$mumRT.type <- NA;
  }else{
    current.proc$mumRT <- TRUE
    current.proc$mumRT.type <- rtOpt;
  }
  current.proc$mode <- mode;
  current.proc$adducts <- NA;
  current.proc$peakFormat <- "mpt";
  current.proc$instrument <- as.numeric(instrumentOpt);
  current.proc$rt_frac <- 0.02
  current.proc$primary_ion <- "yes"
  current.proc <<- current.proc
  return(1);
}


RemoveData <- function(dataName){
  mbSetObj <- .get.mbSetObj(NA);
  if(!is.null(mbSetObj$dataSets[[dataName]])){
    mbSetObj$dataSets[[dataName]] <- NULL;
    unlink(paste0(dataName, "_data"), recursive = TRUE)
  }
  if(mbSetObj$module.type=="meta"){
    if(!is.null(mdata.all[[dataName]])){
      mdata.all[[dataName]] <<- NULL;
    }
  }
  
  return(.set.mbSetObj(mbSetObj));
}

GetMicMetDataDims <- function(dataType,dataName){
  if(is.null(current.proc$mic)){
    
    data<-data.table::fread(dataName)
    dm <- dim(data);
    dm[2] <- dm[2]
    naNum <- sum(is.na(data));
    
    
  }else{
    
    if(dataType=="mic"){
      dm <- current.proc$mic$data.proc
      naNum <- sum(is.na(current.proc$mic$data.proc));
      
    }else{
      dm <- current.proc$met$data.proc
      naNum <- sum(is.na(current.proc$met$data.proc));
      
    }
  }
  
  return(c(dm, naNum));
}


GetMetaTaxaInfoMMP <- function(mbSetObj,istaxalbl){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  proc.phyobj <- mbSetObj$dataSet$proc.phyobj;
  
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
  
  return(c(taxa.nms[!is.na(taxa.nms)],"OTU"));
  
}


CleanMMP<- function(){
  rm(list = ls())
}


ReScale <- function(x,first,last){(last-first)/(max(x)-min(x))*(x-min(x))+first}



GetNetsName <- function(){
  rownames(net.stats);
}

GetNetsEdgeNum <- function(){
  as.numeric(net.stats$Edge);
}

GetNetsNodeNum <- function(){
  as.character(net.stats$Node);
}

GetNetsQueryNum <- function(){
  as.numeric(net.stats$Query);
}

GetMicNm <- function(){
  as.character(corrRes$source);
}

GetMetNm <- function(){
  as.character(corrRes$target);
}

GetCorrIdx <- function(){
  as.numeric(corrRes$corrindex);
}

GetCorrPval <- function(){
  as.numeric(corrRes$corrpval);
}

GetPredPval <- function(){
  as.numeric(corrRes$predpval);
}


GetNetsNameString <- function(){
  nms <- paste(rownames(net.stats), collapse="||");
  return(nms);
}

GetCorrRes <- function(mbSetObj){
  
  mbSetObj <- .get.mbSetObj(mbSetObj);
  corr.pval <- mbSetObj$analSet$corr.pval
  idxkeep <- rownames(corr.pval) %in% mbSetObj$analSet$m2mNet_graphlist$nodes$name
  corr.pval <- reshape2::melt(corr.pval[idxkeep,idxkeep])
  corrRes <- mbSetObj$analSet$m2mNet_graphlist$links
  corrRes <- dplyr::left_join(corrRes,corr.pval,by=c("source"="Var1","target"="Var2"))
  corrRes <- corrRes[,c(1,2,3,7,4)]
  names(corrRes)[3:5] <- c("corrindex","corrpval","predpval")
  corrRes<<-corrRes
  return(1)
}


GetCurrentScatter  <- function(){
  
  return(jsonNms_scatter)
}


convert2JsonList <- function(my.list){
  lapply(my.list, function(x){
    if(length(x) == 1){
      matrix(x);
    }else{
      x;
    }
  });
}


ComputeEncasingDiablo <- function(filenm, type, names.vec, level=0.95, omics="NA",taxalvl="OTU"){
  Sys.setenv(RGL_USE_NULL = TRUE)
  level <- as.numeric(level)
  names = strsplit(names.vec, "; ")[[1]]
  

 if(reductionOptGlobal == "mofa"){
    if(!exists("mofa.res")) mofa.res <- ov_qs_read("mofa.res.qs")
    if(grepl("pca_", omics, fixed=TRUE)){
      pos.xyz <- mofa.res$pca.scatter[[taxalvl]][[omics]]$score/1000
    }else{
      pos.xyz <- mofa.res$pos.xyz[[taxalvl]]
    }
  } else if(reductionOptGlobal %in% c("diablo", "spls")){
    if(!exists("diablo.res")){
      diablo.res <- ov_qs_read("diablo.res.qs")
    }
    if(grepl("pca_", omics, fixed=TRUE)){
      pos.xyz<-diablo.res$pca.scatter[[taxalvl]][[omics]]$score/1000
    }else{

      if(omics == "microbiome"){
        pos.xyz = diablo.res$pos.xyz[[taxalvl]]
      }else{
        pos.xyz = diablo.res$pos.xyz2[[taxalvl]]
      }
    }

  }else{
    procrustes.res <- ov_qs_read("procrustes.res.qs")
    pos.xyz = procrustes.res$pos.xyz[[taxalvl]]
  }
  
  inx = rownames(pos.xyz) %in% names
  coords = as.matrix(pos.xyz[inx, c(1:3)])

  tryCatch({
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
    message("[ComputeEncasingDiablo] ", e$message)
    sink(filenm); cat("{}"); sink()
  })
  return(filenm)
}

#' Compute Encasing for Multiple Groups (Batch Version) - Diablo
#' @description Processes all groups in a single R call for diablo/spls
#' @param filenm Base output filename
#' @param type Encasing type ("alpha", "ellipse", "contour")
#' @param groups_json JSON string containing array of groups with their sample IDs
#' @param level Confidence level (default 0.95)
#' @param omics Omics type (default "NA")
#' @param taxalvl Taxa level (default "OTU")
#' @return JSON filename
#' @export
ComputeEncasingBatchDiablo <- function(filenm, type, groups_json, level = 0.95, omics = "NA", taxalvl = "OTU") {
  Sys.setenv(RGL_USE_NULL = TRUE)
  level <- as.numeric(level)

  groups_list <- RJSONIO::fromJSON(groups_json)
  if (is.data.frame(groups_list)) {
    groups_list <- split(groups_list, seq_len(nrow(groups_list)))
  }

  if(reductionOptGlobal == "mofa"){
    if(!exists("mofa.res")) mofa.res <- ov_qs_read("mofa.res.qs")
    if(grepl("pca_", omics, fixed=TRUE)){
      pos.xyz <- mofa.res$pca.scatter[[taxalvl]][[omics]]$score/1000
    }else{
      pos.xyz <- mofa.res$pos.xyz[[taxalvl]]
    }
  } else if(reductionOptGlobal %in% c("diablo", "spls")){
    if(!exists("diablo.res")){
      diablo.res <- ov_qs_read("diablo.res.qs")
    }
    if(grepl("pca_", omics, fixed=TRUE)){
      pos.xyz<-diablo.res$pca.scatter[[taxalvl]][[omics]]$score/1000
    }else{
      if(omics == "microbiome"){
        pos.xyz = diablo.res$pos.xyz[[taxalvl]]
      }else{
        pos.xyz = diablo.res$pos.xyz2[[taxalvl]]
      }
    }
  }else{
    procrustes.res <- ov_qs_read("procrustes.res.qs")
    pos.xyz = procrustes.res$pos.xyz[[taxalvl]]
  }

  # Parse groups and extract coords in master
  group_data <- lapply(seq_along(groups_list), function(i) {
    g <- groups_list[[i]]
    if (is.character(g)) { gn <- unname(g["group"]); ids <- unname(g["ids"]) }
    else if (is.data.frame(g)) { gn <- g$group[1]; ids <- g$ids[1] }
    else { gn <- g$group; ids <- g$ids }
    nms <- strsplit(ids, "; ")[[1]]
    inx <- rownames(pos.xyz) %in% nms
    list(group = gn, coords = as.matrix(pos.xyz[inx, c(1:3)]))
  })

  tryCatch({
    result_list <- rsclient_isolated_exec(
      func_body = function(input_data) {
        Sys.setenv(RGL_USE_NULL = TRUE)
        lapply(input_data$groups, function(g) {
          coords <- g$coords
          if (nrow(coords) < 4) return(list(group = g$group, mesh = list(), error = "Insufficient points"))
          tryCatch({
            pos <- cov(coords, y = NULL, use = "everything")
            center <- colMeans(coords)
            t_val <- sqrt(qchisq(input_data$level, 3))
            mesh <- list()
            mesh[[1]] <- rgl::ellipse3d(x = as.matrix(pos), centre = center, t = t_val)
            list(group = g$group, mesh = mesh, error = NULL)
          }, error = function(e) {
            list(group = g$group, mesh = list(), error = e$message)
          })
        })
      },
      input_data = list(groups = group_data, level = level),
      packages = c("rgl", "qs2"),
      timeout = 120,
      output_type = "qs"
    )
    if (!is.list(result_list) || isFALSE(result_list$success)) {
      sink(filenm); cat("{}"); sink()
    } else {
      sink(filenm); cat(RJSONIO::toJSON(result_list)); sink()
    }
  }, error = function(e) {
    message("[ComputeEncasingBatchDiablo] ", e$message)
    sink(filenm); cat("{}"); sink()
  })
  return(filenm)
}

#'Scatter plot of one microbiome feature against one metabolite
#'@description Plots the two members of a cross-omics pair against each other for the same
#'samples, coloured by group, with a fitted line and the Pearson correlation. The DIABLO
#'cross-omics correlation table lists exactly such pairs, and a box plot of either half on its
#'own cannot show the relationship the row reports.
#'
#'Reads the fitted DIABLO model from the working directory rather than from live analysis
#'state, so the same call serves the interactive page and the workflow dashboard.
#'@param featX Feature name from either block (order does not matter).
#'@param featY Feature name from the other block.
#'@param imgName Image name WITHOUT extension.
#'@param format Image format, "png" or "pdf".
#'@param dpi Image resolution.
#'@export
PlotMmpPairScatter <- function(featX, featY, imgName, format = "png", dpi = 150) {
  model <- ov_qs_read("diablo_model.qs")
  blocks <- model$X
  # A continuous outcome is fitted with block.spls, which appends the RESPONSE to X as a block
  # literally named "Y" (and leaves model$Y NULL). Left in, a feature can resolve into it and
  # the panel plots the outcome as though it were an omics feature.
  if (!is.null(names(blocks))) blocks <- blocks[setdiff(names(blocks), "Y")]
  if (is.null(blocks) || !length(blocks)) stop("no integrated blocks in the DIABLO model")

  where <- function(f) {
    for (b in names(blocks)) if (f %in% colnames(blocks[[b]])) return(b)
    NA_character_
  }
  bx <- where(featX); by <- where(featY)
  if (is.na(bx)) stop(paste0("feature not in the integrated data: ", featX))
  if (is.na(by)) stop(paste0("feature not in the integrated data: ", featY))

  x <- as.numeric(blocks[[bx]][, featX])
  y <- as.numeric(blocks[[by]][, featY])
  keep <- is.finite(x) & is.finite(y)
  if (sum(keep) < 3) stop("fewer than three samples have both features")
  x <- x[keep]; y <- y[keep]

  grp <- NULL
  if (!is.null(model$Y)) {
    g <- factor(model$Y)
    if (length(g) == length(keep)) grp <- droplevels(g[keep])
  }
  pal <- c("#5a9bd4", "#d76a6a", "#67a97d", "#c9a227", "#8e79b0", "#c07b56")
  col <- if (is.null(grp)) rep("#5a9bd4", length(x)) else pal[(as.integer(grp) - 1L) %% length(pal) + 1L]

  ct <- suppressWarnings(stats::cor.test(x, y))
  sub <- sprintf("Pearson r = %.2f, p = %s, n = %d", unname(ct$estimate),
                 format.pval(ct$p.value, digits = 2, eps = 1e-4), length(x))

  Cairo::Cairo(file = paste0(imgName, ".", format), type = format, unit = "in",
               width = 6.5, height = 5.6, dpi = dpi, bg = "white")
  # Close on EVERY exit. Without this a failure after the device opens leaves it current, and
  # the next plot in that R session is written into this figure's filename -- so a later click
  # is served a completely unrelated image as "the pair scatter".
  on.exit(try(grDevices::dev.off(), silent = TRUE), add = TRUE)
  op <- graphics::par(mar = c(4.6, 4.6, 3.6, 1.4))
  graphics::plot(x, y, pch = 19, col = col, cex = 1.1,
                 xlab = paste0(featX, "  (", bx, ")"), ylab = paste0(featY, "  (", by, ")"),
                 main = paste0(featX, "  vs  ", featY))
  graphics::mtext(sub, side = 3, line = 0.2, cex = 0.85, col = "grey25")
  # Trend line only when it is defined: two identical x values give a vertical fit and lm
  # returns NA slope, which abline draws as nothing but warns.
  if (stats::sd(x) > 0) {
    fit <- stats::lm(y ~ x)
    if (all(is.finite(stats::coef(fit)))) graphics::abline(fit, col = "grey35", lwd = 2, lty = 2)
  }
  if (!is.null(grp) && nlevels(grp) > 1)
    graphics::legend("topleft", legend = levels(grp),
                     # Wrap exactly as the points do. Taking the first n colours instead gave
                     # groups 7+ an NA key while their points reused colour 1, so two groups
                     # shared a colour and two keys drew nothing -- silently, above six groups.
                     col = pal[(seq_len(nlevels(grp)) - 1L) %% length(pal) + 1L],
                     pch = 19, bty = "n", cex = 0.9)
  graphics::par(op)
  invisible(paste0(imgName, ".", format))
}

#'Variance explained per factor, as a report-ready table
#'@description The MOFA variance figure shows the shape of the decomposition; this publishes
#'the numbers behind it. Same column contract as OmicsAnalyst's function of the same name,
#'so the two tools' reports read alike.
#'@param alg currently "mofa" (DIABLO reports cross-validated error instead, see
#'GetDiabloBerTables)
#'@param taxalvl taxonomy level to read when the run covered several
#'@export
GetDimRedVarExpTable <- function(alg = "mofa", taxalvl = NULL){
  empty <- data.frame(Component = character(0), stringsAsFactors = FALSE);
  f <- paste0(alg, ".res.qs");
  if(!file.exists(f)) return(empty);
  res <- tryCatch(ov_qs_read(f), error = function(e) NULL);
  if(is.null(res) || is.null(res$misc)) return(empty);
  lvl <- if(!is.null(taxalvl) && taxalvl %in% names(res$misc)) taxalvl else names(res$misc)[1];
  v <- res$misc[[lvl]]$var.exp;
  if(is.null(v) || length(dim(v)) != 2 || nrow(v) == 0) return(empty);
  v <- as.matrix(v);
  layers <- colnames(v);
  if(is.null(layers) || length(layers) != ncol(v)){
    layers <- c("Microbiome", "Metabolomics")[seq_len(ncol(v))];
  }
  comps <- rownames(v);
  if(is.null(comps)) comps <- paste0("Factor", seq_len(nrow(v)));
  df <- data.frame(Component = comps, stringsAsFactors = FALSE);
  for(i in seq_along(layers)){
    df[[paste0(layers[i], " (%)")]] <- round(as.numeric(v[, i]) * 100, 2);
  }
  df[["Total (%)"]] <- round(rowSums(v, na.rm = TRUE) * 100, 2);
  rownames(df) <- NULL;
  df
}

#'DIABLO cross-validation tables
#'@description PlotDiagnostic already writes diablo_ber_summary.csv and
#'diablo_ber_per_comp.csv, but nothing ever read them -- the model's predictive performance
#'existed on disk while the report and slides carried only the BER curve. Returns whichever
#'is asked for, empty when the cross-validation could not be computed.
#'@param which "summary" or "per_comp"
#'@export
GetDiabloBerTables <- function(which = "summary"){
  f <- if(identical(which, "per_comp")) "diablo_ber_per_comp.csv" else "diablo_ber_summary.csv";
  if(!file.exists(f)) return(data.frame());
  tryCatch(utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE),
           error = function(e) data.frame());
}

#' Contrast matrix for groups of any name
#'
#' The same matrix as limma's makeContrasts. makeContrasts reads a comparison as an R formula, so it stops at a group
#' called "Wild type", "High-fat" or "5 mg/kg". Here the group names are looked up as they are written.
#' @param ... Comparisons such as "A-B" or "(A-B)-(C-D)"; a named one gives its column that name
#' @param contrasts The comparisons as one character vector
#' @param levels The design matrix, a factor, or the names of its columns
ContrastsForGroups <- function(..., contrasts = NULL, levels) {
  lev <- if (is.factor(levels)) base::levels(levels) else if (is.null(dim(levels))) as.character(levels) else colnames(levels)
  lev[lev == "(Intercept)"] <- "Intercept"
  n <- length(lev)
  con <- c(unlist(list(...)), contrasts)
  nms <- if (is.null(names(con))) rep("", length(con)) else names(con)
  nms[!nzchar(nms)] <- con[!nzchar(nms)]
  one <- function(x) {
    # a comparison of two groups, by far the most common
    hit <- which(outer(lev, lev, paste, sep = "-") == x | outer(lev, lev, paste, sep = " - ") == x, arr.ind = TRUE)
    if (nrow(hit) == 1L) { v <- numeric(n); v[hit[1, 1]] <- v[hit[1, 1]] + 1; v[hit[1, 2]] <- v[hit[1, 2]] - 1; return(v) }
    # otherwise an expression: each group name, the longest that fits, is replaced by a plain one
    out <- ""; i <- 1L; len <- nchar(x); by.len <- order(-nchar(lev)); w <- nchar(lev)
    while (i <= len) {
      k <- 0L
      if (i == 1L || grepl("[-+*/( ]", substr(x, i - 1L, i - 1L))) for (j in by.len) {
        if (w[j] > 0L && substr(x, i, i + w[j] - 1L) == lev[j] && (i + w[j] > len || grepl("[-+*/) ]", substr(x, i + w[j], i + w[j])))) { k <- j; break }
      }
      if (k > 0L) { out <- paste0(out, ".L", k); i <- i + w[k] } else { out <- paste0(out, substr(x, i, i)); i <- i + 1L }
    }
    env <- stats::setNames(lapply(seq_len(n), function(k) as.numeric(seq_len(n) == k)), paste0(".L", seq_len(n)))
    v <- tryCatch(eval(parse(text = out), env, baseenv()), error = function(e) NULL)
    if (!is.numeric(v) || length(v) != n)
      stop("The comparison \"", x, "\" does not fit the groups of the data: ", paste(lev, collapse = ", "), call. = FALSE)
    v
  }
  matrix(unlist(lapply(con, one)), nrow = n, dimnames = list(Levels = lev, Contrasts = unname(nms)))
}
