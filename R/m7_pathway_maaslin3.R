#'Module 7 Species-pathway page: MaAsLin 3 fits on the shotgun filtered inputs
#'@description Called by ShotgunMaaslin3.java; was resources/rscripts/_shotgun_maaslin3.R.
M7PathwayMaaslin3 <- function(mode, run, target, feature, image, paths, settings, covariates) {
    # This adapter uses the existing Shotgun filtered inputs and MaAsLin 3's native fits.
    # Rserve stays synchronous; the existing callr helper isolates fitting memory.
    get_table <- function(raw, filtered="", idset) {
        if (!nzchar(raw)) return(NULL)
        if (nzchar(filtered)) {
            m <- as.matrix(ov_qs_read(filtered))
        } else {
            a <- data.table::fread(raw, check.names=FALSE, data.table=FALSE)
            m <- as.matrix(a[-1L])
            rownames(m) <- a[[1L]]
        }
        if (anyDuplicated(rownames(m)) || anyDuplicated(colnames(m)) ||
            !all(idset %in% colnames(m)) || !is.numeric(m) || any(!is.finite(m)) || any(m < 0))
            stop("The selected table is not aligned, or contains invalid abundances.", call.=FALSE)
        m[, idset, drop=FALSE]
    }
    eligible <- function(m, integrity=FALSE, singleton="sample", constants=TRUE) {
        if (is.null(m)) return(m)
        keep <- rep(TRUE,nrow(m))
        if (integrity) {
            if (singleton=="sample") keep <- rowSums(m > 0) >= 2L
            if (singleton=="count") keep <- rowSums(m) > 1
            if (constants) keep <- keep & apply(m,1,function(x) length(unique(x)) > 1L)
        }
        m[keep & rowSums(m > 0) > 0L,,drop=FALSE]
    }
    pathway_id <- function(x) trimws(sub(":.*$", "", sub("\\|.*$", "", x)))
    fit <- function(m, state, name, norm="TSS", median=TRUE) {
        if (is.null(m) || nrow(m) < 1L) return(data.frame())
        if (norm=="TSS" && any(colSums(m) <= 0)) {
            empty <- colnames(m)[colSums(m) <= 0]
            stop(paste("No positive total for sample(s):", paste(head(empty, 8L), collapse=", "),
                       ". Adjust the filters."), call.=FALSE)
        }
        lookup <- rownames(m)
        rownames(m) <- paste0("feature_",seq_len(nrow(m)))
        output <- file.path(run,name)
        res <- rsclient_isolated_exec(
            function(inpt) {
                set.seed(1L)
                mirai::daemons(0)
                maaslin3::maaslin3(input_data=as.data.frame(t(inpt$data)),
                    input_metadata=inpt$meta, output=inpt$output,
                    formula=inpt$formula, normalization=inpt$norm, transform="LOG",
                    median_comparison_abundance=inpt$median, median_comparison_prevalence=FALSE,
                    max_significance=inpt$cutoff, plot_summary_plot=FALSE,
                    plot_associations=FALSE, save_models=FALSE, save_plots_rds=FALSE,
                    cores=1L, verbosity="WARN")
                utils::read.delim(file.path(inpt$output,"all_results.tsv"), check.names=FALSE)
            }, list(data=m, meta=state$meta, output=output, formula=state$formula,
                    norm=norm, median=median, cutoff=state$cutoff),
            packages=c("maaslin3"), timeout=360, allow_fallback=FALSE)
        if (is.list(res) && identical(res$success,FALSE)) stop(res$message,call.=FALSE)
        if (!is.data.frame(res) || !all(c("feature","metadata","value","model","coef","qval_joint","qval_individual") %in% names(res)))
            stop("MaAsLin 3 did not produce the expected result table.",call.=FALSE)
        res <- res[res$metadata=="primary",,drop=FALSE]
        if (state$discrete) res <- res[res$value=="comparison",,drop=FALSE]
        res$feature <- lookup[match(res$feature,rownames(m))]
        if (anyNA(res$feature)) stop("MaAsLin 3 returned an unknown feature.",call.=FALSE)
        res
    }
    model_q <- function(q) is.finite(q) & q >= 0 & q <= 1
    below_cutoff <- function(q, cutoff) model_q(q) & q < cutoff
    present_rows <- function(a, cutoff, keys=NULL, shares=NULL) {
        n <- if (is.null(keys)) unique(as.character(a$feature)) else keys
        val <- function(model,col) {
            x <- a[a$model %in% model,,drop=FALSE]
            if (!nrow(x)) return(rep(NA_real_,length(n)))
            x[[col]][match(n,x$feature)]
        }
        pq <- val("prevalence","qval_individual")
        aq <- val("abundance","qval_individual")
        joint <- val(c("prevalence","abundance"),"qval_joint")
        e <- data.frame(feature=n, detection=val("prevalence","coef"), detectionQ=pq,
            abundance=val("abundance","coef"), abundanceQ=aq, jointQ=joint,
            share=if(is.null(shares)) rep(NA_real_,length(n)) else unname(shares[n]),
            stringsAsFactors=FALSE)
        if (is.null(keys)) {
            best_q <- pmin(ifelse(model_q(e$detectionQ), e$detectionQ, Inf),
                           ifelse(model_q(e$abundanceQ), e$abundanceQ, Inf))
            e <- e[order(best_q,e$feature),,drop=FALSE]
        }
        as.list(e)
    }
    if (mode=="run") {
        # 2026-12-15 (Khoi speed rule, round 4): Submit = target "taxonomy" (species only, new workspace);
        # switching to pathways = target "functional", which adds the pathway fit to the same workspace;
        # target "" = both tables at once (previous behaviour).
        resume <- nzchar(target) && file.exists(file.path(run,"view_state.rds"))
        if (resume) {
            state <- readRDS(file.path(run,"view_state.rds"))
            meta <- state$meta; ids <- rownames(meta); all_ids <- state$all_ids
        } else {
        if (!nzchar(run) || !dir.create(run)) stop("Could not create the results workspace.",call.=FALSE)
        # phyloseq::sample_data extends data.frame, but as.data.frame() can
        # preserve its S4 class. The native model formula requires a base table.
        meta <- mbSet$dataSet$sample_data
        meta <- if (inherits(meta, "sample_data")) methods::as(meta, "data.frame") else as.data.frame(meta)
        vars <- c(settings[1L], covariates, if (nzchar(settings[4L])) settings[4L])
        if (anyDuplicated(vars) || !all(vars %in% names(meta)))
            stop("Choose distinct metadata fields for the comparison, covariates and blocking factor.",call.=FALSE)
        all_ids <- rownames(meta)
        keep <- stats::complete.cases(meta[,vars,drop=FALSE])
        discrete <- nzchar(settings[2L])
        if (discrete) {
            keep <- keep & as.character(meta[[vars[1L]]]) %in% settings[2:3]
        } else {
            value <- suppressWarnings(as.numeric(as.character(meta[[vars[1L]]])))
            keep <- keep & is.finite(value)
        }
        meta <- droplevels(meta[keep,vars,drop=FALSE])
        if (nrow(meta)<4L) stop("Not enough samples with complete metadata.",call.=FALSE)
        ids <- rownames(meta)
        names(meta) <- c("primary", if(length(covariates)) paste0("adjust_",seq_along(covariates)),
                         if(nzchar(settings[4L])) "block")
        if (discrete) {
            meta$primary <- factor(meta$primary, levels=settings[2:3], labels=c("reference","comparison"))
            if (any(table(meta$primary)<2L)) stop("At least two samples are needed in each comparison group.",call.=FALSE)
        } else {
            meta$primary <- value[keep]
            if (length(unique(meta$primary))<2L) stop("Primary metadata must vary.",call.=FALSE)
        }
        fixed <- setdiff(names(meta),"block")
        if ("block" %in% names(meta)) {
            meta$block <- factor(meta$block)
            if (nlevels(meta$block)<2L || nlevels(meta$block)>=nrow(meta))
                stop("The blocking factor must have repeated levels and at least two groups.",call.=FALSE)
        }
        formula <- paste("~",paste(c(fixed,if("block" %in% names(meta)) "(1|block)"),collapse=" + "))
        mm <- stats::model.matrix(stats::reformulate(fixed),meta)
        if (qr(mm)$rank<ncol(mm) || nrow(mm)<=ncol(mm))
            stop("The design is rank deficient. Check the covariates and comparison groups.",call.=FALSE)
        state <- list(meta=meta, discrete=discrete, labels=settings[2:3], formula=formula,
            cutoff=as.numeric(settings[5L]), paths=paths, all_ids=all_ids, singleton=settings[8L],
            constants=settings[9L]=="true")
        }
        kinds <- if (nzchar(target)) target else c("taxonomy","functional")
        results <- list()
        for (i in 1:2) {
            kind <- c("taxonomy","functional")[i]
            raw <- paths[i*2L-1L]; filtered <- paths[i*2L]
            if (!nzchar(raw) || !kind %in% kinds) next
            results[[kind]] <- tryCatch({
                original <- eligible(get_table(raw,filtered,all_ids),!nzchar(filtered),state$singleton,state$constants)
                original <- eligible(original[,ids,drop=FALSE])
                if (!nrow(original)) stop("No features remain.",call.=FALSE)
                state[[kind]] <- original
                a <- fit(original,state,kind,if(settings[5L+i]=="true") "NONE" else "TSS")
                list(rows=present_rows(a,state$cutoff))
            }, error=function(e) list(error=conditionMessage(e)))
        }
        a <- results$functional$rows
        # a second fit in the same workspace rebuilds the Species <-> Pathway summaries
        if (resume) unlink(file.path(run,"bridge_sums_v1.rds"))
        if (!"functional" %in% kinds) {
            # species-only fit: keep the pathway list (empty until pathways are fitted)
            if (is.null(state$pathways)) state$pathways <- character()
        } else if (!is.null(a) && nzchar(paths[5L])) {
            ids_only <- data.table::fread(paths[5L],select=1L,showProgress=FALSE)[[1L]]
            matched <- unique(pathway_id(ids_only[grepl("\\|",ids_only)]))
            state$pathways <- a$feature[(below_cutoff(a$detectionQ, state$cutoff) |
                       below_cutoff(a$abundanceQ, state$cutoff)) & pathway_id(a$feature) %in% matched]
        } else state$pathways <- character()
        saveRDS(state,file.path(run,"view_state.rds"))
        return(c(results,list(pathways=state$pathways,samples=nrow(meta))))
    }
    state <- readRDS(file.path(run,"view_state.rds"))
    ids <- rownames(state$meta)

    # Explorer summaries use the aligned source values, not transformed fit tables.
    # Build once per regression run; neither direction performs a model fit.
    # 2026-12-14 (Khoi, Graphical Summary ideas 3 + 4): % of samples in each group where each feature is
    # detected (> 0), from the same matrices MaAsLin 3 fitted.
    if (mode=="occurrence") {
        if (!isTRUE(state$discrete)) return(list(taxonomy=list(), functional=list()))
        r <- state$meta$primary=="reference"; k <- state$meta$primary=="comparison"
        pct <- function(m) {
            if (is.null(m) || !nrow(m)) return(list(feature=character(), ref=numeric(), cmp=numeric()))
            m <- m[, ids, drop=FALSE]
            list(feature=rownames(m), ref=unname(100*rowMeans(m[,r,drop=FALSE] > 0)), cmp=unname(100*rowMeans(m[,k,drop=FALSE] > 0)))
        }
        return(list(taxonomy=pct(state$taxonomy), functional=pct(state$functional)))
    }
    if (mode %in% c("bridge_taxon","bridge_pathway")) {
        if (!isTRUE(state$discrete) || !nzchar(state$paths[3L]) || !nzchar(state$paths[5L]))
            stop("Group summaries need a categorical comparison and both pathway tables.",call.=FALSE)
        cache <- file.path(run,"bridge_sums_v1.rds")
        normalize_taxon <- function(x) {
            x <- sub("^.*[|.]s__", "", x)
            x <- sub("^s__", "", x)
            tolower(gsub("[[:space:]]+", "_", trimws(x)))
        }
        groups <- list(state$meta$primary=="reference", state$meta$primary=="comparison")
        if (!file.exists(cache)) {
            raw <- get_table(state$paths[5L],"",ids)
            # Meteor2: the 7th path holds the module totals of the same contributions (M7ModuleContribution)
            total <- get_table(if (length(state$paths)>6L && nzchar(state$paths[7L])) state$paths[7L] else state$paths[3L],"",ids)
            header <- rownames(raw)
            keep <- grepl("\\|",header) & !grepl("^(UNMAPPED|UNINTEGRATED|UNGROUPED)(\\||:|$)",header,ignore.case=TRUE)
            header <- header[keep]
            labels <- sub("^[^|]*\\|","",header)
            total_ids <- pathway_id(rownames(total))
            unique_total <- !(duplicated(total_ids)|duplicated(total_ids,fromLast=TRUE))
            allowed <- total_ids[unique_total]
            path <- pathway_id(header)
            permitted <- path %in% allowed
            header <- header[permitted]; labels <- labels[permitted]; path <- path[permitted]
            raw <- raw[header,,drop=FALSE]
            total <- total[unique_total,,drop=FALSE]
            tax_ids <- rownames(state$taxonomy)
            if (is.null(tax_ids)) tax_ids <- character()
            tax_keys <- normalize_taxon(tax_ids)
            unique_tax <- !(duplicated(tax_keys)|duplicated(tax_keys,fromLast=TRUE))
            tax <- tax_ids[unique_tax][match(normalize_taxon(labels),tax_keys[unique_tax])]
            unknown <- grepl("^(unmapped|unclassified|unintegrated|unknown)$",trimws(labels),ignore.case=TRUE)
            tax[unknown] <- NA_character_
            labels[unknown] <- "Unclassified"
            sums <- data.frame(path=path,taxon=tax,label=labels,
                ref=rowSums(raw[,groups[[1L]],drop=FALSE]),cmp=rowSums(raw[,groups[[2L]],drop=FALSE]),
                stringsAsFactors=FALSE)
            sums <- sums[sums$ref>0 | sums$cmp>0,,drop=FALSE]
            total <- data.frame(id=allowed,name=rownames(total),
                ref=rowSums(total[,groups[[1L]],drop=FALSE]),cmp=rowSums(total[,groups[[2L]],drop=FALSE]),
                stringsAsFactors=FALSE)
            saveRDS(list(sums=sums,total=total),cache)
        }
        b <- readRDS(cache)
        d <- b$sums; t <- b$total
        pct <- function(x,total) ifelse(total>0,100*x/total,NA_real_)
        if (mode=="bridge_taxon") {
            x <- d[!is.na(d$taxon) & d$taxon==feature,,drop=FALSE]
            if (!nrow(x)) return(list(items=list(),count=0L))
            sums <- stats::aggregate(x[,c("ref","cmp"),drop=FALSE],list(path=x$path),sum)
            ids_t <- match(sums$path,t$id)
            ref <- pct(sums$ref,t$ref[ids_t]); cmp <- pct(sums$cmp,t$cmp[ids_t])
            rank <- order(-pmax(ifelse(is.na(ref),-1,ref),ifelse(is.na(cmp),-1,cmp)),t$name[ids_t])
            return(list(items=lapply(utils::head(rank,20L),function(i)
                list(id=t$name[ids_t[i]],name=t$name[ids_t[i]],reference=ref[i],comparison=cmp[i])),
                count=length(rank)))
        }
        pid <- pathway_id(feature)
        x <- d[d$path==pid,,drop=FALSE]
        if (!nrow(x)) return(list(items=list(),count=0L))
        # Consolidate equivalent strata without assigning unclassified rows to any taxon.
        k <- ifelse(is.na(x$taxon),paste0("label:",x$label),paste0("taxon:",x$taxon))
        groups_x <- split(seq_len(nrow(x)),k)
        items <- lapply(groups_x,function(i) {
            taxon <- x$taxon[i[1L]]
            list(id=if(is.na(taxon)) "" else taxon,
                 name=if(is.na(taxon)) sub("^.*s__","",x$label[i[1L]]) else sub("^.*s__","",taxon),
                 reference=sum(x$ref[i]),comparison=sum(x$cmp[i]))
        })
        rtotal <- sum(x$ref); ctotal <- sum(x$cmp)
        items <- unname(items[order(-vapply(items,function(z)z$reference+z$comparison,numeric(1L)))])
        unknown <- vapply(items,function(z)identical(z$name,"Unclassified") && !nzchar(z$id),logical(1L))
        named <- items[!unknown]; keep <- utils::head(named,12L)
        if (length(named)>12L) {
            rest <- named[seq.int(13L,length(named))]
            keep <- c(keep,list(list(id="",name="Other named taxa",
                reference=sum(vapply(rest,function(z)z$reference,numeric(1L))),
                comparison=sum(vapply(rest,function(z)z$comparison,numeric(1L))))))
        }
        keep <- c(keep,items[unknown])
        return(list(items=lapply(keep,function(z)
            list(id=z$id,name=z$name,reference=pct(z$reference,rtotal),comparison=pct(z$comparison,ctotal))),
            count=length(items),groupSums=c(rtotal,ctotal)))
    }
    if (mode %in% c("contributors","shares")) {
        if (!feature %in% state$pathways) stop("Choose a significant pathway with matched stratified data.",call.=FALSE)
        key <- match(feature,state$pathways)
        prepared_file <- file.path(run,paste0("contributors_",key,".rds"))
        if (!file.exists(prepared_file)) {
            raw <- get_table(state$paths[5L],"",ids)
            taxa <- sub("^.*?\\|","",rownames(raw),perl=TRUE)
            idx <- pathway_id(rownames(raw))==pathway_id(feature) & grepl("\\|",rownames(raw)) &
                   !grepl("^(unmapped|unclassified|unintegrated|unknown)$",trimws(taxa),ignore.case=TRUE)
            m <- raw[idx,,drop=FALSE]
            total <- get_table(state$paths[3L],"",ids)
            total <- total[pathway_id(rownames(total))==pathway_id(feature),,drop=FALSE]
            if (nrow(total)!=1L || sum(total)<=0) stop("The source pathway total is missing or ambiguous.",call.=FALSE)
            share <- sort(rowSums(m)/sum(total),decreasing=TRUE)
            show <- names(share)[share >= 0.01]
            if (nzchar(state$paths[6L])) {
                selected <- get_table(state$paths[5L],state$paths[6L],ids)
                eligible_ids <- rownames(selected)
            } else {
                # Apply the integrity feature filters across the shared cohort before
                # excluding any samples for missing model metadata.
                baseline <- get_table(state$paths[5L],"",state$all_ids)
                eligible_ids <- rownames(eligible(baseline,TRUE,state$singleton,state$constants))
            }
            tested <- intersect(show,eligible_ids)
            tested <- tested[rowSums(m[tested,,drop=FALSE]>0)>0]
            saveRDS(list(share=share,show=show,tested=tested,data=m[tested,,drop=FALSE]),prepared_file)
        }
        prepared <- readRDS(prepared_file)
        share <- prepared$share
        show <- prepared$show
        tested <- prepared$tested
        if (!length(show)) return(list(rows=present_rows(data.frame(),state$cutoff,character(),share),message="No named contributor met the 1% cutoff."))
        if (mode=="shares")
            return(list(rows=present_rows(data.frame(),state$cutoff,show,share),message="Contribution shares are from the original pathway total. Select Run contributor tests for q-values."))
        if (!length(tested)) return(list(rows=present_rows(data.frame(),state$cutoff,show,share),
            message="No contributor passed the stratified table filters."))
        # Preserve source scale: total-sum scaling within one pathway would change the question.
        # Test against zero for singleton follow-up; otherwise use the native median reference.
        a <- fit(prepared$data,state,paste0("pathway_",key),
                 "NONE",length(tested)>1L)
        return(list(rows=present_rows(a,state$cutoff,show,share),
            message=paste(length(tested),"contributors included in this pathway-only fit.",
                if(length(tested)>1L) "Abundance reference: the fitted within-pathway median." else "Abundance reference: zero (only one contributor).")))
    }
    if (mode=="view") {
        tab <- state[[target]]
        if (is.null(tab) || !feature %in% rownames(tab)) stop("The feature is not in the current result.",call.=FALSE)
        d <- data.frame(x=state$meta$primary, y=as.numeric(tab[feature,]))
        g <- ggplot2::ggplot
        theme <- ggplot2::theme_bw(base_size=13)
        if (state$discrete) {
            d$x <- factor(d$x,levels=c("reference","comparison"),labels=state$labels)
            dat <- stats::aggregate(I(d$y>0),list(group=d$x),mean)
            totals <- table(d$x)
            dat$label <- paste0(round(dat$x*as.numeric(totals)),"/",as.numeric(totals))
            p1 <- g(dat,ggplot2::aes(group,x*100)) + ggplot2::geom_col(fill="#0096ff",width=.6) +
                ggplot2::geom_text(ggplot2::aes(label=label),vjust=-.5) +
                ggplot2::scale_y_continuous(limits=c(0,110),breaks=seq(0,100,25)) +
                ggplot2::labs(x=NULL,y="Detected (%)") + theme
            p2 <- g(d[d$y>0,,drop=FALSE],ggplot2::aes(x,y)) +
                ggplot2::geom_boxplot(fill="#0096ff",alpha=.45) +
                ggplot2::scale_x_discrete(limits=state$labels) +
                ggplot2::labs(x=NULL,y="Abundance when detected (input scale)") + theme
        } else {
            p1 <- g(d,ggplot2::aes(x, as.integer(y>0))) + ggplot2::geom_jitter(height=.04,color="#0096ff") +
                ggplot2::scale_y_continuous(breaks=0:1,labels=c("No","Yes")) +
                ggplot2::labs(x="Primary metadata",y="Detected") + theme
            p2 <- g(d[d$y>0,,drop=FALSE],ggplot2::aes(x,y)) + ggplot2::geom_point(color="#0096ff") +
                ggplot2::labs(x="Primary metadata",y="Abundance when detected (input scale)") + theme
        }
        ggplot2::ggsave(paste0(image[1],".png"),p1,width=5,height=4,dpi=110)
        ggplot2::ggsave(paste0(image[2],".png"),p2,width=5,height=4,dpi=110)
        return(list(ok=1L))
    }
    stop("Unknown action.",call.=FALSE)
}

#'Species-by-module contributions of Meteor2 data for the Species <-> Module tab
#'@description Same rule as M7ComputeContribution (m7_function.R) and SrApplyCompleteness (sr_upload.R):
#'in each sample a species adds its abundance to a module only when its completeness for that module is
#'at or above the threshold. Abundances are proportions of the sample total, as in the MaAsLin 3 fit.
#'Writes two tables read by M7PathwayMaaslin3: contributions ("module|species") and module totals.
#'@param tax.file Meteor2 species table (msp|lineage, one column per sample)
#'@param comp.file Meteor2 module completeness table (msp_name, mod_id, one column per sample)
#'@param threshold completeness threshold of the Data Filter page
#'@param contr.file,total.file output files
#'@return number of species-module pairs
M7ModuleContribution <- function(tax.file, comp.file, threshold, contr.file, total.file) {
    if (!is.finite(threshold) || threshold < 0 || threshold > 1)
        stop("The completeness threshold must be between 0 and 1.",call.=FALSE)
    read <- function(f,...) data.table::fread(f,...,header=TRUE,check.names=FALSE,data.table=FALSE,showProgress=FALSE)
    tax <- read(tax.file)
    comp <- read(comp.file,colClasses=list(character=1:2))
    samples <- colnames(tax)[-1L]
    if (!all(samples %in% colnames(comp)))
        stop("The completeness table does not contain every sample of the species table.",call.=FALSE)
    species <- as.character(tax[[1L]])
    abundance <- as.matrix(tax[,samples,drop=FALSE])
    abundance[is.na(abundance)] <- 0
    total <- colSums(abundance)
    abundance <- sweep(abundance,2L,ifelse(total>0,total,1),"/")
    idx <- match(as.character(comp[[1L]]),sub("\\|.*$","",species))
    comp <- comp[!is.na(idx),,drop=FALSE]
    idx <- idx[!is.na(idx)]
    score <- as.matrix(comp[,samples,drop=FALSE])
    value <- abundance[idx,,drop=FALSE]
    value[is.na(score) | score < threshold - 1e-12] <- 0
    keep <- rowSums(value) > 0
    if (!any(keep)) stop("No species reaches the completeness threshold for any module.",call.=FALSE)
    module <- as.character(comp[[2L]])[keep]
    value <- value[keep,,drop=FALSE]
    totals <- rowsum(value,module)
    write <- function(id,m,f) data.table::fwrite(data.frame(feature=id,m,check.names=FALSE),f,sep="\t",quote=FALSE)
    write(paste0(module,"|",species[idx[keep]]),value,contr.file)
    write(rownames(totals),totals,total.file)
    length(module)
}
