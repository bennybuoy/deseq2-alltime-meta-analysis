#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9454756)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9454756
# ---------------------------------------------------------------------------
# Standalone Cook's-replacement split-brain replay: PMC9454756 (Cancers 2022, FAP colon organoids)
# Data: GEO GSE207398 counts + Pheno (n=13: 7 Healthy vs 6 FAP). Primary design ~ Sex + Age + Risk (continuous Age).
# Counterfactual (NOT the published model): unadjusted ~ Risk, max cell n=7 -> replacement active.
suppressPackageStartupMessages({library(DESeq2);library(apeglm);library(limma);library(edgeR);library(jsonlite)})
d <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9454756")
cnt <- read.csv(file.path(d,"GSE207398_counts.csv.gz"),row.names=1,check.names=FALSE)
ph <- read.csv(file.path(d,"GSE207398_Pheno.csv.gz"),row.names=1,check.names=FALSE)
rownames(ph) <- sub("^\ufeff","",rownames(ph)); stopifnot(all(colnames(cnt)==rownames(ph)))
ph$Risk <- factor(ph$Risk,levels=c("Healthy","FAP")); ph$Sex <- factor(ph$Sex); ph$Age <- as.numeric(ph$Age)
cm <- round(as.matrix(cnt)); cm <- cm[rowSums(cm)>=10,]
run <- function(design,coef){
  dds <- DESeqDataSetFromMatrix(cm,ph,design); dds <- DESeq(dds,quiet=TRUE)
  rep <- if("replace" %in% colnames(mcols(dds))) sum(mcols(dds)$replace,na.rm=TRUE) else 0
  has_rc <- "replaceCounts" %in% assayNames(dds)
  res <- results(dds,name=coef)
  bug <- lfcShrink(dds,coef=coef,res=res,type="apeglm",quiet=TRUE)
  dds2 <- dds; if(has_rc) counts(dds2) <- counts(dds,replaced=TRUE)
  fix <- lfcShrink(dds2,coef=coef,res=res,type="apeglm",quiet=TRUE)
  ok <- !is.na(res$padj); sig <- ok & res$padj<0.05
  flip <- ok & sign(bug$log2FoldChange)!=sign(fix$log2FoldChange) & abs(bug$log2FoldChange-fix$log2FoldChange)>0
  delta <- abs(bug$log2FoldChange-fix$log2FoldChange)
  mm <- model.matrix(design,ph); v <- voom(calcNormFactors(DGEList(cm)),mm,plot=FALSE)
  vf <- lmFit(v,mm); vf <- eBayes(vf); vl <- vf$coefficients[,"RiskFAP"]
  nc <- counts(dds,normalized=TRUE); g <- ph$Risk
  auc <- apply(nc,1,function(x){r<-rank(x);(sum(r[g=="FAP"])-sum(g=="FAP")*(sum(g=="FAP")+1)/2)/(sum(g=="FAP")*sum(g=="Healthy"))})
  sf <- which(flip & sig)
  list(design=deparse(design),n_samples=ncol(cm),n_genes_tested=sum(ok),n_replaced=as.integer(rep),
       has_replaceCounts=has_rc,n_sig05=sum(sig),n_total_flips=sum(flip),n_sig_flips=length(sf),
       n_sig_delta_ge_1=sum(sig & delta>=1,na.rm=TRUE),max_abs_delta_all=max(delta,na.rm=TRUE),
       max_abs_delta_sig=if(any(sig)) max(delta[sig],na.rm=TRUE) else 0,
       voom_fixed=sum(sign(vl[sf])==sign(fix$log2FoldChange[sf])),wilcox_fixed=sum(sign(auc[sf]-0.5)==sign(fix$log2FoldChange[sf])),
       top_sig_flips=lapply(head(sf[order(-delta[sf])],10),function(i)list(gene=rownames(cm)[i],padj=res$padj[i],buggy_lfc=bug$log2FoldChange[i],fixed_lfc=fix$log2FoldChange[i],voom_lfc=vl[i],wilcox_auc=auc[i])))
}
out <- list(pmcid="PMC9454756",deseq2_version=as.character(packageVersion("DESeq2")),apeglm_version=as.character(packageVersion("apeglm")),limma_version=as.character(packageVersion("limma")),
  primary=run(~Sex+Age+Risk,"Risk_FAP_vs_Healthy"),counterfactual_unadjusted=run(~Risk,"Risk_FAP_vs_Healthy"))
write_json(out,file.path(d,"replay_summary.json"),auto_unbox=TRUE,digits=NA,pretty=TRUE)
cat(toJSON(out,auto_unbox=TRUE,digits=NA,pretty=TRUE))
