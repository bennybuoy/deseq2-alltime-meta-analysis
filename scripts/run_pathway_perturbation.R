#!/usr/bin/env Rscript
# Downstream Pathway Perturbation Benchmark (fgseaMultilevel + ORA)
# Compares buggy DESeq2 lfcShrink() vs Cook's-replacement-consistent fixed lfcShrink()
# on MSigDB Hallmark (H) and Reactome (C2:CP:REACTOME) across human & mouse cohorts.

suppressPackageStartupMessages({
  library(fgsea)
  library(msigdbr)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript run_pathway_perturbation.R <bundles_dir> <out_dir> <workers>")
}
bundles_dir <- args[1]
out_dir <- args[2]
n_workers <- as.integer(args[3])
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "results"), recursive = TRUE, showWarnings = FALSE)

# Pre-build MSigDB gene sets (both Ensembl and Symbol) for Human and Mouse
build_sets <- function(species_name) {
  h_df <- tryCatch(
    msigdbr(species = species_name, collection = "H"),
    error = function(e) msigdbr(species = species_name, category = "H")
  )
  r_df <- tryCatch(
    msigdbr(species = species_name, collection = "C2", subcollection = "CP:REACTOME"),
    error = function(e) msigdbr(species = species_name, category = "C2", subcategory = "CP:REACTOME")
  )
  ens_col <- if ("ensembl_gene" %in% colnames(h_df)) "ensembl_gene" else "gene_symbol"
  list(
    hallmark_sym = lapply(split(h_df$gene_symbol, h_df$gs_name), function(x) unique(x[!is.na(x) & nzchar(x)])),
    reactome_sym = lapply(split(r_df$gene_symbol, r_df$gs_name), function(x) unique(x[!is.na(x) & nzchar(x)])),
    hallmark_ens = lapply(split(h_df[[ens_col]], h_df$gs_name), function(x) unique(x[!is.na(x) & nzchar(x)])),
    reactome_ens = lapply(split(r_df[[ens_col]], r_df$gs_name), function(x) unique(x[!is.na(x) & nzchar(x)])),
    valid_sym = unique(c(h_df$gene_symbol, r_df$gene_symbol)),
    valid_ens = unique(c(h_df[[ens_col]], r_df[[ens_col]]))
  )
}

cat("[pathway] Loading MSigDB Hallmark + Reactome (Ensembl + Symbol) for Human and Mouse...\n")
sets_hs <- build_sets("Homo sapiens")
sets_mm <- build_sets("Mus musculus")

# Also load full C5/all-collection symbol vocab from msigdbr for clean human vs mouse symbol detection
hs_valid_sym <- sets_hs$valid_sym
mm_valid_sym <- sets_mm$valid_sym

map_genes_to_key <- function(raw_ids) {
  ids <- as.character(raw_ids)
  ens_strip <- sub("\\..*$", "", ids)
  # 1. Human Ensembl directly
  if (sum(grepl("^ENSG[0-9]{11}", ens_strip)) >= 500L) {
    return(list(species = "human", key_mode = "ens", id_type = "ENSG", keys = ifelse(grepl("^ENSG[0-9]{11}", ens_strip), ens_strip, NA_character_)))
  }
  # 2. Mouse Ensembl directly
  if (sum(grepl("^ENSMUSG[0-9]{11}", ens_strip)) >= 500L) {
    return(list(species = "mouse", key_mode = "ens", id_type = "ENSMUSG", keys = ifelse(grepl("^ENSMUSG[0-9]{11}", ens_strip), ens_strip, NA_character_)))
  }
  # 3. Format "SYM (ENSG...)"
  if (sum(grepl("\\(ENSG[0-9]{11}", ids)) >= 500L) {
    ext <- ifelse(grepl("\\(ENSG[0-9]{11}", ids), sub("^.*\\((ENSG[0-9]{11}).*$", "\\1", ids), NA_character_)
    return(list(species = "human", key_mode = "ens", id_type = "SYM_ENSG", keys = ext))
  }
  # 4. Format "chr...@ENSG...@SYM@..."
  if (sum(grepl("@ENSG[0-9]{11}@", ids)) >= 500L) {
    ext <- ifelse(grepl("@ENSG[0-9]{11}@", ids), sub("^.*@(ENSG[0-9]{11})@.*$", "\\1", ids), NA_character_)
    return(list(species = "human", key_mode = "ens", id_type = "AT_ENSG", keys = ext))
  }
  # 5. Format "SYM|ENTREZ"
  if (sum(grepl("^[A-Za-z0-9-]+\\|[0-9]+$", ids)) >= 500L) {
    ext <- sub("\\|.*$", "", ids)
    if (sum(ext %in% hs_valid_sym) >= 200L) {
      return(list(species = "human", key_mode = "sym", id_type = "SYM_PIPE", keys = ifelse(nzchar(ext), ext, NA_character_)))
    }
  }
  # 6. Direct symbol matching (Human vs Mouse against MSigDB Hallmark+Reactome vocab; keep all non-empty symbols in background!)
  n_hs <- sum(ids %in% hs_valid_sym)
  n_mm <- sum(ids %in% mm_valid_sym)
  if (max(n_hs, n_mm) >= 200L) {
    if (n_hs >= n_mm) {
      return(list(species = "human", key_mode = "sym", id_type = "SYMBOL", keys = ifelse(nzchar(ids), ids, NA_character_)))
    } else {
      return(list(species = "mouse", key_mode = "sym", id_type = "SYMBOL", keys = ifelse(nzchar(ids), ids, NA_character_)))
    }
  }
  list(species = "other", key_mode = "none", id_type = "unmapped", keys = rep(NA_character_, length(ids)))
}

# Exact hypergeometric ORA
run_ora_dir <- function(deg_syms, bg_syms, pathways, min_size = 15L, max_size = 500L) {
  bg <- unique(bg_syms)
  deg <- intersect(unique(deg_syms), bg)
  N <- length(bg)
  K <- length(deg)
  if (N < 100L || K == 0L) {
    return(data.frame(pathway = character(0), overlap = integer(0), size = integer(0), pval = numeric(0), padj = numeric(0)))
  }
  pnames <- names(pathways)
  pvals <- rep(NA_real_, length(pnames))
  ovs <- integer(length(pnames))
  szs <- integer(length(pnames))
  keep <- logical(length(pnames))
  for (i in seq_along(pnames)) {
    ps <- intersect(pathways[[i]], bg)
    M <- length(ps)
    if (M >= min_size && M <= max_size) {
      keep[i] <- TRUE
      szs[i] <- M
      ov <- length(intersect(deg, ps))
      ovs[i] <- ov
      pvals[i] <- if (ov > 0L) phyper(ov - 1L, M, N - M, K, lower.tail = FALSE) else 1.0
    }
  }
  if (!any(keep)) {
    return(data.frame(pathway = character(0), overlap = integer(0), size = integer(0), pval = numeric(0), padj = numeric(0)))
  }
  df <- data.frame(pathway = pnames[keep], overlap = ovs[keep], size = szs[keep], pval = pvals[keep], stringsAsFactors = FALSE)
  df$padj <- p.adjust(df$pval, method = "BH")
  df
}

compare_fgsea <- function(bug_stats, fix_stats, pathways, seed = 42L) {
  set.seed(seed)
  fb <- suppressWarnings(fgseaMultilevel(pathways = pathways, stats = bug_stats, minSize = 15L, maxSize = 500L, nproc = 1L))
  set.seed(seed)
  ff <- suppressWarnings(fgseaMultilevel(pathways = pathways, stats = fix_stats, minSize = 15L, maxSize = 500L, nproc = 1L))
  fb <- as.data.frame(fb[, c("pathway", "pval", "padj", "NES", "size")])
  ff <- as.data.frame(ff[, c("pathway", "pval", "padj", "NES", "size")])
  m <- merge(fb, ff, by = "pathway", suffixes = c("_bug", "_fix"))
  if (nrow(m) == 0L) return(list(n_tested = 0L))
  sig_b <- !is.na(m$padj_bug) & (m$padj_bug < 0.05)
  sig_f <- !is.na(m$padj_fix) & (m$padj_fix < 0.05)
  opp_any <- (sig_b | sig_f) & !is.na(m$NES_bug) & !is.na(m$NES_fix) & (m$NES_bug * m$NES_fix < 0)
  opp_both <- (sig_b & sig_f) & !is.na(m$NES_bug) & !is.na(m$NES_fix) & (m$NES_bug * m$NES_fix < 0)
  dnes <- abs(m$NES_fix - m$NES_bug)
  ok_nes <- is.finite(m$NES_bug) & is.finite(m$NES_fix)
  rho <- if (sum(ok_nes) >= 3L) suppressWarnings(cor(m$NES_bug[ok_nes], m$NES_fix[ok_nes], method = "spearman")) else NA_real_
  # Top changed examples
  chg_idx <- which(opp_both | opp_any | (sig_b != sig_f))
  top_ex <- list()
  if (length(chg_idx) > 0L) {
    ord <- chg_idx[order(-dnes[chg_idx])][seq_len(min(5L, length(chg_idx)))]
    for (k in ord) {
      top_ex[[length(top_ex) + 1L]] <- list(
        pathway = m$pathway[k],
        nes_bug = round(m$NES_bug[k], 4), nes_fix = round(m$NES_fix[k], 4),
        padj_bug = signif(m$padj_bug[k], 4), padj_fix = signif(m$padj_fix[k], 4)
      )
    }
  }
  list(
    n_tested = nrow(m),
    n_sig_bug = sum(sig_b),
    n_sig_fix = sum(sig_f),
    n_sig_bug_only = sum(sig_b & !sig_f),
    n_sig_fix_only = sum(!sig_b & sig_f),
    n_sig_changed = sum(sig_b != sig_f),
    n_sig_both_sign_flip = sum(opp_both),
    n_sig_any_sign_flip = sum(opp_any),
    max_abs_delta_nes = if (any(is.finite(dnes))) max(dnes[is.finite(dnes)]) else 0,
    nes_spearman_rho = rho,
    top_changed = top_ex
  )
}

compare_ora <- function(up_bug, dn_bug, up_fix, dn_fix, bg, pathways) {
  ob_up <- run_ora_dir(up_bug, bg, pathways); of_up <- run_ora_dir(up_fix, bg, pathways)
  ob_dn <- run_ora_dir(dn_bug, bg, pathways); of_dn <- run_ora_dir(dn_fix, bg, pathways)
  sb_up <- ob_up$pathway[!is.na(ob_up$padj) & ob_up$padj < 0.05]
  sf_up <- of_up$pathway[!is.na(of_up$padj) & of_up$padj < 0.05]
  sb_dn <- ob_dn$pathway[!is.na(ob_dn$padj) & ob_dn$padj < 0.05]
  sf_dn <- of_dn$pathway[!is.na(of_dn$padj) & of_dn$padj < 0.05]
  # True direction flips: exclusively UP in bug & exclusively DOWN in fix (or vice versa)
  up_only_b <- setdiff(sb_up, sb_dn); dn_only_b <- setdiff(sb_dn, sb_up)
  up_only_f <- setdiff(sf_up, sf_dn); dn_only_f <- setdiff(sf_dn, sf_up)
  dir_flips <- union(intersect(up_only_b, dn_only_f), intersect(dn_only_b, up_only_f))
  list(
    up_sig_bug = length(sb_up), up_sig_fix = length(sf_up),
    up_bug_only = length(setdiff(sb_up, sf_up)), up_fix_only = length(setdiff(sf_up, sb_up)),
    dn_sig_bug = length(sb_dn), dn_sig_fix = length(sf_dn),
    dn_bug_only = length(setdiff(sb_dn, sf_dn)), dn_fix_only = length(setdiff(sf_dn, sb_dn)),
    total_sig_changed = length(setdiff(sb_up, sf_up)) + length(setdiff(sf_up, sb_up)) +
                        length(setdiff(sb_dn, sf_dn)) + length(setdiff(sf_dn, sb_dn)),
    n_dir_flips = length(dir_flips),
    dir_flip_pathways = as.list(head(dir_flips, 5L))
  )
}

run_one_study <- function(bpath) {
  pmcid <- basename(bpath)
  tbl_path <- file.path(bpath, "deseq2_gene_table.tsv.gz")
  if (!file.exists(tbl_path)) return(NULL)
  out_json <- file.path(out_dir, "results", paste0(pmcid, ".json"))
  if (file.exists(out_json)) return(fromJSON(out_json, simplifyVector = FALSE))

  df <- read.delim(gzfile(tbl_path), check.names = FALSE, stringsAsFactors = FALSE)
  ok <- !is.na(df$padj) & is.finite(df$buggy_lfc) & is.finite(df$fixed_lfc)
  df <- df[ok, , drop = FALSE]
  mp <- map_genes_to_key(df$gene)
  if (mp$species == "other") {
    res <- list(pmcid = pmcid, mapped = FALSE, species = "other", id_type = mp$id_type, n_tested = nrow(df))
    write_json(res, out_json, auto_unbox = TRUE, pretty = TRUE, na = "null")
    return(res)
  }
  df$sym <- mp$keys
  df <- df[!is.na(df$sym) & nzchar(df$sym), , drop = FALSE]
  # Deduplicate duplicate symbols deterministically by largest baseMean (independent of buggy vs fixed LFC!)
  df <- df[order(-df$baseMean, df$gene), , drop = FALSE]
  df <- df[!duplicated(df$sym), , drop = FALSE]

  n_flips_mapped <- sum((df$padj < 0.05) & (df$buggy_lfc * df$fixed_lfc < 0))
  n_d1_mapped <- sum((df$padj < 0.05) & (abs(df$fixed_lfc - df$buggy_lfc) >= 1.0))

  # DEG sets at standard cutoff padj < 0.05 & |LFC| >= 1
  sig05 <- df$padj < 0.05
  up_bug <- df$sym[sig05 & df$buggy_lfc >= 1.0]
  dn_bug <- df$sym[sig05 & df$buggy_lfc <= -1.0]
  up_fix <- df$sym[sig05 & df$fixed_lfc >= 1.0]
  dn_fix <- df$sym[sig05 & df$fixed_lfc <= -1.0]

  deg_chg <- list(
    up_bug = length(up_bug), up_fix = length(up_fix),
    up_bug_only = length(setdiff(up_bug, up_fix)), up_fix_only = length(setdiff(up_fix, up_bug)),
    dn_bug = length(dn_bug), dn_fix = length(dn_fix),
    dn_bug_only = length(setdiff(dn_bug, dn_fix)), dn_fix_only = length(setdiff(dn_fix, dn_bug)),
    up_to_dn_flips = length(intersect(up_bug, dn_fix)),
    dn_to_up_flips = length(intersect(dn_bug, up_fix))
  )

  # Pre-ranked vectors (deterministic tie-break using rank of baseMean * 1e-12 so identical LFCs stay identically ordered!)
  tb <- seq_len(nrow(df)) * 1e-12
  bug_lfc_rank <- setNames(df$buggy_lfc + tb, df$sym)
  fix_lfc_rank <- setNames(df$fixed_lfc + tb, df$sym)

  # Signed -log10(padj) ranking (common alternative in RNA-seq GSEA)
  nlp <- -log10(pmax(df$padj, 1e-300))
  bug_sig_rank <- setNames(sign(df$buggy_lfc) * nlp + tb, df$sym)
  fix_sig_rank <- setNames(sign(df$fixed_lfc) * nlp + tb, df$sym)

  sets_sp <- if (mp$species == "human") sets_hs else sets_mm
  sets <- if (mp$key_mode == "ens") {
    list(hallmark = sets_sp$hallmark_ens, reactome = sets_sp$reactome_ens)
  } else {
    list(hallmark = sets_sp$hallmark_sym, reactome = sets_sp$reactome_sym)
  }

  res <- list(
    pmcid = pmcid,
    mapped = TRUE,
    species = mp$species,
    id_type = mp$id_type,
    n_mapped_genes = nrow(df),
    n_flips_mapped = n_flips_mapped,
    n_d1_mapped = n_d1_mapped,
    deg_lfc1_changes = deg_chg,
    fgsea_lfc_hallmark = compare_fgsea(bug_lfc_rank, fix_lfc_rank, sets$hallmark, seed = 42L),
    fgsea_lfc_reactome = compare_fgsea(bug_lfc_rank, fix_lfc_rank, sets$reactome, seed = 42L),
    fgsea_signedp_hallmark = compare_fgsea(bug_sig_rank, fix_sig_rank, sets$hallmark, seed = 42L),
    fgsea_signedp_reactome = compare_fgsea(bug_sig_rank, fix_sig_rank, sets$reactome, seed = 42L),
    ora_lfc1_hallmark = compare_ora(up_bug, dn_bug, up_fix, dn_fix, df$sym, sets$hallmark),
    ora_lfc1_reactome = compare_ora(up_bug, dn_bug, up_fix, dn_fix, df$sym, sets$reactome)
  )
  write_json(res, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6, na = "null")
  cat(sprintf("  [%s] %s (%s, G=%d, flips=%d) | H-fgsea(LFC): chg=%d flip_both=%d | R-fgsea(LFC): chg=%d flip_both=%d | H-ORA chg=%d | R-ORA chg=%d\n",
    pmcid, mp$species, mp$id_type, nrow(df), n_flips_mapped,
    res$fgsea_lfc_hallmark$n_sig_changed, res$fgsea_lfc_hallmark$n_sig_both_sign_flip,
    res$fgsea_lfc_reactome$n_sig_changed, res$fgsea_lfc_reactome$n_sig_both_sign_flip,
    res$ora_lfc1_hallmark$total_sig_changed, res$ora_lfc1_reactome$total_sig_changed))
  res
}

bdirs <- sort(list.dirs(bundles_dir, recursive = FALSE, full.names = TRUE))
bdirs <- bdirs[file.exists(file.path(bdirs, "deseq2_gene_table.tsv.gz"))]
cat(sprintf("[pathway] Processing %d bundles with %d workers...\n", length(bdirs), n_workers))
results <- parallel::mclapply(bdirs, run_one_study, mc.cores = n_workers)
cat("[pathway] ALL DONE!\n")
