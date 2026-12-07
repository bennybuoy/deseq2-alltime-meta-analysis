#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(fgsea)
  library(msigdbr)
  library(jsonlite)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
bundles_dir <- args[1]
out_dir <- args[2]
n_workers <- as.integer(args[3])
dir.create(file.path(out_dir, 'results'), recursive = TRUE, showWarnings = FALSE)

fetch_col <- function(sp, col, subcol = NULL) {
  tryCatch({
    if (is.null(subcol)) msigdbr(species = sp, collection = col)
    else msigdbr(species = sp, collection = col, subcollection = subcol)
  }, error = function(e) {
    if (is.null(subcol)) msigdbr(species = sp, category = col)
    else msigdbr(species = sp, category = col, subcategory = subcol)
  })
}

build_ext_sets <- function(sp) {
  # Keep exact same H + Reactome vocab for identical human vs mouse symbol detection as run_pathway_perturbation.R
  h_df <- fetch_col(sp, 'H')
  r_df <- fetch_col(sp, 'C2', 'CP:REACTOME')
  gobp_df <- fetch_col(sp, 'C5', 'GO:BP')
  kegg_med_df <- tryCatch(fetch_col(sp, 'C2', 'CP:KEGG_MEDICUS'), error = function(e) NULL)
  kegg_leg_df <- tryCatch(fetch_col(sp, 'C2', 'CP:KEGG_LEGACY'), error = function(e) NULL)
  wp_df <- tryCatch(fetch_col(sp, 'C2', 'CP:WIKIPATHWAYS'), error = function(e) NULL)

  to_list <- function(df, col) {
    if (is.null(df) || nrow(df) == 0L) return(list())
    lapply(split(df[[col]], df$gs_name), function(x) unique(x[!is.na(x) & nzchar(x)]))
  }
  ens_col <- if ('ensembl_gene' %in% colnames(h_df)) 'ensembl_gene' else 'gene_symbol'
  list(
    gobp_sym = to_list(gobp_df, 'gene_symbol'),
    gobp_ens = to_list(gobp_df, ens_col),
    kegg_med_sym = to_list(kegg_med_df, 'gene_symbol'),
    kegg_med_ens = to_list(kegg_med_df, ens_col),
    kegg_leg_sym = to_list(kegg_leg_df, 'gene_symbol'),
    kegg_leg_ens = to_list(kegg_leg_df, ens_col),
    wp_sym = to_list(wp_df, 'gene_symbol'),
    wp_ens = to_list(wp_df, ens_col),
    valid_sym = unique(c(h_df$gene_symbol, r_df$gene_symbol))
  )
}

cat('[ext-pathway] Loading GO:BP, KEGG_MEDICUS, KEGG_LEGACY, WIKIPATHWAYS for Human & Mouse...\n')
sets_hs <- build_ext_sets('Homo sapiens')
sets_mm <- build_ext_sets('Mus musculus')
cat(sprintf('[ext-pathway] HS sets: GOBP=%d KEGG_MED=%d KEGG_LEG=%d WP=%d | MM sets: GOBP=%d KEGG_MED=%d KEGG_LEG=%d WP=%d\n',
  length(sets_hs$gobp_sym), length(sets_hs$kegg_med_sym), length(sets_hs$kegg_leg_sym), length(sets_hs$wp_sym),
  length(sets_mm$gobp_sym), length(sets_mm$kegg_med_sym), length(sets_mm$kegg_leg_sym), length(sets_mm$wp_sym)))

hs_valid_sym <- sets_hs$valid_sym
mm_valid_sym <- sets_mm$valid_sym

map_genes_to_key <- function(raw_ids) {
  ids <- as.character(raw_ids)
  ens_strip <- sub('\\..*$', '', ids)
  if (sum(grepl('^ENSG[0-9]{11}', ens_strip)) >= 500L)
    return(list(species = 'human', key_mode = 'ens', id_type = 'ENSG', keys = ifelse(grepl('^ENSG[0-9]{11}', ens_strip), ens_strip, NA_character_)))
  if (sum(grepl('^ENSMUSG[0-9]{11}', ens_strip)) >= 500L)
    return(list(species = 'mouse', key_mode = 'ens', id_type = 'ENSMUSG', keys = ifelse(grepl('^ENSMUSG[0-9]{11}', ens_strip), ens_strip, NA_character_)))
  if (sum(grepl('\\(ENSG[0-9]{11}', ids)) >= 500L) {
    ext <- ifelse(grepl('\\(ENSG[0-9]{11}', ids), sub('^.*\\((ENSG[0-9]{11}).*$', '\\1', ids), NA_character_)
    return(list(species = 'human', key_mode = 'ens', id_type = 'SYM_ENSG', keys = ext))
  }
  if (sum(grepl('@ENSG[0-9]{11}@', ids)) >= 500L) {
    ext <- ifelse(grepl('@ENSG[0-9]{11}@', ids), sub('^.*@(ENSG[0-9]{11})@.*$', '\\1', ids), NA_character_)
    return(list(species = 'human', key_mode = 'ens', id_type = 'AT_ENSG', keys = ext))
  }
  if (sum(grepl('^[A-Za-z0-9-]+\\|[0-9]+$', ids)) >= 500L) {
    ext <- sub('\\|.*$', '', ids)
    if (sum(ext %in% hs_valid_sym) >= 200L)
      return(list(species = 'human', key_mode = 'sym', id_type = 'SYM_PIPE', keys = ifelse(nzchar(ext), ext, NA_character_)))
  }
  n_hs <- sum(ids %in% hs_valid_sym); n_mm <- sum(ids %in% mm_valid_sym)
  if (max(n_hs, n_mm) >= 200L) {
    return(list(species = if (n_hs >= n_mm) 'human' else 'mouse', key_mode = 'sym', id_type = 'SYMBOL', keys = ifelse(nzchar(ids), ids, NA_character_)))
  }
  list(species = 'other', key_mode = 'none', id_type = 'unmapped', keys = rep(NA_character_, length(ids)))
}

run_ora_dir <- function(deg_syms, bg_syms, pathways, min_size = 15L, max_size = 500L) {
  if (length(pathways) == 0L) return(data.frame(pathway = character(0), overlap = integer(0), size = integer(0), pval = numeric(0), padj = numeric(0)))
  bg <- unique(bg_syms); deg <- intersect(unique(deg_syms), bg)
  N <- length(bg); K <- length(deg)
  if (N < 100L || K == 0L) return(data.frame(pathway = character(0), overlap = integer(0), size = integer(0), pval = numeric(0), padj = numeric(0)))
  # Fast vectorized intersection via match
  bg_map <- setNames(seq_len(N), bg)
  deg_flag <- logical(N); deg_flag[bg_map[deg]] <- TRUE
  pnames <- names(pathways)
  pvals <- rep(NA_real_, length(pnames)); ovs <- integer(length(pnames)); szs <- integer(length(pnames)); keep <- logical(length(pnames))
  for (i in seq_along(pnames)) {
    idx <- bg_map[pathways[[i]]]
    idx <- idx[!is.na(idx)]
    M <- length(idx)
    if (M >= min_size && M <= max_size) {
      keep[i] <- TRUE; szs[i] <- M
      ov <- sum(deg_flag[idx]); ovs[i] <- ov
      pvals[i] <- if (ov > 0L) phyper(ov - 1L, M, N - M, K, lower.tail = FALSE) else 1.0
    }
  }
  if (!any(keep)) return(data.frame(pathway = character(0), overlap = integer(0), size = integer(0), pval = numeric(0), padj = numeric(0)))
  df <- data.frame(pathway = pnames[keep], overlap = ovs[keep], size = szs[keep], pval = pvals[keep], stringsAsFactors = FALSE)
  df$padj <- p.adjust(df$pval, method = 'BH')
  df
}

compare_fgsea <- function(bug_stats, fix_stats, pathways, seed = 42L) {
  if (length(pathways) == 0L) return(list(n_tested = 0L))
  set.seed(seed)
  fb <- suppressWarnings(fgseaMultilevel(pathways = pathways, stats = bug_stats, minSize = 15L, maxSize = 500L, nproc = 1L))
  set.seed(seed)
  ff <- suppressWarnings(fgseaMultilevel(pathways = pathways, stats = fix_stats, minSize = 15L, maxSize = 500L, nproc = 1L))
  fb <- as.data.frame(fb[, c('pathway', 'pval', 'padj', 'NES', 'size')])
  ff <- as.data.frame(ff[, c('pathway', 'pval', 'padj', 'NES', 'size')])
  m <- merge(fb, ff, by = 'pathway', suffixes = c('_bug', '_fix'))
  if (nrow(m) == 0L) return(list(n_tested = 0L))
  sig_b <- !is.na(m$padj_bug) & (m$padj_bug < 0.05)
  sig_f <- !is.na(m$padj_fix) & (m$padj_fix < 0.05)
  opp_any <- (sig_b | sig_f) & !is.na(m$NES_bug) & !is.na(m$NES_fix) & (m$NES_bug * m$NES_fix < 0)
  opp_both <- (sig_b & sig_f) & !is.na(m$NES_bug) & !is.na(m$NES_fix) & (m$NES_bug * m$NES_fix < 0)
  dnes <- abs(m$NES_fix - m$NES_bug)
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
    n_tested = nrow(m), n_sig_bug = sum(sig_b), n_sig_fix = sum(sig_f),
    n_sig_bug_only = sum(sig_b & !sig_f), n_sig_fix_only = sum(!sig_b & sig_f),
    n_sig_changed = sum(sig_b != sig_f),
    n_sig_both_sign_flip = sum(opp_both), n_sig_any_sign_flip = sum(opp_any),
    max_abs_delta_nes = if (any(is.finite(dnes))) max(dnes[is.finite(dnes)]) else 0,
    top_changed = top_ex
  )
}

compare_ora <- function(up_bug, dn_bug, up_fix, dn_fix, bg, pathways) {
  if (length(pathways) == 0L) return(list(total_sig_changed = 0L, n_dir_flips = 0L, dir_flip_pathways = list()))
  ob_up <- run_ora_dir(up_bug, bg, pathways); of_up <- run_ora_dir(up_fix, bg, pathways)
  ob_dn <- run_ora_dir(dn_bug, bg, pathways); of_dn <- run_ora_dir(dn_fix, bg, pathways)
  sb_up <- ob_up$pathway[!is.na(ob_up$padj) & ob_up$padj < 0.05]
  sf_up <- of_up$pathway[!is.na(of_up$padj) & of_up$padj < 0.05]
  sb_dn <- ob_dn$pathway[!is.na(ob_dn$padj) & ob_dn$padj < 0.05]
  sf_dn <- of_dn$pathway[!is.na(of_dn$padj) & of_dn$padj < 0.05]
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

run_one <- function(bpath) {
  pmcid <- basename(bpath)
  if (pmcid == 'PMC12089695') return(NULL)
  tbl_path <- file.path(bpath, 'deseq2_gene_table.tsv.gz')
  if (!file.exists(tbl_path)) return(NULL)
  out_json <- file.path(out_dir, 'results', paste0(pmcid, '.json'))
  if (file.exists(out_json)) return(fromJSON(out_json, simplifyVector = FALSE))

  df <- read.delim(gzfile(tbl_path), check.names = FALSE, stringsAsFactors = FALSE)
  ok <- !is.na(df$padj) & is.finite(df$buggy_lfc) & is.finite(df$fixed_lfc)
  df <- df[ok, , drop = FALSE]
  mp <- map_genes_to_key(df$gene)
  if (mp$species == 'other') {
    res <- list(pmcid = pmcid, mapped = FALSE, species = 'other')
    write_json(res, out_json, auto_unbox = TRUE, pretty = TRUE, na = 'null')
    return(res)
  }
  df$sym <- mp$keys
  df <- df[!is.na(df$sym) & nzchar(df$sym), , drop = FALSE]
  df <- df[order(-df$baseMean, df$gene), , drop = FALSE]
  df <- df[!duplicated(df$sym), , drop = FALSE]

  sig05 <- df$padj < 0.05
  up_bug <- df$sym[sig05 & df$buggy_lfc >= 1.0]; dn_bug <- df$sym[sig05 & df$buggy_lfc <= -1.0]
  up_fix <- df$sym[sig05 & df$fixed_lfc >= 1.0]; dn_fix <- df$sym[sig05 & df$fixed_lfc <= -1.0]
  tb <- seq_len(nrow(df)) * 1e-12
  bug_lfc <- setNames(df$buggy_lfc + tb, df$sym)
  fix_lfc <- setNames(df$fixed_lfc + tb, df$sym)

  sp <- if (mp$species == 'human') sets_hs else sets_mm
  suf <- if (mp$key_mode == 'ens') '_ens' else '_sym'
  s_gobp <- sp[[paste0('gobp', suf)]]
  s_kmed <- sp[[paste0('kegg_med', suf)]]
  s_kleg <- sp[[paste0('kegg_leg', suf)]]
  s_wp   <- sp[[paste0('wp', suf)]]

  res <- list(
    pmcid = pmcid, mapped = TRUE, species = mp$species, n_mapped_genes = nrow(df),
    fgsea_gobp = compare_fgsea(bug_lfc, fix_lfc, s_gobp, 42L),
    fgsea_kegg_med = compare_fgsea(bug_lfc, fix_lfc, s_kmed, 42L),
    fgsea_kegg_leg = compare_fgsea(bug_lfc, fix_lfc, s_kleg, 42L),
    fgsea_wp = compare_fgsea(bug_lfc, fix_lfc, s_wp, 42L),
    ora_gobp = compare_ora(up_bug, dn_bug, up_fix, dn_fix, df$sym, s_gobp),
    ora_kegg_med = compare_ora(up_bug, dn_bug, up_fix, dn_fix, df$sym, s_kmed),
    ora_kegg_leg = compare_ora(up_bug, dn_bug, up_fix, dn_fix, df$sym, s_kleg),
    ora_wp = compare_ora(up_bug, dn_bug, up_fix, dn_fix, df$sym, s_wp)
  )
  write_json(res, out_json, auto_unbox = TRUE, pretty = TRUE, na = 'null')
  cat(sprintf('[done] %s (%s) gobp_fg=%d kmed_fg=%d kleg_fg=%d wp_fg=%d\n',
      pmcid, mp$species, res$fgsea_gobp$n_sig_changed, res$fgsea_kegg_med$n_sig_changed, res$fgsea_kegg_leg$n_sig_changed, res$fgsea_wp$n_sig_changed))
  res
}

bpaths <- sort(list.dirs(bundles_dir, full.names = TRUE, recursive = FALSE))
cat(sprintf('[ext-pathway] Starting %d bundle dirs on %d workers...\n', length(bpaths), n_workers))
out <- mclapply(bpaths, run_one, mc.cores = n_workers)
cat('[ext-pathway] ALL DONE!\n')
