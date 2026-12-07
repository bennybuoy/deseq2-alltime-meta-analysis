#!/usr/bin/env Rscript
# ==============================================================================
# Unified 6-Database Downstream Pathway Perturbation Benchmark (Full Detail)
# Runs fgseaMultilevel + Exact Hypergeometric ORA across all 6 MSigDB databases:
#   1. Hallmark (H)
#   2. Reactome (C2:CP:REACTOME)
#   3. GO Biological Process (C5:GO:BP)
#   4. WikiPathways (C2:CP:WIKIPATHWAYS)
#   5. KEGG Legacy (C2:CP:KEGG_LEGACY)
#   6. KEGG Medicus (C2:CP:KEGG_MEDICUS)
#
# Saves BOTH exact summary metrics AND complete changed-pathway tables with
# contributing shifted genes per pathway so every audited paper gets a full
# gene-to-pathway audit trail.
#
# Usage:
#   Rscript run_pathway_all6db_full.R <bundles_dir> <out_dir> <n_workers>
# ==============================================================================

suppressPackageStartupMessages({
  library(fgsea)
  library(msigdbr)
  library(jsonlite)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("Usage: Rscript run_pathway_all6db_full.R <bundles_dir> <out_dir> <n_workers>")
}
bundles_dir <- args[1]
out_dir <- args[2]
n_workers <- as.integer(args[3])
dir.create(file.path(out_dir, "results"), recursive = TRUE, showWarnings = FALSE)

fetch_col <- function(sp, col, subcol = NULL) {
  tryCatch({
    if (is.null(subcol)) msigdbr(species = sp, collection = col)
    else msigdbr(species = sp, collection = col, subcollection = subcol)
  }, error = function(e) {
    if (is.null(subcol)) msigdbr(species = sp, category = col)
    else msigdbr(species = sp, category = col, subcategory = subcol)
  })
}

build_all6_sets <- function(sp) {
  h_df        <- fetch_col(sp, "H")
  r_df        <- fetch_col(sp, "C2", "CP:REACTOME")
  gobp_df     <- fetch_col(sp, "C5", "GO:BP")
  wp_df       <- tryCatch(fetch_col(sp, "C2", "CP:WIKIPATHWAYS"), error = function(e) NULL)
  kegg_leg_df <- tryCatch(fetch_col(sp, "C2", "CP:KEGG_LEGACY"), error = function(e) NULL)
  kegg_med_df <- tryCatch(fetch_col(sp, "C2", "CP:KEGG_MEDICUS"), error = function(e) NULL)

  to_list <- function(df, col) {
    if (is.null(df) || nrow(df) == 0L) return(list())
    lapply(split(df[[col]], df$gs_name), function(x) unique(x[!is.na(x) & nzchar(x)]))
  }
  ens_col <- if ("ensembl_gene" %in% colnames(h_df)) "ensembl_gene" else "gene_symbol"

  # Build Ensembl -> Symbol lookup table for human-readable pathway gene lists
  all_dfs <- Filter(Negate(is.null), list(h_df, r_df, gobp_df, wp_df, kegg_leg_df, kegg_med_df))
  ens_vec <- unlist(lapply(all_dfs, function(d) as.character(d[[ens_col]])), use.names = FALSE)
  sym_vec <- unlist(lapply(all_dfs, function(d) as.character(d$gene_symbol)), use.names = FALSE)
  ok_map <- !is.na(ens_vec) & nzchar(ens_vec) & !is.na(sym_vec) & nzchar(sym_vec)
  ens_vec <- ens_vec[ok_map]; sym_vec <- sym_vec[ok_map]
  keep_u <- !duplicated(ens_vec)
  ens2sym <- setNames(sym_vec[keep_u], ens_vec[keep_u])

  list(
    h_sym        = to_list(h_df, "gene_symbol"),
    h_ens        = to_list(h_df, ens_col),
    r_sym        = to_list(r_df, "gene_symbol"),
    r_ens        = to_list(r_df, ens_col),
    gobp_sym     = to_list(gobp_df, "gene_symbol"),
    gobp_ens     = to_list(gobp_df, ens_col),
    wp_sym       = to_list(wp_df, "gene_symbol"),
    wp_ens       = to_list(wp_df, ens_col),
    kegg_leg_sym = to_list(kegg_leg_df, "gene_symbol"),
    kegg_leg_ens = to_list(kegg_leg_df, ens_col),
    kegg_med_sym = to_list(kegg_med_df, "gene_symbol"),
    kegg_med_ens = to_list(kegg_med_df, ens_col),
    valid_sym    = unique(c(h_df$gene_symbol, r_df$gene_symbol)),
    ens2sym      = ens2sym
  )
}

cat("[pathway-6db] Loading all 6 MSigDB collections for Human & Mouse...\n")
sets_hs <- build_all6_sets("Homo sapiens")
sets_mm <- build_all6_sets("Mus musculus")
cat(sprintf("[pathway-6db] HS: H=%d R=%d GOBP=%d WP=%d KLEG=%d KMED=%d | MM: H=%d R=%d GOBP=%d WP=%d KLEG=%d KMED=%d\n",
  length(sets_hs$h_sym), length(sets_hs$r_sym), length(sets_hs$gobp_sym),
  length(sets_hs$wp_sym), length(sets_hs$kegg_leg_sym), length(sets_hs$kegg_med_sym),
  length(sets_mm$h_sym), length(sets_mm$r_sym), length(sets_mm$gobp_sym),
  length(sets_mm$wp_sym), length(sets_mm$kegg_leg_sym), length(sets_mm$kegg_med_sym)))

hs_valid_sym <- sets_hs$valid_sym
mm_valid_sym <- sets_mm$valid_sym

map_genes_to_key <- function(raw_ids) {
  ids <- as.character(raw_ids)
  ens_strip <- sub("\\..*$", "", ids)
  if (sum(grepl("^ENSG[0-9]{11}", ens_strip)) >= 500L)
    return(list(species = "human", key_mode = "ens", id_type = "ENSG", keys = ifelse(grepl("^ENSG[0-9]{11}", ens_strip), ens_strip, NA_character_)))
  if (sum(grepl("^ENSMUSG[0-9]{11}", ens_strip)) >= 500L)
    return(list(species = "mouse", key_mode = "ens", id_type = "ENSMUSG", keys = ifelse(grepl("^ENSMUSG[0-9]{11}", ens_strip), ens_strip, NA_character_)))
  if (sum(grepl("\\(ENSG[0-9]{11}", ids)) >= 500L) {
    ext <- ifelse(grepl("\\(ENSG[0-9]{11}", ids), sub("^.*\\((ENSG[0-9]{11}).*$", "\\1", ids), NA_character_)
    return(list(species = "human", key_mode = "ens", id_type = "SYM_ENSG", keys = ext))
  }
  if (sum(grepl("\\(ENSMUSG[0-9]{11}", ids)) >= 500L) {
    ext <- ifelse(grepl("\\(ENSMUSG[0-9]{11}", ids), sub("^.*\\((ENSMUSG[0-9]{11}).*$", "\\1", ids), NA_character_)
    return(list(species = "mouse", key_mode = "ens", id_type = "SYM_ENSMUSG", keys = ext))
  }
  if (sum(grepl("@ENSG[0-9]{11}@", ids)) >= 500L) {
    ext <- ifelse(grepl("@ENSG[0-9]{11}@", ids), sub("^.*@(ENSG[0-9]{11})@.*$", "\\1", ids), NA_character_)
    return(list(species = "human", key_mode = "ens", id_type = "AT_ENSG", keys = ext))
  }
  if (sum(grepl("^[A-Za-z0-9-]+\\|[0-9]+$", ids)) >= 500L) {
    ext <- sub("\\|.*$", "", ids)
    if (sum(ext %in% hs_valid_sym) >= 200L)
      return(list(species = "human", key_mode = "sym", id_type = "SYM_PIPE", keys = ifelse(nzchar(ext), ext, NA_character_)))
  }
  # Also handle "ENSG...|SYMBOL" or "SYMBOL_ENSG..."
  if (sum(grepl("^ENSG[0-9]{11}[^0-9]", ids)) >= 500L) {
    ext <- ifelse(grepl("^ENSG[0-9]{11}", ids), sub("^(ENSG[0-9]{11}).*$", "\\1", ids), NA_character_)
    return(list(species = "human", key_mode = "ens", id_type = "ENSG_PREFIX", keys = ext))
  }
  if (sum(grepl("^ENSMUSG[0-9]{11}[^0-9]", ids)) >= 500L) {
    ext <- ifelse(grepl("^ENSMUSG[0-9]{11}", ids), sub("^(ENSMUSG[0-9]{11}).*$", "\\1", ids), NA_character_)
    return(list(species = "mouse", key_mode = "ens", id_type = "ENSMUSG_PREFIX", keys = ext))
  }
  n_hs <- sum(ids %in% hs_valid_sym)
  n_mm <- sum(ids %in% mm_valid_sym)
  if (max(n_hs, n_mm) >= 200L) {
    return(list(species = if (n_hs >= n_mm) "human" else "mouse", key_mode = "sym", id_type = "SYMBOL", keys = ifelse(nzchar(ids), ids, NA_character_)))
  }
  list(species = "other", key_mode = "none", id_type = "unmapped", keys = rep(NA_character_, length(ids)))
}

run_ora_dir <- function(deg_syms, bg_syms, pathways, min_size = 15L, max_size = 500L) {
  empty <- data.frame(pathway = character(0), overlap = integer(0), size = integer(0), pval = numeric(0), padj = numeric(0), stringsAsFactors = FALSE)
  if (length(pathways) == 0L) return(empty)
  bg <- unique(bg_syms); deg <- intersect(unique(deg_syms), bg)
  N <- length(bg); K <- length(deg)
  if (N < 100L || K == 0L) return(empty)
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
  if (!any(keep)) return(empty)
  df <- data.frame(pathway = pnames[keep], overlap = ovs[keep], size = szs[keep], pval = pvals[keep], stringsAsFactors = FALSE)
  df$padj <- p.adjust(df$pval, method = "BH")
  df
}

fmt_gene_labels <- function(keys, key_mode, ens2sym, key2raw, dlfc_map, max_n = 12L) {
  if (length(keys) == 0L) return(list())
  # Sort by |dLFC| descending
  dv <- dlfc_map[keys]
  dv[is.na(dv)] <- 0
  ord <- order(-dv)
  keys <- keys[ord][seq_len(min(max_n, length(keys)))]
  labs <- if (key_mode == "ens") {
    s <- unname(ens2sym[keys])
    ifelse(!is.na(s) & nzchar(s), s, ifelse(!is.na(key2raw[keys]), unname(key2raw[keys]), keys))
  } else {
    keys
  }
  as.list(unique(labs))
}

compare_fgsea_full <- function(bug_stats, fix_stats, pathways, shifted_keys, key_mode, ens2sym, key2raw, dlfc_map, seed = 42L) {
  if (length(pathways) == 0L) return(list(n_tested = 0L, n_sig_changed = 0L, changed = list()))
  set.seed(seed)
  fb <- suppressWarnings(fgseaMultilevel(pathways = pathways, stats = bug_stats, minSize = 15L, maxSize = 500L, nproc = 1L))
  set.seed(seed)
  ff <- suppressWarnings(fgseaMultilevel(pathways = pathways, stats = fix_stats, minSize = 15L, maxSize = 500L, nproc = 1L))
  fb_df <- as.data.frame(fb[, c("pathway", "pval", "padj", "NES", "size")])
  ff_df <- as.data.frame(ff[, c("pathway", "pval", "padj", "NES", "size")])
  le_bug <- setNames(fb$leadingEdge, fb$pathway)
  le_fix <- setNames(ff$leadingEdge, ff$pathway)

  m <- merge(fb_df, ff_df, by = "pathway", suffixes = c("_bug", "_fix"))
  if (nrow(m) == 0L) return(list(n_tested = 0L, n_sig_changed = 0L, changed = list()))

  sig_b <- !is.na(m$padj_bug) & (m$padj_bug < 0.05)
  sig_f <- !is.na(m$padj_fix) & (m$padj_fix < 0.05)
  opp_any  <- (sig_b | sig_f) & !is.na(m$NES_bug) & !is.na(m$NES_fix) & (m$NES_bug * m$NES_fix < 0)
  opp_both <- (sig_b & sig_f) & !is.na(m$NES_bug) & !is.na(m$NES_fix) & (m$NES_bug * m$NES_fix < 0)
  dnes <- abs(m$NES_fix - m$NES_bug)
  ok_nes <- is.finite(m$NES_bug) & is.finite(m$NES_fix)
  rho <- if (sum(ok_nes) >= 3L) suppressWarnings(cor(m$NES_bug[ok_nes], m$NES_fix[ok_nes], method = "spearman")) else NA_real_

  chg_idx <- which(opp_both | opp_any | (sig_b != sig_f))
  changed_rows <- list()
  if (length(chg_idx) > 0L) {
    ord <- chg_idx[order(-dnes[chg_idx])]
    for (k in ord) {
      pname <- m$pathway[k]
      st <- if (opp_both[k]) "both_flip"
            else if (opp_any[k]) "any_flip"
            else if (sig_f[k] && !sig_b[k]) "fix_only"
            else "bug_only"
      # Shifted genes belonging to this pathway (prioritizing leading-edge union)
      p_genes <- pathways[[pname]]
      le_u <- unique(c(le_bug[[pname]], le_fix[[pname]]))
      hit_le <- intersect(shifted_keys, le_u)
      hit_all <- intersect(shifted_keys, p_genes)
      drv <- if (length(hit_le) > 0L) hit_le else hit_all
      changed_rows[[length(changed_rows) + 1L]] <- list(
        p = pname,
        st = st,
        nb = round(m$NES_bug[k], 4),
        nf = round(m$NES_fix[k], 4),
        dn = round(m$NES_fix[k] - m$NES_bug[k], 4),
        pb = signif(m$padj_bug[k], 4),
        pf = signif(m$padj_fix[k], 4),
        sz = as.integer(m$size_fix[k]),
        n_sh = as.integer(length(hit_all)),
        g = fmt_gene_labels(drv, key_mode, ens2sym, key2raw, dlfc_map, 10L)
      )
    }
  }

  list(
    n_tested = as.integer(nrow(m)),
    n_sig_bug = as.integer(sum(sig_b)),
    n_sig_fix = as.integer(sum(sig_f)),
    n_sig_bug_only = as.integer(sum(sig_b & !sig_f)),
    n_sig_fix_only = as.integer(sum(!sig_b & sig_f)),
    n_sig_changed = as.integer(sum(sig_b != sig_f)),
    n_sig_both_sign_flip = as.integer(sum(opp_both)),
    n_sig_any_sign_flip = as.integer(sum(opp_any)),
    spearman_nes = if (is.finite(rho)) round(rho, 4) else NA_real_,
    max_abs_delta_nes = if (any(is.finite(dnes))) round(max(dnes[is.finite(dnes)]), 4) else 0,
    changed = changed_rows
  )
}

compare_ora_full <- function(up_bug, dn_bug, up_fix, dn_fix, bg, pathways, key_mode, ens2sym, key2raw, dlfc_map) {
  if (length(pathways) == 0L) {
    return(list(up_sig_bug = 0L, up_sig_fix = 0L, up_bug_only = 0L, up_fix_only = 0L,
                dn_sig_bug = 0L, dn_sig_fix = 0L, dn_bug_only = 0L, dn_fix_only = 0L,
                total_sig_changed = 0L, n_dir_flips = 0L, dir_flip_pathways = list(), changed = list()))
  }
  ob_up <- run_ora_dir(up_bug, bg, pathways); of_up <- run_ora_dir(up_fix, bg, pathways)
  ob_dn <- run_ora_dir(dn_bug, bg, pathways); of_dn <- run_ora_dir(dn_fix, bg, pathways)

  sb_up <- ob_up$pathway[!is.na(ob_up$padj) & ob_up$padj < 0.05]
  sf_up <- of_up$pathway[!is.na(of_up$padj) & of_up$padj < 0.05]
  sb_dn <- ob_dn$pathway[!is.na(ob_dn$padj) & ob_dn$padj < 0.05]
  sf_dn <- of_dn$pathway[!is.na(of_dn$padj) & of_dn$padj < 0.05]

  up_only_b <- setdiff(sb_up, sb_dn); dn_only_b <- setdiff(sb_dn, sb_up)
  up_only_f <- setdiff(sf_up, sf_dn); dn_only_f <- setdiff(sf_dn, sf_up)
  dir_flips <- union(intersect(up_only_b, dn_only_f), intersect(dn_only_b, up_only_f))

  # Collect full list of changed ORA pathways (up & down)
  changed_rows <- list()
  add_dir_changes <- function(ob, of, deg_b, deg_f, dir_label) {
    all_p <- union(ob$pathway[!is.na(ob$padj) & ob$padj < 0.05], of$pathway[!is.na(of$padj) & of$padj < 0.05])
    if (length(all_p) == 0L) return()
    # Keep only changed (sig in one arm only) or strict dir flip
    ib <- match(all_p, ob$pathway)
    ifx <- match(all_p, of$pathway)
    pb <- ifelse(is.na(ib), 1.0, ob$padj[ib])
    pf <- ifelse(is.na(ifx), 1.0, of$padj[ifx])
    ovb <- ifelse(is.na(ib), 0L, ob$overlap[ib])
    ovf <- ifelse(is.na(ifx), 0L, of$overlap[ifx])
    sz  <- ifelse(!is.na(ifx), of$size[ifx], ob$size[ib])
    is_sb <- !is.na(pb) & pb < 0.05
    is_sf <- !is.na(pf) & pf < 0.05
    keep <- which((is_sb != is_sf) | (all_p %in% dir_flips))
    if (length(keep) == 0L) return()
    # Sort by min(pb, pf)
    ord <- keep[order(pmin(pb[keep], pf[keep]))]
    for (k in ord) {
      pname <- all_p[k]
      st <- if (pname %in% dir_flips) "dir_flip" else if (is_sf[k] && !is_sb[k]) "fix_only" else "bug_only"
      p_genes <- pathways[[pname]]
      diff_g <- union(setdiff(intersect(deg_f, p_genes), intersect(deg_b, p_genes)),
                      setdiff(intersect(deg_b, p_genes), intersect(deg_f, p_genes)))
      changed_rows[[length(changed_rows) + 1L]] <<- list(
        p = pname,
        dir = dir_label,
        st = st,
        ovb = as.integer(ovb[k]),
        ovf = as.integer(ovf[k]),
        sz = as.integer(sz[k]),
        pb = signif(pb[k], 4),
        pf = signif(pf[k], 4),
        g = fmt_gene_labels(diff_g, key_mode, ens2sym, key2raw, dlfc_map, 10L)
      )
    }
  }
  add_dir_changes(ob_up, of_up, up_bug, up_fix, "UP")
  add_dir_changes(ob_dn, of_dn, dn_bug, dn_fix, "DOWN")

  list(
    up_sig_bug = as.integer(length(sb_up)),
    up_sig_fix = as.integer(length(sf_up)),
    up_bug_only = as.integer(length(setdiff(sb_up, sf_up))),
    up_fix_only = as.integer(length(setdiff(sf_up, sb_up))),
    dn_sig_bug = as.integer(length(sb_dn)),
    dn_sig_fix = as.integer(length(sf_dn)),
    dn_bug_only = as.integer(length(setdiff(sb_dn, sf_dn))),
    dn_fix_only = as.integer(length(setdiff(sf_dn, sb_dn))),
    total_sig_changed = as.integer(length(setdiff(sb_up, sf_up)) + length(setdiff(sf_up, sb_up)) +
                                   length(setdiff(sb_dn, sf_dn)) + length(setdiff(sf_dn, sb_dn))),
    n_dir_flips = as.integer(length(dir_flips)),
    dir_flip_pathways = as.list(dir_flips),
    changed = changed_rows
  )
}

# Verified non-Human/Mouse vertebrates whose gene symbols overlap HGNC/MGI
NON_HUMAN_MOUSE_VERTEBRATES <- c(
  PMC12829788 = "bovine (Bos taurus)",
  PMC12879437 = "ovine/caprine (Ovis aries / Capra hircus)",
  PMC13327539 = "avian (Taeniopygia guttata, zebra finch)",
  PMC13674598 = "non-human primate (Callithrix jacchus, marmoset)",
  PMC12852738 = "rat (Rattus norvegicus)"
)

run_one <- function(bpath) {
  pmcid <- basename(bpath)
  if (pmcid == "PMC12089695") return(NULL)
  tbl_path <- file.path(bpath, "deseq2_gene_table.tsv.gz")
  if (!file.exists(tbl_path)) return(NULL)
  out_json <- file.path(out_dir, "results", paste0(pmcid, ".json"))
  if (pmcid %in% names(NON_HUMAN_MOUSE_VERTEBRATES)) {
    res <- list(pmcid = pmcid, mapped = FALSE, species = unname(NON_HUMAN_MOUSE_VERTEBRATES[[pmcid]]),
                id_type = "non_human_mouse_vertebrate")
    write_json(res, out_json, auto_unbox = TRUE, pretty = FALSE, na = "null")
    return(res)
  }
  if (file.exists(out_json) && file.info(out_json)$mtime >= file.info(tbl_path)$mtime) {
    return(fromJSON(out_json, simplifyVector = FALSE))
  }

  df <- read.delim(gzfile(tbl_path), check.names = FALSE, stringsAsFactors = FALSE)
  ok <- !is.na(df$padj) & is.finite(df$buggy_lfc) & is.finite(df$fixed_lfc)
  df <- df[ok, , drop = FALSE]
  mp <- map_genes_to_key(df$gene)
  if (mp$species == "other") {
    res <- list(pmcid = pmcid, mapped = FALSE, species = "other", id_type = mp$id_type)
    write_json(res, out_json, auto_unbox = TRUE, pretty = FALSE, na = "null")
    return(res)
  }
  df$sym <- mp$keys
  df <- df[!is.na(df$sym) & nzchar(df$sym), , drop = FALSE]
  df <- df[order(-df$baseMean, df$gene), , drop = FALSE]
  df <- df[!duplicated(df$sym), , drop = FALSE]

  sig05 <- df$padj < 0.05
  up_bug <- df$sym[sig05 & df$buggy_lfc >= 1.0]; dn_bug <- df$sym[sig05 & df$buggy_lfc <= -1.0]
  up_fix <- df$sym[sig05 & df$fixed_lfc >= 1.0]; dn_fix <- df$sym[sig05 & df$fixed_lfc <= -1.0]
  deg_bug <- union(up_bug, dn_bug); deg_fix <- union(up_fix, dn_fix)
  deg_flips <- union(intersect(up_bug, dn_fix), intersect(dn_bug, up_fix))

  # Shifted genes in this study (any significant replaced gene with |dLFC| >= 0.25 or sign flip)
  dlfc_vec <- abs(df$fixed_lfc - df$buggy_lfc)
  is_rep <- as.logical(df$replaced)
  is_rep[is.na(is_rep)] <- FALSE
  shifted_mask <- (is_rep | dlfc_vec >= 0.25) & (dlfc_vec >= 0.25 | (df$buggy_lfc * df$fixed_lfc < 0)) & sig05
  shifted_keys <- df$sym[shifted_mask]
  dlfc_map <- setNames(dlfc_vec, df$sym)
  key2raw <- setNames(df$gene, df$sym)

  tb <- seq_len(nrow(df)) * 1e-12
  bug_lfc <- setNames(df$buggy_lfc + tb, df$sym)
  fix_lfc <- setNames(df$fixed_lfc + tb, df$sym)

  sp <- if (mp$species == "human") sets_hs else sets_mm
  suf <- if (mp$key_mode == "ens") "_ens" else "_sym"
  ens2sym <- sp$ens2sym

  dbs <- list(
    h        = sp[[paste0("h", suf)]],
    r        = sp[[paste0("r", suf)]],
    gobp     = sp[[paste0("gobp", suf)]],
    wp       = sp[[paste0("wp", suf)]],
    kegg_leg = sp[[paste0("kegg_leg", suf)]],
    kegg_med = sp[[paste0("kegg_med", suf)]]
  )

  res <- list(
    pmcid = pmcid,
    mapped = TRUE,
    species = mp$species,
    id_type = mp$id_type,
    n_mapped_genes = as.integer(nrow(df)),
    deg = list(
      n_bug = as.integer(length(deg_bug)),
      n_fix = as.integer(length(deg_fix)),
      bug_only = as.integer(length(setdiff(deg_bug, deg_fix))),
      fix_only = as.integer(length(setdiff(deg_fix, deg_bug))),
      changed = as.integer(length(union(setdiff(deg_bug, deg_fix), setdiff(deg_fix, deg_bug))) + length(deg_flips)),
      flips = as.integer(length(deg_flips)),
      up_bug_only = as.integer(length(setdiff(up_bug, up_fix))),
      up_fix_only = as.integer(length(setdiff(up_fix, up_bug))),
      dn_bug_only = as.integer(length(setdiff(dn_bug, dn_fix))),
      dn_fix_only = as.integer(length(setdiff(dn_fix, dn_bug)))
    ),
    fg_h    = compare_fgsea_full(bug_lfc, fix_lfc, dbs$h,        shifted_keys, mp$key_mode, ens2sym, key2raw, dlfc_map, 42L),
    fg_r    = compare_fgsea_full(bug_lfc, fix_lfc, dbs$r,        shifted_keys, mp$key_mode, ens2sym, key2raw, dlfc_map, 42L),
    fg_gobp = compare_fgsea_full(bug_lfc, fix_lfc, dbs$gobp,     shifted_keys, mp$key_mode, ens2sym, key2raw, dlfc_map, 42L),
    fg_wp   = compare_fgsea_full(bug_lfc, fix_lfc, dbs$wp,       shifted_keys, mp$key_mode, ens2sym, key2raw, dlfc_map, 42L),
    fg_kleg = compare_fgsea_full(bug_lfc, fix_lfc, dbs$kegg_leg, shifted_keys, mp$key_mode, ens2sym, key2raw, dlfc_map, 42L),
    fg_kmed = compare_fgsea_full(bug_lfc, fix_lfc, dbs$kegg_med, shifted_keys, mp$key_mode, ens2sym, key2raw, dlfc_map, 42L),
    ora_h    = compare_ora_full(up_bug, dn_bug, up_fix, dn_fix, df$sym, dbs$h,        mp$key_mode, ens2sym, key2raw, dlfc_map),
    ora_r    = compare_ora_full(up_bug, dn_bug, up_fix, dn_fix, df$sym, dbs$r,        mp$key_mode, ens2sym, key2raw, dlfc_map),
    ora_gobp = compare_ora_full(up_bug, dn_bug, up_fix, dn_fix, df$sym, dbs$gobp,     mp$key_mode, ens2sym, key2raw, dlfc_map),
    ora_wp   = compare_ora_full(up_bug, dn_bug, up_fix, dn_fix, df$sym, dbs$wp,       mp$key_mode, ens2sym, key2raw, dlfc_map),
    ora_kleg = compare_ora_full(up_bug, dn_bug, up_fix, dn_fix, df$sym, dbs$kegg_leg, mp$key_mode, ens2sym, key2raw, dlfc_map),
    ora_kmed = compare_ora_full(up_bug, dn_bug, up_fix, dn_fix, df$sym, dbs$kegg_med, mp$key_mode, ens2sym, key2raw, dlfc_map)
  )

  write_json(res, out_json, auto_unbox = TRUE, pretty = FALSE, na = "null")
  cat(sprintf("[done] %s (%s, %d genes) H=%d R=%d GOBP=%d WP=%d KLEG=%d KMED=%d | DEG_chg=%d\n",
      pmcid, mp$species, nrow(df),
      res$fg_h$n_sig_changed, res$fg_r$n_sig_changed, res$fg_gobp$n_sig_changed,
      res$fg_wp$n_sig_changed, res$fg_kleg$n_sig_changed, res$fg_kmed$n_sig_changed,
      res$deg$changed))
  res
}

bpaths <- sort(list.dirs(bundles_dir, full.names = TRUE, recursive = FALSE))
cat(sprintf("[pathway-6db] Starting %d bundle dirs on %d workers...\n", length(bpaths), n_workers))
out <- mclapply(bpaths, run_one, mc.cores = n_workers)
cat("[pathway-6db] ALL DONE!\n")
