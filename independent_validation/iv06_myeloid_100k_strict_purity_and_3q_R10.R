#!/usr/bin/env Rscript
# Evaluate myeloid controls and purity-adjusted correlations using fixed resampling seeds.

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
  library(Matrix)
})

auto_proj <- tryCatch({
  fa <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(fa)) dirname(dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", fa[1])), mustWork = FALSE))) else getwd()
}, error = function(e) getwd())
args <- commandArgs(trailingOnly = TRUE)
DATA_ROOT <- if (length(args) >= 1) args[1] else Sys.getenv("MTOR_DATA_ROOT")
OUT_DIR   <- if (length(args) >= 2) args[2] else file.path(auto_proj, "independent_validation")
R7_ROOT   <- if (length(args) >= 3) args[3] else auto_proj
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

r1 <- file.path(DATA_ROOT, "cesc_specific_candidate_reboot_2026-07-28")
af1_p <- file.path(R7_ROOT, "submission_Human_Genomics/Additional_files/Additional_file_1_Frozen_Gene_Modules.csv")
if (file.exists(af1_p)) {
  af1 <- fread(af1_p)
  get_mod <- function(m) unique(af1[record_type == "Module_Registry" & module_or_screen == m, human_symbol])
} else {
  af1 <- fread(file.path(R7_ROOT, "results/01_frozen_gene_modules.tsv"))
  get_mod <- function(m) unique(af1[module == m, human_symbol])
}

# 1. Rebuild TCGA scores from raw HiSeqV2 (303 primary -01 tumors -> 302 survival patients)
hi <- fread(file.path(r1, "immune_therapy/TIDE_CESC_locked_axes_v1/data/raw/TCGA.CESC.sampleMap_HiSeqV2_PANCAN.gz"))
ex <- t(as.matrix(hi[, grep("-01$", names(hi)), with = FALSE])); colnames(ex) <- hi[[1]]
surv <- fread(file.path(r1, "data/frozen_inputs/tcga_pancancer_survival__survival.tsv"))
patients <- sort(intersect(rownames(ex), surv[`cancer type abbreviation` == "CESC", sample]))
abs0 <- fread(file.path(r1, "bulk_gate/TCGA_CESC_fixed11_v1/cache/TCGA_mastercalls.abs_tables_JSedit.fixed.txt"))
pur <- as.numeric(abs0$purity[match(patients, substr(abs0$array, 1, 15))])
keep289 <- which(is.finite(pur))
stopifnot(length(patients) == 302L, length(keep289) == 289L)

zz <- scale(ex)[patients, ]
sc_mod <- function(mn) {
  g <- intersect(get_mod(mn), colnames(zz))
  if ("PKM" %in% g) g <- setdiff(g, "PKM2")
  rowMeans(zz[, g, drop = FALSE], na.rm = TRUE)
}

A <- sc_mod("mTORC1_MetabCore"); M <- sc_mod("Mtx_Mac"); K <- sc_mod("Mac_Marker")
D <- A - M; G5 <- sc_mod("mTOR_Glyco5"); L8 <- sc_mod("mTOR_Lipo8")
X9 <- sc_mod("Hypoxia_NoOverlap")
X10 <- rowMeans(zz[, c(setdiff(get_mod("Hypoxia_NoOverlap"), "HILPDA"), "C7orf68")])
PIK <- ex[patients, "PIK3CA"]
q3_7 <- sc_mod("amp3q_Proxy7"); q3_6 <- sc_mod("amp3q_NoPIK3CA6"); q3_4 <- sc_mod("amp3q_Strict3q26_4")

# Rank-partial correlation helper (re-ranking inside subset/resample)
rank_cols <- function(X) {
  out <- colRanks(as.matrix(X), ties.method = "average", preserveShape = TRUE)
  colnames(out) <- colnames(X)
  out
}
rank_resid <- function(X, z_cov) qr.resid(qr(cbind(1, rank(z_cov))), rank_cols(X))

# 2. Exact A, Glyco5, Lipo8 correlations with Hypoxia, PIK3CA, Purity, & 3q proxies (n=302 raw & n=289 purity-adjusted)
tx <- cbind(A = A, M = M, D = D, K = K, G = G5, L = L8,
            X9 = X9, X10 = X10, PIK3CA = PIK, amp3q_7 = q3_7, amp3q_6 = q3_6, amp3q_4 = q3_4)
refs <- c("X9", "X10", "PIK3CA", "amp3q_7", "amp3q_6", "amp3q_4")

eval_3q_metrics <- function(idx, adj_pur = FALSE) {
  R <- cor(if (adj_pur) rank_resid(tx[idx, ], pur[idx]) else rank_cols(tx[idx, ]))
  gl <- R["G", refs] - R["L", refs]
  c(
    setNames(R["A", refs], paste0("rho_A_", refs)),
    setNames(gl, paste0("G_minus_L_", refs)),
    direct_delta4_minus_delta6 = unname(gl["amp3q_4"] - gl["amp3q_6"]),
    A_X9_minus_PIK3CA = unname(R["A", "X9"] - R["A", "PIK3CA"]),
    A_X9_minus_3q4    = unname(R["A", "X9"] - R["A", "amp3q_4"]),
    if (adj_pur) setNames(cor(tx[idx, c("A","M","D","K")], pur[idx], method = "spearman")[, 1], paste0("rho_purity_", c("A","M","D","K")))
  )
}

ci_bounds <- function(bmat) t(apply(bmat, 1, quantile, probs = c(0.025, 0.975, 0.025/4, 1 - 0.025/4, 0.025/6, 1 - 0.025/6), names = FALSE))

rho_3q_dt <- rbindlist(lapply(c(FALSE, TRUE), function(adj) {
  ii <- if (adj) keep289 else seq_along(A)
  B  <- if (adj) 10000L else 3000L
  set.seed(if (adj) 20261220L else 20261222L)
  obs <- eval_3q_metrics(ii, adj)
  qb  <- ci_bounds(replicate(B, eval_3q_metrics(sample(ii, replace = TRUE), adj)))
  data.table(n = length(ii), purity_adjusted = adj, B = B, metric = names(obs),
             estimate = as.numeric(obs), lo95 = qb[, 1], hi95 = qb[, 2],
             bonf4_lo = qb[, 3], bonf4_hi = qb[, 4], bonf6_lo = qb[, 5], bonf6_hi = qb[, 6])
}))
fwrite(rho_3q_dt, file.path(OUT_DIR, "iv06_tcga_hypoxia_pik3ca_3q_audit.tsv"), sep = "\t")
cat("[iv06] TCGA correlations of A & Glyco5-Lipo8 3q audit:\n")
print(rho_3q_dt[metric %in% c("rho_A_X9", "rho_A_PIK3CA", "rho_A_amp3q_7", "A_X9_minus_PIK3CA",
                              "G_minus_L_amp3q_6", "G_minus_L_amp3q_4", "direct_delta4_minus_delta6",
                              "rho_purity_A", "rho_purity_M", "rho_purity_D"),
                .(n, purity_adjusted, metric, round(estimate, 4), round(lo95, 4), round(hi95, 4), round(bonf4_lo, 4), round(bonf4_hi, 4))])

# 3. Rebuild 926-Gene Myeloid Pool, Original 5,000 NN20 (127 Tight), & Independent 100,000-Draw Strict Sampling!
g19 <- readRDS(file.path(r1, "immune_ecology/GSE197461_locked_axes_v1/preprocessing/GSE197461_patient_lineage_pseudobulk_singlet_counts.rds"))
g29 <- readRDS(file.path(r1, "preprocessing/GSE297041/GSE297041_patient_time_lineage_pseudobulk_counts.rds"))
g29$metadata[, patient_id := as.character(patient_id)]
lcpm_pb <- function(cnt) { cs <- colSums(cnt); log2(1 + sweep(as.matrix(cnt), 2, cs, "/") * 1e6) }

m19 <- g19$metadata[n_cells >= 20]; e19 <- lcpm_pb(g19$counts[, m19$pseudobulk_id])
p19 <- sort(unique(m19$patient))
my19 <- sapply(p19, function(p) m19[patient == p & lineage == "myeloid", pseudobulk_id][1])
ep19 <- sapply(p19, function(p) m19[patient == p & lineage == "epithelial", pseudobulk_id][1])
cf19 <- sapply(p19, function(p) m19[patient == p & lineage == "CAF", pseudobulk_id][1])

disc5 <- c("324", "325", "327", "330", "332")
m29 <- g29$metadata[n_cells >= 20 & timepoint == "pre_RT" & patient_id %in% disc5]; e29 <- lcpm_pb(g29$counts[, m29$pseudobulk_id])
my29 <- sapply(disc5, function(p) m29[patient_id == p & broad_lineage == "myeloid", pseudobulk_id][1])
ep29 <- sapply(disc5, function(p) m29[patient_id == p & broad_lineage == "epithelial_tumor_candidate", pseudobulk_id][1])
cf29 <- sapply(disc5, function(p) m29[patient_id == p & broad_lineage == "CAF_candidate", pseudobulk_id][1])

cu <- fread(file.path(r1, "tables/GSE235046_CESC_perturbation_candidate_universe.tsv.gz"))
both_g <- Reduce(intersect, list(rownames(e19), rownames(e29), colnames(ex)))
g1_st <- cbind(avg = rowMeans(e19[both_g, my19]), enrich = rowMeans(e19[both_g, my19] - e19[both_g, ep19]),
               n = rowSums(e19[both_g, my19] - e19[both_g, ep19] > 0), caf = rowMeans(e19[both_g, my19] - e19[both_g, cf19]))
g2_st <- cbind(avg = rowMeans(e29[both_g, my29]), enrich = rowMeans(e29[both_g, my29] - e29[both_g, ep29]),
               n = rowSums(e29[both_g, my29] - e29[both_g, ep29] > 0), caf = rowMeans(e29[both_g, my29] - e29[both_g, cf29]))
sd_tc <- colSds(ex[, both_g]); names(sd_tc) <- both_g
core13 <- c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","mTORC1_Machinery","Mtx_Strict_Up54","Mtx_Strict_NonISR",
            "Mtx_Strict_ISR14","Mtx_Strict_Down43","Mitophagy_Core","Mac_Marker","Epi_Marker","CAF_Marker","Prolif_Core")
ok_p <- (g1_st[, "n"] >= 7 & g1_st[, "caf"] > 0 & g1_st[, "enrich"] > 1) &
        (g2_st[, "n"] >= 5 & g2_st[, "caf"] > 0 & g2_st[, "enrich"] > 1 & g2_st[, "avg"] > 2) & (sd_tc > 1e-8)
pool926 <- setdiff(both_g[ok_p], unique(c(unlist(lapply(core13, get_mod)), cu$human_symbol)))
stopifnot(length(pool926) == 926L)

targets46 <- get_mod("Mtx_Mac")
all_pt <- c(pool926, targets46)
feat6 <- scale(cbind(g1_st[all_pt, 1:2], g2_st[all_pt, 1:2], sd_tc[all_pt],
                     cor(zz[, all_pt], K, method = "spearman")[, 1]))
ranks_nn <- apply(as.matrix(dist(feat6))[pool926, targets46], 2, order)

draw_nn20_batch <- function(n_draws, seed_val) {
  set.seed(seed_val)
  n_p <- length(pool926); n_t <- length(targets46)
  replicate(n_draws, {
    taken <- logical(n_p); out <- integer(n_t)
    for (j in sample.int(n_t)) {
      ids0 <- ranks_nn[, j]; pick <- ids0[!taken[ids0]][sample.int(20L, 1L)]
      out[j] <- pick; taken[pick] <- TRUE
    }
    out
  })
}

draws_5k <- draw_nn20_batch(5000L, 7282L)
zz_pool  <- zz[, pool926, drop = FALSE]

# Fast matrix multiplication for set means: (302 x 926) %*% indicator / 46!
scores_from_draws <- function(dr_mat) {
  B <- ncol(dr_mat)
  # Build sparse 926 x B indicator matrix
  i_idx <- as.integer(dr_mat)
  j_idx <- rep(seq_len(B), each = nrow(dr_mat))
  W <- Matrix::sparseMatrix(i = i_idx, j = j_idx, x = 1 / nrow(dr_mat), dims = c(ncol(zz_pool), B))
  as.matrix(zz_pool %*% W)
}

v5k <- scores_from_draws(draws_5k)
rhoK_M <- cor(M, K, method = "spearman"); sd_M <- sd(M)
rK_5k  <- drop(cor(v5k, K, method = "spearman")); sd_5k <- colSds(v5k)
tight_127 <- which(abs(rK_5k - rhoK_M) <= 0.01 & abs(sd_5k / sd_M - 1) <= 0.05)
cat(sprintf("[iv06] Seed 7282 tight sets in 5,000 draws: %d\n", length(tight_127)))
stopifnot(length(tight_127) == 127L)

# Sample 100,000 candidate sets under each seed for the strict matching check.!
cat("[iv06] Drawing 100,000 independent 6D-NN20 sets (seed 20260806 & reference seed 480127)...\n")
rx65 <- ranks_nn[1:65, ]
fast_100k_strict <- function(seed_val, use_batch_r = FALSE) {
  set.seed(seed_val)
  do.call(cbind, lapply(1:40, function(b_idx) {
    dm <- replicate(2500L, {
      used <- logical(length(pool926)); ch <- integer(46L)
      ord <- sample.int(46L)
      if (use_batch_r) {
        rv <- sample.int(20L, 46L, replace = TRUE)
        for (j in ord) { opt <- rx65[, j]; pk <- opt[!used[opt]][rv[j]]; ch[j] <- pk; used[pk] <- TRUE }
      } else {
        for (j in ord) { opt <- rx65[, j]; pk <- opt[!used[opt]][sample.int(20L, 1L)]; ch[j] <- pk; used[pk] <- TRUE }
      }
      ch
    })
    v <- as.matrix(zz_pool %*% Matrix::sparseMatrix(i = c(dm), j = rep(seq_len(2500L), each = 46L), x = 1/46, dims = c(ncol(zz_pool), 2500L)))
    c1 <- which(abs(colSds(v) / sd_M - 1) <= 0.05)
    c2 <- which(abs(drop(cor(v[, c1, drop = FALSE], K, method = "spearman")) - rhoK_M) <= 0.01)
    v[, c1[c2], drop = FALSE]
  }))
}
v_tight_100k     <- fast_100k_strict(20260806L, FALSE)
v_tight_100k_reference <- fast_100k_strict(480127L,   TRUE)
cat(sprintf("[iv06] Retained strict sets out of 100,000: Indep(20260806)=%d, Reference(480127)=%d\n",
            ncol(v_tight_100k), ncol(v_tight_100k_reference)))

# Load TIMER2.0 37 myeloid deconvolution outputs
E_til <- new.env()
nm_til <- load(file.path(r1, "immune_ecology/TCGA_CESC_locked_axes_v1/data/raw/tcga_TIL.rda"), envir = E_til)
til_df <- as.data.frame(E_til[[nm_til[1]]])
Y37 <- as.matrix(til_df[match(patients, substr(til_df[[1]], 1, 15)),
                        grepl("macrophage|monocyte|neutrophil|dendritic|myeloid", names(til_df), ignore.case = TRUE)])
m2_4 <- paste0("Macrophage M2_", c("QUANTISEQ", "CIBERSORT", "CIBERSORT-ABS", "XCELL"))
stopifnot(ncol(Y37) == 37L)

eval_emp_37 <- function(S_null, adj_pur = FALSE, tag = "") {
  idx <- if (adj_pur) keep289 else seq_along(M)
  tr  <- function(mat) if (adj_pur) rank_resid(mat[idx, , drop = FALSE], pur[idx]) else rank_cols(mat[idx, , drop = FALSE])
  R   <- cor(tr(cbind(M, S_null)), tr(Y37))
  rM  <- R[1, ]; rN <- R[-1, , drop = FALSE]
  B   <- nrow(rN)
  gt  <- colSums(sweep(rN, 2, rM, "-") > 0)
  p2  <- pmin(1, 2 * (1 + pmin(gt, B - gt)) / (B + 1))
  dt  <- data.table(scheme = tag, n = length(idx), purity_adjusted = adj_pur, B_sets = B,
                    output = colnames(Y37), rho_M = rM, null_mean = colMeans(rN),
                    diff_M_minus_null = rM - colMeans(rN), frac_null_gt_M = gt / B,
                    p_twosided = p2, q37_BH = p.adjust(p2, "BH"))
  dt[output %in% m2_4, q4_BH := p.adjust(p_twosided, "BH")]
  dt
}

m2_emp_dt <- rbindlist(list(
  eval_emp_37(v5k[, 1:1000], FALSE, "NN20_1000_Raw302"),
  eval_emp_37(v5k[, 1:1000], TRUE,  "NN20_1000_Purity289"),
  eval_emp_37(v5k[, tight_127], FALSE, "Strict127_Raw302"),
  eval_emp_37(v5k[, tight_127], TRUE,  "Strict127_Purity289"),
  eval_emp_37(v_tight_100k,     FALSE, "Indep100k_Strict_Raw302"),
  eval_emp_37(v_tight_100k,     TRUE,  "Indep100k_Strict_Purity289"),
  eval_emp_37(v_tight_100k_reference, FALSE, "ReferenceSeed480127_100k_Strict_Raw302"),
  eval_emp_37(v_tight_100k_reference, TRUE,  "ReferenceSeed480127_100k_Strict_Purity289")
))
fwrite(m2_emp_dt, file.path(OUT_DIR, "iv06_m2_37outputs_nn20_and_100k_strict.tsv"), sep = "\t")
cat("\n[iv06] Four M2 outputs across NN20 (302 & 289) and Independent 100k Strict Matching:\n")
print(m2_emp_dt[output %in% m2_4, .(scheme, n, B_sets, output, round(rho_M, 3), round(frac_null_gt_M, 3), round(q4_BH, 4), round(q37_BH, 4))])

# 4. Patient-Paired 3,000-Bootstrap CIs & Bonf4 for (M - K), (M - K8), and (M - Strict127_Mean) under Raw302 & Purity289
K8 <- rowMeans(zz[, setdiff(get_mod("Mac_Marker"), c("CD163", "MRC1", "C1QA", "C1QB", "C1QC"))])
v_s127 <- v5k[, tight_127, drop = FALSE]

boot_m2_contrasts <- function(adj_pur = FALSE) {
  idx <- if (adj_pur) keep289 else seq_along(M)
  one_draw <- function(ii) {
    tr <- function(mat) if (adj_pur) rank_resid(mat[ii, , drop = FALSE], pur[ii]) else rank_cols(mat[ii, , drop = FALSE])
    R  <- cor(tr(cbind(M, K, K8, v_s127)), tr(Y37[, m2_4]))
    c(
      setNames(R[1, ], paste0("rhoM__", m2_4)),
      setNames(R[2, ], paste0("rhoK__", m2_4)),
      setNames(R[1, ] - R[2, ], paste0("M_minus_K__", m2_4)),
      setNames(R[1, ] - R[3, ], paste0("M_minus_K8__", m2_4)),
      setNames(R[1, ] - colMeans(R[-(1:3), , drop = FALSE]), paste0("M_minus_Strict127Mean__", m2_4))
    )
  }
  set.seed(20261224L)
  obs <- one_draw(idx)
  bmat <- replicate(3000L, one_draw(sample(idx, replace = TRUE)))
  qb <- ci_bounds(bmat)
  data.table(n = length(idx), purity_adjusted = adj_pur, contrast_id = names(obs),
             estimate = as.numeric(obs), lo95 = qb[, 1], hi95 = qb[, 2],
             bonf4_lo = qb[, 3], bonf4_hi = qb[, 4])
}

m2_boot_dt <- rbind(boot_m2_contrasts(FALSE), boot_m2_contrasts(TRUE))
fwrite(m2_boot_dt, file.path(OUT_DIR, "iv06_m2_patient_boot3000_MminusK_and_Strict127.tsv"), sep = "\t")
cat("\n[iv06] Purity-adjusted (n=289) & unadjusted (n=302) M-K and M-Strict127Mean Bonf4 intervals:\n")
print(m2_boot_dt[grepl("^(M_minus_K__|M_minus_Strict127Mean__)", contrast_id),
                 .(n, purity_adjusted, contrast_id, round(estimate, 3), round(lo95, 3), round(hi95, 3), round(bonf4_lo, 3), round(bonf4_hi, 3))])

# 5. PanImmune n=298 Intact M46 vs NN20/Uniform/RankPartial q8 & Fixed-5 Deletion Attenuation (M46 - M41)
E_pan <- new.env()
nm_pan <- load(file.path(r1, "immune_ecology/TCGA_CESC_locked_axes_v1/data/raw/tcga_pan_immune_signature.rda"), envir = E_pan)
pis_df <- as.data.frame(E_pan[[nm_pan[1]]])
pan_axes <- c("IL8_21978456", "GRANS_PCA_16704732", "Neutrophils", "CSF1_response",
              "Macrophages.M2", "Macrophages.M1", "IFNG_score_21050467", "TGFB_score_21050467")
pm <- t(as.matrix(pis_df[, -(1:2)])); colnames(pm) <- make.unique(as.character(pis_df$SetName))
pan_mat <- pm[match(patients, substr(rownames(pm), 1, 15)), pan_axes]
idx298 <- which(complete.cases(pan_mat))
stopifnot(length(idx298) == 298L)

set.seed(20261218L)
unif_1k <- replicate(1000L, sample.int(length(pool926), length(targets46)))
v_unif1k <- scores_from_draws(unif_1k)
M41 <- rowMeans(zz[, setdiff(targets46, c("CCL3", "CXCL2", "OSM", "AQP9", "NLRP3"))])

eval_pan <- function(null_mat, rank_part = FALSE, tag = "") {
  S_all <- cbind(M, M41, null_mat)[idx298, ]
  Y_p   <- pan_mat[idx298, ]
  K_p   <- K[idx298]
  R <- if (rank_part) {
    cor(rank_resid(S_all, K_p), rank_resid(Y_p, K_p))
  } else {
    cor(qr.resid(qr(cbind(1, K_p)), S_all), Y_p, method = "spearman")
  }
  rM <- R[1, ]; rM41 <- R[2, ]; rN <- R[-(1:2), , drop = FALSE]
  B  <- nrow(rN)
  gt <- colSums(sweep(rN, 2, rM, "-") > 0) # note: upper-tail p = (1 + #(null >= obs)) / (B + 1)
  ge <- colSums(sweep(rN, 2, rM, "-") >= -1e-12)
  p1_up <- (1 + ge) / (B + 1)
  p2    <- pmin(1, 2 * (1 + pmin(gt, B - gt)) / (B + 1))
  data.table(scheme = tag, n = length(idx298), axis = colnames(Y_p),
             rho_M46 = rM, rho_M41 = rM41, delta_M46_minus_M41 = rM - rM41,
             p1_upper = p1_up, q8_1sided = p.adjust(p1_up, "BH"),
             p2_twosided = p2, q8_2sided = p.adjust(p2, "BH"))
}

pan_dt <- rbindlist(list(
  eval_pan(v5k[, 1:1000], FALSE, "NN20_LinearResidK_298"),
  eval_pan(v_unif1k,      FALSE, "Uniform_LinearResidK_298"),
  eval_pan(v5k[, 1:1000], TRUE,  "NN20_RankPartialK_298")
))
# 3,000-draw paired patient bootstrap for M46 - M41 attenuation on n=298
set.seed(20261225L)
att_one <- function(ii) {
  Kp <- K[ii]; Sp <- qr.resid(qr(cbind(1, Kp)), cbind(M[ii], M41[ii]))
  R  <- cor(Sp, pan_mat[ii, ], method = "spearman")
  R[1, ] - R[2, ]
}
att_obs  <- att_one(idx298)
att_boot <- replicate(3000L, att_one(sample(idx298, replace = TRUE)))
pan_att_dt <- data.table(
  axis = pan_axes, n = length(idx298),
  attenuation_M46_minus_M41 = as.numeric(att_obs),
  boot_lo95 = apply(att_boot, 1, quantile, 0.025),
  boot_hi95 = apply(att_boot, 1, quantile, 0.975)
)
fwrite(pan_dt, file.path(OUT_DIR, "iv06_panimmune_q8_audit.tsv"), sep = "\t")
fwrite(pan_att_dt, file.path(OUT_DIR, "iv06_panimmune_5gene_attenuation_boot3000.tsv"), sep = "\t")
print(pan_dt[axis %in% c("IL8_21978456", "Neutrophils", "GRANS_PCA_16704732")])
print(pan_att_dt[axis %in% c("IL8_21978456", "Neutrophils", "GRANS_PCA_16704732")])
cat("[iv06] DONE.\n")
