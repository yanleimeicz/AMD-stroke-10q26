# EyeGEx Retina (HTRA1 / PLEKHA1) and arterial/blood 10q26 eQTL colocalization with CAD and AMD (coloc.abf across 3 priors).
# Note: Both CAD and AMD are evaluated with coloc.abf here; multi-signal SuSiE-RSS coloc.susie for CAD is run in j01b_eyegex_cad_susie.R.
# Project root: set COMORBIDITY_ROOT to override; default = parent of the 'scripts' folder.
PROJ_ROOT <- Sys.getenv("COMORBIDITY_ROOT", unset = "")
if (!nzchar(PROJ_ROOT)) {
  args <- commandArgs(trailingOnly = FALSE)
  sf <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
  PROJ_ROOT <- if (!is.na(sf) && nzchar(sf)) dirname(dirname(dirname(normalizePath(sf)))) else getwd()
}
PROJ_ROOT <- gsub("\\\\", "/", PROJ_ROOT)
if (dir.exists(file.path(PROJ_ROOT, "Rlib"))) .libPaths(c(file.path(PROJ_ROOT, "Rlib"), .libPaths()))
suppressMessages({ library(data.table); library(coloc) })

D <- file.path(PROJ_ROOT, "derived", "tissue_eqtl")
OUT <- file.path(PROJ_ROOT, "results", "jmg")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

rsnps <- fread(file.path(D, "region_snps.tsv"))[region == "10q26_HTRA1"]
eq <- readRDS(file.path(D, "eqtl_harmonised.rds"))[
  region == "10q26_HTRA1" & gene %in% c("HTRA1", "PLEKHA1", "ARMS2") &
    dataset %in% c("EyeGEx_Retina", "GTEx_Artery_Aorta", "GTEx_Artery_Coronary", "GTEx_Artery_Tibial", "eQTLGen_Blood")
]
gw_old <- readRDS(file.path(D, "gwas_regions.rds"))[region == "10q26_HTRA1" & trait %in% c("AMD_FG", "AMD_IAMDGC")]

# ---------------- Load 4 EUR CAD GWAS at 10q26_HTRA1
pos38_min <- min(rsnps$pos38, na.rm = TRUE); pos38_max <- max(rsnps$pos38, na.rm = TRUE)
pos37_min <- min(rsnps$pos37, na.rm = TRUE); pos37_max <- max(rsnps$pos37, na.rm = TRUE)

# 1. Aragam 2022 CAD (GRCh38)
ar_pre <- file.path(PROJ_ROOT, "tmp", "aragam_10q26.tsv")
ar_f <- if (file.exists(ar_pre)) ar_pre else file.path(PROJ_ROOT, "derived", "story", "GCST90132314.h.tsv.gz")
ar <- fread(ar_f, select = c("chromosome", "base_pair_location", "effect_allele", "other_allele",
                             "beta", "standard_error", "effect_allele_frequency", "p_value", "rsid"))
ar <- ar[chromosome == 10 & base_pair_location >= pos38_min & base_pair_location <= pos38_max]
ar <- merge(ar, rsnps[, .(SNP, pos38)], by.x = "base_pair_location", by.y = "pos38")
ar[, SNP := fifelse(!is.na(rsid) & grepl("^rs", rsid), rsid, SNP)]
ar <- ar[, .(trait = "CAD_Aragam2022", SNP, ea = toupper(effect_allele), oa = toupper(other_allele),
             beta, se = standard_error, p = p_value, eaf = effect_allele_frequency,
             ncase = 181522, ncontrol = 984168)]

# 2. FinnGen R12 I9_CORATHER (GRCh38, 2 Mb region preferred)
fg_2m <- file.path(PROJ_ROOT, "derived", "jmg", "finngen_corather_10q26_2Mb.tsv")
fg_f <- if (file.exists(fg_2m)) fg_2m else file.path(PROJ_ROOT, "derived", "revision6", "finngen_cad_10q26_region.tsv")
fg <- fread(fg_f)[endpoint == "I9_CORATHER" & pos >= pos38_min & pos <= pos38_max]
fg <- merge(fg, rsnps[, .(SNP, pos38, A1, A2)], by.x = "pos", by.y = "pos38")
fg <- fg[(toupper(alt) == A1 & toupper(ref) == A2) | (toupper(alt) == A2 & toupper(ref) == A1)]
fg <- fg[, .(trait = "CAD_FG", SNP, ea = toupper(alt), oa = toupper(ref),
             beta, se = sebeta, p = pval, eaf = af_alt, ncase = 63307, ncontrol = 416171)]

# 3. Pan-UKB EUR CAD phecode 411.4 (GRCh37)
pu <- fread(file.path(PROJ_ROOT, "derived", "panukb", "region_CAD_phe411.4.tsv"),
            select = c("chr", "pos", "ref", "alt", "af_cases_EUR", "af_controls_EUR",
                       "beta_EUR", "se_EUR", "neglog10_pval_EUR", "low_confidence_EUR"))
pu <- pu[chr == 10 & pos >= pos37_min & pos <= pos37_max & low_confidence_EUR == FALSE & is.finite(beta_EUR) & se_EUR > 0]
pu <- merge(pu, rsnps[!is.na(pos37), .(SNP, pos37, A1, A2)], by.x = "pos", by.y = "pos37")
pu <- pu[(toupper(alt) == A1 & toupper(ref) == A2) | (toupper(alt) == A2 & toupper(ref) == A1)]
pu <- pu[, .(trait = "CAD_PanUKB", SNP, ea = toupper(alt), oa = toupper(ref),
             beta = beta_EUR, se = se_EUR, p = 10^(-neglog10_pval_EUR),
             eaf = af_controls_EUR, ncase = 23888, ncontrol = 382052)]

# 4. CARDIoGRAMplusC4D 2015 (GRCh37)
c4_pre <- file.path(PROJ_ROOT, "tmp", "c4d_10q26.tsv")
c4_f <- if (file.exists(c4_pre)) c4_pre else file.path(PROJ_ROOT, "derived", "revision6", "c4d_2015_cad.txt")
c4 <- fread(c4_f)
c4 <- c4[chr == 10 & bp_hg19 >= pos37_min & bp_hg19 <= pos37_max]
c4 <- merge(c4, rsnps[!is.na(pos37), .(SNP, pos37, A1, A2)], by.x = "bp_hg19", by.y = "pos37")
c4 <- c4[(toupper(effect_allele) == A1 & toupper(noneffect_allele) == A2) |
           (toupper(effect_allele) == A2 & toupper(noneffect_allele) == A1)]
c4 <- c4[, .(trait = "CAD_C4D2015", SNP, ea = toupper(effect_allele), oa = toupper(noneffect_allele),
             beta = as.numeric(beta), se = as.numeric(se_dgc), p = as.numeric(p_dgc),
             eaf = as.numeric(effect_allele_freq), ncase = 60801, ncontrol = 123504)]

gw <- rbindlist(list(
  gw_old[, .(trait, SNP, ea = toupper(ea), oa = toupper(oa), beta, se, p, eaf, ncase, ncontrol)],
  ar, fg, pu, c4
), fill = TRUE)
gw <- unique(gw[is.finite(beta) & is.finite(se) & se > 0], by = c("trait", "SNP"))
message("GWAS 10q26 counts:")
print(gw[, .(n_snps = .N, min_p = min(p, na.rm = TRUE)), by = trait])

# ---------------- coloc.abf across priors p12 in {1e-5, 5e-6, 1e-6}
PRIORS <- c(1e-5, 5e-6, 1e-6)
eq_keys <- unique(eq[, .(gene, dataset)])
g_traits <- unique(gw$trait)
ab_res <- list()

for (i in seq_len(nrow(eq_keys))) {
  gn <- eq_keys$gene[i]; ds <- eq_keys$dataset[i]
  e <- eq[gene == gn & dataset == ds]
  if (min(e$p, na.rm = TRUE) > 1e-5) next
  for (tr in g_traits) {
    g <- gw[trait == tr]
    m <- merge(e, g, by = "SNP", suffixes = c("_e", "_g"))
    m <- m[(toupper(ea_e) == ea_g & toupper(oa_e) == oa_g) | (toupper(ea_e) == oa_g & toupper(oa_e) == ea_g)]
    m[, gb_al := fifelse(toupper(ea_e) == ea_g, beta_g, -beta_g)]
    m <- m[is.finite(gb_al) & is.finite(se_g) & se_g > 0 & !is.na(maf) & maf > 0.01 & maf < 0.99]
    if (nrow(m) < 50) next
    d1 <- list(beta = m$beta_e, varbeta = m$se_e^2, snp = m$SNP, type = "quant", N = m$n[1], MAF = m$maf)
    s <- m$ncase[1] / (m$ncase[1] + m$ncontrol[1])
    d2 <- list(beta = m$gb_al, varbeta = m$se_g^2, snp = m$SNP, type = "cc", s = s, MAF = m$maf)
    for (p12v in PRIORS) {
      r <- tryCatch(suppressWarnings(suppressMessages(coloc.abf(d1, d2, p12 = p12v))), error = function(er) NULL)
      if (is.null(r)) next
      top <- r$results[which.max(r$results$SNP.PP.H4), "snp"]
      mt <- m[SNP == top][1]
      ab_res[[length(ab_res) + 1]] <- data.table(
        gene = gn, dataset = ds, trait = tr, p12 = p12v, nsnps = nrow(m),
        min_p_eqtl = min(m$p_e), top_snp_eqtl = m$SNP[which.min(m$p_e)],
        min_p_gwas = min(m$p_g), top_snp_gwas = m$SNP[which.min(m$p_g)],
        PP.H0 = r$summary[["PP.H0.abf"]], PP.H1 = r$summary[["PP.H1.abf"]],
        PP.H2 = r$summary[["PP.H2.abf"]], PP.H3 = r$summary[["PP.H3.abf"]], PP.H4 = r$summary[["PP.H4.abf"]],
        coloc_snp = top, coloc_snp_PP = max(r$results$SNP.PP.H4),
        dir_expr_to_risk = sign(mt$beta_e * mt$gb_al)
      )
    }
  }
}
ab <- rbindlist(ab_res)
fwrite(ab[order(dataset, gene, trait, -p12)], file.path(OUT, "eyegex_cad_coloc_abf.tsv"), sep = "\t")
message("Done j01_eyegex_cad_coloc.R (coloc.abf)")
