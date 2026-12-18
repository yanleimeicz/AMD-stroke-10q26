# Fast SuSiE-RSS + coloc.susie for EyeGEx (HTRA1 / PLEKHA1) vs 4 CAD GWAS at 10q26.
# Note: AMD is evaluated via coloc.abf only (no external LD SuSiE on AMD to avoid LD-mismatch artifacts).
# Project root: set COMORBIDITY_ROOT to override; default = parent of the 'scripts' folder.
PROJ_ROOT <- Sys.getenv("COMORBIDITY_ROOT", unset = "")
if (!nzchar(PROJ_ROOT)) {
  args <- commandArgs(trailingOnly = FALSE)
  sf <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
  PROJ_ROOT <- if (!is.na(sf) && nzchar(sf)) dirname(dirname(dirname(normalizePath(sf)))) else getwd()
}
PROJ_ROOT <- gsub("\\\\", "/", PROJ_ROOT)
if (dir.exists(file.path(PROJ_ROOT, "Rlib"))) .libPaths(c(file.path(PROJ_ROOT, "Rlib"), .libPaths()))
suppressMessages({ library(data.table); library(coloc); library(susieR) })

D <- file.path(PROJ_ROOT, "derived", "tissue_eqtl")
OUT <- file.path(PROJ_ROOT, "results", "jmg")
W <- file.path(D, "cojo")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

rsnps <- fread(file.path(D, "region_snps.tsv"))[region == "10q26_HTRA1"]
eq <- readRDS(file.path(D, "eqtl_harmonised.rds"))[
  region == "10q26_HTRA1" & gene %in% c("HTRA1", "PLEKHA1") & dataset == "EyeGEx_Retina"
]

pos38_min <- min(rsnps$pos38, na.rm = TRUE); pos38_max <- max(rsnps$pos38, na.rm = TRUE)
pos37_min <- min(rsnps$pos37, na.rm = TRUE); pos37_max <- max(rsnps$pos37, na.rm = TRUE)

ar_pre <- file.path(PROJ_ROOT, "tmp", "aragam_10q26.tsv")
ar_f <- if (file.exists(ar_pre)) ar_pre else file.path(PROJ_ROOT, "derived", "story", "GCST90132314.h.tsv.gz")
ar <- fread(ar_f, select = c("chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error", "p_value", "rsid"))
ar <- ar[chromosome == 10 & base_pair_location >= pos38_min & base_pair_location <= pos38_max]
ar <- merge(ar, rsnps[, .(SNP, pos38)], by.x = "base_pair_location", by.y = "pos38")
ar[, SNP := fifelse(!is.na(rsid) & grepl("^rs", rsid), rsid, SNP)]
ar <- ar[, .(trait = "CAD_Aragam2022", SNP, ea = toupper(effect_allele), oa = toupper(other_allele), beta, se = standard_error, p = p_value, n = 1165690)]

fg_2m <- file.path(PROJ_ROOT, "derived", "jmg", "finngen_corather_10q26_2Mb.tsv")
fg_f <- if (file.exists(fg_2m)) fg_2m else file.path(PROJ_ROOT, "derived", "revision6", "finngen_cad_10q26_region.tsv")
fg <- fread(fg_f)[endpoint == "I9_CORATHER" & pos >= pos38_min & pos <= pos38_max]
fg <- merge(fg, rsnps[, .(SNP, pos38, A1, A2)], by.x = "pos", by.y = "pos38")
fg <- fg[(toupper(alt) == A1 & toupper(ref) == A2) | (toupper(alt) == A2 & toupper(ref) == A1)]
fg <- fg[, .(trait = "CAD_FG", SNP, ea = toupper(alt), oa = toupper(ref), beta, se = sebeta, p = pval, n = 479478)]

pu <- fread(file.path(PROJ_ROOT, "derived", "panukb", "region_CAD_phe411.4.tsv"),
            select = c("chr", "pos", "ref", "alt", "beta_EUR", "se_EUR", "neglog10_pval_EUR", "low_confidence_EUR"))
pu <- pu[chr == 10 & pos >= pos37_min & pos <= pos37_max & low_confidence_EUR == FALSE & is.finite(beta_EUR) & se_EUR > 0]
pu <- merge(pu, rsnps[!is.na(pos37), .(SNP, pos37, A1, A2)], by.x = "pos", by.y = "pos37")
pu <- pu[(toupper(alt) == A1 & toupper(ref) == A2) | (toupper(alt) == A2 & toupper(ref) == A1)]
pu <- pu[, .(trait = "CAD_PanUKB", SNP, ea = toupper(alt), oa = toupper(ref), beta = beta_EUR, se = se_EUR, p = 10^(-neglog10_pval_EUR), n = 405940)]

c4_pre <- file.path(PROJ_ROOT, "tmp", "c4d_10q26.tsv")
c4_f <- if (file.exists(c4_pre)) c4_pre else file.path(PROJ_ROOT, "derived", "revision6", "c4d_2015_cad.txt")
c4 <- fread(c4_f)[chr == 10 & bp_hg19 >= pos37_min & bp_hg19 <= pos37_max]
c4 <- merge(c4, rsnps[!is.na(pos37), .(SNP, pos37, A1, A2)], by.x = "bp_hg19", by.y = "pos37")
c4 <- c4[(toupper(effect_allele) == A1 & toupper(noneffect_allele) == A2) | (toupper(effect_allele) == A2 & toupper(noneffect_allele) == A1)]
c4 <- c4[, .(trait = "CAD_C4D2015", SNP, ea = toupper(effect_allele), oa = toupper(noneffect_allele), beta = as.numeric(beta), se = as.numeric(se_dgc), p = as.numeric(p_dgc), n = 184305)]

gw <- rbindlist(list(ar, fg, pu, c4))
gw <- unique(gw[is.finite(beta) & is.finite(se) & se > 0], by = c("trait", "SNP"))

BFILE <- file.path(PROJ_ROOT, "data", "raw", "ref", "g1000_eur", "g1000_eur")
s10_snps <- fread(file.path(W, "susie10.snps"), header = FALSE)$V1
bim <- fread(paste0(BFILE, ".bim"), header = FALSE, select = c(1, 2, 4, 5, 6), col.names = c("chr", "SNP", "pos37", "A1", "A2"))
b10 <- bim[SNP %in% s10_snps][order(pos37)]
R <- as.matrix(fread(file.path(W, "susie10.ld"), header = FALSE))
dimnames(R) <- list(b10$SNP, b10$SNP)
ok <- which(colSums(is.na(R)) == 0); R <- R[ok, ok]; b10 <- b10[ok]

ld_375 <- fread(file.path(W, "ld_rs3750848.ld"))[, .(SNP = SNP_B, r2 = R2)]
ld_267 <- fread(file.path(W, "ld_rs2672592.ld"))[, .(SNP = SNP_B, r2 = R2)]
r2of <- function(s, ref) {
  tb <- if (ref == "rs3750848") ld_375 else ld_267
  v <- tb[SNP == s]$r2; if (length(v)) v[1] else if (s == ref) 1 else NA_real_
}
zalign <- function(d) {
  d <- merge(b10[, .(SNP, A1, A2)], d, by = "SNP")
  d[, z := fifelse(toupper(ea) == A1, beta / se, fifelse(toupper(ea) == A2, -beta / se, NA_real_))]
  d <- d[is.finite(z)]; d[match(b10$SNP, SNP)][!is.na(SNP)]
}

SETS <- list()
for (tr in unique(gw$trait)) SETS[[tr]] <- zalign(gw[trait == tr, .(SNP, ea, oa, beta, se, n)])
for (gn in c("HTRA1", "PLEKHA1")) SETS[[paste0("eQTL_", gn, "_EyeGEx_Retina")]] <- zalign(eq[gene == gn, .(SNP, ea, oa, beta, se, n)])

FITS <- list()
for (nm in names(SETS)) {
  d <- SETS[[nm]]; n <- max(d$n, na.rm = TRUE)
  cat(sprintf("Fitting %s (nsnp=%d, n=%d)...\n", nm, nrow(d), n)); flush.console()
  s <- tryCatch(suppressWarnings(susie_rss(z = d$z, R = R[d$SNP, d$SNP], n = n, L = 5,
                                           estimate_residual_variance = FALSE, max_iter = 200,
                                           coverage = 0.95, min_abs_corr = 0.5)), error = function(e) NULL)
  if (!is.null(s)) { names(s$pip) <- d$SNP; colnames(s$alpha) <- d$SNP }
  FITS[[nm]] <- list(name = nm, n = n, nsnp = nrow(d), fit = s)
  cat(sprintf("  -> n_cs=%d\n", if (!is.null(s) && !is.null(s$sets$cs)) length(s$sets$cs) else 0L)); flush.console()
}

cs_tab <- rbindlist(lapply(FITS, function(f) {
  s <- f$fit
  if (is.null(s) || is.null(s$sets$cs)) return(data.table(dataset = f$name, n_cs = 0L))
  rbindlist(lapply(names(s$sets$cs), function(cn) {
    idx <- s$sets$cs[[cn]]; snp <- names(s$pip)[idx]; lead <- snp[which.max(s$pip[idx])]
    data.table(dataset = f$name, n_cs = length(s$sets$cs), cs = cn, cs_size = length(idx),
               lead = lead, lead_pip = max(s$pip[idx]),
               r2_lead_rs3750848 = r2of(lead, "rs3750848"), r2_lead_rs2672592 = r2of(lead, "rs2672592"),
               has_rs2672592 = "rs2672592" %in% snp, has_rs4237541 = "rs4237541" %in% snp, has_rs3750848 = "rs3750848" %in% snp,
               snps = paste(head(snp[order(-s$pip[idx])], 12), collapse = ","))
  }))
}), fill = TRUE)
fwrite(cs_tab, file.path(OUT, "eyegex_cad_susie_cs.tsv"), sep = "\t")

pairs <- CJ(gwas = unique(gw$trait), eqtl = grep("^eQTL_", names(SETS), value = TRUE))
cs_res <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
  g <- pairs$gwas[i]; e <- pairs$eqtl[i]
  s1 <- FITS[[g]]$fit; s2 <- FITS[[e]]$fit
  if (is.null(s1) || is.null(s2) || is.null(s1$sets$cs) || is.null(s2$sets$cs)) {
    return(data.table(gwas = g, eqtl = e, note = "no credible set in one trait"))
  }
  r <- tryCatch(coloc.susie(s1, s2), error = function(er) NULL)
  if (is.null(r) || is.null(r$summary)) return(data.table(gwas = g, eqtl = e, note = "coloc.susie failed / no overlap"))
  sm <- as.data.table(r$summary)
  sm[, .(gwas = g, eqtl = e, hit1, hit2, nsnps, PP.H3 = PP.H3.abf, PP.H4 = PP.H4.abf,
         hit1_r2_rs3750848 = sapply(hit1, r2of, "rs3750848"), hit2_r2_rs3750848 = sapply(hit2, r2of, "rs3750848"),
         hit1_r2_rs2672592 = sapply(hit1, r2of, "rs2672592"), hit2_r2_rs2672592 = sapply(hit2, r2of, "rs2672592"))]
}), fill = TRUE)
fwrite(cs_res, file.path(OUT, "eyegex_cad_coloc_susie.tsv"), sep = "\t")
cat("All done!\n")
