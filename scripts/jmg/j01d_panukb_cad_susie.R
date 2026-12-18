# Run in-sample UKB LD SuSiE-RSS for Pan-UKB CAD_phe411.4.
# Project root: set COMORBIDITY_ROOT to override; default = parent of the 'scripts' folder.
PROJ_ROOT <- Sys.getenv("COMORBIDITY_ROOT", unset = "")
if (!nzchar(PROJ_ROOT)) {
  args <- commandArgs(trailingOnly = FALSE)
  sf <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
  PROJ_ROOT <- if (!is.na(sf) && nzchar(sf)) dirname(dirname(dirname(normalizePath(sf)))) else getwd()
}
PROJ_ROOT <- gsub("\\\\", "/", PROJ_ROOT)
if (dir.exists(file.path(PROJ_ROOT, "Rlib"))) .libPaths(c(file.path(PROJ_ROOT, "Rlib"), .libPaths()))
suppressMessages({ library(data.table); library(susieR) })

IN <- file.path(PROJ_ROOT, "results", "jmg", "panukb_susie_in")
OUT <- file.path(PROJ_ROOT, "results", "jmg")
d <- fread(file.path(IN, "CAD_phe411.4_z.tsv"))
p <- nrow(d)
R <- matrix(readBin(file.path(IN, "CAD_phe411.4_R.f64"), "double", p * p, endian = "little"), p, p)
n <- d$n[1]
kr <- tryCatch(kriging_rss(d$z, R, n = n), error = function(e) NULL)
nout <- if (is.null(kr)) NA_integer_ else sum(kr$conditional_dist$logLR > 2 & abs(kr$conditional_dist$z) > 2)
fit <- susie_rss(z = d$z, R = R, n = n, L = 10, max_iter = 500, estimate_residual_variance = FALSE)
cs <- fit$sets$cs
pip <- fit$pip

out <- rbindlist(lapply(names(cs), function(cn) {
  m <- cs[[cn]]
  top <- m[which.max(pip[m])]
  data.table(
    trait = "CAD_phe411.4_PanUKB_insample", n_variants = p, n = n, kriging_outliers = nout,
    cs = cn, cs_size = length(m), lead_pos37 = d$pos[top], lead_ref = d$ref[top], lead_alt = d$alt[top],
    lead_pip = pip[top], purity_min_r = fit$sets$purity[cn, "min.abs.corr"],
    has_rs3750848_124215315 = 124215315 %in% d$pos[m],
    has_rs2672592_124230750 = 124230750 %in% d$pos[m],
    has_rs4237541_124237947 = 124237947 %in% d$pos[m],
    cs_positions37 = paste(d$pos[m][order(-pip[m])], collapse = ",")
  )
}))
fwrite(out, file.path(OUT, "panukb_cad_insample_susie.tsv"), sep = "\t")
print(out[, .(cs, cs_size, lead_pos37, lead_pip, purity_min_r, kriging_outliers, has_rs2672592_124230750, has_rs4237541_124237947)])
