"""Extract Pan-UKB CAD_phe411.4 SuSiE input with UKB British in-sample LD (same pipeline as panukb_02_analysis.py)
and check 3-SNP / 2-SNP conditional z-scores for rs4237541 vs rs2672592 in EyeGEx and Aragam 2022 CAD.
"""
import gzip
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse, stats

P = Path(os.environ.get("COMORBIDITY_ROOT") or Path(__file__).resolve().parents[2])
D_PU = P / "derived" / "panukb"
OUT = P / "results" / "jmg"
OUT.mkdir(parents=True, exist_ok=True)
IN_DIR = OUT / "panukb_susie_in"
IN_DIR.mkdir(parents=True, exist_ok=True)

# 1. Load UKB British in-sample LD (PolyFun format)
ldv = pd.read_csv(D_PU / "ld" / "chr10_123000001_126000001.gz", sep=r"\s+")
ldv.columns = [c.lower() for c in ldv.columns]
M = sparse.load_npz(D_PU / "ld" / "chr10_123000001_126000001.npz").tocsr()

posmap = {}
for i, (pos, a1, a2) in enumerate(zip(ldv.position, ldv.allele1, ldv.allele2)):
    posmap.setdefault(int(pos), []).append((i, a1, a2))

def ld_index(pos, ref, alt):
    for i, a1, a2 in posmap.get(int(pos), []):
        if a1 == ref and a2 == alt:
            return i, 1
        if a1 == alt and a2 == ref:
            return i, -1
    return None, 0

def Rsub(idx):
    A = M[idx][:, idx].toarray()
    A = A + A.T
    np.fill_diagonal(A, 1.0)
    return A

# Build Pan-UKB CAD_phe411.4 SuSiE input (GRCh37 124.0-124.45 Mb, matching panukb_02_analysis.py)
d = pd.read_csv(D_PU / "region_CAD_phe411.4.tsv", sep="\t", dtype={"chr": str})
d = d[d.beta_EUR.notna() & d.se_EUR.notna()].copy()
d["z"] = d.beta_EUR / d.se_EUR
d["af_EUR"] = d.af_controls_EUR
d = d[(d.pos >= 124_000_000) & (d.pos <= 124_450_000) & (d.af_EUR.between(0.005, 0.995))].copy()
d = d[d.low_confidence_EUR.astype(str) != "True"].copy()
ix = [ld_index(p, r, a) for p, r, a in zip(d.pos, d.ref, d.alt)]
d["ld_i"] = [i for i, _ in ix]
d["ld_s"] = [s for _, s in ix]
d = d[d.ld_i.notna()].drop_duplicates("ld_i").sort_values("pos")
idx = d.ld_i.astype(int).tolist()
sg = d.ld_s.values.astype(float)
Rm = Rsub(idx) * np.outer(sg, sg)
n_cad = 23888 + 382052
d[["pos", "ref", "alt", "af_EUR", "beta_EUR", "se_EUR", "z"]].assign(n=n_cad).to_csv(IN_DIR / "CAD_phe411.4_z.tsv", sep="\t", index=False)
Rm.astype("<f8").tofile(IN_DIR / "CAD_phe411.4_R.f64")
print(f"Pan-UKB CAD_phe411.4 SuSiE input: {len(d)} variants, n={n_cad}")

# 2. Check UKB in-sample LD r between rs3750848 (124215315), rs2672592 (124230750), rs4237541 (124237947)
key_pos = {"rs3750848": (124215315, "G"), "rs2672592": (124230750, "T"), "rs4237541": (124237947, "C")}
d_all = pd.read_csv(D_PU / "region_CAD_phe411.4.tsv", sep="\t", dtype={"chr": str})
ukb_idx, ukb_sg = {}, {}
for rs, (pos, ea_target) in key_pos.items():
    row = d_all[d_all.pos == pos].iloc[0]
    i, s_ld = ld_index(pos, row.ref, row.alt)
    s_ea = 1 if row.alt == ea_target else -1
    ukb_idx[rs] = i
    ukb_sg[rs] = s_ld * s_ea

R_ukb3 = Rsub([ukb_idx["rs3750848"], ukb_idx["rs2672592"], ukb_idx["rs4237541"]])
svec = np.array([ukb_sg["rs3750848"], ukb_sg["rs2672592"], ukb_sg["rs4237541"]])
R_ukb3 = R_ukb3 * np.outer(svec, svec)
print("UKB in-sample r matrix (rs3750848-G, rs2672592-T, rs4237541-C):")
print(np.round(R_ukb3, 4))

# 1000G EUR r(rs2672592-T, rs4237541-C) from susie10.ld
s10_snps = pd.read_csv(P / "derived" / "tissue_eqtl" / "cojo" / "susie10.snps", header=None)[0].tolist()
bim = pd.read_csv(P / "data" / "raw" / "ref" / "g1000_eur" / "g1000_eur.bim", sep=r"\s+", header=None, names=["chr","SNP","cm","pos37","A1","A2"])
b10 = bim[bim.SNP.isin(s10_snps)].sort_values("pos37").reset_index(drop=True)
R10 = np.loadtxt(P / "derived" / "tissue_eqtl" / "cojo" / "susie10.ld")
i267 = b10.index[b10.SNP == "rs2672592"][0]
i423 = b10.index[b10.SNP == "rs4237541"][0]
a1_267, a1_423 = b10.loc[i267, "A1"], b10.loc[i423, "A1"]
r_TC = R10[i267, i423] * (1 if a1_267 == "T" else -1) * (1 if a1_423 == "C" else -1)
print(f"1000G EUR r(rs2672592-T, rs4237541-C) = {r_TC:.4f}, r2 = {r_TC**2:.4f} (A1: {a1_267}, {a1_423})")

# Check EyeGEx HTRA1 at rs2672592 and rs4237541
with gzip.open(P / "data" / "raw" / "eqtl" / "eyegex" / "retina_nominal_chr10.txt.gz", "rt") as f:
    hdr = f.readline().strip().split()
    ey = [ln.strip().split() for ln in f if "ENSG00000166033" in ln and ("rs2672592:" in ln or "rs4237541:" in ln)]
ey_df = pd.DataFrame(ey, columns=hdr)

def cond_z(za, zb, r):
    zc = (za - r * zb) / np.sqrt(1 - r**2)
    return zc, 2 * stats.norm.sf(abs(zc))

z_ey = {}
for _, row in ey_df.iterrows():
    rs = row.V8.split(":")[0]
    z_val = np.sign(float(row.V13)) * stats.norm.isf(float(row.V12) / 2)
    target = "T" if rs == "rs2672592" else "C"
    z_ey[rs] = z_val * (1 if row.Effect_allele == target else -1)

zc_ey, pc_ey = cond_z(z_ey["rs2672592"], z_ey["rs4237541"], r_TC)
print(f"EyeGEx HTRA1: z(rs2672592-T)={z_ey['rs2672592']:.3f}, z(rs4237541-C)={z_ey['rs4237541']:.3f} -> z(rs2672592 | rs4237541)={zc_ey:.3f}, P={pc_ey:.4f}")

# Aragam 2022 CAD
ar_pre = P / "tmp" / "aragam_10q26.tsv"
ar_path = ar_pre if ar_pre.exists() else P / "derived" / "story" / "GCST90132314.h.tsv.gz"
ar = pd.read_csv(ar_path, sep="\t")
ar = ar[ar.rsid.isin(["rs2672592", "rs4237541"])]
z_ar = {}
for rs, target in [("rs2672592", "T"), ("rs4237541", "C")]:
    row = ar[ar.rsid == rs].iloc[0]
    z_ar[rs] = (1 if row.effect_allele == target else -1) * (row.beta / row.standard_error)
zc_ar, pc_ar = cond_z(z_ar["rs2672592"], z_ar["rs4237541"], r_TC)
print(f"Aragam CAD: z(rs2672592-T)={z_ar['rs2672592']:.3f}, z(rs4237541-C)={z_ar['rs4237541']:.3f} -> z(rs2672592 | rs4237541)={zc_ar:.3f}, P={pc_ar:.2e}")
