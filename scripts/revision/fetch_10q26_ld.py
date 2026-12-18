"""Reproduce the 10q26 pairwise LD tables:
1) results/revision/10q26/ld_ensembl_EUR_FIN_EAS.tsv via Ensembl REST LD API (1000G phase 3 EUR, FIN, EAS)
2) results/revision/10q26/ld_1000G_EUR_r_dprime.tsv via PLINK --r dprime on g1000_eur
"""
import csv, os, subprocess, time
from itertools import combinations
from pathlib import Path
import requests

ROOT = Path(os.environ.get("COMORBIDITY_ROOT", Path(__file__).resolve().parents[2]))
OUT = ROOT / "results" / "revision" / "10q26"
OUT.mkdir(parents=True, exist_ok=True)
TMP = ROOT / "tmp" / "ld_10q26"
TMP.mkdir(parents=True, exist_ok=True)

SNPS_ENS = ["rs3750848", "rs10490924", "rs11200638", "rs2672592", "rs72631113"]
SNPS_PLINK = ["rs61871745", "rs72631113", "rs10490924", "rs36212733", "rs3750848", "rs3750846", "rs11200638", "rs2672592"]
POPS = ("EUR", "FIN", "EAS")

SES = requests.Session()
SES.trust_env = False


def fetch_ensembl_ld():
    rows = []
    for pop in POPS:
        pname = f"1000GENOMES:phase_3:{pop}"
        for s1, s2 in combinations(SNPS_ENS, 2):
            url = f"https://rest.ensembl.org/ld/human/pairwise/{s1}/{s2}?population_name={pname}"
            for i in range(4):
                try:
                    r = SES.get(url, headers={"Content-Type": "application/json"}, timeout=30)
                    r.raise_for_status()
                    d = r.json()
                    if d:
                        rows.append([pop, d[0]["variation1"], d[0]["variation2"], d[0]["r2"], d[0]["d_prime"]])
                    break
                except Exception:
                    time.sleep(2 * (i + 1))
    dest = OUT / "ld_ensembl_EUR_FIN_EAS.tsv"
    with open(dest, "w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f, delimiter="\t")
        wr.writerow(["pop", "snp1", "snp2", "r2", "dprime"])
        wr.writerows(rows)
    print(f"Wrote {len(rows)} rows to {dest}")


def run_plink_ld():
    bfile = ROOT / "data" / "raw" / "ref" / "g1000_eur" / "g1000_eur"
    plink = ROOT / "data" / "raw" / "tools" / "plink" / "plink.exe"
    if not plink.exists():
        plink = Path("plink")
    snplist = TMP / "snps.txt"
    snplist.write_text("\n".join(SNPS_PLINK) + "\n", encoding="utf-8")
    pref = TMP / "plink_ld"
    cmd = [str(plink), "--bfile", str(bfile), "--chr", "10", "--extract", str(snplist),
           "--r", "dprime", "--ld-window-r2", "0", "--ld-window", "99999", "--ld-window-kb", "99999",
           "--allow-no-sex", "--out", str(pref)]
    subprocess.run(cmd, check=True)
    ld_file = Path(str(pref) + ".ld")
    dest = OUT / "ld_1000G_EUR_r_dprime.tsv"
    lines = [ln.split() for ln in ld_file.read_text(encoding="utf-8").splitlines() if ln.strip()]
    with open(dest, "w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f, delimiter="\t")
        for row in lines:
            wr.writerow(row)
    print(f"Wrote {len(lines) - 1} pairs to {dest}")


if __name__ == "__main__":
    fetch_ensembl_ld()
    run_plink_ld()
