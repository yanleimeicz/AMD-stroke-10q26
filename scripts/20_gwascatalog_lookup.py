"""Look up GWAS Catalog studies/associations via REST API v2 and list summary-statistics FTP files.
Pass --iamdgc52 to write results/revision/mr/input/iamdgc_52_independent_gwascatalog.tsv (GCST003219).
"""
import csv, os, re, sys, time
from pathlib import Path
import requests

ROOT = Path(os.environ.get("COMORBIDITY_ROOT", Path(__file__).resolve().parents[2]))
API_V2 = "https://www.ebi.ac.uk/gwas/rest/api/v2"
FTP = "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
SES = requests.Session()
SES.trust_env = False
w = lambda s: sys.stdout.buffer.write((s + "\n").encode("utf-8"))


def get_json(url, **kw):
    for i in range(6):
        try:
            r = SES.get(url, timeout=120, **kw)
            r.raise_for_status()
            return r.json()
        except Exception:
            time.sleep(5 * (i + 1))
    return {}


def ftp_dir(acc):
    n = int(acc[4:])
    lo = (n - 1) // 1000 * 1000 + 1
    return f"{FTP}/GCST{lo:08d}-GCST{lo + 999:08d}/{acc}/" if n >= 90000000 else f"{FTP}/GCST{lo:06d}-GCST{lo + 999:06d}/{acc}/"


def list_ftp(url):
    try:
        html = SES.get(url, timeout=120).text
        return [h for h in re.findall(r'href="([^"?/][^"]*)"', html)]
    except Exception as e:
        return [f"ERR {e}"]


def fetch_iamdgc52():
    out = ROOT / "results" / "revision" / "mr" / "input" / "iamdgc_52_independent_gwascatalog.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    page = 0
    while True:
        d = get_json(f"{API_V2}/associations", params={"accession_id": "GCST003219", "size": 100, "page": page})
        assocs = d.get("_embedded", {}).get("associations", [])
        if not assocs:
            break
        for a in assocs:
            snps = [x.get("rs_id") for x in (a.get("snp_allele") or []) if x.get("rs_id")]
            snp = ";".join(snps) if snps else ""
            loc = ";".join(a.get("locations") or [])
            genes = ";".join(a.get("mapped_genes") or [])
            pval = a.get("p_value", "")
            or_val = a.get("or_per_copy_num") or a.get("or_value") or ""
            rows.append([snp, loc, genes, pval, or_val])
        pg = d.get("page", {})
        if page + 1 >= pg.get("totalPages", 1):
            break
        page += 1
    with open(out, "w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f, delimiter="\t")
        wr.writerow(["SNP", "location_grch38", "mapped_genes", "p_value", "OR_reported"])
        wr.writerows(rows)
    w(f"Wrote {len(rows)} associations to {out}")


if __name__ == "__main__":
    args = sys.argv[1:]
    if "--iamdgc52" in args:
        fetch_iamdgc52()
        args = [a for a in args if a != "--iamdgc52"]

    for name, pmid in {"WMH (Sargurupremraj 2020)": 32358547, "IAMDGC AMD (Fritsche 2016)": 26691988}.items():
        st = get_json(f"{API_V2}/studies", params={"pubmed_id": pmid, "size": 200}).get("_embedded", {}).get("studies", [])
        w(f"\n=== {name}: {len(st)} studies")
        for s in st:
            w(f"{s['accession_id']} | ss={s.get('full_summary_stats_available')} | {s.get('disease_trait', '')[:60]} | {s.get('initial_sample_size', '')[:100]}")
        time.sleep(1)

    for acc in args:
        u = ftp_dir(acc)
        w(f"\n--- {acc} {u}")
        for f in list_ftp(u):
            w("   " + f)
            if f.endswith("/") and "harmon" in f:
                for g in list_ftp(u + f):
                    w("      " + g)
