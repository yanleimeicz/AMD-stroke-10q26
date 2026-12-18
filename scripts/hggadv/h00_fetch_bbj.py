"""Fetch BioBank Japan (pheweb.jp, GRCh37) 10q26 regional summary statistics for CAD, MI, and IS.
Writes: <COMORBIDITY_ROOT>/derived/hggadv/bbj_{CAD,MI,IS}_b37.json
"""
import json, os, time
from pathlib import Path
from urllib.parse import quote
import requests

ROOT = Path(os.environ.get("COMORBIDITY_ROOT", Path(__file__).resolve().parents[2]))
OUT = ROOT / "derived" / "hggadv"
OUT.mkdir(parents=True, exist_ok=True)

PHENOS = ("CAD", "MI", "IS")
FILT = quote("chromosome in  '10' and position ge 124150000 and position le 124300000", safe="")
SES = requests.Session()
SES.trust_env = False


def fetch_pheno(ph: str) -> None:
    url = f"https://pheweb.jp/api/region/{ph}/lz-results/?filter={FILT}"
    for i in range(5):
        try:
            r = SES.get(url, timeout=60)
            r.raise_for_status()
            data = r.json()
            assert "data" in data and len(data["data"].get("rsid", [])) > 0, f"Empty response for {ph}"
            dest = OUT / f"bbj_{ph}_b37.json"
            dest.write_bytes(r.content)
            print(f"Saved {dest} ({len(data['data']['rsid'])} variants)")
            return
        except Exception as exc:
            print(f"Retry {ph} ({i + 1}/5): {exc}")
            time.sleep(3 * (i + 1))
    raise RuntimeError(f"Failed to fetch BBJ {ph} from {url}")


if __name__ == "__main__":
    for ph in PHENOS:
        fetch_pheno(ph)
