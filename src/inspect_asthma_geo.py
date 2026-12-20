"""Lista los archivos suplementarios reales de GSE181710 y GSE193816 en NCBI FTP."""

from pathlib import Path
import re
import requests


def list_geo_suppl(geo_id: str) -> None:
    prefix = geo_id[:-3] + "nnn"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{geo_id}/suppl/"
    resp = requests.get(url, timeout=30)
    print(f"\n=== {geo_id} ({resp.status_code}) ===")
    files = re.findall(r'href="([^"]+\.(?:gz|h5ad|csv|tsv|txt|mtx|rds|tar))"', resp.text, re.I)
    for f in files:
        print(" -", f)


if __name__ == "__main__":
    for gid in ("GSE181710", "GSE193816"):
        list_geo_suppl(gid)
