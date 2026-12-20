"""Descarga el binario oficial de AutoDock Vina para Windows desde GitHub Releases."""

from __future__ import annotations

from pathlib import Path
import requests


def download_vina_windows(bin_dir: Path) -> Path:
    bin_dir.mkdir(parents=True, exist_ok=True)
    out_exe = bin_dir / "vina.exe"
    if out_exe.exists() and out_exe.stat().st_size > 100_000:
        print(f"Vina ya existe en {out_exe}")
        return out_exe

    api_url = "https://api.github.com/repos/ccsb-scripps/AutoDock-Vina/releases/latest"
    resp = requests.get(api_url, timeout=30)
    resp.raise_for_status()
    assets = resp.json().get("assets", [])

    win_asset = next(
        (a for a in assets if "win" in a["name"].lower() and a["name"].lower().endswith(".exe")),
        None,
    )
    if win_asset is None:
        raise RuntimeError(f"No se encontró binario .exe de Windows en: {[a['name'] for a in assets]}")

    print(f"Descargando {win_asset['name']}...")
    bin_resp = requests.get(win_asset["browser_download_url"], timeout=120)
    bin_resp.raise_for_status()
    out_exe.write_bytes(bin_resp.content)
    print(f"Guardado en {out_exe} ({out_exe.stat().st_size} bytes)")
    return out_exe


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    download_vina_windows(root / "bin")
