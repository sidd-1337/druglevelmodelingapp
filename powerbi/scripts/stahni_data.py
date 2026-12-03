"""Stáhne otevřená data SÚKL potřebná pro ukázku do powerbi/data/raw.

Zdroj: https://opendata.sukl.gov.cz (podmínky užití: volné užití s uvedením zdroje).
Skript nic nemění, jen stahuje a rozbaluje. Již stažené soubory přeskočí.
"""
from __future__ import annotations

import sys
import urllib.request
import zipfile
from pathlib import Path

BASE = "https://opendata.sukl.gov.cz/soubory"
RAW = Path(__file__).resolve().parents[1] / "data" / "raw"

# Snímek DLP a rozsah LEK-13 jsou zafixované, aby byla čísla v dokumentaci reprodukovatelná.
DLP_SNIMEK = "20261127"
LEK13_ROCNI = [2021, 2022, 2023, 2024, 2025]
LEK13_MESICNI_2026 = range(1, 11)  # leden až říjen 2026

SOUBORY: list[tuple[str, str]] = [
    (f"{BASE}/SOD{DLP_SNIMEK}/DLP{DLP_SNIMEK}.zip", "dlp/DLP.zip"),
    (f"{BASE}/MR/mr.zip", "mr/mr.zip"),
]
SOUBORY += [(f"{BASE}/LEK13/LEK13_{r}/LEK13_{r}.zip", f"lek13/LEK13_{r}.zip") for r in LEK13_ROCNI]
SOUBORY += [
    (f"{BASE}/LEK13/LEK13_2026/LEK13_2026{m:02d}v01.csv", f"lek13/LEK13_2026{m:02d}.csv")
    for m in LEK13_MESICNI_2026
]


def stahni(url: str, cil: Path) -> None:
    if cil.exists() and cil.stat().st_size > 0:
        print(f"  už existuje: {cil.name}")
        return
    cil.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
    with urllib.request.urlopen(req, timeout=120) as resp, open(cil, "wb") as f:
        while blok := resp.read(1 << 20):
            f.write(blok)
    print(f"  staženo: {cil.name} ({cil.stat().st_size / 1e6:.1f} MB)")


def main() -> int:
    for url, rel in SOUBORY:
        cil = RAW / rel
        stahni(url, cil)
        if cil.suffix == ".zip":
            with zipfile.ZipFile(cil) as z:
                z.extractall(cil.parent)
    print("Hotovo:", RAW)
    return 0


if __name__ == "__main__":
    sys.exit(main())
