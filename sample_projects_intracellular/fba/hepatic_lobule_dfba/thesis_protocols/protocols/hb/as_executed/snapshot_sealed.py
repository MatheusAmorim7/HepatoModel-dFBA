#!/usr/bin/env python3
"""Fotografa (mtime_ns, tamanho) de todos os arquivos das pastas seladas de origem (DS, IL, NU) ANTES das corridas. RH7 compara depois."""
import json
from pathlib import Path
HERE = Path(__file__).resolve().parent; NB = HERE.parent; ROOT = NB.parent
snap = {}
for d in ("lobule_diet_serine_regime_2026_12_07", "lobule_local_induction_2026_12_08", "lobule_nitrogen_urea_pair_2026_12_08"):
    for p in sorted((NB / d).rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts: s = p.stat(); snap[str(p.relative_to(ROOT))] = (s.st_mtime_ns, s.st_size)
json.dump(snap, open(HERE / "sealed_mtimes.json", "w"), indent=0); print(len(snap), "arquivos")
