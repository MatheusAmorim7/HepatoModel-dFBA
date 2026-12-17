#!/usr/bin/env python3
"""mtime e tamanho dos arquivos das pastas seladas antes das corridas (HC7)."""
import json
from pathlib import Path
HERE = Path(__file__).resolve().parent; NB = HERE.parent; snap = {}
for d in ("lobule_zonation_per_enzyme_2026_12_03", "lobule_zonation_native_2026_11_21", "lobule_hb_flow_correction_2026_12_09", "lobule_hb_rerun_ds_il_nu_2026_12_09",
          "lobule_tumor_network_2026_12_10", "lobule_tumor_t3_2026_12_11", "lobule_tumor_t4_2026_12_11", "lobule_tumor_t5_2026_12_11"):
    for p in sorted((NB / d).rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts: s = p.stat(); snap[str(p.relative_to(NB.parent))] = (s.st_mtime_ns, s.st_size)
json.dump(snap, open(HERE / "sealed_mtimes.json", "w"), indent=0); print(len(snap))
