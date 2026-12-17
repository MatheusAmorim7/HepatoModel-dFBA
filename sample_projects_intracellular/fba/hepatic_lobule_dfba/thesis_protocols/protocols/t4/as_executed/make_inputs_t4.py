#!/usr/bin/env python3
"""Entradas T4 (fatorial 2x2 hepatocitos-no-foco x celulas tumorais/voxel), por edicoes de texto afirmadas.
fel_pnh2_*: T3 fel_pnh_* (vaso, sem hepatocitos no foco) com 2 celulas/voxel em vez de 4.
fel_perf4_*: T2 fel_perf_* (vaso, com hepatocitos) com 4 celulas/voxel em vez de 2 (contrafactual: phi total > 1, declarado).
Nada mais muda (dt 0,02, 600 passos, tumor no passo 200, mesmo motor native_t3 sem O2 forcado)."""
import json, re, shutil
from pathlib import Path
HERE = Path(__file__).resolve().parent; NB = HERE.parent
T2, T3 = NB / "lobule_tumor_network_2026_12_10", NB / "lobule_tumor_t3_2026_12_11"; T4s = str(HERE)
M2, M3 = json.load(open(T2 / "inputs/arms.json")), json.load(open(T3 / "inputs/arms.json"))
ARMS = {"fel_pnh2_r075": (T3, "fel_pnh_r075", "4", "2"), "fel_pnh2_r150": (T3, "fel_pnh_r150", "4", "2"),
        "fel_perf4_r075": (T2, "fel_perf_r075", "2", "4"), "fel_perf4_r150": (T2, "fel_perf_r150", "2", "4")}
meta = {}
for arm, (D, src, old, new) in ARMS.items():
    Ds = str(D); s = (D / "inputs" / src / "control.xml").read_text(); d = HERE / "inputs" / arm; d.mkdir(parents=True, exist_ok=True)
    if (D / "inputs" / src / "cells.csv").exists():
        shutil.copyfile(D / "inputs" / src / "cells.csv", d / "cells.csv")
        assert s.count(f"{Ds}/inputs/{src}<") == 1; s = s.replace(f"{Ds}/inputs/{src}<", f"{T4s}/inputs/{arm}<")
    s = s.replace(Ds + "/", T4s + "/"); assert Ds not in s and str(T2) not in s and str(T3) not in s
    tn = re.search(r'<tumor_network [^>]*>(.*?)</tumor_network>', s, re.S); body = tn.group(1)
    nv = len(re.findall(r'<voxel id="\d+"', body)); assert body.count(f'cells="{old}"') == nv == s.count('cells="')
    s = s.replace(tn.group(0), tn.group(0).replace(f'cells="{old}"', f'cells="{new}"'))
    assert "o2_forced" not in s and 'steps="600"' in s and 'start_step="200"' in s and 'dt="0.02"' in s
    (d / "control.xml").write_text(s)
    m = dict((M3 if D == T3 else M2)[src]); m.update(origem=f"{D.name}/{src}", celulas_por_voxel=int(new)); meta[arm] = m
    print(arm, "voxels", nv, "cells", old, "->", new, "rotulo", m["rotulo"])
json.dump(meta, open(HERE / "inputs/arms.json", "w"), indent=1)
