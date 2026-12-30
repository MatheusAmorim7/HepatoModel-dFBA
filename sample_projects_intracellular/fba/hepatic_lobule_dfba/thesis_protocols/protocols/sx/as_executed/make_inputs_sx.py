#!/usr/bin/env python3
"""Entradas do protocolo SX: capacidade de exportacao de serina dos hepatocitos x tamanho do foco.

Bracos (pnh cinetico, 2 celulas/voxel, mesmo centro de foco do T2-T5):
  sx_r075_E100  foco de 75 um,  E = 0,2241        (capacidade do KT)  <- base cinetica do r075, que o T5 nao rodou
  sx_r075_E075  foco de 75 um,  E = 0,75 x 0,2241  (capacidade reduzida em 25%)
  sx_r150_E075  foco de 150 um, E = 0,75 x 0,2241  (par do kin_pnh2_r150 do T5, que e o mesmo com fator 1)

E = 0 nao e usado: no regime felig a serina do plasma e zero, entao desligar a exportacao leva todo o tecido
a zero (pre-voo), um braco degenerado. A reducao parcial e que informa.

Paridade: reconstruir o braco r150 com E = 0,2241 por este caminho tem de reproduzir, caractere a caractere,
o inputs/kin_pnh2_r150/control.xml do T5 (depois de normalizar so os caminhos de pasta). E a prova de que o
construtor nao introduziu nenhuma outra mudanca alem do fator sobre E."""
import json, tempfile
from pathlib import Path
import numpy as np
import build_pnh as B

HERE = Path(__file__).resolve().parent; NB = HERE.parent
T5 = NB / "lobule_tumor_t5_2026_12_11"

x0 = B.base(HERE); F41 = B.focus41(x0)
C = (float(np.mean([v % 50 for v in F41])), float(np.mean([v // 50 for v in F41])))
F150 = B.disk(C, 7.5); assert set(F41) <= set(F150) and (len(F41), len(F150)) == (41, 178)

# --- paridade contra o T5 -----------------------------------------------------------------------
with tempfile.TemporaryDirectory() as td:
    td = Path(td); xp, _ = B.build(HERE, td, F150, 2, 1.0)
    ref = (T5 / "inputs/kin_pnh2_r150/control.xml").read_text()
    ref = ref.replace(str(T5 / "runs"), str(HERE / "runs")).replace(str(T5 / "mcf7_base.lp.txt"), str(HERE / "mcf7_base.lp.txt"))
    ref = ref.replace(str(T5 / "inputs/kin_pnh2_r150"), str(td))
    assert str(T5) not in ref, "sobrou caminho do T5"
    print("paridade r150 E=1 contra T5:", "IDENTICO" if xp == ref else "DIFERENTE")
    if xp != ref:
        import difflib
        d = [l for l in difflib.unified_diff(ref.split(">"), xp.split(">"), n=1, lineterm="")][:40]
        print("\n".join(d)); raise SystemExit("paridade falhou")
    parity_cells = (td / "cells.csv").read_text() == (T5 / "inputs/kin_pnh2_r150/cells.csv").read_text()
    print("paridade cells.csv:", parity_cells); assert parity_cells

# --- bracos -------------------------------------------------------------------------------------
ARMS = {"sx_r075_E100": (F41, 1.0), "sx_r075_E075": (F41, 0.75), "sx_r150_E075": (F150, 0.75)}
meta = {}
for arm, (vox, fator) in ARMS.items():
    d = HERE / "inputs" / arm
    x, m = B.build(HERE, d, vox, 2, fator)
    (d / "control.xml").write_text(x)
    m.update(rotulo="felig_N788", origem="RH/felig_N788_hb", foco="r075" if len(vox) == 41 else "r150", centro_foco=list(C))
    meta[arm] = m
    print(arm, {k: m[k] for k in ("voxels_foco", "hosts", "hosts_excluidos", "exportadores", "E")})
meta["_referencia_T5"] = dict(braco="lobule_tumor_t5_2026_12_11/inputs/kin_pnh2_r150", papel="r150 com E = 0,2241 (ja rodado no T5)", serina41_uM_T5=10.7568)
json.dump(meta, open(HERE / "inputs/arms.json", "w"), indent=1)
