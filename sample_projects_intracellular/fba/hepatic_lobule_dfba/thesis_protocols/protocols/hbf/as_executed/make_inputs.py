#!/usr/bin/env python3
"""Entradas HB: copia exata dos control.xml de NH/AP/KT acrescentando SO o atributo o2_buffer_flow ao <case> (e, nas
corridas de paridade, steps=20). Hct: ELSA-Brasil (Almeida et al., Sao Paulo Med J 2026, PMC13200561), adultos,
mediana 42,1%, intervalo de referencia 36-48,5%. Escreve inputs/<braco>/control.xml e inputs/arms.json."""
import json, re
from pathlib import Path
HERE = Path(__file__).resolve().parent; NB = HERE.parent
C_DISS = 0.07868600494305554; HB_S = 8.9 * 0.95; BETA = 107.45239901452385
def beta_flow(hct): return (C_DISS + HB_S / (1 - hct)) / C_DISS - 1
assert abs((C_DISS + HB_S) / C_DISS - 1 - BETA) < 1e-9          # o beta atual e exatamente a formula sem Hct
NH, AP, KT = "lobule_nitrogen_high_urea_2026_12_08", "lobule_assumption_propagation_2026_12_08", "lobule_serine_kinetic_exchange_2026_12_08"
SRC = {**{a: NH for a in ["U045_on", "U060_on", "U060_off", "U080_on", "U100_on", "U100_off"]}, "FEL_U021": AP, "VDP_U021": AP, "S_Ex": KT}
ARMS = {f"{a}_hb": (a, 0.421, None) for a in SRC}
ARMS.update({"U060_on_hb036": ("U060_on", 0.36, None), "U060_on_hb0485": ("U060_on", 0.485, None),
             "PAR20NH_hb_default": ("U045_on", None, 20), "PAR20_hb_default": ("FEL_U021", None, 20), "PAR20_hb_equal": ("FEL_U021", "equal", 20)})
meta = {}
for name, (a, hct, steps) in ARMS.items():
    src = NB / SRC[a] / "inputs" / a / "control.xml"; x = src.read_text(); case = re.search(r'<case [^>]*>', x).group(0)
    assert f'o2_buffer="{BETA!r}"' in case or 'o2_buffer="107.45239901452385"' in case, (a, case)
    new = case
    if steps: assert 'steps="400"' in new; new = new.replace('steps="400"', f'steps="{steps}"')
    bf = BETA if hct == "equal" else (beta_flow(hct) if hct is not None else None)
    if bf is not None: new = new.replace(' />', f' o2_buffer_flow="{bf!r}" />') if new.endswith(' />') else new.replace('>', f' o2_buffer_flow="{bf!r}">', 1)
    y = x.replace(case, new, 1)
    diff = [(p, q) for p, q in zip(x.split("\n"), y.split("\n")) if p != q]
    assert len(diff) <= 1 and len(x.split("\n")) == len(y.split("\n"))
    d = HERE / "inputs" / name; d.mkdir(parents=True, exist_ok=True); (d / "control.xml").write_text(y)
    meta[name] = dict(origem=str(src.relative_to(NB.parent)), rotulo=a, Hct=hct, o2_buffer_flow=bf, steps=steps or 400, linhas_alteradas=len(diff),
                      fator_entrega_Hb=(None if bf is None else (1 + bf) / (1 + BETA)))
json.dump(meta, open(HERE / "inputs" / "arms.json", "w"), indent=1)
for k, v in meta.items(): print(k, v["rotulo"], v["Hct"], v["o2_buffer_flow"], v["fator_entrega_Hb"], v["linhas_alteradas"])
