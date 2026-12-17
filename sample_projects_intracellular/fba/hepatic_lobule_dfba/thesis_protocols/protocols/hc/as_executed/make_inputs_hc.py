#!/usr/bin/env python3
"""Inputs for protocol HC: protocol H (per-enzyme zonation, emergent glucose) repeated on the calibrated model.

Base: notebooks/lobule_hb_flow_correction_2026_12_09/inputs/FEL_U021_hb/control.xml
(ATPM 21.6, Hct 0.421 O2 flow buffer, serial vascular sinusoid 6x8, felig inlets, urea task 0.21, serine free, tumour serine sink as in the base).

Changes per arm, and nothing else:
  * output= and save/<folder> redirected to this folder;
  * case label = arm name;
  * emergent glucose family exactly as in protocol H: per-host glucose bounds [0, 10] (glucose_ub=10), no task_glucose,
    glycogen ceiling = GP profile (glycogen_cap), case glucose_reward=200;
  * PEPCK (r0123), FBP1 (r0487) and G6Pase (r0396) ceilings = kappa * E_s(x) * J / 1000, with E_s(x) = 1 + (1/s - 1) x normalised to mean 1 over hosts.
PAR20_base: exact copy of the base (only output/folder/label redirected, steps=20) for the engine parity check.
"""
import hashlib, json, re, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; NB = HERE.parent; ROOT = NB.parent
PRJ = ROOT / "sample_projects_intracellular/fba/hepatic_lobule_dfba"; CFG = PRJ / "config"
sys.path.insert(0, str(PRJ / "scripts")); import vascular_ref as V
BASE = NB / "lobule_hb_flow_correction_2026_12_09/inputs/FEL_U021_hb/control.xml"
cells = pd.read_csv(CFG / "cells.csv"); vox = (np.floor((cells.y + 500) / 20).astype(int) * 50 + np.floor((cells.x + 500) / 20).astype(int)).values
x = (V.node_map()[vox] % 8 + .5) / 8
J = {"r0123": 1.482, "r0487": 0.856, "r0396": 2.0232727272727}; NOM = 1000.0
def m(s): E = 1 + (1 / s - 1) * x; return E / E.mean()
#            PEPCK, FBP1, G6Pase, glycogen phosphorylase, kappa   (same arms and values as protocol H, plus its three controls)
ARMS = {"C0_uniform_k15": (1, 1, 1, 1, 1.5), "C3_s3_k15": (3, 3, 3, 3, 1.5), "H1_central_k15": (3.2, 2.25, 2.2, 2.25, 1.5),
        "H2_menosDP_k15": (1.7, 1.0, 0.9, 2.0, 1.5), "H3_maisDP_k15": (5.0, 3.5, 3.7, 2.4, 1.5),
        "C3_s3_k10": (3, 3, 3, 3, 1.0), "H4_central_k10": (3.2, 2.25, 2.2, 2.25, 1.0)}
src = BASE.read_text()
PROF = re.compile(r'<profile cell_id="(\d+)" ([^>]*?) />')
profs = PROF.findall(src); assert len(profs) == 3000 and [int(c) for c, _ in profs] == list(range(3000))
base_attr = [dict(re.findall(r'(\w+)="([^"]*)"', a)) for _, a in profs]
assert all(set(a) == {"r0054", "r0353", "r0396", "r0123", "r0487", "task_glucose", "urea_task"} for a in base_attr)
# the calibrated base already carries s=3, kappa=1.5 enzyme ceilings and the s=3 profile on the glucose task / glycogen ceiling
for i, a in enumerate(base_attr):
    for r in J: assert a[r] == repr(float(1.5 * m(3)[i] * J[r] / NOM)), ("base enzyme ceiling is not s=3 kappa=1.5", i, r)
    assert a["task_glucose"] == repr(float(m(3)[i])), ("base glucose task profile is not s=3", i)
OUT = str(HERE / "runs")
def common(t, label, steps=None):
    t, n = re.subn(r'(<finite_resource_control [^>]*?)output="[^"]*"', rf'\1output="{OUT}"', t, count=1); assert n == 1
    t, n = re.subn(r'<folder>[^<]*lobule_assumption_propagation_2026_12_08/runs</folder>', f"<folder>{OUT}</folder>", t); assert n == 1
    case = re.search(r'<case [^>]*>', t).group(0); new = re.sub(r'label="[^"]*"', f'label="{label}"', case, count=1)
    if steps: assert 'steps="400"' in new; new = new.replace('steps="400"', f'steps="{steps}"')
    return t.replace(case, new, 1), new
meta = {}
def write(name, t, info):
    d = HERE / "inputs" / name; d.mkdir(parents=True, exist_ok=True); (d / "control.xml").write_text(t)
    info.update(base=str(BASE.relative_to(ROOT)), sha256=hashlib.sha256(t.encode()).hexdigest()); meta[name] = info
t, case = common(src, "PAR20_base", steps=20)
diff = [(p, q) for p, q in zip(src.split("\n"), t.split("\n")) if p != q]
assert len(src.split("\n")) == len(t.split("\n")) and len(diff) <= 3
write("PAR20_base", t, dict(family="felig_task (base copy)", steps=20, lines_changed=len(diff)))
for name, (sp, sf, sg, sgp, k) in ARMS.items():
    t, case = common(src, name)
    assert "glucose_reward" not in case
    t = t.replace(case, case.replace(' />', ' glucose_reward="200.0" />') if case.endswith(' />') else case.replace('>', ' glucose_reward="200.0">', 1), 1)
    w = {"r0123": m(sp), "r0487": m(sf), "r0396": m(sg)}; gp = m(sgp)
    def prof(mo):
        i = int(mo.group(1)); a = base_attr[i]
        enz = " ".join(f'{r}="{float(k * w[r][i] * J[r] / NOM)!r}"' for r in ("r0396", "r0123", "r0487"))
        return (f'<profile cell_id="{i}" r0054="{a["r0054"]}" r0353="{a["r0353"]}" {enz} glucose_ub="10.0" '
                f'glycogen_cap="{float(gp[i])!r}" urea_task="{a["urea_task"]}" />')
    t, n = PROF.subn(prof, t); assert n == 3000
    if name == "C3_s3_k15":   # same enzyme ceilings as the base; only the glucose family changes
        for (_, a0), (_, a1) in zip(profs, PROF.findall(t)):
            b0, b1 = dict(re.findall(r'(\w+)="([^"]*)"', a0)), dict(re.findall(r'(\w+)="([^"]*)"', a1))
            assert all(b0[r] == b1[r] for r in ("r0054", "r0353", "r0396", "r0123", "r0487", "urea_task")) and b1["glycogen_cap"] == b0["task_glucose"]
    write(name, t, dict(family="emergent (glucose_reward 200, glucose [0,10])", atpm=21.6, dt=0.02, steps=400,
                        s=dict(PEPCK=sp, FBP1=sf, G6Pase=sg, GP=sgp), kappa=k))
(HERE / "inputs/arms.json").write_text(json.dumps(meta, indent=1)); print("ok", list(meta))
