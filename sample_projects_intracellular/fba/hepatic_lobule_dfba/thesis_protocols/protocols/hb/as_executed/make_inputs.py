#!/usr/bin/env python3
"""Entradas RH: copia exata dos control.xml de DS/IL/NU acrescentando o atributo o2_buffer_flow ao <case> e redirecionando
os caminhos de saida (output= e <folder>) para runs/ desta pasta
(Hct 0,421, ELSA-Brasil PMC13200561; mesma formula do protocolo HB). Paridade: sem o atributo e steps=20.
Escreve inputs/<braco>/control.xml e inputs/arms.json."""
import json, re
from pathlib import Path
HERE = Path(__file__).resolve().parent; NB = HERE.parent
C_DISS = 0.07868600494305554; HB_S = 8.9 * 0.95; BETA = 107.45239901452385
def beta_flow(hct): return (C_DISS + HB_S / (1 - hct)) / C_DISS - 1
BF = beta_flow(0.421); assert abs(BF - 185.58272714080113) < 1e-9
DS, IL, NU = "lobule_diet_serine_regime_2026_12_07", "lobule_local_induction_2026_12_08", "lobule_nitrogen_urea_pair_2026_12_08"
SRC = {"D98_E0": DS, "D98_Ec": DS, "D15_E0": DS, "D15_Ec": DS, "N788_q05": IL, "felig_N788": NU, "vdPhi_N788": NU}
ARMS = {f"{a}_hb": (a, BF, None) for a in SRC}
ARMS.update({"PAR20DS_default": ("D15_Ec", None, 20), "PAR20NU_default": ("felig_N788", None, 20)})
meta = {}
for name, (a, bf, steps) in ARMS.items():
    src = NB / SRC[a] / "inputs" / a / "control.xml"; x = src.read_text(); case = re.search(r'<case [^>]*>', x).group(0)
    assert f'label="{a}"' in case and 'o2_buffer="107.45239901452385"' in case and "o2_buffer_flow" not in case, (a, case)
    new = case
    if steps: assert 'steps="400"' in new; new = new.replace('steps="400"', f'steps="{steps}"')
    if bf is not None: assert new.endswith(' />'); new = new.replace(' />', f' o2_buffer_flow="{bf!r}" />')
    y = x.replace(case, new, 1)
    # o atributo output do <finite_resource_control> (mesma linha) apontava para runs/ da pasta selada de origem; no HB isso
    # regravou cells.csv/rules.txt (conteudo identico) em NH/AP/KT. Aqui ele e redirecionado para runs/ desta pasta.
    o_old = f'output="{NB / SRC[a] / "runs"}"'; o_new = f'output="{HERE / "runs"}"'
    assert y.count(o_old) == 1; y = y.replace(o_old, o_new)
    f_old = f'<folder>{NB / SRC[a] / "runs"}</folder>'; f_new = f'<folder>{HERE / "runs"}</folder>'   # pasta de saida do PhysiCell
    assert y.count(f_old) == 1; y = y.replace(f_old, f_new)
    diff = [(p, q) for p, q in zip(x.split("\n"), y.split("\n")) if p != q]
    assert len(diff) == 2 and len(x.split("\n")) == len(y.split("\n"))          # linha do <case> + linha do <folder>
    assert sum(p.strip() == f_old for p, _ in diff) == 1
    assert str(NB / SRC[a]) not in y
    d = HERE / "inputs" / name; d.mkdir(parents=True, exist_ok=True); (d / "control.xml").write_text(y)
    meta[name] = dict(origem=str(src.relative_to(NB.parent)), protocolo=SRC[a], rotulo=a, o2_buffer_flow=bf, steps=steps or 400,
                      linhas_alteradas=len(diff), fator_entrega_Hb=(None if bf is None else (1 + bf) / (1 + BETA)))
json.dump(meta, open(HERE / "inputs" / "arms.json", "w"), indent=1)
for k, v in meta.items(): print(k, v["rotulo"], v["o2_buffer_flow"], v["fator_entrega_Hb"], v["steps"], v["linhas_alteradas"])
