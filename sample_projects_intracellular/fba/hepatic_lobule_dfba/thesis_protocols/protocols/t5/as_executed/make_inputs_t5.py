#!/usr/bin/env python3
"""Entradas T5: o fatorial 2x2 do T4 em r150 com a troca de serina dos hosts pela lei cinetica do KT
(J = E - P*C, recalculada a cada passo), no lugar da tarefa fixa do RH. Edicoes de texto afirmadas:
(1) campo serina uptake="false" -> "true" (como no KT); (2) serine_task REMOVIDO de todos os perfis;
(3) bloco <kinetic_exchange field="serine" E_default="0.0" P_default="0.82629"> com E = valor exato da tarefa
fixa (0.2241) nos hosts que a tinham (os mesmos exportadores), P = 0.82629 (KT) em todos.
Nada mais muda (dt 0,02, 600 passos, tumor no passo 200, motor native_t3)."""
import json, re, shutil
from pathlib import Path
HERE = Path(__file__).resolve().parent; NB = HERE.parent; T5s = str(HERE)
T2, T3, T4 = NB / "lobule_tumor_network_2026_12_10", NB / "lobule_tumor_t3_2026_12_11", NB / "lobule_tumor_t4_2026_12_11"
P = "0.82629"
ARMS = {"kin_perf2_r150": (T2, "fel_perf_r150", 2), "kin_perf4_r150": (T4, "fel_perf4_r150", 4),
        "kin_pnh2_r150": (T4, "fel_pnh2_r150", 2), "kin_pnh4_r150": (T3, "fel_pnh_r150", 4)}
meta = {}
for arm, (D, src, ncell) in ARMS.items():
    Ds = str(D); s = (D / "inputs" / src / "control.xml").read_text(); d = HERE / "inputs" / arm; d.mkdir(parents=True, exist_ok=True)
    if (D / "inputs" / src / "cells.csv").exists():
        shutil.copyfile(D / "inputs" / src / "cells.csv", d / "cells.csv")
        assert s.count(f"{Ds}/inputs/{src}<") == 1; s = s.replace(f"{Ds}/inputs/{src}<", f"{T5s}/inputs/{arm}<")
    s = s.replace(Ds + "/", T5s + "/"); assert all(str(x) not in s for x in (T2, T3, T4))
    sf = '<field name="serine" reaction="EX_HC00068_s" C="3" N="1" uptake="false" />'; assert s.count(sf) == 1
    s = s.replace(sf, sf.replace('uptake="false"', 'uptake="true"'))
    prof = re.findall(r'<profile cell_id="(\d+)"[^>]*serine_task="([^"]+)"[^>]*/>', s); nprof = len(re.findall(r'<profile ', s)); assert len(prof) == nprof
    ids = [int(c) for c, _ in prof]; assert ids == list(range(nprof))
    exp = [(int(c), v) for c, v in prof if float(v) > 0]; assert set(v for _, v in exp) == {"0.22409999999999997"} and all(float(v) == 0 for _, v in prof if float(v) <= 0)
    s, n = re.subn(r' serine_task="[^"]+"', "", s); assert n == nprof and "serine_task" not in s
    blk = f'<kinetic_exchange field="serine" E_default="0.0" P_default="{P}">' + "".join(f'<host id="{c}" E="{v}" P="{P}" />' for c, v in exp) + "</kinetic_exchange>"
    assert s.count("</finite_resource_control>") == 1 and "kinetic_exchange" not in s; s = s.replace("</finite_resource_control>", blk + "</finite_resource_control>")
    tn = re.search(r'<tumor_network [^>]*>(.*?)</tumor_network>', s, re.S).group(1); assert set(re.findall(r'cells="([^"]+)"', tn)) == {str(ncell)}
    assert "o2_forced" not in s and 'steps="600"' in s and 'start_step="200"' in s and 'dt="0.02"' in s
    (d / "control.xml").write_text(s)
    meta[arm] = dict(origem=f"{D.name}/{src}", rotulo="felig_N788", hosts=nprof, exportadores=len(exp), E=0.2241, P=float(P), celulas_por_voxel=ncell,
                     hepatocitos_no_foco="perf" in arm)
    print(arm, "hosts", nprof, "exportadores", len(exp), "cells", ncell)
json.dump(meta, open(HERE / "inputs/arms.json", "w"), indent=1)
