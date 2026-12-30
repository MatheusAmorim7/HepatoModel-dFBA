#!/usr/bin/env python3
"""Entradas do protocolo PF: posicao do foco no eixo porto-central.

O lobulo do modelo e radial: o segmento 0 (periportal, entrada do sangue) ocupa a borda da malha e o
segmento 7 (pericentral) o centro. Os dois bracos poem o MESMO foco (disco de raio 3,5 voxels = 70 um,
40 voxels, 2 celulas/voxel, lei cinetica, hepatocitos do foco nao criados) em duas posicoes do mesmo raio
geometrico (y = 24,5), para que a diferenca seja a posicao no eixo e nao o tamanho nem a densidade:

  pf_pp_r075  centro (8,0; 24,5)   segmentos 1-3   periportal
  pf_pc_r075  centro (21,0; 24,5)  segmentos 5-7   pericentral

Observacao de desenho, declarada: perto da veia central os 6 setores do sinusoide convergem, entao o foco
pericentral ocupa tres setores (2, 3 e 4) enquanto o periportal cabe dentro de um so (setor 3). Isso e
geometria do lobulo, nao escolha do braco, e esta registrado como confundidor conhecido.
O construtor build_pnh.py e o mesmo do SX, validado por paridade caractere a caractere contra o T5."""
import json
from pathlib import Path
import numpy as np
import build_pnh as B

HERE = Path(__file__).resolve().parent; NB = HERE.parent
NPZ = NB / "paper_ric_sysbiorio_2026_12_14/campos_figuras.npz"

x0 = B.base(HERE)
import xml.etree.ElementTree as ET
nm = np.array([int(float(v)) for v in ET.fromstring(x0).find("finite_resource_control/vascular/node_map").text.split()])
seg, sect = nm % 8, nm // 8
z = np.load(NPZ, allow_pickle=True); ser0 = z["sem_tumor__ser"]            # serina basal, corrida sem tumor do RH
assert (z["node_map"] == nm).all(), "node_map do npz difere do control.xml"

ARMS = {"pf_pp_r075": (8.0, 24.5), "pf_pc_r075": (21.0, 24.5)}
meta = {}
for arm, c in ARMS.items():
    vox = B.disk(c, 3.5); assert len(vox) == 40
    d = HERE / "inputs" / arm
    x, m = B.build(HERE, d, vox, 2, 1.0)
    (d / "control.xml").write_text(x)
    m.update(rotulo="felig_N788", origem="RH/felig_N788_hb", foco="r075", centro_foco=list(c), voxels=vox,
             segmentos=np.bincount(seg[vox], minlength=8).tolist(), setores=np.bincount(sect[vox], minlength=6).tolist(),
             raio_medio_voxels=float(np.hypot(np.array(vox) % 50 - 24.5, np.array(vox) // 50 - 24.5).mean()),
             serina_basal_sem_tumor_uM=float(ser0[vox].mean()))
    meta[arm] = m
    print(arm, "voxels", len(vox), "hosts_excl", m["hosts_excluidos"], "exportadores restantes", m["exportadores"],
          "segmentos", m["segmentos"], "setores", m["setores"], "serina basal %.2f uM" % m["serina_basal_sem_tumor_uM"])

# exportadores perdidos em cada posicao (os hosts do foco que tinham tarefa de serina no RH)
import re
hv = np.array([int(v) for _, v in re.findall(r'<cell id="(\d+)" voxel="(\d+)">', x0)])
exp0 = np.array([float(v) > 0 for _, v in re.findall(r'<profile cell_id="(\d+)"[^>]*serine_task="([^"]+)"', x0)])
assert len(hv) == len(exp0) == 3000 and exp0.sum() == 788
for arm, c in ARMS.items():
    drop = np.isin(hv, B.disk(c, 3.5))
    meta[arm]["exportadores_excluidos"] = int(exp0[drop].sum())
    print(arm, "exportadores nao criados:", meta[arm]["exportadores_excluidos"], "de", int(drop.sum()), "hosts do foco")
json.dump(meta, open(HERE / "inputs/arms.json", "w"), indent=1)
