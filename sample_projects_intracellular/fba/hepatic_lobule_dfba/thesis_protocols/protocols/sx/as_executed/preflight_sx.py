#!/usr/bin/env python3
"""Pre-voo SX: replica offline do campo serina (a mesma do T4/T5, validada a 1e-13) com a lei cinetica
J = E - P*C por host e o tumor no teto MCF7 x C/(K+C) limitado pelo estoque. Serve para FIXAR as previsoes
antes de rodar o motor; nao substitui a corrida (o LP conjunto nao entra aqui).

Medida primaria: media da serina nos voxels DO PROPRIO foco do braco, ultimo passo, em uM.
Medida secundaria: media nos 41 voxels centrais fixos (F41), a mesma do T4/T5, para continuidade."""
import json, re, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; NB5 = HERE.parent / "lobule_tumor_t5_2026_12_11"; sys.path.insert(0, str(HERE))
from replica import read_case, Transport, K, VOX
from tumor_offline import NET, KSER, GDW
LBSER = -NET["lb"][NET["ids"].index("R_EX_ser_L_e")]
META = {k: v for k, v in json.load(open(HERE / "inputs/arms.json")).items() if not k.startswith("_")}


def leia(arm):
    t = Path(arm).read_text() if str(arm).endswith(".xml") else (HERE / "inputs" / arm / "control.xml").read_text()
    hv = np.array([int(v) for _, v in re.findall(r'<cell id="(\d+)" voxel="(\d+)">', t)])
    kb = re.search(r'<kinetic_exchange [^>]*E_default="([^"]+)" P_default="([^"]+)">(.*?)</kinetic_exchange>', t, re.S)
    E = np.full(len(hv), float(kb.group(1))); P = np.full(len(hv), float(kb.group(2)))
    for c, e, p in re.findall(r'<host id="(\d+)" E="([^"]+)" P="([^"]+)" />', kb.group(3)):
        E[int(c)] = float(e); P[int(c)] = float(p)
    b = re.search(r'<tumor_network [^>]*>(.*?)</tumor_network>', t, re.S).group(1)
    tv = np.array([int(v) for v in re.findall(r'<voxel id="(\d+)"', b)])
    tc = np.array([float(c) for c in re.findall(r'<voxel id="\d+" cells="([^"]+)"', b)])
    return hv, E, P, tv, tc


def simula(arm, Efator=None, start=200):
    xml = Path(arm) if str(arm).endswith(".xml") else HERE / "inputs" / arm / "control.xml"; case = read_case(xml); f = case["fields"].index("serine"); dt = case["dt"]
    hv, E, P, tv, tc = leia(arm)
    if Efator is not None: E = E * Efator
    T = Transport(dt, case["ge"], case["gw"], case["plasma"], case["Vb"], case["node_map"])
    Cin = case["inlets"].get("serine", 0.0); q = case["init"][:, f].copy(); b = np.full(K, Cin)
    for step in range(case["steps"]):
        c, b = T.advance(q / VOX, b, Cin); avail = c * VOX; nxt = avail.copy()
        if step >= start:
            C = avail[tv] / VOX; per = tc * GDW * dt / 60; u = per * LBSER * C / (KSER + C)
            res = np.where(avail[tv] > 0, np.minimum(1e-12, avail[tv] * .5), 0)
            u = np.minimum(u, np.maximum(0, avail[tv] - res)); nxt[tv] -= u
        J = E - P * avail[hv] / VOX
        np.add.at(nxt, hv, J * .12 * dt / 60)
        assert (nxt >= -1e-15).all(), "estoque negativo na replica"
        q = nxt
    return avail, tv, J, E


uM = lambda a, v: float(1e3 * a[v].mean() / VOX)
F41 = sorted(int(v) for v in re.findall(r'<voxel id="(\d+)"', re.search(
    r'<tumor_network [^>]*>(.*?)</tumor_network>', (HERE / "inputs/sx_r075_E100/control.xml").read_text(), re.S).group(1)))
out = dict(previsao={}, extra={})
for arm in META:
    av, tv, J, E = simula(arm)
    out["previsao"][arm] = dict(serina_foco_uM=uM(av, tv), serina_F41_uM=uM(av, F41), voxels_foco=len(tv),
                                J_export_media=float(J[E > 0].mean()) if (E > 0).any() else 0.0,
                                J_captacao_media=float(J[E == 0].mean()), J_soma=float(J.sum()))
    print(arm, "foco %.4f uM | F41 %.4f uM | J soma %.2f" % (out["previsao"][arm]["serina_foco_uM"], out["previsao"][arm]["serina_F41_uM"], J.sum()))
# (a) validacao da replica contra o motor: o braco kin_pnh2_r150 do T5 (r150 com fator 1) ja rodou
T5XML = NB5 / "inputs/kin_pnh2_r150/control.xml"
av, tv, _, _ = simula(T5XML)
mot = 10.756823529411765
out["extra"]["validacao_replica_vs_motor_T5_kin_pnh2_r150"] = dict(replica_F41_uM=uM(av, F41), motor_F41_uM=mot,
                                                                   rel=abs(uM(av, F41) - mot) / mot, replica_foco178_uM=uM(av, tv))
print("validacao replica vs motor (T5 kin_pnh2_r150): replica %.4f  motor %.4f  rel %.2e"
      % (uM(av, F41), mot, out["extra"]["validacao_replica_vs_motor_T5_kin_pnh2_r150"]["rel"]))
# (b) curva de E (so na replica) nas duas geometrias, para localizar o cruzamento de K = 12,8 uM
for base_arm, nome in ((("sx_r075_E100"), "r075"), ((str(T5XML)), "r150")):
    linha = {}
    for fat in (1.0, 0.9, 0.8, 0.75, 0.5):
        av, tv, _, _ = simula(base_arm, Efator=fat); linha[f"E{int(fat*100):03d}"] = dict(foco=uM(av, tv), F41=uM(av, F41))
    out["extra"][f"curva_E_{nome}_replica"] = linha
    print(nome, "curva E:", {k: round(v["foco"], 3) for k, v in linha.items()})
json.dump(out, open(HERE / "PREFLIGHT_SX.json", "w"), indent=1)
print("\nescrito PREFLIGHT_SX.json")
