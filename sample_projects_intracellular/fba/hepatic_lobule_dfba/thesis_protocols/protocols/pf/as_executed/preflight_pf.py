#!/usr/bin/env python3
"""Pre-voo PF: replica offline do campo serina (a mesma do T4/T5, validada a 1e-13 e conferida contra o motor
no SX a 5e-6) com a lei cinetica J = E - P*C por host e o tumor no teto MCF7 x C/(K+C) limitado pelo estoque.
Fixa as previsoes antes de rodar; nao substitui a corrida (o LP conjunto nao entra aqui).

Medida: media da serina nos 40 voxels DO PROPRIO foco de cada braco, ultimo passo, em uM. Os dois bracos tem
o mesmo numero de voxels, a mesma densidade e a mesma lei; muda so a posicao no eixo porto-central."""
import json, re, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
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
out = dict(previsao={})
for arm in META:
    av, tv, J, E = simula(arm)
    out["previsao"][arm] = dict(serina_foco_uM=uM(av, tv), voxels_foco=len(tv),
                                J_export_media=float(J[E > 0].mean()) if (E > 0).any() else 0.0,
                                J_captacao_media=float(J[E == 0].mean()), J_soma=float(J.sum()))
    print(arm, "foco %.4f uM | J soma %.2f" % (out["previsao"][arm]["serina_foco_uM"], J.sum()))

# diferenca entre as duas posicoes, com a serina basal (sem tumor) de cada regiao para referencia
pp, pc = out["previsao"]["pf_pp_r075"]["serina_foco_uM"], out["previsao"]["pf_pc_r075"]["serina_foco_uM"]
out["contraste"] = dict(periportal_uM=pp, pericentral_uM=pc, diferenca_uM=pc - pp, razao_pc_pp=pc / pp,
                        K_uM=12.8, periportal_abaixo_de_K=pp < 12.8, pericentral_abaixo_de_K=pc < 12.8,
                        basal_sem_tumor_uM=dict(periportal=META["pf_pp_r075"]["serina_basal_sem_tumor_uM"],
                                                pericentral=META["pf_pc_r075"]["serina_basal_sem_tumor_uM"]),
                        exportadores_nao_criados=dict(periportal=META["pf_pp_r075"]["exportadores_excluidos"],
                                                      pericentral=META["pf_pc_r075"]["exportadores_excluidos"]))
print("\ncontraste:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in out["contraste"].items() if not isinstance(v, dict)})
json.dump(out, open(HERE / "PREFLIGHT_PF.json", "w"), indent=1)
print("escrito PREFLIGHT_PF.json")
