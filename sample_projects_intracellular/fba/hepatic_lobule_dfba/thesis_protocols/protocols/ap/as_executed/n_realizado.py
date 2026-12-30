#!/usr/bin/env python3
"""Nitrogenio REALMENTE consumido pelos bracos do KT, contra a medida AV, em toda a banda de escala.
g e um TETO (escala limites inferiores), nao o consumo. Esta e a verificacao que faltava."""
import gzip, json, sys
from pathlib import Path
import numpy as np
import xml.etree.ElementTree as ET
NB = Path(__file__).resolve().parents[1]; KT = NB / "lobule_serine_kinetic_exchange_2026_12_08"
sys.path.insert(0, str(NB.parents[0] / "sample_projects_intracellular/fba/hepatic_lobule_dfba/scripts"))
from common import reaction_ids
RX = reaction_ids(); NR = len(RX)
root = ET.parse(KT / "inputs/S_Ex/control.xml").getroot().find("finite_resource_control")
F = [(f.get("name"), f.get("reaction"), float(f.get("N"))) for f in root.findall("field")]
COLS = [(n, RX.index(r), N) for n, r, N in F if N > 0]
AV_N = 190.0            # umol N/min, aporte hepatico de N por medida arteriovenosa (scenarios6.py)
U0, ULO, UHI = 321.0, 225.7, 383.8
print("colunas com nitrogenio:", ", ".join(n for n, _, _ in COLS))
print("\n%-7s %10s %10s %10s | %s" % ("braco", "N entra", "N sai", "N liquido", "N liquido / AV 190 umol/min"))
out = {}
for arm in ("N_E0", "N_Em", "S_E0", "S_Em", "S_E141", "S_Ex"):
    n = json.load(open(KT / "runs" / arm / "summary.json"))["accepted_steps"]
    g = gzip.open(KT / "runs" / arm / "fluxes.f64.gz")
    for _ in range(n): fl = np.frombuffer(g.read(3000 * NR * 8), "<f8").reshape(3000, NR)
    ent = sai = 0.0
    for name, j, Nat in COLS:
        v = fl[:, j].sum() * Nat
        if v < 0: ent += -v
        else: sai += v
    liq = ent - sai
    # liq esta em unidades de N por lobulo de 3000 hosts; por host = liq/3000; figado = por host * UNIT
    per_host = liq / 3000
    out[arm] = dict(N_entra_unid=ent, N_sai_unid=sai, N_liquido_unid=liq, N_por_host=per_host,
                    umol_min=dict(central=per_host * U0, baixo=per_host * ULO, alto=per_host * UHI),
                    vezes_AV=dict(central=per_host * U0 / AV_N, baixo=per_host * ULO / AV_N, alto=per_host * UHI / AV_N))
    r = out[arm]["vezes_AV"]
    print("%-7s %10.2f %10.2f %10.2f | %.2fx (banda %.2f - %.2f)" % (arm, ent, sai, liq, r["central"], r["baixo"], r["alto"]))

# a fronteira do NH/ZU e por host; a literatura de ureia escala com 1/unidade
print("\n== a conclusao de inviabilidade sobrevive a banda de escala?")
NH_MAX = 0.60   # maior ureia por host que o motor sustentou com exportacao (NH; ZU estendeu a 0,60 zonado)
UREA = {"excrecao urinaria": (0.93, 1.55), "Vilstrup": (None, 1.04), "Young (tracador)": (1.12, 1.12), "van de Poll (AV)": (0.19, 0.21)}
print("fronteira sustentada pelo motor: %.2f unidades de ureia por host" % NH_MAX)
print("%-22s %-28s %s" % ("metodo", "melhor caso (unidade maxima)", "veredito em TODA a banda"))
surv = {}
for k, (a, b) in UREA.items():
    best = (a if a is not None else b) * U0 / UHI          # menor valor possivel em unidades do modelo
    worst = b * U0 / ULO
    vd = "INVIAVEL sempre" if best > NH_MAX else ("VIAVEL sempre" if worst <= NH_MAX else "depende da escala")
    surv[k] = dict(melhor_caso=best, pior_caso=worst, veredito=vd)
    print("%-22s %-28.3f %s" % (k, best, vd))
json.dump(dict(N_realizado=out, AV_N_umol_min=AV_N, unidade=dict(central=U0, baixo=ULO, alto=UHI),
               fronteira_por_host=NH_MAX, ureia=surv), open("N_REALIZADO.json", "w"), indent=1, default=float)
print("\nN_REALIZADO.json escrito")
