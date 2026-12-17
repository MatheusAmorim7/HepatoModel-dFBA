#!/usr/bin/env python3
"""Captacao de N LIQUIDA POR CAMPO no orgao — e isso que o cateterismo AV enxerga.
O balanco liquido total de N e zero por conservacao; o que a medida ve e a entrada de
aminoacidos menos a saida de ureia/glutamato/ornitina, campo a campo."""
import gzip, json, sys
from pathlib import Path
import numpy as np
import xml.etree.ElementTree as ET
NB = Path(__file__).resolve().parents[1]; KT = NB / "lobule_serine_kinetic_exchange_2026_12_08"
sys.path.insert(0, str(NB.parents[0] / "sample_projects_intracellular/fba/hepatic_lobule_dfba/scripts"))
from common import reaction_ids
RX = reaction_ids()
root = ET.parse(KT / "inputs/S_Ex/control.xml").getroot().find("finite_resource_control")
COLS = [(f.get("name"), RX.index(f.get("reaction")), float(f.get("N"))) for f in root.findall("field") if float(f.get("N")) > 0]
AV_N = 190.0; U = dict(central=321.0, baixo=225.7, alto=383.8)
out = {}
for arm in ("N_E0", "S_E0", "S_Em", "S_E141", "S_Ex"):
    n = json.load(open(KT / "runs" / arm / "summary.json"))["accepted_steps"]
    g = gzip.open(KT / "runs" / arm / "fluxes.f64.gz")
    for _ in range(n): fl = np.frombuffer(g.read(3000 * len(RX) * 8), "<f8").reshape(3000, len(RX))
    per = {}; capt = 0.0; lib = 0.0
    for name, j, Nat in COLS:
        net = fl[:, j].sum() * Nat        # <0 = o orgao capta
        per[name] = net
        if net < 0: capt += -net
        else: lib += net
    ph = capt / 3000
    out[arm] = dict(por_campo=per, N_captado_unid=capt, N_liberado_unid=lib, por_host=ph,
                    umol_min={k: ph * v for k, v in U.items()}, vezes_AV={k: ph * v / AV_N for k, v in U.items()})
    r = out[arm]
    print("%-7s capta %7.2f libera %7.2f unid-N | por host %.4f | %6.1f umol N/min (banda %.0f-%.0f) | %.2fx AV (banda %.2f-%.2f)"
          % (arm, capt, lib, ph, r["umol_min"]["central"], r["umol_min"]["baixo"], r["umol_min"]["alto"],
             r["vezes_AV"]["central"], r["vezes_AV"]["baixo"], r["vezes_AV"]["alto"]))
print("\ncampos, braco S_Ex (negativo = captado pelo orgao, em unidades de N):")
for k, v in sorted(out["S_Ex"]["por_campo"].items(), key=lambda x: x[1]):
    if abs(v) > 1e-6: print("   %-14s %+10.2f" % (k, v))
json.dump(dict(arms=out, AV_N_umol_min=AV_N, unidade=U), open("N_LIQUIDO_CAMPO.json", "w"), indent=1, default=float)
print("\nN_LIQUIDO_CAMPO.json escrito")
