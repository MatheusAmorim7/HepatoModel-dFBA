"""Protocolo NU — o par nitrogenio-ureia como eixo, nao como constante.
Fonte unica. Cada par (g, U) vem da MESMA fonte sempre que possivel, porque
s_max = 0.4315*g - 2U e a diferenca entre dois numeros grandes (Z1, protocolo Z)."""
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; NB = HERE.parent
sys.path.insert(0, str(NB / "lobule_tumor_sink_nitrogen_scenarios_2026_12_07")); from scenarios import NIN, NOUT, FOCUS
sys.path.insert(0, str(NB / "lobule_local_induction_2026_12_08")); from scenarios4 import RINGS, ring_hosts, K_UM, TUMOR

PLASMA_SERINE_mM = 0.0        # dieta sem serina, como no protocolo IL: isola a contribuicao hepatica
SMAX = lambda g, U: 0.4315 * g - 2 * U          # Z1, validado no protocolo Z

# Pares (g, ureia). Procedencia em APORTE_N_HEPATICO_PT.md e LEVANTAMENTO_UREIA_PT.md.
PAIRS = {
 "A3":    dict(g=1.0, U=0.19, src="base herdada do cenario L; g=1.0 nao vem de fonte unica"),
 "vdP":   dict(g=1.2, U=0.21, src="van de Poll 2008: N captado 0,5-0,6 unidades (g 1,1-1,3) e ureia liberada 57 umol/kg/h = 0,21, MESMO estudo"),
 "vdPhi": dict(g=1.3, U=0.21, src="van de Poll 2008, extremo superior da faixa de N"),
 "felig": dict(g=1.4, U=0.19, src="Felig 1973 sem glutamina (~190 umol N/min = 0,6 unidades) + amonia de van de Poll; ureia AV 0,19"),
 "tracer":dict(g=5.1, U=1.10, src="ureia por tracador (Shangraw 1999, Young 2000) = 1,1; g=5,1 e o N exigido por ela. NAO rodado: s_max = 0 por construcao"),
}
for k, v in PAIRS.items(): v["s_max"] = SMAX(v["g"], v["U"])

# Braços: anel x par. O anel N788 (250 um) e o que corresponde a extensao medida
# da inducao no artigo (244 um, 754 hepatocitos) — literature_ganguly_induction_extent_2026_12_08.
ARMS = {}
for pk in ("vdP", "vdPhi", "felig"):
    ARMS[f"{pk}_N788"] = dict(pair=pk, ring="N788")
for rk in ("N409", "N154"):
    ARMS[f"felig_{rk}"] = dict(pair="felig", ring=rk)
for k, v in ARMS.items():
    v.update(hosts=ring_hosts(v["ring"]), task=PAIRS[v["pair"]]["s_max"], **{x: PAIRS[v["pair"]][x] for x in ("g", "U")})

if __name__ == "__main__":
    print("%-8s %5s %5s %8s  %s" % ("par", "g", "U", "s_max", "procedencia"))
    for k, v in PAIRS.items(): print("%-8s %5.2f %5.2f %8.4f  %s" % (k, v["g"], v["U"], v["s_max"], v["src"][:70]))
    print("\n%-12s %5s %6s %8s %8s" % ("braco", "hosts", "s_max", "total", "prev uM"))
    for k, v in ARMS.items():
        tot = len(v["hosts"]) * v["task"]
        print("%-12s %5d %6.4f %8.2f %8.1f" % (k, len(v["hosts"]), v["task"], tot, tot * 0.110))
