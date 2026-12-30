"""Protocolo AP — propagar as suposicoes de escala e, com isso, perguntar se o orcamento de
nitrogenio MEDIDO por via arteriovenosa sustenta a exportacao de serina que o tumor precisa.

O protocolo KT respondeu a magnitude: cruzar o limiar de 12,76 uM exige E = 0,161-0,182
unidades/host. Mas os bracos do KT rodaram a ureia 0,45 e g = 2,4818, isto e, a 1,69-1,75x o
aporte de N que a medida AV reporta. Esta e a verificacao que faltava.

A grandeza decisiva: s_max = 0,4315*g - 2U, o teto de serina POR HOSPEDEIRO (protocolo Z,
confirmado aqui pelo LP real a 4 casas). g vem do aporte de N; U vem da ureia medida.
"""
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; NB = HERE.parent
sys.path.insert(0, str(NB / "lobule_tumor_sink_nitrogen_scenarios_2026_12_07")); from scenarios import NIN, NOUT, FOCUS
sys.path.insert(0, str(NB / "lobule_local_induction_2026_12_08")); from scenarios4 import ring_hosts, K_UM, TUMOR
sys.path.insert(0, str(NB / "lobule_urea_zonation_2026_12_08")); from scenarios8 import weights
sys.path.insert(0, str(HERE.parents[1] / "sample_projects_intracellular/fba/hepatic_lobule_dfba/scripts")); from common import cells_info
_, VOX, SEG_H, SEG_V = cells_info()

UNIT_UMOL_MIN = 321.0
RING = ring_hosts("N788")
P_FIT   = 0.82629      # calibrado no protocolo KT pela fracao de extracao medida de Felig
E_CROSS = 0.1709       # capacidade que cruza K=12,76 uM na dieta -SG (KT, confirmado no motor)
E_MEAS  = 0.016        # topo da faixa in vitro de Ganguly — ver ADENDO A do PROTOCOL_KT.md
PLASMA_SG = 0.0

# aportes hepaticos de N por medida arteriovenosa, em umol N/min (70 kg)
APORTES = {"LO":  (154.0, "van de Poll 2008, limite inferior do N captado (132 umol N/kg/h)"),
           "VDP": (185.5, "van de Poll 2008, limite superior (159 umol N/kg/h)"),
           "FEL": (190.0, "Felig 1973 sem glutamina + amonia do van de Poll (levantamento v2)")}
G_OF_N = lambda N: (N / UNIT_UMOL_MIN) / 0.4315
SMAX   = lambda g, U: 0.4315 * g - 2 * U

ARMS = {}
def arm(name, aporte, U, E, gene="UNI", rotulo=""):
    N, src = APORTES[aporte]; g = G_OF_N(N)
    t = U * weights(gene)[SEG_H]
    s = SMAX(g, t)
    hosts = RING if E > 0 else []
    ARMS[name] = dict(aporte=aporte, N_umol_min=N, fonte_N=src, g=g, U_mean=U, gene=gene, tasks=t, E=E, P=P_FIT,
                      Cin=PLASMA_SG, rotulo=rotulo, smax_min=float(s.min()), smax_anel_min=float(s[np.array(RING)].min()),
                      anel_cabe=bool((s[np.array(RING)] >= E - 1e-12).all()) if E > 0 else True,
                      fora_viavel=bool((s >= -1e-12).all()),
                      margem_pct=float(100 * (s[np.array(RING)].min() / E - 1)) if E > 0 else None,
                      previsao="completa" if ((s[np.array(RING)] >= E - 1e-12).all() and (s >= -1e-12).all()) else "REJEITADO")
arm("FEL_U021",      "FEL", 0.21, E_CROSS, rotulo="o fio da navalha: margem +0,6%")
arm("FEL_U019",      "FEL", 0.19, E_CROSS, rotulo="mesmo aporte, ureia no limite inferior AV")
arm("VDP_U019",      "VDP", 0.19, E_CROSS, rotulo="aporte van de Poll alto, ureia 0,19")
arm("VDP_U021",      "VDP", 0.21, E_CROSS, rotulo="van de Poll alto, ureia 0,21: previsto INVIAVEL")
arm("LO_U019",       "LO",  0.19, E_CROSS, rotulo="van de Poll baixo: previsto INVIAVEL com folga")
arm("FEL_U021_Em",   "FEL", 0.21, E_MEAS,  rotulo="referencia casada no fio da navalha, capacidade medida")
arm("FEL_U021_NAGS", "FEL", 0.21, E_CROSS, gene="NAGS", rotulo="perfil humano pericentral: previsto INVIAVEL")
if __name__ == "__main__":
    print("%-15s %4s %6s %5s %-5s %9s %9s %8s | previsao" % ("braco","N","g","U","perfil","s_max anel","E","margem"))
    for k, v in ARMS.items():
        print("%-15s %4.0f %6.4f %5.2f %-5s %9.4f %9.4f %7s%% | %s" % (k, v["N_umol_min"], v["g"], v["U_mean"],
              v["gene"], v["smax_anel_min"], v["E"], "%+.1f" % v["margem_pct"] if v["margem_pct"] else "-", v["previsao"]))
