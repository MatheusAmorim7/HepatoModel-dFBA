"""Protocolo ZU — o perfil zonal da tarefa de ureia como eixo, com dados humanos.

Perfis digitalizados da Fig. 3b de Yakubovsky et al., Nature 653:1149 (2026), 8 zonas de
percentis iguais (Metodos do artigo), mesma contagem dos nossos segmentos. O artigo mostra que
o ciclo da ureia humano NAO tem uma direcao unica: NAGS, CPS1, OTC e ASL sao pericentrais,
ASS1 e periportal. Por isso o perfil e o EIXO, nao uma premissa.
Limite conhecido: sao perfis de mRNA; o artigo valida por imuno-histoquimica apenas PCK2 e GLUT2.
"""
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; NB = HERE.parent
sys.path.insert(0, str(NB / "lobule_tumor_sink_nitrogen_scenarios_2026_12_07")); from scenarios import NIN, NOUT, FOCUS
sys.path.insert(0, str(NB / "lobule_local_induction_2026_12_08")); from scenarios4 import ring_hosts, K_UM, TUMOR
sys.path.insert(0, str(HERE.parents[1] / "sample_projects_intracellular/fba/hepatic_lobule_dfba/scripts")); from common import cells_info
_, VOX, SEG_H, SEG_V = cells_info()
PLASMA_SERINE_mM = 0.0
S_TARGET = 0.141            # nivel vdPhi, o mesmo do protocolo NH
RING = ring_hosts("N788")   # 788 hepatocitos = extensao medida da inducao (244 um)
FIG = json.load(open(NB / "literature_human_zonation_2026_12_08/PERFIS_FIG3B.json"))

def weights(gene):
    """Peso por segmento (0 = periportal .. 7 = pericentral), normalizado para media 1 nos 3000."""
    if gene == "UNI": w = np.ones(8)
    else:
        v = FIG[gene]["central_to_portal"]           # indice 0 = central = nosso segmento 7
        w = np.array([v[7 - s] for s in range(8)])
    return w / w[SEG_H].mean()

def tasks(gene, U_mean):
    w = weights(gene); return U_mean * w[SEG_H]      # ureia por hepatocito; media no lobulo = U_mean

G_OF = lambda Umax: (S_TARGET + 2 * Umax) / 0.4315   # g minimo que entrega S_TARGET no hepatocito de MAIOR ureia

ARMS = {}
def arm(name, gene, U_mean, export=True, g_override=None):
    t = tasks(gene, U_mean)
    ARMS[name] = dict(gene=gene, U_mean=U_mean, tasks=t, g=g_override or G_OF(t.max()),
                      export=export, hosts=RING if export else [], task=S_TARGET if export else 0.0)
# ureia media do lobulo fixa em 0,45 (o valor que completa uniforme no protocolo NH)
arm("CPS1_on", "CPS1", 0.45); arm("NAGS_on", "NAGS", 0.45); arm("ASS1_on", "ASS1", 0.45)
arm("UNIg_on", "UNI", 0.45, g_override=None)                      # ajustado abaixo ao g do NAGS
ARMS["UNIg_on"]["g"] = ARMS["NAGS_on"]["g"]                        # controle casado em g: isola perfil de g
arm("UNI_off", "UNI", 0.45, export=False, g_override=G_OF(0.45))   # referencia casada do U045_on (NH)
arm("NAGS_off", "NAGS", 0.45, export=False)
arm("ASS1_060", "ASS1", 0.60)                                      # fronteira: uniforme 0,60 foi REJEITADO no NH
if __name__ == "__main__":
    print("%-9s %-5s %6s %6s %7s %7s %7s | ureia media no anel" % ("braco", "perfil", "U_med", "g", "U_min", "U_max", "export"))
    for k, v in ARMS.items():
        t = v["tasks"]
        print("%-9s %-5s %6.2f %6.3f %7.3f %7.3f %7s | %.3f" % (k, v["gene"], v["U_mean"], v["g"], t.min(), t.max(), v["export"], t[RING].mean()))
