"""Protocolo NH — a ureia alta no motor, com g MINIMO para cada ureia.
Diferenca essencial do cenario H do protocolo TS: lá g=6.0 dava permissao de captacao
muito acima do necessario (s_max 0.589 para tarefa 0.22), e o que esgotou os estoques
compartilhados pode ter sido a permissao, nao a ureia. Aqui g e o minimo que entrega
s_target, de modo que o eixo testado e a ureia."""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; NB = HERE.parent
sys.path.insert(0, str(NB / "lobule_tumor_sink_nitrogen_scenarios_2026_12_07")); from scenarios import NIN, NOUT, FOCUS
sys.path.insert(0, str(NB / "lobule_local_induction_2026_12_08")); from scenarios4 import ring_hosts, K_UM, TUMOR

PLASMA_SERINE_mM = 0.0          # como nos protocolos IL e NU
S_TARGET = 0.141                # nivel do braco vdPhi, que levou 788 hepatocitos ao limiar
RING = "N788"                   # 788 hepatocitos = extensao medida da inducao (244 um)
G_OF = lambda U: (S_TARGET + 2 * U) / 0.4315      # g minimo que entrega S_TARGET (NV4, conferido)
UREA = [0.45, 0.60, 0.80, 1.00]
ARMS = {}
for U in UREA:
    ARMS["U%03d_on" % round(U * 100)] = dict(U=U, g=G_OF(U), task=S_TARGET, export=True)
for U in (0.60, 1.00):          # referencias sem exportacao no MESMO par (g,U): corrige o NU6
    ARMS["U%03d_off" % round(U * 100)] = dict(U=U, g=G_OF(U), task=0.0, export=False)
for v in ARMS.values(): v["hosts"] = ring_hosts(RING) if v["export"] else []
if __name__ == "__main__":
    print("%-10s %5s %6s %6s %5s %8s" % ("braco", "U", "g", "tarefa", "anel", "N captado"))
    for k, v in ARMS.items():
        print("%-10s %5.2f %6.3f %6.3f %5d %8.3f" % (k, v["U"], v["g"], v["task"], len(v["hosts"]), 0.4315 * v["g"]))
