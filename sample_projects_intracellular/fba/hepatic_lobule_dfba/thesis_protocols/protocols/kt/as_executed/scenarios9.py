"""Protocolo KT — a troca de serina do hepatocito passa de TAREFA FIXADA a LEI CINETICA.

Motivo: o protocolo ZU mostrou que, com a tarefa fixada (lower=upper), todo braco aceito devolve
exatamente o mesmo 12,754 uM. O modelo so responde "o figado SUSTENTA X?", nunca "QUANTO ele faz?".
Registrado em [[protocol-zu-urea-zonation]].

Lei: J_c = E_c - P * C(voxel de c)   [unidades de fluxo por host; J>0 exporta]
  - termo de captacao linear em C. Justificativa: Km aparente da serina em hepatocitos isolados de
    rato e 3-5 mM (Joseph, Bradford & McGivan, Biochem J 176:827, 1978, abstract; faixa conjunta de
    alanina/serina/glutamina, 37 C, ratos em jejum). Com C de plasma 0,03-0,13 mM, C/Km = 0,006-0,043,
    ou seja primeira ordem. LIMITE: Km de rato, nao humano; e o valor nao e especifico da serina.
  - P calibrado pela FRACAO DE EXTRACAO medida, grandeza adimensional, nao por um Vmax inventado:
    Felig, Owen, Wahren & Cahill, J Clin Invest 48:584 (1969), Tabela V, pos-absortivo N=5:
    serina arterial 128,8 +- 8,7 umol/L, diferenca artero-hepatico-venosa 31,5 +- 8,3 umol/L (P<0,01).
    Extracao = 31,5/128,8 = 24,5% (banda do SEM: 17,9%-30,9%).
    LIMITE: cateterismo de veia hepatica mede o leito ESPLANCNICO (intestino incluido), logo atribuir
    toda a extracao ao hepatocito e um LIMITE SUPERIOR de P. Isso e conservador para a tese: P maior
    significa que o figado reabsorve mais serina e alimentar o tumor fica mais DIFICIL.
  - E_c = capacidade de exportacao. 0 fora do anel induzido. Dentro do anel, faixa medida in vitro
    de Ganguly et al. 2026: 0,003-0,016 unidades/celula (densidade celular nao publicada no artigo;
    registrado em [[regime-map-axis-plasma-serine]]).
"""
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; NB = HERE.parent
sys.path.insert(0, str(NB / "lobule_tumor_sink_nitrogen_scenarios_2026_12_07")); from scenarios import NIN, NOUT, FOCUS
sys.path.insert(0, str(NB / "lobule_local_induction_2026_12_08")); from scenarios4 import ring_hosts, K_UM, TUMOR
sys.path.insert(0, str(HERE.parents[1] / "sample_projects_intracellular/fba/hepatic_lobule_dfba/scripts")); from common import cells_info
_, VOX, SEG_H, SEG_V = cells_info()

FELIG_ART_mM   = 0.1288          # serina arterial pos-absortiva (Felig 1969, Tab. V)
FELIG_AHV_mM   = 0.0315          # diferenca A-HV
FELIG_AHV_SEM  = 0.0083
EXTRACTION     = FELIG_AHV_mM / FELIG_ART_mM
EXTRACTION_LO  = (FELIG_AHV_mM - FELIG_AHV_SEM) / FELIG_ART_mM
EXTRACTION_HI  = (FELIG_AHV_mM + FELIG_AHV_SEM) / FELIG_ART_mM
PLASMA_NORMAL  = 0.0982          # dieta normal, o mesmo valor do protocolo DS
PLASMA_SG      = 0.0             # dieta sem serina/glicina (-SG), onde o mecanismo importa
E_MEASURED     = (0.003, 0.016)  # faixa in vitro de Ganguly
RING           = ring_hosts("N788")
UREA_MEAN      = 0.45            # uniforme 0,45: o unico nivel que o motor sustenta com exportacao (NH)
G_OF  = lambda J_max: (J_max + 2 * UREA_MEAN) / 0.4315
UNIT_UMOL_MIN  = 321.0

P_FIT = 0.82629            # calibrado em PREFLIGHT_KT.json (extracao central 24,5%)
P_FIT_BAND = (0.55168, 1.14391)
E_CROSS = 0.1709           # capacidade que cruza K no -SG com P central (pre-voo)
G_ALL = (E_CROSS + 2 * UREA_MEAN) / 0.4315   # = 2.4818076...: igual em TODOS os bracos, isola E de g
ARMS = {
  "N_E0":   dict(Cin=PLASMA_NORMAL, E=0.0,        rotulo="dieta normal, sem inducao"),
  "N_Em":   dict(Cin=PLASMA_NORMAL, E=0.016,      rotulo="dieta normal, capacidade medida (topo)"),
  "S_E0":   dict(Cin=PLASMA_SG,     E=0.0,        rotulo="-SG, sem inducao (referencia casada)"),
  "S_Em":   dict(Cin=PLASMA_SG,     E=0.016,      rotulo="-SG, capacidade medida (topo)"),
  "S_E141": dict(Cin=PLASMA_SG,     E=0.141,      rotulo="-SG, casado com a tarefa fixada do ZU"),
  "S_Ex":   dict(Cin=PLASMA_SG,     E=E_CROSS,    rotulo="-SG, capacidade de cruzamento do pre-voo"),
}
for _v in ARMS.values(): _v.update(P=P_FIT, g=G_ALL, urea=UREA_MEAN)
