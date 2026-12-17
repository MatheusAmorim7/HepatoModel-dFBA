#!/usr/bin/env python3
"""Propagacao das suposicoes de escala nao fontadas pelas conclusoes publicadas do projeto.
Puramente analitico: nenhuma corrida de motor. Escreve PROPAGACAO.json."""
import json
import numpy as np

# --- as tres suposicoes de escala e suas fontes (ou ausencia de fonte) ---
LIVER_KG   = dict(valor=1.5,   banda=(1.14, 1.64), fonte="SEM FONTE no projeto; Wang 2010 da 1,39 +- 0,25 kg por RM -> banda = media +- 1 SD")
CELLS_PER_G= dict(valor=107e6, banda=(99e6, 117e6), fonte="Wilson 2003, 107e6 hepatocitos/g; banda +-9% (dispersao tipica entre doadores relatada)")
PER_HOST   = dict(valor=0.12,  banda=(0.12, 0.12), fonte="escala operacional definida no caso; A02 diz explicitamente NAO calibrada biologicamente")

def unit_umol_min(mass_kg, cells_g, per_host_pmol_h=0.12):
    """1 unidade de fluxo por host -> umol/min no figado inteiro."""
    n = mass_kg * 1000 * cells_g
    return per_host_pmol_h * n / 1e6 / 60          # pmol/h -> umol/min

U0 = unit_umol_min(LIVER_KG["valor"], CELLS_PER_G["valor"])
lo = unit_umol_min(LIVER_KG["banda"][0], CELLS_PER_G["banda"][0])
hi = unit_umol_min(LIVER_KG["banda"][1], CELLS_PER_G["banda"][1])
print("unidade de conversao: %.1f umol/min  (banda %.1f - %.1f, ou seja %+.0f%% / %+.0f%%)"
      % (U0, lo, hi, 100*(lo/U0-1), 100*(hi/U0-1)))

# --- 1. a cadeia da ureia: valores de literatura em umol/min convertidos para unidades do modelo ---
# cada fonte da uma taxa de producao de ureia em umol/min no corpo inteiro (ja registrada em
# notebooks/lobule_nitrogen_evidence_2026_12_08/RASTREAMENTO_UREIA_N_PT.md, em unidades a 321)
UREA_AT_321 = {
    "excrecao urinaria":      (0.93, 1.55),
    "Vilstrup (depuracao)":   (None, 1.04),
    "Young (tracador)":       (1.12, 1.12),
    "van de Poll (AV)":       (0.19, 0.21),
}
print("\n1. UREIA — o valor em unidades do modelo ESCALA COM 1/unidade, logo um figado MENOR aumenta a tensao")
rows = {}
for k, (a, b) in UREA_AT_321.items():
    conv = lambda x: None if x is None else (x*U0/hi, x*U0/lo)   # banda: unidade maior -> unidades menores
    ra, rb = conv(a), conv(b)
    full = (ra[0] if ra else None, rb[1])
    rows[k] = dict(a_321=a, b_321=b, banda_completa=full)
    print("   %-24s a 321: %s-%.2f | com a banda de escala: %s-%.2f"
          % (k, "?" if a is None else "%.2f"%a, b, "?" if full[0] is None else "%.2f"%full[0], full[1]))

# --- 2. o que NAO depende da escala ---
print("\n2. O que NAO depende de nenhuma dessas suposicoes (grandezas por host ou adimensionais):")
indep = [
 ("E de cruzamento do KT", "0,161-0,182 unidades/host", "por host; a unidade de conversao cancela"),
 ("P do KT", "0,826 unidades/(host.mM)", "calibrado por FRACAO DE EXTRACAO, adimensional"),
 ("limiar K do tumor", "12,76 uM", "concentracao medida, independente de escala"),
 ("fracao da demanda do tumor", "8,1% / 49,9%", "razao"),
 ("superestimativa da tarefa fixada", "22,0%", "razao entre dois braços do mesmo modelo"),
 ("razao seg0/seg7 do KT6", "1,0588", "razao"),
 ("lactato/serina e O2/serina", "1,000 e 0,611", "razoes de fluxo"),
 ("teto de nitrogenio s_max = 0,4315g - 2U", "por host", "relacao interna ao LP"),
 ("fronteira de ureia do NH/ZU", "0,45-0,60 por host", "por host"),
]
for n, v, w in indep: print("   %-38s %-28s %s"%(n, v, w))

# --- 3. o que depende, e como ---
print("\n3. O que depende, e com que expoente:")
dep = [
 ("comparacao ureia modelo-vs-literatura", "1/unidade", "linear inversa; figado menor -> literatura pede MAIS unidades"),
 ("aporte de N da medida AV (190 umol/min -> 0,59 unidades)", "1/unidade", "idem"),
 ("VO2 alvo (43 mL/min)", "massa", "linear na massa; ja fechado pelo protocolo VO por balanco de massa"),
 ("ATPM 21,6", "calibrado ao VO2", "herda a massa; ver protocolo VO"),
]
for n, e, w in dep: print("   %-55s %-14s %s"%(n, e, w))

json.dump(dict(suposicoes=dict(massa=LIVER_KG, celulas_por_g=CELLS_PER_G, escala_por_host=PER_HOST),
               unidade_umol_min=dict(valor=U0, banda=(lo, hi)), ureia=rows,
               independentes=[dict(grandeza=n, valor=v, razao=w) for n,v,w in indep],
               dependentes=[dict(grandeza=n, expoente=e, nota=w) for n,e,w in dep]),
          open("PROPAGACAO.json","w"), indent=1, default=float)
print("\nPROPAGACAO.json escrito")
