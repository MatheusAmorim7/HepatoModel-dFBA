# Resultados RH: DS, IL e NU com o hematócrito corrigido (2026-12-10)

**Placar: 8/8.** Previsões registradas antes das corridas (PROTOCOL_RH.md, GATE.json aprovado). Scores em
SCORES_RH.json, gerados por analyze_rh.py.

| Previsão | Resultado |
|---|---|
| RH0. Paridade de 20 passos (sem o atributo, saída redirecionada) vs `native_ts2` | PASSA: states, fluxes e vessel idênticos byte a byte, em D15_Ec e felig_N788 |
| RH1. Os 7 braços completam 400 passos | PASSA |
| RH2. Fluxos, 3000 × 225 × 400, desvio ≤ 1e-9 | PASSA: diferença **0,0** em todos os braços (inclui a troca de O₂; consumo de O₂ idêntico) |
| RH3. Campos que não são O₂, tecido (3 blocos) e vaso, desvio ≤ 1e-9 | PASSA: diferença **0,0** |
| RH4. Serina do foco (desvio ≤ 1e-9) e veredicto de K | PASSA: desvio 0,0; os veredictos não mudam |
| RH5. Extração do vaso × 0,5813 ± 0,010; O₂ PC/PP no tecido sobe | PASSA: razão de 0,58127 a 0,58135; PC/PP de 0,786–0,788 para 0,875–0,877 |
| RH6. Livro-razão ≤ 1e-9 pmol | PASSA: máximo de 7,6e-14 |
| RH7. Nenhum dos 596 arquivos de DS, IL e NU tocado (mtime e tamanho) | PASSA |

**Serina do foco (µM), RH = original:**

| Braço | Serina do foco (µM) | Cruza K = 13 µM? |
|---|---|---|
| D98_E0 | 96,04 | sim |
| D98_Ec | 114,47 | sim |
| D15_E0 | 13,80 | sim |
| D15_Ec | 31,83 | sim |
| N788_q05 (IL) | 4,35 | não |
| felig_N788 (NU) | 20,67 | sim |
| vdPhi_N788 (NU) | 12,75 | não |

O ganho do export no foco (Ec/E0 − 1) é igual ao original: +19,2% em D98 e +131% em D15.

**O₂ (só o que muda).**
- Extração do vaso: de 0,262–0,264 para 0,152–0,153.
- O₂ no tecido, razão PC/PP: de ~0,79 para ~0,88.
- Consumo de O₂ do lóbulo: variação de 0,0.

**Leitura.**
- Em DS, IL e NU, o O₂ nunca foi limite ativo de nenhum LP. Com o HB e o PD, isso agora vale por corrida
  em todos os protocolos que sustentam o mapa de regimes.
- A inferência registrada no capítulo (seção 9) foi substituída pela verificação por corrida.
- Isto **não** é validação biológica. Mostra só que os veredictos não dependem do erro de entrada
  corrigido em A19.

**Registro de procedência, falha de processo do HB.**
- No HB, o `<folder>` herdado dos control.xml de origem fez o PhysiCell regravar cells.csv, rules.txt,
  rules.html, detailed_rules.*, cell_rules_parsed.csv e random_seed.txt em `runs/` de NH, AP e KT (data de
  2026-12-09).
- O conteúdo ficou idêntico byte a byte (mesmo md5 da cópia em DS, que não foi tocada), e os resultados
  (states, fluxes, vessel, ledger) não foram tocados.
- Só a data desses arquivos auxiliares mudou nessas pastas seladas.
- Aqui, `output=` e `<folder>` foram redirecionados. O RH0 mostra que isso não altera nenhum byte de
  resultado, e o RH7 confirma que nenhuma pasta selada foi tocada.
