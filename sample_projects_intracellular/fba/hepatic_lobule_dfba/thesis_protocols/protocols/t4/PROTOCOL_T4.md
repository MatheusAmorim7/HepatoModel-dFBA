# Protocolo T4: hepatócitos do foco × densidade tumoral (2026-12-11)

**Motivação.** O T3-5 falhou: o vaso explica só 3,5% da perda de serina do foco avascular de 150 µm
(f_vaso = 0,035).
- A perda vem do que os braços pnh e avas têm em comum e o perf não tem:
  - (a) os hepatócitos do foco não criados;
  - (b) 4 células tumorais por voxel, contra 2 no perf.
- O T4 separa (a) de (b) com um fatorial 2×2 em felig, vaso presente nos dois níveis:

| | 2 células/voxel | 4 células/voxel |
|---|---|---|
| **Com hepatócitos no foco** | T2 fel_perf (existente) | **T4 fel_perf4** (novo) |
| **Sem hepatócitos no foco** | **T4 fel_pnh2** (novo) | T3 fel_pnh (existente) |

**Decisão do pesquisador (2026-12-11):** "Ok, pode seguir com os dois", sobre "corrigir o capítulo" e
"registrar um braço T4 para separar hepatócitos de densidade tumoral (perfundido com hepatócitos e
4/voxel, ou só-tumor com 2/voxel)". Como os dois braços completam o fatorial, rodo ambos.

**Braços** (`make_inputs_t4.py`). Mesmo motor `native_t3` (sha c53a3364831bf316, idêntico ao do T3), sem O₂
forçado, dt 0,02, 600 passos, tumor no passo 200:
- `fel_pnh2_r075`, `fel_pnh2_r150`: T3 fel_pnh_* com `cells="2"`. Hosts 2933 e 2714, os mesmos não criados
  do T3: 67 e 286.
- `fel_perf4_r075`, `fel_perf4_r150`: T2 fel_perf_* com `cells="4"`, 3000 hosts.
  - **Contrafactual declarado:** 4 células tumorais (8 pL) mais os hepatócitos no voxel de 8 pL dão φ total
    > 1.
  - Serve para decompor o efeito, não como geometria física.

**Fatos conhecidos antes de rodar** (calculados das entradas depois do T3, antes do T4):
- Todos os hepatócitos não criados nos focos eram exportadores de serina da tarefa fixa, 0,2241 cada:
  **67/67 em r075 e 286/286 em r150**. Isso retira 36% dos 788 exportadores do anel em r150.
- A serina dos hosts é uma tarefa fixa por host.
- O tumor fica no teto cinético (T2-7).
- Por isso o campo de serina é reproduzido pela réplica offline (`preflight_t4.py`: transporte + tarefa
  fixa + teto MCF7 × C/(K + C), limitado pelo estoque).
  - Validação contra o motor: rel ≤ 1,1e-13 em T2 fel_perf_r075/r150 e em T3 fel_pnh_r075/r150
    (`PREFLIGHT_T4.json`).
- As previsões de serina abaixo vêm dessa réplica. **O teste do motor é se as hipóteses dela continuam
  valendo:**
  - teto sempre ativo;
  - LP tumoral e LPs dos hosts viáveis com 4 células junto dos hepatócitos.

## Previsões

- **T4-0. Motor.** O `native_t3` usado é idêntico byte a byte (sha256) ao do T3. A paridade com o T2 já
  foi demonstrada no T3-0.
- **T4-1. Execução.** Os 4 braços completam 600 passos, sem rejeição.
  - Incerteza: média para fel_perf4, porque 4 células tumorais disputam o estoque do voxel com os
    hepatócitos.
- **T4-2. Serina = réplica.** Serina média nos 41 voxels centrais, último passo, com |rel| ≤ 1e-6 contra o
  pré-voo:

  | Braço | Serina prevista (µM) |
  |---|---|
  | fel_pnh2_r075 | 19,6759 |
  | fel_pnh2_r150 | 13,0727 |
  | fel_perf4_r075 | 21,6523 |
  | fel_perf4_r150 | 20,4457 |

- **T4-3. Decomposição em r150**, com os 4 cantos medidos no motor:
  - cantos: perf2 do T2, perf4 do T4, pnh2 do T4, pnh4 do T3;
  - efeito dos hepatócitos: H = ½[(perf2 − pnh2) + (perf4 − pnh4)];
  - efeito da densidade: D = ½[(perf2 − perf4) + (pnh2 − pnh4)];
  - interação: I = (perf2 − perf4) − (pnh2 − pnh4).
  - Previsão: **H/(H + D) ≥ 0,85** (réplica 0,92) e |I| ≤ 0,5 µM (réplica 0,16).
  - r075 fica exploratório, sem critério.
- **T4-4. O₂ no foco** (mínimo nos voxels tumorais, último passo):
  - fel_perf4 ≥ 57 µM nos dois raios. O perf2 tinha 60,3–60,7 µM, com queda < 1 µM, que deve no máximo
    dobrar.
  - fel_pnh2 ≥ 63 µM nos dois raios (o pnh4 tinha 63,5–63,7).
- **T4-5. Balanço e procedência.** Livro-razão ≤ 1e-9 pmol nos braços aceitos. Nenhum arquivo de T2, T3, RH,
  HB ou TO alterado (mtime e tamanho).

## Fora do escopo

- Ajustar células/voxel, φ, dt ou passos depois dos resultados.
- Reparos; relaxar ATP; remover hosts durante a corrida. Só vale a exclusão a priori já autorizada nos
  braços pnh.
- Tocar em BioFVM/, core/ ou modules/; alegar validação; commit ou push.
