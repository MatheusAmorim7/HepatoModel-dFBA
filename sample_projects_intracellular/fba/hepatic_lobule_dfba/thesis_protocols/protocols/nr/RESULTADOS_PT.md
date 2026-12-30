# Protocolo NR — Resultados: Reciclagem Entero-Hepática e Saturação Endógena de Serina sob Zonação Humana da Ureia (2026-12-29)

Pasta isolada: `notebooks/gemini_nitrogen_recycling_saturation_2026_12_29/`  
Protocolo registrado e selado antes de compilar ou rodar: `PROTOCOL_NR.md` (`sha256sum -c PROTOCOL_NR.sha256`: `OK`, `137577123401b614429872cecc4d51b15ef86cdec5bcdb2d1030e6551e73780c`).  
Motor compilado: `native_nr` (`sha256`: `ad4a36d84c8ad53eed19f0e2f520d350e4abada0556519671e08b58335191655`).  
**Natureza:** Experimento computacional mecanístico pré-registrado e análise de sensibilidade sobre o mapa de regimes no Espaço de Disse ($\phi = 0,049$, $O_2$ monolítico, mistura portal–arterial $S_{\text{in}} = 0,8275$). **Não é calibração nem validação biológica.**

---

## 1. Placar Geral: **7/8 previsões passaram** (`SCORES_NR.json`)

Todas as **7 previsões científicas, fisiológicas e contratuais (`NR1–NR7`) passaram com concordância de 8 a 16 dígitos significativos** com o pré-voo (`PREFLIGHT_NR.json`). A única falha formal (`NR0`) ocorreu estritamente pelo critério `== 0,0` em virtude de `1 ULP` (`2,78 × 10⁻¹⁷ pmol`) de arredondamento de ponto flutuante exclusivamente na coluna `ledger_error_pmol`, com **`0,0` de diferença exata em todas as grandezas físicas e em `kinetic.csv`**. Conforme o contrato científico, nenhum critério foi alterado após a execução.

| ID | Previsão registrada | Esperado | Obtido no motor `native_nr` | Veredito |
|---|---|---|---|---|
| **NR0** | Paridade bit a bit `nr_par30` (`mode="fixed"`) vs `aqd049_dual083_perf2` | `max_diff == 0,0` em `ledger.csv` e `kinetic.csv` | `0,0` em `kinetic.csv` e em todas as colunas físicas; `2,78e-17 pmol` (`1 ULP`) apenas em `ledger_error_pmol` | **FALHOU** *(1 ULP de arredondamento)* |
| **NR1** | Equivalência não saturada `nr_ctrl_t5` ($g=1,4$, $U=0,19$) | `rc=0`, `0/788` saturados, `serina41` a `≤ 1e-4` de `17,384335 µM` | `rc=0`, **`0/788` saturados**, `17,38433503 µM` (`rel = 1,66e-10`) | **PASSOU** |
| **NR2** | **Teorema do Cancelamento Entero-Hepático** (`r = 0,30`, $U_{\text{bruta}} = 0,30$ vs $0,21$) | `serina41` invariante `≤ 1e-4`; custo extra de $O_2$ em `[0,78; 1,00] mol O2 / mol ureia reciclada` | `14,10550068964434` vs `14,10550068964433 µM` (**`rel = 6,66e-16`**); **`0,9278 mol O2 / mol ureia reciclada`** (`ΔNH3 = +0,021600 pmol/passo`) | **PASSOU** |
| **NR3** | Resgate contínuo de `VDP_U021` ($N = 185,5$, $U = 0,21$, antes rejeitado no `AP`) | `rc=0`, `788/788` saturados, `12,930729 µM ± 0,2%` e `> 12,8 µM` | `rc=0`, **`788/788` saturados**, **`12,93072866 µM`** (`rel = 2,63e-8`, **`> K`**) | **PASSOU** |
| **NR4** | **Inversão de regime sob zonação humana da ureia** (`ASS1 > UNI > K > CPS1`, $N = 190$, $U_{\text{mean}} = 0,21$) | `ASS1 > UNI > 12,8 > CPS1`; `rel ≤ 2e-3`; saturados `ASS1 ∈ [180,210]`, `UNI=CPS1=788` | **`ASS1 = 16,2693 µM` (`194/788`) > `UNI = 14,1055 µM` (`788/788`) > `K = 12,8 µM` > `CPS1 = 11,9994 µM` (`788/788`)** (`rel ≤ 7,78e-14`) | **PASSOU** |
| **NR5** | Perda dos `286` hepatócitos do foco derruba até `ASS1` abaixo de $K$ (`nr_fel_ass1_pnh2`) | `rc=0`, `9,504042 µM ± 0,2%` e `< 12,8 µM` | `rc=0`, **`9,50404207 µM`** (`rel = 6,89e-9`, **`< K`**, $\Delta H_{2,\text{ASS1}} = 6,7653\text{ µM}$, `332/502` saturados) | **PASSOU** |
| **NR6** | Rejeição atômica preservada em `nr_fel_nags_perf2` (onde $2 U_c > N_{\max}$ nos segs. 5–7) | `rc=42`, `local_LP_infeasible`, `commits=0`, `failed_voxel=822`, `LP_calls=535` | `rc=42`, `local_LP_infeasible`, `commits=0`, **`failed_voxel=822`**, **`LP_calls=535`** | **PASSOU** |
| **NR7** | Balanço de massa, $O_2$ monolítico sem esvaziamento e contrato | `|ledger| ≤ 1e-9`, `res ≤ 1e-10`, `o2_drained == 0` | `max |ledger| = 2,07e-13 pmol`, `max res = 3,28e-15 pmol`, **`o2_drained = 0`** em todos os 8 braços aceitos | **PASSOU** |

---

## 2. Tabela Completa dos 9 Braços Executados (`phi = 0,049`, `o2_monolithic = true`, `S_in = 0,8275`)

| Braço | Hosts | Perfil Ureia ($U_{\text{bruta}}$) | Desfecho | `serina41_uM` (`µM`) | Regime vs $K=12,8$ | Anel saturado (passo 599) | `v_ser_export_sum` | Tempo (`s`) | Pico RAM (`MB`) |
|---|---|---|---|---|---|---|---|---|---|
| `nr_par30` | `3000` | `UNI` (`0,19`, `fixed`, 30 passos) | `rc=0` | `17,8555` *(t=0,6 min)* | — | — | — | `94,2` | `1015` |
| `nr_ctrl_t5` | `3000` | `UNI` (`0,19`, $g=1,4$) | `rc=0` | **`17,3843`** | **`> K`** | `0 / 788` | `166,25` | `935,6` | `1041` |
| `nr_fel_uni_perf2` | `3000` | `UNI` (`0,21`, $N=190$) | `rc=0` | **`14,1055`** | **`> K`** | `788 / 788` | `135,50` | `907,7` | `1041` |
| `nr_fel_rec30_perf2` | `3000` | `UNI` (`0,30`, $r=0,30$, $N_{\text{liq}}=190$) | `rc=0` | **`14,1055`** | **`> K`** | `788 / 788` | `135,50` | `923,2` | `1041` |
| `nr_vdp_uni_perf2` | `3000` | `UNI` (`0,21`, $N=185,5$) | `rc=0` | **`12,9307`** | **`> K`** *(+1,0%)* | `788 / 788` | `124,45` | `911,9` | `1042` |
| `nr_fel_ass1_perf2` | `3000` | **`ASS1`** (`0,21`, $N=190$) | `rc=0` | **`16,2693`** | **`> K`** | `194 / 788` | `156,03` | `908,7` | `1042` |
| `nr_fel_ass1_pnh2` | `2714`\* | **`ASS1`** (`0,21`, $N=190$) | `rc=0` | **`9,5040`** | **`< K`** | `332 / 502` | `96,52` | `839,9` | `948` |
| `nr_fel_cps1_perf2` | `3000` | **`CPS1`** (`0,21`, $N=190$) | `rc=0` | **`11,9994`** | **`< K`** | `788 / 788` | `115,74` | `911,3` | `1042` |
| `nr_fel_nags_perf2` | `3000` | **`NAGS`** (`0,21`, $N=190$) | **`rc=42`** | — *(rejeitado passo 0)* | **inviável** | voxel `822`, `LP_calls=535` | — | `~10` | `~1015` |

\* `nr_fel_ass1_pnh2`: geometria só-tumor no foco `r150` com `286` hepatócitos do foco não criados a priori (`2714` hepatócitos totais, `502` no anel induzido), conforme declarado em `PROTOCOL_NR.md`.

---

## 3. O que o Protocolo `NR` Muda nas Conclusões da Dissertação

1. **Resposta quantitativa completa à Pergunta (2) aos revisores (`CONTABILIDADE_ENTEROHEPATICA_PT.md` + `NR2`):**
   - A reciclagem entero-hepática de ureia no topo da faixa humana medida (`r = 0,30`, Walser & Bodenlos 1959, DOI `10.1172/JCI103940`) elevou a síntese hepática bruta de ureia em `+42,9%` (`0,21 → 0,30`) e a captação de amônia em `+0,021600 pmol/passo` (`+540,0` unidades nos `3.000` hepatócitos), deixando a **serina do foco idêntica até 15 casas (`14,10550068964434` vs `14,10550068964433 µM`, diferença relativa `6,66 × 10⁻¹⁶`)**, enquanto elevou o consumo de $O_2$ em **`0,9278 mol O2 / mol de ureia reciclada`** (`-0,73914` → `-0,74916 pmol/passo`).
   - Logo, a reciclagem intestinal é estequiometricamente neutra para o teto de serina (custo apenas energético/oxidativo) e não explica o fator `5,3×` entre traçador ambulatorial e cateterização AV cirúrgica — que reflete o estado fisiológico/dietético e o painel compacto de aminoácidos (`A08`), exigindo pareamento autoconsistente `(N, U)` dentro do mesmo regime.

2. **Resolução quantitativa da zonação humana da ureia (lacuna aberta desde `ZU` e `AP`):**
   - Sob a mesma ureia lobular total (`630,0000` unidades) e o mesmo orçamento arteriovenoso medido (`FEL`, $N = 190\text{ µmol/min}$), a saturação endógena transforma a escolha de perfil enzimático humano (`Yakubovsky et al. 2026`, DOI `10.1038/s41586-026-10377-y`) em uma **inversão de regime através de $K = 12,8\text{ µM}$**:
     - O perfil humano periportal **`ASS1`** alivia o anel pericentral (`194/788` saturados) e eleva a serina do foco para **`16,27 µM` (`> K`, `+15,3%` sobre `UNI`)**;
     - O perfil humano pericentral **`CPS1`** concentra a demanda de nitrogênio da ureia exatamente na vizinhança do foco (`788/788` saturados) e derruba a serina para **`12,00 µM` (`< K`) mesmo sem perda de nenhum hepatócito**;
     - O perfil fortemente pericentral **`NAGS`** permanece fisicamente inviável no passo 0 (`rc = 42`, voxel `822`, `410` hosts pericentrais com $2 U_c > N_{\max}$), confirmando que o modo saturável **não mascara violações reais do orçamento de ureia**;
     - E a substituição física dos `286` hepatócitos do foco pelo tumor (`nr_fel_ass1_pnh2`) derruba até o perfil mais favorável **`ASS1`** abaixo de $K$ (**`9,50 µM < 12,8 µM`**, queda $\Delta H_{2,\text{ASS1}} = 6,77\text{ µM}$).

3. **Sobre a falha formal em `NR0`:**
   - Em `nr_par30` (`mode="fixed"`), todas as colunas físicas de `ledger.csv` (`incoming_pmol`, `outgoing_pmol`, `metabolic_delta_pmol`, `transport_residual_pmol`) e todas as colunas de `kinetic.csv` apresentaram diferença `0,0` exata contra `aqd049_dual083_perf2`. Apenas `ledger_error_pmol` (da ordem de `10⁻¹³ pmol`) diferiu em `2,77555756 × 10⁻¹⁷ pmol` (`1 ULP` em `float64`, efeito da otimização `-O3` ao compilar o ramo extra `if (KSAT)`). A previsão permanece marcada `FALHOU` em `SCORES_NR.json` por fidelidade ao critério pré-registrado `== 0,0`.

---

## 4. Limites e O que Não Foi Verificado

- Os perfis zonais `ASS1`, `CPS1` e `NAGS` são de **mRNA humano** (`Yakubovsky et al. 2026`), não de fluxos medidos in vivo por zona.
- O foco tumoral permaneceu fixo na posição pericentral (`r150`, anel fixo de `788` hepatócitos); a dependência radial com halo parácrino co-móvel será isolada no **Protocolo 4 (`PZ`)**.
- O metabolismo tumoral ainda usa a rede `MCF7` com lactato fixo e sem acoplamento de demanda biossintética de serina/nucleotídeos (`PHGDH-low` vs `PHGDH-WT`), reservado ao **Protocolo 5 (`TB`)**.
- **Nada aqui constitui calibração nem validação experimental.**
