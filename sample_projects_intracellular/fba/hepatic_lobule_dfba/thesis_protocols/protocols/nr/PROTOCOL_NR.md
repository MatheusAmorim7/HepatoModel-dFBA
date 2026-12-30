# Protocolo NR — Reciclagem Entero-Hepática e Saturação Endógena de Serina sob Zonação Humana da Ureia (2026-12-29)

Registrado **antes** de criar o código C++ do motor `native_nr`, compilar ou executar qualquer simulação nativa.  
**Natureza:** Experimento computacional mecanístico pré-registrado e análise de sensibilidade com propagação de incerteza sobre o mapa de regimes. **Não é calibração nem validação biológica.**

---

## 1. Por quê

Este protocolo resolve duas limitações centrais identificadas na auditoria do relatório de 23/12/2026 (`notebooks/report_full_2026_12_23/fonte_numerada_pt.md`, seções 3.4, 3.5 e Pergunta 2 aos revisores) e nos protocolos anteriores `ZU` e `AP`:

1. **O gargalo tudo-ou-nada da troca imposta de serina (`ZU` e `AP`):**
   - No protocolo `ZU` (`notebooks/lobule_urea_zonation_2026_12_08/RESULTADOS_PT.md:27-53`), as previsões `ZU1`, `ZU3` e `ZU7` (ordenamento da serina entregue ao foco sob os perfis humanos de mRNA `ASS1 > UNI > CPS1 > NAGS` de Yakubovsky et al., *Nature* 2026, DOI `10.1038/s41586-026-10377-y`) resultaram **inavaliáveis** porque a exportação de serina estava cravada como igualdade (`lower = upper`), produzindo `12,754 µM` idênticos em todos os braços viáveis.
   - No protocolo `AP` (`notebooks/lobule_assumption_propagation_2026_12_08/RESULTADOS_PT.md:10-20, 62-75`), sob a lei cinética $J = E - P C$ também imposta como igualdade (`lower = upper = J`), qualquer hepatócito cujo teto estequiométrico local de nitrogênio $s_{\max,c} = 0,43154\,g - 2 U_c$ caísse abaixo de $J$ abortava o passo 0 (`rc = 42`, `commits = 0`). Assim, o orçamento de nitrogênio decidia apenas **se o braço existia** (com dispersão `0,0 µM` entre os aceitos), impedindo medir **quanta serina** o lóbulo entrega ao foco metastático sob `VDP_U021`, `ASS1` e `CPS1` no regime arteriovenoso medido (`FEL`, $N = 190\text{ µmol/min}$, $U_{\text{mean}} = 0,21$).
   - **Solução mecanística sem pós-processamento:** Em hepatócitos induzidos (`E_c > 0`), substituir a igualdade artificial `v_ser == E_c - P_c C` pela faixa cinética fisiológica **`-P_c C <= v_ser <= E_c - P_c C`** acoplada a uma recompensa linear no objetivo L1 (`SERINE_REWARD = 200`, idêntica em escala ao `GLUCOSE_REWARD = 200` já adotado na seção 2.6 do relatório, `fonte_numerada_pt.md:23`). O pré-voo no LP real de 225 reações (`PREFLIGHT_NR.json`, chave `reward_scan`) comprova que `W = 200` seleciona endogenamente $v_{\text{ser},c} = \min(E_c - P_c C,\, s_{\max,c})$ com erro `0,0` e sem ativar ciclos espúrios (diferença na norma L1 `≤ 1,14e-13`), mantendo rejeição atômica (`rc = 42`) sempre que a própria tarefa de ureia exceder a retenção máxima de nitrogênio ($s_{\max,c} < 0$, como em `NAGS`).

2. **Pergunta (2) aos revisores — Reciclagem entero-hepática de ureia (`CONTABILIDADE_ENTEROHEPATICA_PT.md`):**
   - A hidrólise bacteriana intestinal de `15%–30%` da ureia sintetizada (`Walser & Bodenlos 1959`, DOI `10.1172/JCI103940`, propagada como intervalo $r \in [0,15;\, 0,30]$) eleva a síntese hepática bruta $U_{\text{bruta}} = U_{\text{liq}} / (1 - r)$ enquanto devolve estequiometricamente $+2(U_{\text{bruta}} - U_{\text{liq}})$ de amônia portal extraída em primeira passagem (`van de Poll et al. 2008`, DOI `10.1152/ajpgi.00333.2007`).
   - Testamos diretamente no motor espacial completo ($\phi = 0,049$, Espaço de Disse + $O_2$ monolítico + entrada dual portal–arterial $S_{\text{in}} = 0,8275$ do Protocolo `AQD`) o topo do intervalo ($r = 0,30$: `+42,86%` de síntese bruta de ureia), verificando simultaneamente a **invariância exata da serina do foco** e o **aumento predito do consumo hepático de $O_2$** pela ressíntese energética de ureia.

---

## 2. Desenho

### 2.1 Base de código
- Cópia isolada de `notebooks/gemini_aq_disse_portal_o2_2026_12_29/src/` (`native_aqd`, sha256 `9f70c71707caf8cf76bf50b3a0fa1c04794e20b6697e0ad9bfd919ae952721ac`) — que já incorpora o cache `TumorLP` (`TC`), a fração aquosa do Espaço de Disse (`aqueous_fraction="0.049"`) e o transporte monolítico de $O_2$ (`o2_monolithic="true"`) — para `notebooks/gemini_nitrogen_recycling_saturation_2026_12_29/src/`, compilada como `native_nr`.
- **Dois atributos XML opcionais novos** em `<kinetic_exchange ... mode="saturable" serine_reward="200">`:
  - Padrão quando omitidos: `mode="fixed"`, `serine_reward="0"` → executa exatamente o código de `native_aqd` (paridade bit a bit verificada em `nr_par30`).
  - Quando `mode="saturable"` e `serine_reward="200"`:
    1. Em `JointTemplate` (`src/joint.h` copiado localmente para `notebooks/gemini_nitrogen_recycling_saturation_2026_12_29/src/`), se `SERINE_REWARD > 0` e `SERINE_COL >= 0`, soma `-SERINE_REWARD / k` a `cost[off + SERINE_COL]`.
    2. Na fase `kinetic_exchange`, para cada hepatócito `c`:
       - Se `KE[c] == 0` (fora do anel induzido): `lower[c][KJ] = upper[c][KJ] = -KP[c] * C` (captação cinética basal inalterada).
       - Se `KE[c] > 0` (no anel induzido): `lower[c][KJ] = -KP[c] * C` e `upper[c][KJ] = KE[c] - KP[c] * C`, atualizando igualmente `sbml_model.reactions[KJ]->setLowerBound(...)` e `setUpperBound(...)` antes do `joint_lp` (mantendo o certificado `Scheduler_bound_invariance` intacto).
    3. Após o commit de cada passo aceito em `mode="saturable"`, grava `serine_realized.csv` com `step,v_ser_sum,v_ser_export_sum,v_ser_uptake_sum,n_ring_active,n_ring_saturated` (onde um host induzido `KE[c] > 0` é contado em `n_ring_saturated` quando `selected[c][KJ] < upper[c][KJ] - 1e-7`).

### 2.2 Configuração comum e tabela dos 9 braços
Todos os braços usam a base física estabelecida no Protocolo `AQD` (`aqd049_dual083_perf2`):
- Espaço de Disse $\phi = 0,049$ (`VAQ = 0,000392 nL`), `o2_monolithic="true"`, mistura portal–arterial central $S_{\text{in}} = 0,8275$ ($C_{\text{in},O_2} = 0,064667\text{ mM}$, $\beta = 113,8872$, $\beta_F = 196,6964$), `ATPM = 21,6`, dieta sem serina/glicina (`Cin_ser = 0`), foco tumoral `r150` perfundido (`178` voxels tumorais, `2` células MCF7/voxel = `356` células tumorais entrando no passo `200`, `wall_off = 0`), capacidade induzida no anel `E = 0,2241`, `P = 0,82629`, `dt = 0,02 min`.

| Braço | Passos | Hosts (`ocupados`) | Modo cinético (`W`) | Orçamento N ($g$) | Tarefa média $U$ e Perfil Zonal | Ajuste de Reciclagem ($r$) | O que testa |
|---|---|---|---|---|---|---|---|
| `nr_par30` | `30` | `3000` (`1884`) | `fixed` (`0`) | `T5` (`g = 1,4000`) | `0,19` (`UNI`) | `r = 0` | Paridade bit a bit com `native_aqd` (`aqd049_dual083_perf2`) |
| `nr_ctrl_t5` | `600` | `3000` (`1884`) | `saturable` (`200`) | `T5` (`g = 1,4000`) | `0,19` (`UNI`) | `r = 0` | Controle não saturado ($s_{\max} = 0,2242 > E$): equivalência `saturable` vs `fixed` |
| `nr_fel_uni_perf2` | `600` | `3000` (`1884`) | `saturable` (`200`) | `FEL` `190 µmol/min` (`1,371837`) | `0,21` (`UNI`) | `r = 0` | Referência AV uniforme saturada (`788/788` no teto $s_{\max} = 0,1720$) |
| `nr_fel_rec30_perf2` | `600` | `3000` (`1884`) | `saturable` (`200`) | `FEL` líquido (`1,371837`) | $U_{\text{bruta}} = 0,30$ (`UNI`) | `r = 0,30` (`+0,180` captação `NH3`/host; $C_{\text{in,NH}_3} = 0,305814\text{ mM}$) | Teorema do cancelamento entero-hepático (serina idêntica + custo extra de $O_2$) |
| `nr_vdp_uni_perf2` | `600` | `3000` (`1884`) | `saturable` (`200`) | `VDP` `185,5 µmol/min` (`1,339346`) | `0,21` (`UNI`) | `r = 0` | Resgate do par `VDP_U021` (rejeitado no `AP`) e teste na margem `+1,0%` acima de $K$ |
| `nr_fel_ass1_perf2` | `600` | `3000` (`1884`) | `saturable` (`200`) | `FEL` `190 µmol/min` (`1,371837`) | `0,21` (**`ASS1`** periportal humano) | `r = 0` | Ganho de serina do foco quando a ureia segue o perfil humano periportal `ASS1` |
| `nr_fel_ass1_pnh2` | `600` | `2714` (`1706`)\* | `saturable` (`200`) | `FEL` `190 µmol/min` (`1,371837`) | `0,21` (**`ASS1`** periportal humano) | `r = 0` | Efeito da substituição dos `286` hepatócitos do foco pelo tumor sob perfil `ASS1` |
| `nr_fel_cps1_perf2` | `600` | `3000` (`1884`) | `saturable` (`200`) | `FEL` `190 µmol/min` (`1,371837`) | `0,21` (**`CPS1`** pericentral humano) | `r = 0` | Queda abaixo de $K = 12,8\text{ µM}$ sob perfil pericentral `CPS1` **mesmo com hosts intactos** |
| `nr_fel_nags_perf2` | `600` (previsto abortar no passo `0`) | `3000` (`1884`) | `saturable` (`200`) | `FEL` `190 µmol/min` (`1,371837`) | `0,21` (**`NAGS`** pericentral forte) | `r = 0` | Preservação da rejeição atômica (`rc = 42`, `commits = 0`, voxel `822`) onde $2 U_c > N_{\max}$ |

\* *Declaração contratual de geometria só-tumor no foco:* `nr_fel_ass1_pnh2` usa exatamente a mesma malha celular `cells.csv` de `T5/kin_pnh2_r150` e `AQD/aqd049_pnh2`, em que os `286` hepatócitos localizados dentro dos `178` voxels do foco tumoral `r150` não são criados a priori (`2714` hepatócitos totais, `502` no anel induzido). Nos braços de `3000` hepatócitos, a ureia total imposta ao lóbulo é idêntica entre `UNI`, `ASS1`, `CPS1` e `NAGS` a menos da discretização dos pesos zonais normalizados de `scenarios8.py` (conferida no script de geração).

---

## 3. Previsões Numeradas (População, Denominador e Critério Fixados Antes das Corridas)

Valores da réplica espacial e do LP de 225 reações calculados antes da compilação e gravados em `PREFLIGHT_NR.json`. Em todas as previsões de concentração no foco, `serina41_uM` é a média aritmética da concentração extracelular de serina (bloco `available` de `states.f64.gz` dividido por `VAQ = 0,000392 nL`, em `µM`) sobre os **41 voxels centrais do foco (`F41`) no passo `599`**.

- **NR0 — Paridade bit a bit com modo desligado (`nr_par30`, 30 passos):**
  - População: todas as `750` linhas de `ledger.csv` e `30` linhas de `kinetic.csv` de `nr_par30` comparadas às primeiras `750` e `30` linhas de `aqd049_dual083_perf2`.
  - Critério: diferença numérica máxima absoluta `= 0,0` (`exact_match = True`).

- **NR1 — Equivalência exata no regime não saturado (`nr_ctrl_t5` vs `aqd049_dual083_perf2`, 600 passos):**
  - Raciocínio: Em `T5` ($g = 1,4$, $U = 0,19$), o teto por hepatócito é $s_{\max,\text{LP}} = 0,224198 > E = 0,2241$. Portanto, `0` dos `788` hepatócitos induzidos devem saturar por nitrogênio (`n_ring_saturated == 0` no passo `599`), e a solução endógena com `W = 200` deve reproduzir a lei cinética imposta.
  - População e denominador: `serina41_uM` nos 41 voxels `F41` no passo `599` (denominador: `17,384335 µM` de `aqd049_dual083_perf2`) e contagem `n_ring_saturated` sobre os `788` hosts induzidos.
  - Critério: `rc == 0`, `n_ring_saturated(step=599) == 0` e `|serina41_uM(nr_ctrl_t5) / 17,38433503 - 1| <= 1e-4`.

- **NR2 — Teorema do Cancelamento da Reciclagem Entero-Hepática (`nr_fel_rec30_perf2` vs `nr_fel_uni_perf2`, 600 passos):**
  - Raciocínio (`CONTABILIDADE_ENTEROHEPATICA_PT.md`, seção 3): Aumentar a síntese bruta de ureia em `+42,86%` ($U_{\text{bruta}} = 0,30$ vs $0,21$, $r = 0,30$) junto com o retorno estequiométrico portal de amônia (`+0,180` unid./host e $+\Delta C_{\text{in,NH}_3} = +0,066977\text{ mM}$) deve cancelar identicamente no teto de serina (`serina41_uM = 14,105501 µM` em ambos), enquanto eleva a captação metabólica total de amônia em `+540,0` unidades (`+0,021600 pmol/passo`) e aumenta o consumo metabólico total de $O_2$ em `~0,83–0,95 mol O2 / mol ureia reciclada` (`+250,5` unidades nos 3.000 hosts = `+0,01002 pmol/passo`, ou `+1,36%` sobre o consumo total `hosts + tumor` de `-0,7366 pmol/passo`).
  - População e denominador:
    1. `serina41_uM` nos 41 voxels `F41` no passo `599` (`nr_fel_rec30_perf2` dividido por `nr_fel_uni_perf2`);
    2. Variação de `|metabolic_delta_pmol|` do campo `oxygen` no passo `599` de `ledger.csv` (população explícita: **soma `3.000 hepatócitos + 356 células tumorais`**, como gravado em `ledger.csv`), normalizada pelos `270,0 × 4e-5 = 0,010800 pmol/passo` de ureia reciclada nos 3.000 hepatócitos.
  - Critérios:
    1. `|serina41_uM(nr_fel_rec30_perf2) / serina41_uM(nr_fel_uni_perf2) - 1| <= 1e-4` (invariância `< 0,01%`);
    2. Razão molar incremental de $O_2$ da reciclagem `( |delta_O2(rec30)| - |delta_O2(uni)| ) / 0,010800` dentro de **`[0,78; 1,00] mol O2 / mol ureia reciclada`**.
  - *Por que pode falhar:* Se em algum voxel pericentral o transporte vascular/intersticial da amônia reciclada não entregar os `+0,180` unid./host a todos os hepatócitos do anel, ou se a competição com o tumor desviar o roteamento L1 de carbono/energia, a serina cairá ou o custo de $O_2$ sairá da faixa estequiométrica.

- **NR3 — Resgate contínuo do orçamento `VDP_U021` na margem do limiar (`nr_vdp_uni_perf2`, 600 passos):**
  - Raciocínio: No protocolo `AP`, `VDP_U021` ($N = 185,5\text{ µmol/min}$, $U = 0,21$, $s_{\max} = 0,157933$) foi rejeitado no passo 0 porque $s_{\max} < E$. Sob saturação endógena, todos os `788/788` hosts induzidos operam no teto `0,157933`, entregando no pré-voo `serina41_uM = 12,930729 µM` — apenas `+0,1307 µM` (`+1,02%`) acima de $K = 12,8\text{ µM}$!
  - População e denominador: `serina41_uM` nos 41 voxels `F41` no passo `599` (denominador: pré-voo `12,930729 µM`) e `n_ring_saturated` sobre `788` hosts induzidos.
  - Critérios: `rc == 0` (600 passos completos), `n_ring_saturated(step=599) == 788`, `|serina41_uM / 12,930729 - 1| <= 2e-3` e **`serina41_uM > 12,8 µM`**.
  - *Por que pode falhar genuinamente:* Como a margem prevista sobre $K = 12,8\text{ µM}$ é de apenas **`+0,13 µM` (`+1,0%`)**, qualquer esgotamento compartilhado local de aminoácidos/glicerol ou desvio de transporte `> 1,0%` fará `serina41_uM` cruzar para baixo de `12,8 µM`, invertendo o veredito qualitativo!

- **NR4 — Ordenamento quantitativo sob zonação humana da ureia e inversão de regime `ASS1 > UNI > K > CPS1` (`nr_fel_ass1_perf2`, `nr_fel_uni_perf2`, `nr_fel_cps1_perf2`):**
  - Raciocínio: Esta previsão realiza a medição que ficou inavaliável em `ZU1`/`ZU3`/`ZU7`. Sob o mesmo orçamento arteriovenoso `FEL` ($N = 190\text{ µmol/min}$, $U_{\text{mean}} = 0,21$) e todos os `3.000` hepatócitos presentes:
    - **`ASS1` (humano periportal):** alivia a ureia na zona pericentral do anel; apenas `194/788` hosts saturam no pré-voo e `serina41_uM = 16,269329 µM` (`> 12,8 µM`, `+15,34%` acima de `UNI`);
    - **`UNI` (uniforme):** `788/788` hosts saturam em `0,171952`, dando `serina41_uM = 14,105501 µM` (`> 12,8 µM`);
    - **`CPS1` (humano pericentral):** concentra ureia na zona do foco; `788/788` hosts saturam em `[0,1408; 0,1562]`, derrubando `serina41_uM = 11,999398 µM` (**`< 12,8 µM` mesmo sem perda de nenhum hepatócito!**).
  - Critérios:
    1. Todos os 3 braços completam 600 passos (`rc == 0`) e concordam com o pré-voo em `serina41_uM` dentro de `<= 2e-3` relativo (`0,2%`);
    2. Ordenamento estrito **`serina41_uM(ASS1) > serina41_uM(UNI) > 12,8 µM > serina41_uM(CPS1)`**;
    3. Em `nr_fel_ass1_perf2`, `n_ring_saturated(step=599)` fica em `[180, 210]` (de `788`), enquanto em `nr_fel_uni_perf2` e `nr_fel_cps1_perf2` `n_ring_saturated(step=599) == 788`.

- **NR5 — A perda dos hepatócitos do foco derruba até o perfil humano periportal favorável `ASS1` abaixo de $K$ (`nr_fel_ass1_pnh2` vs `nr_fel_ass1_perf2`):**
  - Raciocínio: Mesmo no perfil humano mais favorável à exportação pericentral (`ASS1`, `16,2693 µM` com hepatócitos no foco), substituir os `286` hepatócitos do foco pelo tumor (`2714` hosts restantes, `502` no anel) remove os exportadores locais e aumenta a demanda relativa sobre os vizinhos (`332/502` saturados no pré-voo), derrubando `serina41_uM` para **`9,504042 µM` (`< 12,8 µM`, queda $\Delta H_{2,\text{ASS1}} = 6,7653\text{ µM}$)**.
  - Critérios: `rc == 0`, `|serina41_uM(nr_fel_ass1_pnh2) / 9,504042 - 1| <= 2e-3` e **`serina41_uM(nr_fel_ass1_pnh2) < 12,8 µM`**.

- **NR6 — Preservação da rejeição atômica onde a ureia sozinha viola o orçamento por hepatócito (`nr_fel_nags_perf2`):**
  - Raciocínio: A saturação endógena permite ao hepatócito reduzir sua exportação de serina até zero (ou captar `-P C`), mas **não relaxa a tarefa de ureia nem o ATP**. No perfil fortemente pericentral `NAGS` ($N = 190$, $U_{\text{mean}} = 0,21$), o modo saturável resgata os segmentos intermediários 3–4 (onde $0 \le s_{\max,c} < E$, deslocando a falha do voxel `626` do protocolo `AP`), mas nos segmentos pericentrais 5–7 há `410` hepatócitos em `256` voxels com $s_{\max,c} < 0$ ($2 U_c > 0,43154\,g$). Na varredura crescente `v = 0..2499`, o primeiro voxel inviável previsto é **`failed_voxel == 822`** (`535º` voxel ocupado → `LP_calls == 535`), segmento 5 (`host 1904`, $U = 0,3103$, $s_{\max} = -0,0287$).
  - Critério: `rc == 42`, `kind == "local_LP_infeasible"`, `commits == 0`, `failed_voxel == 822` e `LP_calls == 535`.
  - *Por que pode falhar:* Se algum voxel ocupado anterior (`v < 822`) falhar por estoque extracelular compartilhado no passo 0 em $\phi = 0,049$, `failed_voxel` será `< 822`.

- **NR7 — Integridade numérica, transporte monolítico de $O_2$ e contrato científico:**
  - População: todos os 25 campos × 600 passos nos 7 braços de 600 passos aceitos (e `nr_par30`).
  - Critérios:
    1. `|ledger_error_pmol| <= 1e-9` e `max_residual_pmol <= 1e-10` em `o2_monolithic.json`;
    2. `o2_drained_voxels_total == 0` em todos os braços completos;
    3. `0` reparos pós-otimização, `0` clipping, `ATPM = 21,6` inalterado e `0` arquivos rastreados ou externos à pasta `notebooks/gemini_nitrogen_recycling_saturation_2026_12_29/` modificados (`git status` limpo).

---

## 4. Se Falhar

- Se **NR2** falhar: o cancelamento estequiométrico local entre síntese bruta de ureia e retorno portal de amônia é quebrado pelo gradiente espacial ao longo do sinusoide ou pelo roteamento L1, obrigando a incluir explicitamente $r \in [0,15;\, 0,30]$ como eixo separado do mapa de regimes.
- Se **NR3** falhar (`serina41_uM <= 12,8 µM` em `VDP_U021`): a fronteira crítica de aporte arteriovenoso de nitrogênio para cruzar $K$ sob tarefa uniforme fica estritamente entre `185,5` e `190,0 µmol/min` mesmo com saturação endógena.
- Se **NR4** falhar: a zonação humana das enzimas do ciclo da ureia (`ASS1` vs `CPS1`) não separa o regime acima/abaixo de $K = 12,8\text{ µM}$ como previsto pela réplica analítica.
- Se **NR6** falhar com `rc == 0` ou `failed_voxel != 822`: indicaria violação na restrição de ureia/captação basal (se `rc == 0`) ou co-limitação de estoque extracelular antes do segmento 5 (se `failed_voxel < 822`).

---

## 5. Fora do Escopo

- Alterar `ATPM = 21,6`, `ge`, `gw`, `E = 0,2241`, `P = 0,82629`, `K = 12,8 µM`, `dt = 0,02`, $\phi = 0,049$, $S_{\text{in}} = 0,8275$ ou as redes SBML (`host_atpm21.6.xml`) e tumoral (`mcf7_base.lp.txt`).
- Mover a posição do foco tumoral ou do halo parácrino (reservado ao **Protocolo 4 — `PZ`**).
- Introduzir demanda biossintética tumoral `PHGDH-low` vs `PHGDH-WT` ou glicólise livre (reservado ao **Protocolo 5 — `TB`**).
- Modificar qualquer arquivo fora de `notebooks/gemini_nitrogen_recycling_saturation_2026_12_29/` ou executar qualquer comando Git de escrita.

---

## 6. Custo Computacional Estimado

Com o cache `TumorLP` (`TC`, speedup `5,25×`) e transporte monolítico de $O_2$ (`AQD`):
- Compilação de `native_nr`: `~25 s`.
- `nr_par30` (`30` passos): `~1 min`.
- `nr_fel_nags_perf2` (rejeição prevista no passo `0`, `535` chamadas de LP): `~10 s`.
- `7` braços completos de `600` passos (`~15,7–16,2 min` cada, rodados **estritamente 1 por vez**, pico de RAM `~1,07 GB` cada): **`~112 minutos`** no total (podendo ser executados em 2 blocos sequenciais: Bloco 1 com `nr_par30`, `nr_fel_nags_perf2`, `nr_ctrl_t5`, `nr_fel_uni_perf2` e `nr_fel_rec30_perf2` [`~50 min`]; Bloco 2 com `nr_vdp_uni_perf2`, `nr_fel_ass1_perf2`, `nr_fel_ass1_pnh2` e `nr_fel_cps1_perf2` [`~64 min`]).
- Espaço em disco em `notebooks/gemini_nitrogen_recycling_saturation_2026_12_29/runs/`: `~7,5 GB`.
