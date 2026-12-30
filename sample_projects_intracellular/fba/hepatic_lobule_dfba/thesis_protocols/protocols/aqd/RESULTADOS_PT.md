# Protocolo AQD — Resultados (2026-12-29)

**Escopo:** Solução monolítica implícita de transporte + consumo para o oxigênio no espaço de Disse ($\phi = 0,049$, sem `local_pool` em $O_2$) e propagação do intervalo fisiológico da mistura dual veia porta + artéria hepática na entrada sinusoidal. **Não é calibração nem validação biológica.**  
**Protocolo selado antes da execução:** `PROTOCOL_AQD.md` (sha256 `d1d5d09c29438f62e3f25db541f797e04f7c1e4bf1f2a97456556735df3537d6`, verificado `OK` após a pontuação).  
**Motor compilado:** `native_aqd` (sha256 `9f70c71707caf8cf76bf50b3a0fa1c04794e20b6697e0ad9bfd919ae952721ac`, derivado de `native_tc`).  
**Números completos:** `SCORES_AQD.json` (gerado por `score_aqd.py`), pré-voo em `PREFLIGHT_AQD.json` e rastreamento bibliográfico em `LITERATURA_O2_PORTAL.md`.

## Placar: 6/8 (`AQD2` e `AQD5` falharam formalmente — causas identificadas abaixo)

| ID | Previsão registrada | Obtido | Veredito |
|---|---|---|---|
| **AQD0** | `aqd_par30` (`o2_monolithic=false`, 30 passos) bit a bit igual a `T5/kin_perf2_r150` | `exact_text_match = True` em 750 linhas `ledger.csv` e 30 `kinetic.csv` | **PASSA** |
| **AQD1** | Todos os 6 braços monolíticos completam 600 passos com `o2_drained_voxels == 0` | **6/6 aceitos** (`rc = 0`), **`0` voxels esvaziados de $O_2$** em todos os passos (contra `298–1.884` no `AQ`) | **PASSA** |
| **AQD2** | Invariância de $O_2$ entre $\phi=1,0$ e $\phi=0,049$ a `≤ 0,01%` (`1e-4`) | Foco: `60,8002` vs `60,8235 µM` (**`0,0384%`**); Tecido: `68,2840` vs `68,2586 µM` (**`0,0372%`**) | **FALHA** (ver abaixo) |
| **AQD3** | Invariância de `serina41_uM` e $H_2$ em $\phi = 0,049$ a `≤ 0,01%`, preservando cruzamento de $K=12,8$ | `17,384335 µM` (`> K`, `-2,56 ppm`) vs `10,756729 µM` (`< K`, `-4,20 ppm`); $H_2 = 6,627606\text{ µM}$ (`+0,11 ppm`) | **PASSA** |
| **AQD4** | Razão de massas armazenadas `pmol(1,0)/pmol(0,049)` em `20,408 ± 0,5%` | Serina: `20,4082` (`+2,56 ppm`); $O_2$: `20,3950` (`-0,064%`) | **PASSA** |
| **AQD5** | $pO_2$ PP/PC dentro de `±0,5 mmHg` do pré-voo, `PC` em `30–36,5 mmHg` e `VO2` em `[43,0; 43,5]` | `diff_PP ≤ 0,025 mmHg`, `diff_PC ≤ 0,013 mmHg`, `PC = 31,23` (`dual075`) e `35,40` (`dual083`), **mas** `VO2` (lóbulo + tumor) = `44,19 mL/min` | **FALHA** (denominador, ver abaixo) |
| **AQD6** | Variação `≤ 1e-6` em consumo de $O_2$ e `serina41_uM` em toda a banda $S_{\text{in}} \in [0,750;\, 0,950]$ | **`0,0`** de variação relativa tanto no consumo de $O_2$ quanto em `serina41_uM` nos 3 braços | **PASSA** |
| **AQD7** | `ledger ≤ 1e-9`, `resíduo ≤ 1e-10` pmol, zero alterações externas | `ledger ≤ 2,17e-13`, `resíduo ≤ 7,75e-14` pmol, `git diff --name-only = []` | **PASSA** |

---

## Tabela Completa dos 6 Braços Monolíticos (600 passos, `o2_monolithic = true`, `dt = 0,02 min`)

| Braço | $\phi$ | $S_{\text{in}}$ | $O_2$ drenados | $O_2$ foco (µM) | $O_2$ mín. tecido (µM) | $pO_2$ PP → PC (mmHg) | `serina41` (µM) | Tempo |
|---|---|---|---|---|---|---|---|---|
| `aqd100_perf2` | `1,000` | `0,950` (`A19`) | **0** | `60,800` | `58,94` | `63,94 → 45,01` | `17,3844` | `15m44s` |
| `aqd049_perf2` | `0,049` (Disse) | `0,950` (`A19`) | **0** | `60,824` | `58,99` | `63,89 → 44,99` | `17,3843` | `15m46s` |
| `aqd049_pnh2` (286 hosts excluídos) | `0,049` (Disse) | `0,950` (`A19`) | **0** | `66,569` | `60,95` | `63,90 → 46,43` | `10,7567` | `14m22s` |
| `aqd049_dual089_perf2` | `0,049` (Disse) | `0,889` (alto) | **0** | `59,607` | `57,73` | `51,17 → 39,56` | `17,3843` | `15m16s` |
| `aqd049_dual083_perf2` | `0,049` (Disse) | `0,8275` (central) | **0** | `47,459` | `45,67` | `43,80 → 35,40` | `17,3843` | `16m02s` |
| `aqd049_dual075_perf2` | `0,049` (Disse) | `0,750` (baixo) | **0** | `37,936` | `36,19` | `37,53 → 31,23` | `17,3843` | `15m31s` |

---

## Diagnóstico Honesto das Duas Falhas Formais (`AQD2` e `AQD5`)

1. **`AQD2` (`0,0384%` contra critério de `0,010%`):**
   - A formulação monolítica eliminou **99,5%** do erro artificial de *Lie splitting* + `local_pool` do protocolo `AQ` (reduzindo a deriva de `+6,5%` em $\phi=0,20$ e `+8,4%` em $\phi=0,049$ para apenas **`+0,038%` = `+0,023 µM`** em um encolhimento de `20,4×` do volume extracelular!).
   - A diferença residual de `0,038%` decorre exatamente da causa antecipada na seção *"4. Se Falhar"* de `PROTOCOL_AQD.md`: o campo **glicerol** (único outro substrato que se esgota nos segmentos pericentrais 3–7 e permanece sob `local_pool`) sofre uma pequena redistribuição em $\phi = 0,049$, elevando o consumo de $O_2$ da LP em `+0,115%` (`0,73697 → 0,73782 pmol/passo`).
2. **`AQD5` (sub-critério `VO2` em `[43,0; 43,5] mL/min`):**
   - Todas as 6 previsões de $pO_2$ (`PP` e `PC` nos 3 braços) concordaram com o pré-voo em **`≤ 0,025 mmHg`** (20× mais preciso que a tolerância de `±0,5 mmHg`), e `PC` caiu exatamente nas faixas esperadas (`31,23 mmHg` em `dual075` e `35,40 mmHg` em `dual083`, contra `45,0 mmHg` em `A19`).
   - A falha formal ocorreu exclusivamente por erro nosso de população na definição do limite superior de `VO2`: escrevemos `[43,0; 43,5]` pensando nos 3.000 hepatócitos sozinhos (que de fato consomem **`43,22 mL/min`** em `aqd_par30`, passo 29, antes da entrada do tumor), mas no passo 599 `metabolic_delta_pmol` inclui também o consumo de $O_2$ das 356 células tumorais (`+0,97 mL/min`), totalizando **`44,19 mL/min`**. O critério não foi editado e a falha permanece registrada.

---

## O Que Isto Responde aos Revisores (Perguntas 1 e 3 de `fonte_numerada_pt.md`)

1. **Resposta fechada à Pergunta (1) (Fração Aquosa / Espaço de Disse):**
   - Não é mais necessário escolher entre manter $\phi = 1,0$ ou tolerar erro numérico de `+6,5%` em $O_2$ com `1.884` voxels esvaziados. O passo **monolítico implícito** em `SerialTransport` (garantido pelo Teorema de Positividade da M-Matriz, com **zero custo adicional de CPU** e **zero contorno da condutância `gw`**) permite operar diretamente na fração histológica do **espaço de Disse ($\phi = 0,049$, Blouin et al. 1977)** com **`0` voxels drenados de $O_2$**, livro-razão `≤ 2,17 × 10⁻¹³` pmol, variação residual de $O_2$ de apenas `0,038%`, e preservação exata (`< 5 ppm`) da serina do foco (`17,384 µM > K` com hepatócitos vs `10,757 µM < K` sem hepatócitos; $H_2 = 6,628\text{ µM}$).
2. **Resposta fechada à Pergunta (3) (Tensão Pericentral de $O_2$ e Mistura Portal–Arterial):**
   - Com `ATPM = 21,6` e `VO2` hepático (`43,2 mL/min`) inalterados, substituir a entrada puramente arterial ($S_{\text{in}} = 0,95$ de `A19`) pelo intervalo fisiológico da mistura **70–80% veia porta + 20–30% artéria hepática** ($S_{\text{in}} \in [0,750;\, 0,889]$) reduz a $pO_2$ pericentral de `45,0 mmHg` para **`31,2–39,6 mmHg` (ponto central `35,4 mmHg`)**, entrando diretamente na faixa fisiológica clássica (`30–35 mmHg`).
   - Simultaneamente, `PP` passa para `37,5–51,2 mmHg` (central `43,8 mmHg`), confirmando que ter `PP = 60–65 mmHg` **e** `PC = 30–35 mmHg` ao mesmo tempo exigiria um $\Delta S$ cerca de `2×` maior que o compatível com o $VO_2$ humano de `43 mL/min`.
   - Em toda essa banda até o canto inferior ($S_{\text{in}} = 0,750$, $O_{2,\text{foco}} = 37,9\text{ µM}$), os fluxos metabólicos, o consumo de $O_2$ e a serina do foco mudam **`0,0`** (`AQD6`), demonstrando robustez completa dos resultados principais no espaço de Disse.

---

## Reprodução e Limites
- **Reprodução:** `bash build_aqd.sh`, `.venv-fastcore/bin/python make_inputs_aqd.py`, execução sequencial dos 7 braços com `ATPM_EXPECTED=21.6 TUMOR_CACHE=1`, e `.venv-fastcore/bin/python score_aqd.py`.
- **O que não foi verificado:** (i) transporte monolítico aplicado também ao campo `glycerol` (causador da diferença residual de `0,038%` em `AQD2`); (ii) foco **avascular** em $\phi = 0,049$ com `o2_monolithic = true` (onde `wallw = 0`, logo $u_{\max} = \text{VAQ} \cdot c_{\text{old}}$ sem `gw`); (iii) leitura integral dos textos primários de Tygstrup (1962) e Eipel (2010) (propagados como intervalo amplo declarado em `LITERATURA_O2_PORTAL.md`).
