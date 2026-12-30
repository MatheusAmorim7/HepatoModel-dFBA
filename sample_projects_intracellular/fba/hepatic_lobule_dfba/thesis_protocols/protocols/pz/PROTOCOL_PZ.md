# Protocolo PZ — Halo Parácrino Co-Móvel (`CXCL5 → PHGDH`) × Posição Radial × Zonação Humana da Ureia (2026-12-29)

Registrado e selado (`PROTOCOL_PZ.sha256`) **antes** de executar qualquer simulação deste protocolo.  
**Natureza:** Experimento computacional mecanístico pré-registrado sobre o mapa de regimes no Espaço de Disse ($\phi = 0,049$, $O_2$ monolítico, mistura portal–arterial $S_{\text{in}} = 0,8275$, saturação endógena de serina). **Não é calibração nem validação biológica.**

---

## 1. Por quê

No protocolo legado `PF` (`notebooks/lobule_focus_position_pf_2026_12_16/RESULTADOS_PT.md:1-18`), mover um foco metastático de `40` voxels (`r = 70 µm`) da região periportal (`pf_pp_r075`, `11,91 µM < K`) para a pericentral (`pf_pc_r075`, `15,23 µM > K`, razão `1,28×`) mostrou vantagem pericentral — **porém com um confundidor estrutural declarado**: o anel de `788` hepatócitos exportadores de serina (`PHGDH+`) permaneceu **estático na região pericentral**, enquanto apenas o tumor mudou de posição.

Biologicamente, a indução de `PHGDH` nos hepatócitos adjacentes é um sinal **parácrino** (`CXCL5 → PHGDH`, `Ganguly et al., Nature 2026`, extensão mínima medida `244 µm` na Fig. 1g): onde quer que a micrometástase se instale ao longo do eixo porto-central, o halo indutor de raio `244 µm` **move-se com o foco**.

Este protocolo remove esse confundidor e testa pela primeira vez o cruzamento entre:
1. **Posição radial do complexo `{foco + halo parácrino co-móvel (244 µm)}`:** Periportal (`PP`, centro `(-330, 0)`, segmentos `1–3`), Médio-Zonal (`MZ`, centro `(-210, 0)`, segmentos `3–5`) e Pericentral (`PC`, centro `(-70, 0)`, segmentos `5–7`);
2. **Zonação humana das enzimas do ciclo da ureia (`Yakubovsky et al., Nature 2026`, DOI `10.1038/s41586-026-10377-y`):** Uniforme (`UNI`), Periportal (`ASS1`) e Pericentral (`CPS1`), sob o orçamento arteriovenoso medido `FEL` ($N = 190\text{ µmol/min}$, $U_{\text{mean}} = 0,21$) e exportação saturável endógena validada no Protocolo `NR`.

**Pergunta central:** Quando o halo parácrino acompanha o tumor, o nicho metabólico acima de $K = 12,8\text{ µM}$ permanece pericentral ou **inverte de posição** conforme o perfil zonal humano do ciclo da ureia?

---

## 2. Desenho

### 2.1 Motor (sem nenhuma alteração de código)
- Binário `native_nr` idêntico ao validado no Protocolo `NR`:
  `notebooks/gemini_nitrogen_recycling_saturation_2026_12_29/native_nr`  
  (`sha256`: `ad4a36d84c8ad53eed19f0e2f520d350e4abada0556519671e08b58335191655`).

### 2.2 Configuração comum e tabela dos 7 braços (`600` passos, `dt = 0,02 min`, tumor entra no passo `200`)
Todos os 7 braços usam a base física validada em `AQD` + `NR`:
- Espaço de Disse $\phi = 0,049$, `o2_monolithic="true"`, mistura portal–arterial central $S_{\text{in}} = 0,8275$, `ATPM = 21,6`, dieta `-SG` (`Cin_ser = 0`), orçamento arteriovenoso `FEL` ($N = 190\text{ µmol/min}$, $g = 1,37183746$), $U_{\text{mean}} = 0,21$, troca cinética `mode="saturable" serine_reward="200"`, `E = 0,2241`, `P = 0,82629`;
- Foco metastático perfundido (`wall_off = 0`) de **`40` voxels** (`r = 70 µm`, `2` células MCF7/voxel = `80` células tumorais);
- **Geometria só-tumor no foco (`pnh`, idêntica ao protocolo `PF`), com contagem de hepatócitos do foco excluídos a priori explicitamente declarada por posição:** `68` em `PP` (`2932` hosts ativos), `67` em `MZ` (`2933` hosts ativos) e `63` em `PC` (`2937` hosts ativos);
- **Halo parácrino co-móvel:** todos os hepatócitos ativos a distância euclidiana `≤ 244 µm` do centro do foco recebem `E = 0,2241` (`561` hosts em `PP`, `683` em `MZ`, `685` em `PC`).

| Braço | Posição (`centro µm`, segs) | Setores do foco | Hosts ativos (`excluídos`) | Halo co-móvel (`≤ 244 µm`) | Perfil de Ureia ($U_{\text{mean}} = 0,21$) | Pré-voo `serina_foco_uM` (`PREFLIGHT_PZ.json`) |
|---|---|---|---|---|---|---|
| `pz_uni_pp` | `PP` `(-330, 0)`, segs `1–3` | `[3]` | `2932` (`68`) | `561` | `UNI` (uniforme) | `10,8872 µM` (`< K`) |
| `pz_uni_mz` | `MZ` `(-210, 0)`, segs `3–5` | `[3]` | `2933` (`67`) | `683` | `UNI` (uniforme) | `12,5486 µM` (`< K`) |
| `pz_uni_pc` | `PC` `( -70, 0)`, segs `5–7` | `[2, 3, 4]` | `2937` (`63`) | `685` | `UNI` (uniforme) | `12,3942 µM` (`< K`) |
| `pz_ass1_pp` | `PP` `(-330, 0)`, segs `1–3` | `[3]` | `2932` (`68`) | `561` | **`ASS1`** (periportal humano) | `10,2070 µM` (`< K`) |
| `pz_ass1_pc` | `PC` `( -70, 0)`, segs `5–7` | `[2, 3, 4]` | `2937` (`63`) | `685` | **`ASS1`** (periportal humano) | **`14,6564 µM` (`> K`)** |
| `pz_cps1_pp` | `PP` `(-330, 0)`, segs `1–3` | `[3]` | `2932` (`68`) | `561` | **`CPS1`** (pericentral humano) | `10,6250 µM` (`< K`) |
| `pz_cps1_pc` | `PC` `( -70, 0)`, segs `5–7` | `[2, 3, 4]` | `2937` (`63`) | `685` | **`CPS1`** (pericentral humano) | `10,5283 µM` (`< K`) |

*(Efeitos geométricos declarados explicitamente, não ocultados: em `PP`, o halo de `244 µm` intercepta a borda circular externa do lóbulo de raio `500 µm`, reduzindo o halo de `~685–700` para `561` hepatócitos; em `PC`, a convergência dos sinusoides faz o foco de `40` voxels tocar `3` setores `[2, 3, 4]` contra `1` setor `[3]` em `PP` e `MZ`. O controle analítico sem truncamento de borda `r_halo = 170 µm` registrado em `PREFLIGHT_PZ.json` confirma que a inversão de sinal `PC/PP(ASS1) = 1,278 > 1` vs `PC/PP(CPS1) = 0,789 < 1` persiste e se acentua na ausência total de truncamento de borda.)*

---

## 3. Previsões Numeradas (População, Denominador e Critério Fixados Antes das Corridas)

Em todas as previsões abaixo, `serina_foco_uM` é a média aritmética da concentração extracelular de serina (bloco `available` de `states.f64.gz` dividido por `VAQ = 0,000392 nL`, em `µM`) sobre os **`40` voxels do próprio foco** de cada braço no passo `599`.

- **PZ0 — Binário e execução completa:**
  - Critério: `sha256(native_nr) == ad4a36d84c8ad53eed19f0e2f520d350e4abada0556519671e08b58335191655` e todos os `7` braços completam `600` passos (`rc == 0`, zero rejeições).

- **PZ1 — Concordância quantitativa com o pré-voo espacial nos 7 braços:**
  - População e denominador: `serina_foco_uM` de cada um dos `7` braços dividida pelo respectivo valor pré-registrado em `PREFLIGHT_PZ.json`.
  - Critério: erro relativo `|motor / preflight - 1| <= 2e-3` (`0,2%`) em **todos os `7` braços**.

- **PZ2 — Deslocamento do pico para a zona média e insuficiência global sob ureia uniforme quando o halo é co-móvel (`pz_uni_mz` vs `pz_uni_pc` e `pz_uni_pp`):**
  - Raciocínio: Diferentemente do protocolo legado `PF` (onde o halo estático impunha pico pericentral acima de $K$), com halo co-móvel (`683` hosts em `MZ`, `685` em `PC`, `561` em `PP`) e ureia uniforme, o pico desloca-se ligeiramente para a **zona média (`MZ`, `12,5486 µM`) > `PC` (`12,3942 µM`) > `PP` (`10,8872 µM`)**, e **nenhuma das 3 posições cruza $K = 12,8\text{ µM}$**.
  - Critério: **`12,8 µM > serina_foco_uM(pz_uni_mz) > serina_foco_uM(pz_uni_pc) > serina_foco_uM(pz_uni_pp)`**, com `n_ring_saturated == n_ring_active` nos 3 braços (`561/561`, `683/683`, `685/685`).
  - *Por que pode falhar:* A diferença entre `MZ` (`12,55 µM`) e `PC` (`12,39 µM`) é de apenas `0,15 µM` (`1,2%`), sensível à convergência setorial e ao acoplamento LP/transporte.

- **PZ3 — Emergência de nicho pericentral sob o perfil humano periportal `ASS1` (`pz_ass1_pc` vs `pz_ass1_pp`):**
  - Raciocínio: Como `ASS1` aloca mais ureia na zona periportal, a zona pericentral fica com folga de nitrogênio (`smax_mean = 0,2345`, apenas `198/685` hosts saturados no pré-voo), elevando `pz_ass1_pc` para **`14,6564 µM (> K)`**, enquanto `pz_ass1_pp` cai para **`10,2070 µM (< K)`** (`489/561` saturados).
  - População e denominador: razão espacial `R_ASS1 = serina_foco_uM(pz_ass1_pc) / serina_foco_uM(pz_ass1_pp)`.
  - Critérios: `serina_foco_uM(pz_ass1_pc) > 14,0 µM` (`> K`), `serina_foco_uM(pz_ass1_pp) < 12,8 µM`, razão `R_ASS1 ∈ [1,40; 1,47]` (pré-voo `1,4359`) e `n_ring_saturated(pz_ass1_pc) ∈ [185, 215]` (de `685`).

- **PZ4 — Colapso e inversão do nicho pericentral sob o perfil humano pericentral `CPS1` (`pz_cps1_pc` vs `pz_cps1_pp`):**
  - Raciocínio: Sob `CPS1`, a demanda de ureia concentra-se na zona pericentral (`685/685` hosts saturados em `PC`), eliminando a vantagem pericentral e invertendo a razão espacial para **`R_CPS1 = PC / PP < 1,0`** (`10,5283 / 10,6250 = 0,9909`), com **ambas as posições abaixo de $K = 12,8\text{ µM}$**.
  - População e denominador: razão `R_CPS1 = serina_foco_uM(pz_cps1_pc) / serina_foco_uM(pz_cps1_pp)`.
  - Critérios: `serina_foco_uM(pz_cps1_pc) < 12,8 µM`, `serina_foco_uM(pz_cps1_pp) < 12,8 µM`, **`R_CPS1 < 1,00`** (pré-voo `0,9909`) e `n_ring_saturated(pz_cps1_pc) == 685`.
  - *Por que pode falhar genuinamente:* Como `R_CPS1 = 0,9909` está apenas `0,9%` abaixo de `1,00`, qualquer pequena diferença de acoplamento LP/transporte `> 0,9%` manteria `PC ≥ PP`!

- **PZ5 — Interação Zonal × Enzimática (`R_ASS1 / R_CPS1`):**
  - Raciocínio: A razão de razões `(PC/PP sob ASS1) / (PC/PP sob CPS1)` mede o efeito puro da troca de zonação enzimática humana sobre a seletividade espacial, cancelando em primeira ordem a geometria radial e o truncamento de borda em `PP`.
  - Pré-voo: `1,4359 / 0,9909 = 1,4491` (`+44,9%` de deslocamento relativo a favor do nicho pericentral sob `ASS1` em relação a `CPS1`).
  - Critério: `R_ASS1 / R_CPS1 ∈ [1,40; 1,50]`.

- **PZ6 — Integridade numérica, transporte monolítico de $O_2$ e contrato científico:**
  - Critério: `max |ledger_error_pmol| <= 1e-9`, `max_residual_pmol <= 1e-10` em `o2_monolithic.json`, `o2_drained_voxels_total == 0` em todos os `7` braços, `ATPM = 21,6`, `0` reparos e `0` alterações fora de `notebooks/gemini_paracrine_zonal_niche_2026_12_29/`.

---

## 4. Se Falhar

- Se **PZ2** falhar (`pz_uni_mz <= 12,8 µM`): sob ureia uniforme e halo co-móvel, nenhuma posição do lóbulo atinge $K$ após substituição dos hepatócitos do foco.
- Se **PZ4** falhar com `R_CPS1 >= 1,00`: a geometria de truncamento da borda em `PP` (`561` vs `685` hosts) ainda compensa a penalidade de nitrogênio de `CPS1` em `PC` no raio `244 µm`, exigindo avaliar o controle `r_halo = 170 µm` no motor.

---

## 5. Fora do Escopo

- Alterar o motor `native_nr`, `ATPM = 21,6`, `E = 0,2241`, `P = 0,82629`, `K = 12,8 µM`, $\phi = 0,049$, $S_{\text{in}} = 0,8275$ ou as redes SBML/MCF7.
- Modificar a rede tumoral para fenótipo biossintético `PHGDH-low` vs `PHGDH-WT` (reservado ao **Protocolo 5 — `TB`**).
- Qualquer alteração de arquivo fora de `notebooks/gemini_paracrine_zonal_niche_2026_12_29/` ou comando Git de escrita.

---

## 6. Custo Computacional Estimado

- Compilação: `0 s` (reuso direto de `native_nr` validado).
- `7` braços completos de `600` passos (`~14–15 min` cada, rodados **estritamente 1 por vez**, pico de RAM `~1,04 GB` cada): **`~102 minutos`** no total.
- Espaço em disco em `notebooks/gemini_paracrine_zonal_niche_2026_12_29/runs/`: `~6,5 GB`.
