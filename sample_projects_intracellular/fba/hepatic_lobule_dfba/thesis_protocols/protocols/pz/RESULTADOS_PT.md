# Protocolo PZ — Resultados: Halo Parácrino Co-Móvel (`CXCL5 → PHGDH`) × Posição Radial × Zonação Humana da Ureia (2026-12-29)

Pasta isolada: `notebooks/gemini_paracrine_zonal_niche_2026_12_29/`  
Protocolo registrado e selado antes de rodar: `PROTOCOL_PZ.md` (`sha256sum -c PROTOCOL_PZ.sha256`: `OK`, `19aa1370b460d25b8eca100fc57ba846a588b28c92d60d9b0ed50d13dcca6546`).  
Motor usado sem alteração: `native_nr` (`sha256`: `ad4a36d84c8ad53eed19f0e2f520d350e4abada0556519671e08b58335191655`).  
**Natureza:** Experimento computacional mecanístico pré-registrado sobre o mapa de regimes no Espaço de Disse ($\phi = 0,049$, $O_2$ monolítico, mistura portal–arterial $S_{\text{in}} = 0,8275$, saturação endógena de serina sob orçamento AV `FEL` $N = 190\text{ µmol/min}$, $U_{\text{mean}} = 0,21$). **Não é calibração nem validação biológica.**

---

## 1. Placar Geral: **7/7 previsões passaram** (`SCORES_PZ.json`)

| ID | Previsão registrada | Esperado | Obtido no motor `native_nr` | Veredito |
|---|---|---|---|---|
| **PZ0** | Binário `native_nr` inalterado e `7` braços em `600` passos (`rc=0`) | `sha256 == ad4a36d8…`, `7/7` `rc=0` | `sha256` idêntico, `7/7` completos (`0` rejeições) | **PASSOU** |
| **PZ1** | Concordância com pré-voo espacial `PREFLIGHT_PZ.json` | `max_rel_diff <= 2e-3` | **`max_rel_diff = 8,25 × 10⁻⁷`** (`< 1 ppm` em todos os `7` braços) | **PASSOU** |
| **PZ2** | Ureia uniforme + halo co-móvel: pico médio-zonal, todos `< K = 12,8 µM` | `12,8 > MZ > PC > PP` e `100%` saturados | **`12,8 > MZ (12,5486) > PC (12,3942) > PP (10,8872 µM)`**, `100%` saturados | **PASSOU** |
| **PZ3** | Perfil humano periportal `ASS1` cria nicho pericentral único `> K` | `PC > 14,0`, `PP < 12,8`, `R_ASS1 ∈ [1,40; 1,47]`, `sat ∈ [185, 215]` | **`PC = 14,6564 µM (> K)`**, `PP = 10,2070 µM (< K)`, **`R_ASS1 = 1,4359`**, **`sat = 198/685`** | **PASSOU** |
| **PZ4** | Perfil humano pericentral `CPS1` colapsa e inverte o nicho (`PC < PP`) | `PC < 12,8`, `PP < 12,8`, `R_CPS1 < 1,00`, `sat == 685` | `PC = 10,5283 µM < PP = 10,6250 µM` (ambos `< K`), **`R_CPS1 = 0,9909 < 1,00`**, **`sat = 685/685`** | **PASSOU** |
| **PZ5** | Interação pura Zonal × Enzimática (`R_ASS1 / R_CPS1`) | `[1,40; 1,50]` | **`1,4491`** (`+44,9%` de seletividade pericentral atribuível à zonação) | **PASSOU** |
| **PZ6** | Balanço de massa, $O_2$ monolítico sem esvaziamento e contrato | `|ledger| ≤ 1e-9`, `res ≤ 1e-10`, `o2_drained == 0` | `max |ledger| = 2,04e-13 pmol`, `max res = 3,25e-15 pmol`, **`o2_drained = 0`** em todos os `7` braços | **PASSOU** |

---

## 2. Tabela Completa dos 7 Braços (`40` voxels no foco, `r = 70 µm`, halo co-móvel `r_halo = 244 µm`, `pnh`)

| Braço | Posição (`centro`, segs) | Hosts ativos (`excluídos`) | Perfil Ureia | `serina_foco_uM` (`µM`) | Mínimo no foco (`µM`) | Regime vs $K=12,8$ | Halo saturado (passo 599) | `v_ser_export_sum` | Tempo (`s`) | Pico RAM (`MB`) |
|---|---|---|---|---|---|---|---|---|---|---|
| `pz_uni_pp` | `PP` `(-330,0)`, segs `1–3` | `2932` (`68`) | `UNI` | **`10,8872`** | `10,5684` | `< K` | `561 / 561` | `96,47` | `872,7` | `997` |
| `pz_uni_mz` | `MZ` `(-210,0)`, segs `3–5` | `2933` (`67`) | `UNI` | **`12,5486`** | `12,3565` | `< K` | `683 / 683` | `117,44` | `853,3` | `998` |
| `pz_uni_pc` | `PC` `( -70,0)`, segs `5–7` | `2937` (`63`) | `UNI` | **`12,3942`** | `12,2848` | `< K` | `685 / 685` | `117,79` | `851,7` | `999` |
| `pz_ass1_pp` | `PP` `(-330,0)`, segs `1–3` | `2932` (`68`) | **`ASS1`** | **`10,2070`** | `9,8301` | `< K` | `489 / 561` | `93,09` | `849,6` | `997` |
| `pz_ass1_pc` | `PC` `( -70,0)`, segs `5–7` | `2937` (`63`) | **`ASS1`** | **`14,6564`** | `14,4810` | **`> K`** *(único!)* | `198 / 685` | `139,35` | `860,5` | `999` |
| `pz_cps1_pp` | `PP` `(-330,0)`, segs `1–3` | `2932` (`68`) | **`CPS1`** | **`10,6250`** | `10,4420` | `< K` | `447 / 561` | `92,91` | `862,8` | `997` |
| `pz_cps1_pc` | `PC` `( -70,0)`, segs `5–7` | `2937` (`63`) | **`CPS1`** | **`10,5283`** | `10,4390` | `< K` | `685 / 685` | `100,16` | `855,3` | `999` |

---

## 3. Descoberta Mecanística Central (Comparação Direta com o Legado `PF`)

1. **Remoção do confundidor de `PF`:** No protocolo legado `PF` (`notebooks/lobule_focus_position_pf_2026_12_16/RESULTADOS_PT.md`), a aparente vantagem pericentral (`1,28×`) era imposta pelo perfil de entrada estático que posicionava todos os `788` exportadores na região pericentral. Quando o halo parácrino `CXCL5 → PHGDH` (`244 µm`) acompanha o foco sob ureia uniforme (`UNI`), a vantagem pericentral desaparece (`MZ = 12,55 > PC = 12,39 > PP = 10,89 µM`) e **nenhuma posição do lóbulo atinge $K = 12,8\text{ µM}$** após a substituição dos hepatócitos do foco.
2. **A zonação humana do ciclo da ureia (`Yakubovsky et al., Nature 2026`) cria — ou destrói — o nicho espacial metastático:**
   - Sob **`ASS1` (periportal humano)**, a carga de ureia desloca-se para a zona periportal e libera margem estequiométrica de nitrogênio na zona pericentral (`198/685` saturados em `PC` vs `489/561` em `PP`), fazendo de **`pz_ass1_pc` (`14,66 µM`, mínimo no foco `14,48 µM > K`) a única combinação em todo o lóbulo capaz de sustentar a micrometástase acima de $K$** (`R_ASS1 = PC / PP = 1,4359×`).
   - Sob **`CPS1` (pericentral humano)**, a competição local entre ureagênese e síntese de serina satura `685/685` hepatócitos do halo pericentral, colapsando o nicho abaixo de $K$ e invertendo a razão espacial (`R_CPS1 = 0,9909 < 1,00`; e `0,789` no controle analítico `r_halo = 170 µm` sem truncamento de borda em `PREFLIGHT_PZ.json`).
   - A interação pura `R_ASS1 / R_CPS1 = 1,4491` quantifica um deslocamento relativo de **`+44,9%`** na seletividade pericentral governado exclusivamente pela zonação humana das enzimas do ciclo da ureia.

---

## 4. Limites e O que Não Foi Verificado

- Os perfis zonais `ASS1` e `CPS1` representam gradientes de mRNA humano (`Yakubovsky et al. 2026`), não taxas enzimáticas medidas in vivo por zona.
- Efeitos geométricos declarados: truncamento do halo `244 µm` na borda externa do lóbulo em `PP` (`561` vs `685` hosts) e convergência de `3` setores em `PC` vs `1` setor em `PP`/`MZ`; a interação `R_ASS1 / R_CPS1 = 1,449` e o controle analítico sem truncamento (`r_halo = 170 µm`) isolam a inversão de sinal independentemente desses fatores.
- O metabolismo tumoral ainda usa a rede `MCF7` com lactato fixo e sem demanda biossintética de serina/nucleotídeos (`PHGDH-low` vs `PHGDH-WT`), objeto do **Protocolo 5 (`TB`)**.
- **Nada aqui constitui calibração nem validação experimental.**
