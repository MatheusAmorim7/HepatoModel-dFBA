# Protocolo TB — Resultados: Fenótipo Biossintético Tumoral (`PHGDH-WT` vs `PHGDH-KO`), Auto-Sufocamento por Crescimento Estagiado e Confronto Externo Não-Circular (2026-12-29)

Pasta isolada: `notebooks/gemini_tumor_biosynthesis_validation_2026_12_29/`  
Protocolo registrado e selado antes de compilar ou rodar: `PROTOCOL_TB.md` (`sha256sum -c PROTOCOL_TB.sha256`: `OK`, `8792f3bb18864d2e5d54088b9c5dd71080c477d9ff15cc0b631ad39c2ea3fd61`).  
Motor compilado: `native_tb` (`sha256`: `b2a3a7d60fe13fadab74b8bf60b0018f71f546580879bcdb096f80a1acf5a2dd`).  
**Natureza:** Experimento computacional mecanístico pré-registrado e confronto externo não-circular (sem ajuste de parâmetros) no Espaço de Disse ($\phi = 0,049$, $O_2$ monolítico, mistura portal–arterial $S_{\text{in}} = 0,8275$, saturação endógena de serina e perfil humano `ASS1`). **Não é calibração nem validação experimental definitiva.**

---

## 1. Placar Geral: **7/7 previsões passaram** (`SCORES_TB.json`)

| ID | Previsão registrada | Esperado | Obtido no motor `native_tb` | Veredito |
|---|---|---|---|---|
| **TB0** | Paridade `tb_par30` (`reward=0`, `fixed_lac`) vs `pz_ass1_pc` | `max_diff <= 1e-12` em `ledger`, `kinetic`, `serine_realized` | **`0,0` exato** em todas as colunas (físicas, `ledger`, `kinetic`, `serine_realized`) | **PASSOU** |
| **TB1** | Dependência estrita de indução parácrina em `-SG` (`PHGDH-KO`, `r = 70 µm`) | `mu_noind <= 1e-9`; `mu_r70` a `≤ 5e-3` de `0,015184` (`55%–58%` WT) | **`mu_noind = 0,000000 h⁻¹` (`0,0%`)**; **`mu_r70 = 0,015184 h⁻¹` (`56,65%` WT, `rel = 7,77e-8`)** | **PASSOU** |
| **TB2** | **Auto-sufocamento espacial** na invasão `r = 70 → 110 → 150 µm` (`PHGDH-KO`, `-SG`) | Queda monotônica em `mu` e `serina`; desaceleração `20%–23%`; `rel ≤ 5e-3` | **`0,015184 → 0,013919 → 0,011904 h⁻¹`** (`14,66 → 12,27 → 9,21 µM`), queda **`-21,60%`**, `rel ≤ 2,38e-7` | **PASSOU** |
| **TB3** | **Imunidade isogênica `PHGDH-WT`** em `r = 150 µm` (`-SG`) via `R_PGCD` | `mu_wt ≈ 0,026802`, `pgcd_wt ∈ [0,0098; 0,0106]`, `pgcd_ko == 0`, `WT/KO ∈ [2,20; 2,30]` | **`mu_wt = 0,026802 h⁻¹` (`100%`)**, **`pgcd_wt = 0,010224`** vs `pgcd_ko = 0,0`, **`WT/KO = 2,2516×`** | **PASSOU** |
| **TB4** | **Resgate dietético completo sem indução** (`d98`, `Cin_ser = 98 µM`, `E = 0`, `r = 150 µm`) | `mu_d98 ≈ 0,024326 ± 1%`, `d98/WT ∈ [0,88; 0,93]` | **`ser = 75,60 µM`**, **`mu_d98 = 0,024326 h⁻¹` (`90,76%` WT, `rel = 9,31e-14`)** | **PASSOU** |
| **TB5** | **Glicólise livre (`lactate_free`)** e confronto não-circular com `Grimes 2014` | `lac <= 1e-6`, `|o2| ∈ [0,645; 0,665]`, `|glc| ∈ [0,100; 0,112]` | **`lac = 0,0`**, **`|o2| = 0,6550 mmol/gDW/h`** (`a = 4,630e-7 m³/kg/s`, **`63,5%` Grimes DLD1**), **`|glc| = 0,1056`** | **PASSOU** |
| **TB6** | Balanço de massa, $O_2$ monolítico sem esvaziamento e contrato | `|ledger| ≤ 1e-9`, `res ≤ 1e-10`, `o2_drained == 0` | `max |ledger| = 2,04e-13 pmol`, `max res = 3,22e-15 pmol`, **`o2_drained = 0`** nos `8` braços | **PASSOU** |

---

## 2. Tabela Completa dos 8 Braços (`PC (-70, 0)`, `ASS1`, $\phi = 0,049$, $S_{\text{in}} = 0,8275$, `FEL` $N = 190$, $U_{\text{mean}} = 0,21$)

| Braço | Raio (`vox`) | Hosts (`excl`) | Halo (`E`) | Dieta / Genótipo | `serina_foco` (`µM`) | `μ_mean` (`h⁻¹`) | `% WT` | `PGCD` | `|O2|` | `|Glc|` | `Lac` | Tempo (`s`) | RAM (`MB`) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `tb_par30` | `70` (`40`) | `2937` (`63`) | `685` (`0,2241`) | `-SG` / `base` (30 st) | `14,6425` | — | — | — | — | — | — | `162,8` | `994` |
| `tb_ko_noind_r070_sg` | `70` (`40`) | `2937` (`63`) | `0` (`0`) | `-SG` / **`PHGDH-KO`** | `0,0000` | **`0,000000`** | **`0,0%`** | `0,0000` | `0,3893` | `0,0969` | `0,1937` | `1280,7` | `998` |
| `tb_ko_ass1_r070_sg` | `70` (`40`) | `2937` (`63`) | `685` (`0,2241`) | `-SG` / **`PHGDH-KO`** | `14,6564` | **`0,015184`** | **`56,7%`** | `0,0000` | `0,5184` | `0,1458` | `0,1937` | `1020,8` | `999` |
| `tb_ko_ass1_r110_sg` | `110` (`96`) | `2841` (`159`) | `589` (`0,2241`) | `-SG` / **`PHGDH-KO`** | `12,2653` | **`0,013919`** | **`51,9%`** | `0,0000` | `0,5081` | `0,1405` | `0,1937` | `841,3` | `976` |
| `tb_ko_ass1_r150_sg` | `150` (`180`) | `2713` (`287`) | `461` (`0,2241`) | `-SG` / **`PHGDH-KO`** | `9,2125` | **`0,011904`** | **`44,4%`** | `0,0000` | `0,4917` | `0,1322` | `0,1937` | `833,1` | `947` |
| `tb_wt_ass1_r150_sg` | `150` (`180`) | `2713` (`287`) | `461` (`0,2241`) | `-SG` / **`PHGDH-WT`** | `9,2125` | **`0,026802`** | **`100,0%`** | **`0,01022`** | `0,6267` | `0,1875` | `0,1937` | `828,4` | `947` |
| `tb_ko_d98_r150_noind` | `150` (`180`) | `2713` (`287`) | `0` (`0`) | **`d98`** / **`PHGDH-KO`** | `75,5997` | **`0,024326`** | **`90,8%`** | `0,0000` | `0,5948` | `0,1850` | `0,1937` | `836,8` | `948` |
| `tb_wt_freelac_r150_sg` | `150` (`180`) | `2713` (`287`) | `461` (`0,2241`) | `-SG` / **`WT (free_lac)`** | `9,2125` | **`0,026802`** | **`100,0%`** | `0,01022` | **`0,6550`** | **`0,1056`** | **`0,0000`** | `827,5` | `948` |

---

## 3. Síntese Científica do Protocolo `TB`

1. **Ponte mecanística direta com `Ganguly et al. (Nature 2026)`:** Apenas nocauteando `R_PGCD` (`PHGDH`) na rede tumoral e deixando `R_biomass_reaction` emergir do microambiente vivo, o modelo reproduz sem ajuste os três eixos centrais da biologia de metástase hepática de PDAC `exSer`-dependente:
   - parada proliferativa total (`0,0%`) em dieta `-SG` quando o sinal parácrino é bloqueado (`E = 0`);
   - resgate proliferativo substancial (`0,0% → 56,7%` de `WT`, tempo de duplicação `45,7 h`) pela indução parácrina do halo pericentral `ASS1`;
   - resgate dietético quase total (`90,8%` de `WT`, mesmo com `E = 0`) em plasma normal `98 µM`, explicando mecanisticamente por que a restrição dietética `-SG` é condição necessária para expor a dependência `CXCL5–PHGDH`.
2. **Paradoxo quantitativo do auto-sufocamento espacial:** Ao expandir de `r = 70 µm` para `150 µm` e substituir `63 → 159 → 287` hepatócitos dentro do próprio halo indutor de `244 µm`, a metástase `PHGDH-KO` reduz sua própria oferta de serina (`14,66 → 12,27 → 9,21 µM`) e **desacelera o próprio crescimento em `-21,60%`** (`0,01518 → 0,01392 → 0,01190 h⁻¹`, tempo de duplicação estendendo de `45,7 h` para `58,2 h`), enquanto o controle isogênico `PHGDH-WT` permanece `2,25×` mais rápido (`100%`) em `r = 150 µm`.
3. **Confronto externo honesto (`Grimes et al. 2014`, `PMC3899881`):** Ao liberar a exportação de lactato (`lactate_free = "true"`), a parcimônia L1 elimina completamente o efeito Warburg (`Lac = 0,0`), corta a captação de glicose em `-43,7%` (`0,1875 → 0,1056`) e gera OCR emergente de `0,6550 mmol/gDW/h` (`a = 4,630 × 10⁻⁷ m³ kg⁻¹ s⁻¹`, `63,5%` de Grimes DLD1 `7,29 ± 1,4 × 10⁻⁷`), registrando abertamente que o efeito Warburg requer restrição adicional de capacidade proteômica/mitocondrial além da parcimônia L1.

---

## 4. Limites e O que Não Foi Verificado
- A rede tumoral é o modelo central `MCF7` usado como proxy de PDAC; a razão estequiométrica (`0,6187 mmol serina / gDW biomassa`) é própria dessa formulação de biomassa.
- O crescimento foi avaliado de forma estagiada (`r = 70, 110, 150 µm`), sem divisão celular mecânica ou necrose dinâmica acopladas no PhysiCell.
- As matrizes brutas do repositório `GSE324743` não foram baixadas nem reanalisadas nesta etapa.
- **Nada aqui constitui calibração nem validação experimental.**
