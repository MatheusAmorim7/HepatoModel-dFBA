# Pacote de Publicação — Sensibilidade Estequiométrica (`±30%`) e 4 Figuras Multi-Painel (`300 dpi` PNG + SVG) (2026-12-30)

Pasta isolada: `notebooks/gemini_figuras_sensibilidade_2026_12_30/`  
Gerado diretamente a partir dos resultados auditados em `SCORES_AQD.json`, `SCORES_NR.json`, `SCORES_PZ.json`, `SCORES_TB.json`, dos campos espaciais 2D reais (`states.f64.gz`) do Protocolo `PZ` e da rede tumoral real de `382` reações (`mcf7_base.lp.txt`). **Nenhuma figura usa dados sintéticos ou ajustados; nenhum arquivo externo foi modificado.**

---

## 1. Passo 2 — Análise de Sensibilidade da Estequiometria Serina/Glicina na Biomassa (`±30%`)

**Objetivo (defesa preventiva contra a Crítica 1 de revisão: `MCF7` como proxy metabólico de `PDAC`):**  
Na rede tumoral `mcf7_base.lp.txt`, a reação `R_biomass_reaction` consome `0,38585` de L-serina citosólica (`met 165`) e `0,50429` de glicina citosólica (`met 100`), totalizando `0,61869 mmol serina / gDW biomassa` no nocaute `PHGDH-KO`. Escalamos ambos os coeficientes simultaneamente em **`0,70×`, `0,85×`, `1,00×`, `1,15×` e `1,30×` (`±30%`)** na rede real de `382` reações (`sensibilidade_estequiometria_serina.py` → `SENSIBILIDADE_SERINA_BIOMASSA.json`), avaliando as concentrações exatas medidas pelo motor `native_tb` nos braços de `600` passos:

| Escala `Ser+Gly` na biomassa | Razão `Ser/bio` (`mmol/gDW`) | `PHGDH-WT` `r=150` (`h⁻¹`) | `KO −SG` sem indução (`h⁻¹`) | `KO −SG` `ASS1` `r=70 µm` (`% WT`) | `KO −SG` `ASS1` `r=110 µm` (`% WT`) | `KO −SG` `ASS1` `r=150 µm` (`% WT`) | Queda auto-sufocamento `70 → 150 µm` | `KO d98` sem indução `r=150 µm` (`% WT`) |
|---|---|---|---|---|---|---|---|---|
| `0,70×` (`−30%`) | `0,50294` | `0,02680` | **`0,00000`** | `0,01868` (`69,7%`) | `0,01712` (`63,9%`) | `0,01464` (`54,6%`) | **`−21,60%`** | `0,02680` (`100,0%`) |
| `0,85×` (`−15%`) | `0,56082` | `0,02680` | **`0,00000`** | `0,01675` (`62,5%`) | `0,01536` (`57,3%`) | `0,01313` (`49,0%`) | **`−21,60%`** | `0,02680` (`100,0%`) |
| **`1,00×` (base `MCF7`)** | **`0,61869`** | **`0,02680`** | **`0,00000`** | **`0,01518` (`56,7%`)** | **`0,01392` (`51,9%`)** | **`0,01190` (`44,4%`)** | **`−21,60%`** | **`0,02433` (`90,8%`)** |
| `1,15×` (`+15%`) | `0,67657` | `0,02680` | **`0,00000`** | `0,01389` (`51,8%`) | `0,01273` (`47,5%`) | `0,01089` (`40,6%`) | **`−21,60%`** | `0,02225` (`83,0%`) |
| `1,30×` (`+30%`) | `0,73445` | `0,02680` | **`0,00000`** | `0,01279` (`47,7%`) | `0,01173` (`43,8%`) | `0,01003` (`37,4%`) | **`−21,60%`** | `0,02049` (`76,5%`) |

### Conclusão robusta frente à crítica `MCF7 vs PDAC` (calculado no LP de 382 reações)
Em toda a banda `±30%` de composição estequiométrica de serina/glicina na biomassa:
1. A parada proliferativa de `PHGDH-KO` sem indução em `-SG` permanece **`0,0%` exato**;
2. O resgate parácrino em `r = 70 µm` varia suavemente de **`47,7%` a `69,7%` de `WT`**;
3. **A queda relativa de crescimento por auto-sufocamento espacial (`r = 70 → 150 µm`) é exatamente invariante em `−21,60%`** em toda a banda `±30%`, pois o fator estequiométrico da linhagem cancela identicamente na razão $\mu(150)/\mu(70) = \frac{C_{150}/(K+C_{150})}{C_{70}/(K+C_{70})}$;
4. O controle isogênico `PHGDH-WT` permanece `1,83×` a `2,67×` mais rápido em `r = 150 µm`, e a dieta normal `d98` sem indução resgata `PHGDH-KO` para **`76,5%–100,0%` de `WT`**.

---

## 2. Passo 1 — Pacote das 4 Figuras Multi-Painel de Publicação (`300 dpi` PNG + SVG Vetorial)

Cada figura foi gravada em dois formatos prontos para submissão internacional (rótulos em inglês conforme padrão *PLoS Computational Biology* / *npj Systems Biology* / *iScience*): `.png` (`300 dpi`) e `.svg` (vetorial editável com fontes preservadas).

### Figura 1 — `fig1_espaco_disse_o2.{png,svg}` (Protocolo `AQD`)
- **Painel A:** Voxels esvaziados de $O_2$ por passo (de `1.884` ocupados): `298`, `972` e `1.884` no esquema legado `AQ` (*Lie splitting* + `local_pool`) contra **`0` e `0`** no esquema monolítico implícito `AQD` em $\phi = 1,0$ e $\phi = 0,049$ (Espaço de Disse), reduzindo a deriva de $O_2$ em **`220×`** (`+8,4% → +0,038%`).
- **Painel B:** Gradiente sinusoidal de $pO_2$ periportal (Seg. 0) → pericentral (Seg. 7) em $\phi = 0,049$ sob a banda fisiológica dual portal–arterial $S_{\text{in}} \in [0,750;\, 0,889]$ (central `0,828`: `43,8 → 35,4 mmHg`; banda pericentral `31,2–39,6 mmHg` interceptando a faixa fisiológica `30–36 mmHg`) contra a referência arterial `A19` (`0,95`: `63,9 → 45,0 mmHg`), sem alterar `ATPM = 21,6` nem `VO2`.
- **Painel C:** Invariância da serina no foco (`17,38 µM` em `perf2` e `10,76 µM` em `pnh2`, efeito de perda de hepatócitos $H_2 = -6,63\text{ µM}$, `< 5 ppm` de variação entre $\phi = 1,0$ e $0,049$ e em toda a banda $S_{\text{in}} \in [0,750;\, 0,950]$).

### Figura 2 — `fig2_reciclagem_zonacao_ureia.{png,svg}` (Protocolo `NR`)
- **Painel A:** Teorema do cancelamento da reciclagem entero-hepática (`r = 30%` vs `r = 0%`): ureia bruta `+42,9%` e captação total de $NH_3$ `+112%`, com serina no foco idêntica até 15 casas (`1,000×`, $\Delta = 6,7 \times 10^{-16}$) e custo oxidativo exato de **`0,928 mol O2 / mol de ureia reciclada`**.
- **Painel B:** Inversão de regime através de $K = 12,8\text{ µM}$ sob orçamento AV medido (`FEL` $N = 190\text{ µmol/min}$, $U_{\text{mean}} = 0,21$): **`ASS1` (`16,27 µM > K`) > `UNI` (`14,11 µM > K`) > `VDP_U021` (`12,93 µM > K`) > $K = 12,8\text{ µM}$ > `CPS1` (`12,00 µM < K`) > `ASS1 pnh2` (`9,50 µM < K`)**, com rejeição atômica preservada em `NAGS` (`rc = 42`, voxel `822`).
- **Painel C:** Fração de hepatócitos do anel induzido saturados endogenamente pelo teto de nitrogênio (`0/788` em `T5`, `194/788` em `ASS1`, `332/502` em `ASS1 pnh2`, `788/788` em `UNI`, `REC30`, `VDP` e `CPS1`).

### Figura 3 — `fig3_nicho_espacial_comovel.{png,svg}` (Protocolo `PZ`)
- **Painéis A–C:** Mapas espaciais 2D reais do campo extracelular de serina no passo `599` (`50 × 50` voxels, `1000 × 1000 µm`, extraídos de `states.f64.gz`) para `pz_ass1_pp` (`10,21 µM`), `pz_ass1_pc` (**`14,66 µM > K`**, único nicho acima do limiar) e `pz_cps1_pc` (`10,53 µM`), exibindo o contorno do foco `70 µm` (magenta), o halo parácrino co-móvel `244 µm` (amarelo tracejado) e o isocontorno $K = 12,8\text{ µM}$ (branco tracejado).
- **Painel D:** Comparação quantitativa `PP` vs `PC` (e `MZ` em `UNI`) entre `UNI`, `ASS1` e `CPS1`, evidenciando `R_ASS1 = 1,44×` contra inversão `R_CPS1 = 0,99×` (interação pura `R_ASS1 / R_CPS1 = 1,449`, `+44,9%`).

### Figura 4 — `fig4_biossintese_autosufocamento_tb.{png,svg}` (Protocolo `TB` + Sensibilidade `±30%`)
- **Painel A:** Curvas de taxa de crescimento emergente $\mu(C_{\text{ser}})$ para os genótipos isogênicos `PHGDH-WT` (azul) vs `PHGDH-KO` (vermelho) com a **banda sombreada de sensibilidade `±30%` na estequiometria serina/biomassa**, sobrepostas aos pontos reais das corridas completas de `600` passos no motor `native_tb`.
- **Painel B:** Taxa proliferativa relativa (`% WT`) ao longo da invasão estagiada (`noInd 0,0%` → `ASS1 r=70: 56,7%` → `r=110: 51,9%` → `r=150: 44,4%`, evidenciando o auto-sufocamento **`−21,6%` invariante em `±30%`**) frente aos controles de resgate dietético (`d98 noInd: 90,8%`) e isogênico (`WT −SG: 100,0%`).
- **Painel C:** Confronto externo não-circular contra `Grimes et al. (2014, PMC3899881)`: taxa volumétrica emergente de $O_2$ (`a = 4,63 × 10⁻⁷ m³ kg⁻¹ s⁻¹` em glicólise livre = `63,5%` de Grimes DLD1 `7,29 ± 1,4 × 10⁻⁷`) e colapso transparente do efeito Warburg (`Lac: 0,194 → 0,000`) sob parcimônia L1.

---

## 3. Como Reproduzir

```bash
.venv-fastcore/bin/python notebooks/gemini_figuras_sensibilidade_2026_12_30/sensibilidade_estequiometria_serina.py
MPLCONFIGDIR=/tmp/mpl_cache_pub .venv-fastcore/bin/python notebooks/gemini_figuras_sensibilidade_2026_12_30/gerar_figuras_publicacao.py
```
