# Confronto Externo Não-Circular do Protocolo TB: Biossíntese Tumoral (`Ganguly 2026`) e Biofísica de $O_2$ (`Grimes 2014`) (2026-12-29)

Documento de referência externa do **Protocolo 5 (`TB`)** (`notebooks/gemini_tumor_biosynthesis_validation_2026_12_29/`), separando rigorosamente **dados públicos medidos**, **saídas calculadas pelo modelo sem ajuste**, **suposições explícitas** e **limitações estruturais**. **Nada aqui constitui calibração ou validação experimental definitiva.**

---

## 1. Frente A — Biofísica de Consumo de $O_2$ e Efeito Warburg (`Grimes et al. 2014`, `PMC3899881`)

### 1.1 Dado medido independente (held-out, nunca usado na construção da rede)
- **Fonte:** David Robert Grimes et al. (2014), *"A method for estimating the oxygen consumption rate in multicellular tumour spheroids"*, *J R Soc Interface*, `PMC3899881` (registro e grandezas consultados via busca web indexada `NIH/PMC`).
- **Valores medidos em esferoides tumorais humanos (DLD1):**
  - Taxa volumétrica de consumo de oxigênio: **`a = 7,29 ± 1,4 × 10⁻⁷ m³ O₂ kg⁻¹ s⁻¹`** (intervalo `[5,89; 8,69] × 10⁻⁷`);
  - Raio limite de difusão de $O_2$ (borda viável antes do núcleo necrótico): **`r_l = 232 ± 22 µm`**.

### 1.2 Predição emergente do modelo (sem ajuste de parâmetros)
Na rede tumoral `mcf7_base.lp.txt` (`382` reações, `360` metabólitos, massa seca `0,2 ng/célula`, volume `2 pL` → `100 gDW/kg tecido úmido`), ao liberar a restrição artificial `lactate_fixed = 0,19374` (`lactate_free = "true"`, `R_EX_lac_L_e ∈ [0, 1000]`) com maximização de biomassa + parcimônia L1 (`PREFLIGHT_TB.json`):
- **Exportação emergente de lactato:** cai de `0,19374` para **`0,00000 mmol/gDW/h`**;
- **Captação de glicose:** cai `-42,2%` (`-0,18280 → -0,10559 mmol/gDW/h`);
- **Consumo emergente de $O_2$:** sobe `+4,2%` (`-0,62856 → -0,65496 mmol/gDW/h`), convertendo a `37 °C` (`0,02545 m³/mol`) em:
  $$a_{\text{modelo}} = 0,65496 \times \frac{0,1\text{ mol kg}^{-1}\text{ h}^{-1}}{3600\text{ s h}^{-1}} \times 0,02545\text{ m}^3\text{ mol}^{-1} = \mathbf{4,630 \times 10^{-7}\text{ m}^3\text{ kg}^{-1}\text{ s}^{-1}}$$
- **Confronto honesto:** `a_modelo` atinge **`63,5%`** do valor médio de Grimes (`7,29 × 10⁻⁷`), ficando `21%` abaixo da extremidade inferior de 1 DP (`5,89 × 10⁻⁷`). Além disso, a parcimônia L1 sem restrição de proteoma/volume mitocondrial **elimina completamente o efeito Warburg (`Lac = 0`)**. Essa discordância estrutural é relatada abertamente como resultado científico — não mascarada por ajuste.

---

## 2. Frente B — Assinatura Mecanística de Metástase Hepática de PDAC (`Ganguly et al., Nature 2026`, DOI `10.1038/s41586-026-11051-z`)

### 2.1 Evidência experimental pública e repositório transcriptômico
- **Fonte:** Ganguly et al., *Nature* 2026;659:228–237, DOI `10.1038/s41586-026-11051-z`; conjunto RNA-seq público depositado no NCBI GEO sob o código **`GSE324743`** (*Mus musculus*, linhagens KPC `WT` vs `Phgdh`-KO em monocultura e cocultura com hepatócitos primários sob restrição de serina/glicina; registro consultado via busca web `NIH/GEO`, sem download de matrizes brutas nesta etapa).
- **Achados qualitativos/estruturais independentes:**
  1. Cerca de `40%` dos PDACs apresentam perda/baixa expressão de `PHGDH` (enzima limitante da biossíntese *de novo* de serina), tornando-se dependentes de serina exógena (`exSer`-dependentes);
  2. Células tumorais `exSer`-dependentes secretam `CXCL5` → receptor `CXCR2` em hepatócitos vizinhos → via `PI3K–AKT` / sequestro citoplasmático de `FOXO3A` → indução parácrina de `Phgdh` nos hepatócitos adjacentes (extensão mínima `244 µm` na Fig. 1g);
  3. O bloqueio do eixo `CXCL5–CXCR2` combinado à dieta sem serina/glicina (`-SG`) reduz drasticamente a carga metastática hepática, enquanto a dieta normal (com serina circulante) mascara essa vulnerabilidade.

### 2.2 Predições qualitativas e quantitativas não-triviais testadas no Protocolo `TB`
Sem alterar a rede estequiométrica nem introduzir parâmetros ad hoc — apenas nocauteando **`R_PGCD` (`PHGDH`: `lb = ub = 0`)** no LP tumoral isogênico `tumor_phgdh_ko.lp.txt` e deixando a taxa de crescimento `R_biomass_reaction ∈ [0, 0,02815]` emergir do microambiente vivo:
1. **Bloqueio parácrino (`E = 0`) em dieta `-SG`:** `PHGDH-KO` entra em **parada proliferativa completa (`μ = 0,0000/h`, `0%` de `WT`)**, mantendo ATP basal (`ATPM = 1,07`);
2. **Resgate parácrino (`ASS1` pericentral, `r = 70 µm`):** a indução de `685` hepatócitos do halo `244 µm` resgata `PHGDH-KO` de `0%` para **`56,7%` da taxa de `WT`** (`μ = 0,01518/h`);
3. **Paradoxo do auto-sufocamento espacial (`r = 70 → 110 → 150 µm`):** à medida que a metástase `PHGDH-KO` expande e substitui `63 → 159 → 287` hepatócitos do próprio halo indutor, sua taxa proliferativa emergente **cai monotonicamente `-21,6%`** (`0,01518 → 0,01392 → 0,01190/h`, dobrando o tempo de duplicação frente ao `WT`);
4. **Imunidade isogênica (`PHGDH-WT`, `r = 150 µm`, `-SG`):** mantém **`100%` da taxa de crescimento (`μ = 0,02680/h`)** ativando `R_PGCD = +0,01022 mmol/gDW/h`;
5. **Resgate dietético (`d98`, `Cin_ser = 98 µM`, `E = 0`, `r = 150 µm`):** dieta normal resgata `PHGDH-KO` para **`90,8%` de `WT`** (`μ = 0,02433/h`) **mesmo sem nenhuma indução de hepatócitos**, explicando mecanisticamente por que a restrição dietética `-SG` é estritamente necessária no protocolo experimental de Ganguly et al. (*Nature* 2026).

---

## 3. O que Não Foi Feito nesta Etapa (Transparência)
- Não baixamos nem reprocessamos as matrizes brutas de expressão diferencial do `GSE324743` (respeitando a política de não baixar conjuntos externos sem solicitação explícita).
- A rede tumoral `MCF7` continua sendo proxy metabólico central para PDAC; as razões estequiométricas (`0,6187 mmol serina / gDW biomassa`) refletem a composição de biomassa do modelo `MCF7`.
