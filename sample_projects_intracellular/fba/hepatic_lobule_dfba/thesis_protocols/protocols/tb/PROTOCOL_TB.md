# Protocolo TB — Fenótipo Biossintético Tumoral (`PHGDH-WT` vs `PHGDH-KO`), Auto-Sufocamento por Crescimento Estagiado e Confronto Externo Não-Circular (2026-12-29)

Registrado e selado (`PROTOCOL_TB.sha256`) **antes** de compilar `native_tb` ou executar qualquer simulação.  
**Natureza:** Experimento computacional mecanístico pré-registrado e confronto externo não-circular (sem ajuste de parâmetros) no Espaço de Disse ($\phi = 0,049$, $O_2$ monolítico, mistura portal–arterial $S_{\text{in}} = 0,8275$, saturação endógena de serina e zonação humana `ASS1`). **Não é calibração nem validação experimental definitiva.**

---

## 1. Por quê

Em todos os protocolos anteriores (`T2–T5`, `SX`, `PF`, `AQ`, `AQD`, `NR`, `PZ`), a rede tumoral `mcf7_base.lp.txt` mantinha a via de biossíntese *de novo* de serina **`R_PGCD` (`PHGDH`) completamente aberta (`[0; 1000]`)**, de modo que o tumor operava efetivamente como **`PHGDH-WT`** e nunca sofria limitação biossintética direta pela queda de serina extracelular — o impacto era lido apenas indiretamente comparando a concentração extracelular contra $K = 12,8\text{ µM}$.

Este protocolo fecha o ciclo mecanístico do [PLANO_MESTRE_PUBLICACAO_PT.md](../gemini_roteiro_alto_impacto_2026_12_29/PLANO_MESTRE_PUBLICACAO_PT.md) integrando três testes decisivos:
1. **Fenótipos tumorais isogênicos `PHGDH-WT` vs `PHGDH-KO` com taxa de crescimento emergente $\mu(v, t)$:** Deixando `R_biomass_reaction ∈ [0; 0,02815]` livre e maximizada antes da parcimônia L1 (`biomass_reward = 2000`, confirmado sem degenerescência em `PREFLIGHT_TB.json`), comparamos o tumor isogênico `PHGDH-KO` (`R_PGCD = 0`, espelhando o PDAC `exSer`-dependente de Ganguly et al., *Nature* 2026) contra `PHGDH-WT` (`R_PGCD` aberto).
2. **Paradoxo do auto-sufocamento espacial (`r = 70 → 110 → 150 µm`) e controles de resgate:** Medimos diretamente no LP tumoral acoplado ao lóbulo vivo (nicho pericentral `ASS1`, halo parácrino co-móvel `244 µm`, orçamento AV `FEL` $N = 190\text{ µmol/min}$, $U_{\text{mean}} = 0,21$):
   - bloqueio da indução (`E = 0` em `-SG`) → parada proliferativa (`μ = 0`);
   - indução parácrina em micrometástase `r = 70 µm` → resgate proliferativo (`56,7%` de `WT`);
   - expansão estagiada `r = 70 → 110 → 150 µm` substituindo `63 → 159 → 287` hepatócitos do próprio halo → desaceleração auto-induzida (`-21,6%`);
   - controles isogênico (`PHGDH-WT` em `-SG`, `100%`) e dietético (`PHGDH-KO` em plasma normal `98 µM` com `E = 0`, `90,8%`).
3. **Confronto externo não-circular com glicólise livre (`lactate_free = "true"`):** Removendo a imposição artificial `lactate_fixed = 0,19374`, medimos o consumo emergente de $O_2$, glicose e lactato no motor acoplado e confrontamos sem ajuste contra os dados de esferoides humanos de Grimes et al. (2014, `PMC3899881`, `CONFRONTO_EXTERNO_TB_PT.md`).

---

## 2. Desenho

### 2.1 Motor isolado `native_tb`
Cópia isolada de `notebooks/gemini_nitrogen_recycling_saturation_2026_12_29/src/` (`native_nr`, sha256 `ad4a36d84c8ad53eed19f0e2f520d350e4abada0556519671e08b58335191655`) para `notebooks/gemini_tumor_biosynthesis_validation_2026_12_29/src/`, compilada como `native_tb`, adicionando **apenas atributos XML opcionais** em `<tumor_network>`:
- `biomass_reaction="R_biomass_reaction"` e `biomass_reward="2000"` (padrão `0.0`: desligado → paridade exata com `native_nr`, verificada em `tb_par30`). Quando `biomass_reward > 0`, define `cost[bio_col] = -biomass_reward` no `TumorLP` (mesmo padrão de `GLUCOSE_REWARD` e `SERINE_REWARD`) e grava `tumor_growth.csv` por passo ativo (`step,voxels,mu_mean,mu_min,mu_max,pgcd_mean,ser_uptake_mean,o2_uptake_mean,glc_uptake_mean,lac_export_mean`).
- `lactate_free="true"` (padrão `false`: impõe `lactate_fixed`). Quando `true`, mantém `R_EX_lac_L_e` livre nos limites do arquivo `.lp.txt` (`[0; 1000]`).

### 2.2 Arquivos LP tumorais isogênicos (gerados de `mcf7_base.lp.txt` sem vias artificiais)
- `tumor_phgdh_wt.lp.txt`: `R_biomass_reaction` `lb = 0.0` (`ub = 0.02815` mantido), `R_PGCD` `[0.0; 1000.0]`.
- `tumor_phgdh_ko.lp.txt`: `R_biomass_reaction` `lb = 0.0` (`ub = 0.02815` mantido), **`R_PGCD` `[0.0; 0.0]`**.
- `tumor_phgdh_wt_freelac.lp.txt`: igual a `tumor_phgdh_wt.lp.txt` com `R_EX_lac_L_e` `[0.0; 1000.0]`.

### 2.3 Tabela dos 8 braços (nicho pericentral `PC (-70, 0)`, `ASS1`, $\phi = 0,049$, `o2_monolithic="true"`, $S_{\text{in}} = 0,8275$, `FEL` $N = 190$, $U_{\text{mean}} = 0,21$, `mode="saturable"`)

| Braço | Passos | Raio foco (`voxels`) | Hosts ativos (`excluídos`) | Halo `244 µm` (`E`) | Dieta `Cin_ser` | Genótipo / Lactato | Pré-voo `serina_foco` (`µM`) | Pré-voo `μ_mean` (`h⁻¹`, `% WT`) |
|---|---|---|---|---|---|---|---|---|
| `tb_par30` | `30` | `70 µm` (`40`) | `2937` (`63`) | `685` (`0,2241`) | `0 µM` (`-SG`) | `mcf7_base` (`reward=0`, `fixed_lac`) | — *(paridade vs `pz_ass1_pc`)* | — |
| `tb_ko_noind_r070_sg` | `600` | `70 µm` (`40`) | `2937` (`63`) | **`0` (`0,0`)** | `0 µM` (`-SG`) | **`PHGDH-KO`** (`fixed_lac`) | `0,0000` | **`0,000000` (`0,0%`)** |
| `tb_ko_ass1_r070_sg` | `600` | `70 µm` (`40`) | `2937` (`63`) | `685` (`0,2241`) | `0 µM` (`-SG`) | **`PHGDH-KO`** (`fixed_lac`) | `14,6564` | **`0,015184` (`56,7%`)** |
| `tb_ko_ass1_r110_sg` | `600` | `110 µm` (`96`) | `2841` (`159`) | `589` (`0,2241`) | `0 µM` (`-SG`) | **`PHGDH-KO`** (`fixed_lac`) | `12,2647` | **`0,013919` (`51,9%`)** |
| `tb_ko_ass1_r150_sg` | `600` | `150 µm` (`180`) | `2713` (`287`) | `461` (`0,2241`) | `0 µM` (`-SG`) | **`PHGDH-KO`** (`fixed_lac`) | `9,2122` | **`0,011904` (`44,4%`)** |
| `tb_wt_ass1_r150_sg` | `600` | `150 µm` (`180`) | `2713` (`287`) | `461` (`0,2241`) | `0 µM` (`-SG`) | **`PHGDH-WT`** (`fixed_lac`) | `9,2122` | **`0,026802` (`100,0%`)** |
| `tb_ko_d98_r150_noind` | `600` | `150 µm` (`180`) | `2713` (`287`) | **`0` (`0,0`)** | **`98 µM` (`d98`)** | **`PHGDH-KO`** (`fixed_lac`) | `75,6001` | **`0,024326` (`90,8%`)** |
| `tb_wt_freelac_r150_sg` | `600` | `150 µm` (`180`) | `2713` (`287`) | `461` (`0,2241`) | `0 µM` (`-SG`) | **`PHGDH-WT` (`lactate_free`)** | `9,2122` | **`0,026802` (`100,0%`)** |

*(Contagem de hepatócitos do foco excluídos a priori na geometria só-tumor declarada explicitamente acima: `63` em `r = 70 µm`, `159` em `r = 110 µm` e `287` em `r = 150 µm`; `2` células tumorais/voxel em todos os braços.)*

---

## 3. Previsões Numeradas (População, Denominador e Critério Fixados Antes das Corridas)

Em todas as previsões abaixo, `mu_mean` é a média aritmética de `R_biomass_reaction` ($\text{h}^{-1}$) sobre todos os voxels do foco tumoral no passo `599` (`tumor_growth.csv`), e `serina_foco_uM` é a média aritmética da concentração de serina (bloco `available` de `states.f64.gz` dividido por `VAQ = 0,000392 nL`, em `µM`) sobre os voxels do próprio foco no passo `599`.

- **TB0 — Paridade com modo legado desligado (`tb_par30` vs `pz_ass1_pc`, 30 passos):**
  - População: todas as colunas físicas de `ledger.csv` (`incoming_pmol`, `outgoing_pmol`, `metabolic_delta_pmol`, `transport_residual_pmol`) nas primeiras `750` linhas e todas as `30` linhas de `kinetic.csv` e `serine_realized.csv`.
  - Critério: diferença máxima absoluta `<= 1e-12` em todas as colunas (exatamente `0,0` esperado nas colunas físicas).

- **TB1 — Dependência estrita de indução parácrina em `-SG` (`tb_ko_noind_r070_sg` vs `tb_ko_ass1_r070_sg`):**
  - Raciocínio: Sem serina plasmática nem indução de hepatócitos (`E = 0`), `PHGDH-KO` entra em parada proliferativa total (`mu_mean == 0`). Com halo parácrino `ASS1` de `244 µm` (`685` hosts), a serina sobe para `14,656 µM` e resgata o crescimento para `0,015184 h⁻¹` (`56,7%` de `WT`).
  - Critérios: `rc == 0` em ambos; `mu_mean(tb_ko_noind_r070_sg) <= 1e-9`; `|mu_mean(tb_ko_ass1_r070_sg) / 0,015184 - 1| <= 5e-3` e `mu_mean(tb_ko_ass1_r070_sg) / 0,026802 ∈ [0,55; 0,58]`.

- **TB2 — Paradoxo do auto-sufocamento espacial durante invasão estagiada (`r = 70 → 110 → 150 µm` em `PHGDH-KO` sob `-SG`):**
  - População e denominador: razão `mu_mean(r=150) / mu_mean(r=70)` entre `tb_ko_ass1_r150_sg` (`180` voxels) e `tb_ko_ass1_r070_sg` (`40` voxels), e ordenamento com o intermediário `tb_ko_ass1_r110_sg` (`96` voxels).
  - Pré-voo: `0,015184 → 0,013919 → 0,011904 h⁻¹` (queda total **`-21,60%`**, razão `0,7840`).
  - Critérios:
    1. Queda monotônica estrita: `mu_mean(r70) > mu_mean(r110) > mu_mean(r150)` e `serina_foco_uM(r70) > serina_foco_uM(r110) > serina_foco_uM(r150)`;
    2. Queda relativa `1 - mu_mean(r150) / mu_mean(r70) ∈ [0,20; 0,23]` (`20%–23%` de desaceleração auto-induzida) e concordância de cada braço com o pré-voo em `<= 5e-3`.

- **TB3 — Imunidade isogênica de `PHGDH-WT` via ativação endógena de `R_PGCD` (`tb_wt_ass1_r150_sg` vs `tb_ko_ass1_r150_sg`):**
  - Raciocínio: No mesmo foco `r = 150 µm` (`9,212 µM` de serina), `PHGDH-WT` ativa `R_PGCD ≈ 0,01022 mmol/gDW/h` e mantém crescimento pleno (`0,026802 h⁻¹`, `2,25×` acima de `PHGDH-KO`).
  - Critérios: `|mu_mean(tb_wt_ass1_r150_sg) / 0,026802 - 1| <= 5e-3`, `pgcd_mean(tb_wt_ass1_r150_sg) ∈ [0,0098; 0,0106]` vs `pgcd_mean(tb_ko_ass1_r150_sg) <= 1e-12`, e razão `mu_mean(WT) / mu_mean(KO) ∈ [2,20; 2,30]`.

- **TB4 — Resgate dietético completo sem indução hepática (`tb_ko_d98_r150_noind`):**
  - Raciocínio: Em dieta normal (`Cin_ser = 98 µM`) com `E = 0` (zero indução de hepatócitos), `PHGDH-KO` a `r = 150 µm` atinge `serina_foco ≈ 75,60 µM` e `mu_mean ≈ 0,024326 h⁻¹` (`90,8%` de `WT`), superando em mais de `2×` o braço `-SG` com indução (`0,011904 h⁻¹`).
  - Critérios: `rc == 0`, `|mu_mean(tb_ko_d98_r150_noind) / 0,024326 - 1| <= 1e-2` e `mu_mean(tb_ko_d98_r150_noind) / mu_mean(tb_wt_ass1_r150_sg) ∈ [0,88; 0,93]`.
  - *Por que pode falhar:* Se a captação basal `-P C` dos `2.713` hepatócitos sob `98 µM` esgotar algum outro nutriente ou alterar a serina no foco além do previsto pela réplica linear, `mu_mean` desviará da faixa.

- **TB5 — Glicólise livre (`tb_wt_freelac_r150_sg`) e confronto não-circular com `Grimes et al. (2014)`:**
  - Raciocínio: Liberando `R_EX_lac_L_e ∈ [0; 1000]`, a parcimônia L1 colapsa a exportação de lactato (`0,19374 → 0,00000`), reduz a captação de glicose de `-0,1828` para `-0,1056 mmol/gDW/h` (`-42%`) e gera OCR emergente de **`0,6550 mmol O2 / gDW / h`** (`a = 4,63 × 10⁻⁷ m³ kg⁻¹ s⁻¹`, `63,5%` de Grimes DLD1 `7,29 ± 1,4 × 10⁻⁷`).
  - Critérios: `rc == 0`, `lac_export_mean <= 1e-6`, `|o2_uptake_mean| ∈ [0,645; 0,665] mmol/gDW/h` (ou seja, `a_37C ∈ [4,55; 4,70] × 10⁻⁷ m³ kg⁻¹ s⁻¹`, honestamente abaixo de Grimes sem ajuste), e `|glc_uptake_mean| ∈ [0,100; 0,112] mmol/gDW/h`.

- **TB6 — Integridade numérica, transporte monolítico de $O_2$ e contrato científico:**
  - Critério: `max |ledger_error_pmol| <= 1e-9`, `max_residual_pmol <= 1e-10` em `o2_monolithic.json`, `o2_drained_voxels_total == 0` em todos os `8` braços aceitos, `ATPM = 21,6` fixo, `0` reparos e `0` alterações fora de `notebooks/gemini_tumor_biosynthesis_validation_2026_12_29/`.

---

## 4. Se Falhar

- Se **TB2** falhar (`mu_mean` não cair ≥ 20%): significa que o halo periférico residual em `r = 150 µm` (`461` hosts) compensa mais da perda dos `287` hosts centrais do que o previsto pela réplica.
- Se **TB4** falhar (`d98` sem indução não resgatar `> 88%` de `WT`): a reabsorção hepática basal de serina em plasma `98 µM` limita a chegada ao centro do foco `r = 150 µm`.
- Se **TB5** mostrar lactato > 0 ou OCR diferente: indicaria uma rota alternativa acoplada a metabólitos do lóbulo (glutamina/alanina/glicerol) ativa no motor completo.

---

## 5. Fora do Escopo

- Acoplar proliferação mecânica (divisão de células tumorais no PhysiCell) ou necrose dinâmica.
- Baixar ou reanalisar arquivos brutos do `GSE324743`.
- Ajustar `ATPM`, `E`, `P`, `K` ou `mcf7_base.lp.txt` para casar com `Grimes 2014`.
- Alterar qualquer arquivo fora de `notebooks/gemini_tumor_biosynthesis_validation_2026_12_29/` ou executar comandos Git de escrita.

---

## 6. Custo Computacional Estimado

- Compilação de `native_tb`: `~30 s`.
- `tb_par30` (`30` passos): `~1,5 min`.
- `7` braços completos de `600` passos (`~14–15 min` cada, rodados **estritamente 1 por vez**, pico de RAM `~1,0 GB` cada): **`~103 minutos`** no total.
- Espaço em disco em `notebooks/gemini_tumor_biosynthesis_validation_2026_12_29/runs/`: `~6,5 GB`.
