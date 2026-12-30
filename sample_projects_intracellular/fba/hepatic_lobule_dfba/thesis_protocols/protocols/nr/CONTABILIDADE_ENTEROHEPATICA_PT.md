# Contabilidade Entero-Hepática de Ureia e Amônia e Reconciliação dos Orçamentos Pós-Absortivos de Nitrogênio (2026-12-29)

Documento analítico e bibliográfico de preparação do **Protocolo `NR`** (`notebooks/gemini_nitrogen_recycling_saturation_2026_12_29/`), dedicado à **Pergunta (2)** do relatório de 23/12/2026 (`notebooks/report_full_2026_12_23/fonte_numerada_pt.md:221`).  
Conforme o contrato científico (`GEMINI.md`), este documento separa explicitamente **dados medidos na literatura**, **resultados calculados pelo modelo**, **suposições de escala** e **interpretação metodológica**.

---

## 1. A Pergunta Aberta

No relatório atual da dissertação (`notebooks/report_full_2026_12_23/fonte_numerada_pt.md:139-145, 221`), a síntese hepática de ureia pós-absortiva aparece dividida em dois grupos de medidas humanas que diferem por um fator de `4,5×` a `5,3×` (independente da massa hepática quando comparados por kg de massa corporal):

1. **Medidas por diferença arteriovenosa (AV) hepática/esplâncnica:** `51–57 µmol ureia/kg/h` (`0,19–0,21` unidade do modelo a `321 µmol/min`), pareadas no mesmo estudo a uma captação hepática medida de nitrogênio de `132–159 µmol N/kg/h` (`154–185,5 µmol N/min` para 70 kg; `190 µmol N/min` combinando aminoácidos esplâncnicos sem glutamina de Felig com amônia de van de Poll).
2. **Medidas de corpo inteiro por diluição isotópica de traçador, depuração amino-N→ureia e excreção urinária de 24 h:** `~240–360 µmol ureia/kg/h` (`0,85–1,55` unidade do modelo a `321 µmol/min`).

Duas questões precisam ser respondidas com rigor:
- **(A)** A **reciclagem entero-hepática de ureia** (hidrólise bacteriana intestinal de ureia sintetizada pelo fígado com retorno portal de amônia) altera o teto estequiométrico de exportação hepática de serina ($s_{\max}$) ou explica a razão `5,3×` entre traçador e diferença AV?
- **(B)** Qual é a origem quantitativa do fator residual entre os dois grupos de medidas, e qual regra de pareamento $(N, U)$ é fisicamente consistente para o mapa de regimes da dissertação?

---

## 2. Dados Medidos na Literatura (com Rastreabilidade do que Foi Lido)

| Fonte | DOI / Identificador | Método e População | Valor Medido na Fonte | Conversão a `321 µmol/min` | Rastreabilidade da Leitura |
|---|---|---|---|---|---|
| **Walser & Bodenlos (1959)**, *J Clin Invest* 38(9):1617–1626 | `10.1172/JCI103940` (`PMC293293`) | Traçador IV de $[^{15}\text{N}]$ e $[^{14}\text{C}]\text{ureia}$ em adultos humanos saudáveis (± neomicina oral) | Fração da ureia sintetizada hidrolisada extrarrenalmente no trato GI: **`r ∈ [0,15; 0,30]`** (`15%–30%`), suprimida por antibiótico oral | Razão síntese bruta / excreção líquida `1/(1 - r) ∈ [1,18; 1,43]` | Registro bibliográfico e resumo quantitativo verificados via busca web indexada (`NIH/JCI`); PDF completo não aberto localmente → propagado como intervalo explícito `[0,15; 0,30]` |
| **van de Poll et al. (2008)**, *Am J Physiol Gastrointest Liver Physiol* 295(4):G760–G765 | `10.1152/ajpgi.00333.2007` | Cateterização portal, arterial e venosa hepática + fluxo Doppler; 21 pacientes cirúrgicos sem hepatopatia/shunt, **jejum de 12 h sob anestesia** (mediana 91 kg) | Intestino libera `NH3 = 32 ± 4 µmol/kg/h`; fígado capta **`NH3 = 34 ± 5 µmol/kg/h`** (saldo esplâncnico `≈ 0`); fígado capta `N total = 132–159 µmol N/kg/h` e libera **`ureia = 57 ± 17 µmol/kg/h`** (`51` esplâncnico) | `U = 0,19–0,21` unid.; `N = 154–185,5 µmol/min` (70 kg) | Verificado contra extração do PDF no projeto (`notebooks/literature_urea_nitrogen_2026_12_07/APORTE_N_HEPATICO_PT.md:10-12`) |
| **Felig, Wahren & Räf (1973)**, *PNAS* 70(6):1775–1779 | `10.1073/pnas.70.6.1775` | Cateter em veia hepática + ICG; 7 homens jovens saudáveis, **jejum de 10–14 h** | Fluxo sanguíneo `1124 ± 48 mL/min`, plasma `660 ± 25 mL/min`; captação esplâncnica de Ala `92,2 ± 5,9`, Ser `20,2 ± 4,7`, Gly `22,2`, Thr `21,5 µmol/L`, etc. (sem Gln intestinal + NH3 de van de Poll: `~190 µmol N/min`) | `N ≈ 190 µmol/min` (`0,592` unid. N; `g = 1,3718`) | Verificado contra PDF no projeto (`APORTE_N_HEPATICO_PT.md:8-9, 19`) |
| **Shangraw & Jahoor (1999)**, *Am J Physiol* 276(5):G1145–G1152 | `10.1152/ajpgi.1999.276.5.G1145` | Infusão primada-contínua de $[^{15}\text{N}_2]\text{ureia}$ por 5 h; controles saudáveis (`n = 6`, jejum `≥ 8 h` após jantar com `0,81 ± 0,09 g prot/kg`) | Taxa de aparecimento **`Ra ureia = 5,05 ± 0,40 µmol/kg/min`** (`303 µmol/kg/h` ≈ `204 mg N/kg/d`) | `U ≈ 1,10` unid. (`banda de escala: 0,92–1,56`) | Verificado contra PDF completo no projeto (`LEVANTAMENTO_UREIA_PT.md:8-9`) |
| **Young et al. (2000)**, *J Nutr* 130(4):761–766 | `10.1093/jn/130.4.761` | Infusão contínua de $[^{15}\text{N}_2]\text{ureia}$ por 24 h em adultos saudáveis sob 4 níveis controlados de ingestão proteica | Produção de ureia linear na ingestão de N (`inclinação 0,89 ± 0,03`, `r = 0,98`): **dieta sem proteína `35,4 ± 7,1 mg N/kg/d`**; pouca proteína `83,4 ± 29,6`; **proteína normal `157 ± 20,6` e `184,5 ± 27,7`**; muita proteína `386 ± 36 mg N/kg/d`. Hidrólise também linear na ingestão (`r = 0,7`) | Sem proteína: **`0,19` unid.**; proteína normal: **`0,85–1,00` unid.** | Tabela 1 verificada contra PDF no projeto (`LEVANTAMENTO_UREIA_PT.md:10-20`) e resumo verificado via busca web |
| **Vilstrup (2024)** | `PMC11612001` | Cinética funcional de depuração amino-N→ureia em humanos | Síntese basal `"cerca de 40 mmol N/h ou menos"` (`≤ 333 µmol ureia/min`) | `U ≤ 1,04` unid. | Verificado em texto aberto no projeto (`RASTREAMENTO_UREIA_N_PT.md:13`) |
| **Levitt & Levitt (2018)**, *Clin Exp Gastroenterol* 11:193–204 | `10.2147/CEG.S163247` | Modelo de balanço de massa humano (70 kg, Tabela 1 pós-prandial) | Fígado: `ureia +305 µmol/min`, `NH3 -75 µmol/min`; atribui o saldo de N a aminoácidos não incluídos nos painéis AV reduzidos | `U ≈ 0,95` unid. | Verificado contra PDF no projeto (`APORTE_N_HEPATICO_PT.md:14`) |

---

## 3. Teorema do Cancelamento Estequiométrico da Reciclagem Entero-Hepática (Calculado / Analítico + LP de 225 Reações)

### 3.1 Balanço analítico de dois compartimentos (Fígado + Lúmen Intestinal)

Considere o sistema acoplado fígado–intestino em regime quase-estacionário:
- Seja $U_{\text{bruta}}$ a taxa de síntese hepática bruta de ureia (a grandeza medida pela diluição isotópica de $[^{15}\text{N}_2]\text{ureia}$ no plasma, uma vez que a ureia reciclada hidrolisada no intestino perde o rótulo $^{15}\text{N}_2$ e não retorna intacta como $[^{15}\text{N}_2]\text{ureia}$ em proporção significativa).
- Uma fração $r \in [0,15;\, 0,30]$ dessa produção bruta difunde/é secretada para o trato gastrointestinal e sofre hidrólise por ureases bacterianas:
  $$J_{\text{rec}} = r \, U_{\text{bruta}}, \qquad U_{\text{liq}} = (1 - r) \, U_{\text{bruta}}, \qquad U_{\text{bruta}} = \frac{U_{\text{liq}}}{1 - r} = U_{\text{liq}} + J_{\text{rec}}$$
  onde $U_{\text{liq}}$ é a eliminação líquida de ureia do organismo.
- Cada mol de ureia hidrolisada no lúmen gera estequiometricamente **2 mols de amônia**:
  $$\text{CO(NH}_2)_2 + \text{H}_2\text{O} \xrightarrow{\text{urease bacteriana}} \text{CO}_2 + 2\,\text{NH}_3$$
- Conforme medido diretamente por cateterização portal e venosa hepática em humanos sem *shunt* portossistêmico (`van de Poll et al. 2008`, `10.1152/ajpgi.00333.2007`: liberação intestinal `32 ± 4` vs. captação hepática `34 ± 5 µmol/kg/h`, extração esplâncnica líquida `≈ 100%`), o retorno portal de amônia reciclada ao fígado é:
  $$\Delta N_{\text{NH}_3,\text{portal}} = +2 \, J_{\text{rec}}$$
- No hepatócito, a ureia consome $2$ átomos de nitrogênio por molécula e a serina exportada consome $1$ átomo de nitrogênio por molécula. Portanto, o teto estequiométrico de exportação de serina por hepatócito na presença de reciclagem $r$ é:
  $$s_{\max}(r) = \underbrace{\big(N_{\text{liq}} + 2 J_{\text{rec}}\big)}_{\text{captação bruta de N}} - 2 \underbrace{\big(U_{\text{liq}} + J_{\text{rec}}\big)}_{\text{síntese bruta de ureia}} \equiv N_{\text{liq}} - 2 U_{\text{liq}} = s_{\max}(0)$$

**Conclusão analítica:** Os termos $+2 J_{\text{rec}}$ (amônia portal reciclada) e $-2 J_{\text{rec}}$ (nitrogênio consumido para ressintetizar a ureia reciclada) **cancelam-se identicamente** para todo $r \in [0, 1)$. A reciclagem entero-hepática funciona como um **ciclo fútil inter-órgãos para o nitrogênio**: ela **não cria nem destrói margem estequiométrica para síntese de serina**, mas **consome ATP (e portanto $O_2$) no fígado** para ressintetizar $J_{\text{rec}}$ (4 ligações fosfato de alta energia por molécula de ureia ressintetizada).

### 3.2 Verificação exata no LP real de 225 reações (`host_atpm21.6.xml`)

No pré-voo do Protocolo `NR` (`PREFLIGHT_NR.json`, chave `recycling_lp_check`), resolvemos o LP completo de 225 reações e 217 metabólitos (`ATPM = 21,6` fixo, orçamento `FEL` $g = 1,371837$, $U_{\text{liq}} = 0,21$, $W_{\text{ser}} = 200$) variando $r$ ao longo de todo o intervalo de Walser & Bodenlos (`0%`, `15%`, `25%`, `30%`):

| Fração reciclada $r$ | $U_{\text{bruta}} = \frac{0,21}{1-r}$ (unid./host) | Retorno portal $+2 J_{\text{rec}}$ em `EX_HC00024_s` | Exportação máxima de serina `v_ser` (unid./host) | Captação de $NH_3$ `-v_nh3` (unid./host) | Consumo de $O_2$ `-v_o2` no host do anel (unid./host) |
|---|---|---|---|---|---|
| `0,00` (sem reciclagem) | `0,2100` | `+0,0000` | **`0,171952438291913`** | `0,320925` | `5,756416` |
| `0,15` (piso Walser) | `0,2471` (`+17,6%`) | `+0,0741` | **`0,171952438291913`** | `0,395043` | `5,791248` (`+0,61%`) |
| `0,25` (centro) | `0,2800` (`+33,3%`) | `+0,1400` | **`0,171952438291913`** | `0,460925` | `5,822210` (`+1,14%`) |
| `0,30` (topo Walser) | `0,3000` (`+42,9%`) | `+0,1800` | **`0,171952438291913`** | `0,500925` | `5,841008` (`+1,47%`) |

E na réplica espacial de 2.500 voxels no Espaço de Disse ($\phi = 0,049$, `PREFLIGHT_NR.json`, chaves `FEL_U021_UNI_perf2` vs `FEL_U021_REC30_perf2`), `serina41_uM` permanece **`14,10550069 µM`** nos dois casos (diferença `3e-15`, zero dígitos perdidos), enquanto o consumo total de $O_2$ dos 3.000 hepatócitos sobe em `+250,50` unidades (`+1,39%`, correspondendo a `0,928 mol O2 / mol ureia reciclada`).

---

## 4. Decomposição da Discrepância de `4,5×–5,3×` (AV vs. Traçador) e Regra de Pareamento

O modelo de dois compartimentos também esclarece **o que a reciclagem explica e o que ela não explica**:

1. **Reciclagem entero-hepática explica um fator `1,18×–1,43×` entre síntese bruta (traçador) e excreção líquida (urina), mas NÃO explica os `5,3×` entre traçador (`303 µmol/kg/h`) e cateterização AV (`57 µmol/kg/h`):**
   - Na cateterização da veia hepática comparada à porta + artéria (`van de Poll et al. 2008`), o sangue venoso hepático é amostrado **antes** de retornar à circulação esplâncnica/intestinal. Portanto, uma medida AV sem viés mediria a própria liberação hepática bruta $U_{\text{bruta}}$, não $U_{\text{liq}}$.
2. **A diferença de `4,5×–5,3×` reflete três fatores documentados na literatura aberta do projeto:**
   - **Estado fisiológico e dietético distinto entre os estudos:** `Shangraw & Jahoor (1999)` (`303 µmol/kg/h`, `1,1` unid.) mediram voluntários ambulatoriais saudáveis `≥ 8 h` após jantar com `0,81 g proteína/kg`. Já `van de Poll et al. (2008)` (`57 µmol/kg/h`, `0,21` unid.) mediram pacientes cirúrgicos sob **anestesia geral, laparotomia e jejum pré-operatório de 12 h**, nos quais tanto a liberação hepática de ureia (`114 µmol N/kg/h`) quanto a captação hepática medida de N (`132–159 µmol N/kg/h`) fecharam internamente em nível baixo — exatamente na mesma faixa de `Young et al. (2000)` para **catabolismo basal sem aporte proteico exógeno** (`35,4 mg N/kg/d` = `0,19` unid.).
   - **Relação sinal-ruído da diferença AV de ureia:** `14 µM` de diferença arteriovenosa sobre um pool arterial de `~3.960 µM` (`0,35%` da concentração basal), multiplicada pela incerteza do fluxo Doppler (`RASTREAMENTO_UREIA_N_PT.md:22-25`).
   - **Incompletude do painel compacto de aminoácidos (`A08`):** A rede atual acopla apenas 8 entradas nitrogenadas (`NIN`: `NH3, Gln, Ala, Asn, Tyr, Phe, Arg, Cit`) com `Gln` líquida quase nula. Como apontam `ASSUMPTIONS.md:13` (`A08`: nove aminoácidos ausentes) e `Levitt & Levitt (2018)` (`10.2147/CEG.S163247`), sustentar o regime ambulatorial alto (`U ≈ 0,85–1,10` unid., `2U ≈ 1,70–2,20` unid. N) exige `N ≈ 550–700 µmol N/min` distribuído pelos demais aminoácidos proteogênicos (Gly, Thr, Val, Leu, Ile, Lys, His, Pro, Met) e pelo turnover intra-hepático de glutamina periportal/pericentral.

### Regra Metodológica Adotada no Mapa de Regimes

- **Proibição de pareamento cruzado inconsistente:** Combinar $U \approx 1,0$ (regime ambulatorial pós-jantar proteico de `Shangraw 1999`) com $N = 190\text{ µmol/min}$ (captação restrita a 8 carreadores em jejum de `Felig 1973` / `van de Poll 2008`) viola a conservação de nitrogênio antes de qualquer tumor ($s_{\max} \approx 0,59 - 2,0 = -1,41 < 0$).
- **Pareamento autoconsistente no regime AV pós-absortivo/jejum:** Os pares $(N, U)$ medidos pelo mesmo princípio arteriovenoso (`FEL`: `190 µmol/min` com `U = 0,19–0,21`; `VDP`: `185,5 µmol/min` com `U = 0,19–0,21`; `LO`: `154 µmol/min` com `U = 0,19`) fecham o balanço de massa hepático na margem exata onde a exportação de serina transita entre suficiente e insuficiente frente a $K = 12,8\text{ µM}$, e são **invariantes à reciclagem entero-hepática $r \in [0,15;\, 0,30]$** (verificado no braço `nr_fel_rec30_perf2` do Protocolo `NR`).
