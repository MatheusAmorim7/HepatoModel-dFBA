# Rastreamento Bibliográfico e Balanço de Massa: Espaço de Disse e Entrada Dual Portal–Arterial de $O_2$ (2026-12-29)

Documento de preparação do **Protocolo `AQD`**. Separa estritamente o que foi **medido em fontes já abertas no projeto**, o que decorre de **balanço de massa analítico**, e o que entra como **intervalo explícito propagado** (onde o texto primário completo não foi aberto localmente).

---

## 1. Volume Extracelular de Referência: Espaço de Disse ($\phi = 0,049$)

- **Medido (fonte primária registrada no projeto):**
  - Blouin A, Bolender RP, Weibel ER. *Distribution of organelles and membranes between hepatocytes and nonhepatocytes in the rat liver parenchyma: a stereological study.* J Cell Biol. 1977;72(2):441–455. DOI: `10.1083/jcb.72.2.441` (citado em `notebooks/lobule_aqueous_fraction_2026_12_18/RESULTADOS_PT.md:14-18` e `notebooks/report_full_2026_12_23/fonte_numerada_pt.md:198-201`).
  - Partição estereológica do parênquima hepático (rato):
    - Espaço perissinusoidal de Disse: **4,9%** ($\phi = 0,049$).
    - Lúmen sinusoidal: **10,6%** (representado separadamente no modelo pelo compartimento vascular `SerialTransport` de 48 nós e `2,0 nL`).
- **Implicação geométrica no modelo (calculado/suposto):**
  - No modelo, o sangue sinusoidal já é um compartimento separado (`Vb = 2,0 nL`), e os estoques intracelulares não são misturados ao meio extracelular (cada célula resolve $S \cdot v = 0$). Portanto, o compartimento aquoso extravascular que banha a membrana basolateral dos hepatócitos corresponde histologicamente ao **espaço de Disse** ($\phi \approx 0,049$, isto é, $V_{\text{aq}} = 0,008\text{ nL} \times 0,049 = 0,000392\text{ nL}$ por voxel de $20 \times 20 \times 20\text{ µm}^3$).
  - **Ressalva de espécie (`A18`):** O valor `4,9%` é estereologia de fígado de rato fixado por perfusão; medida estereológica equivalente em fígado humano saudável de doador vivo não foi encontrada nas fontes abertas do projeto ("não encontrado"). Por isso testamos todo o intervalo $\phi \in \{0,049;\, 0,20;\, 0,50;\, 1,00\}$.

---

## 2. Entrada Dual de Oxigênio no Sinusoide (Veia Porta + Artéria Hepática)

### 2.1 Estado atual no modelo (`A19`, `ASSUMPTIONS.md:65`)
- Em `A19` (`notebooks/lobule_hb_flow_correction_2026_12_09/RESULTADOS_PT.md:9-19`), adotou-se:
  - Hematócrito humano adulto: $\text{Hct} = 0,421$ (faixa `0,36–0,485`, ELSA-Brasil, Almeida et al., *Sao Paulo Med J* 2026, PMC13200561, DOI `10.1590/1516-3180.2025.3017.09122025`).
  - Hemoglobina: `15 g/dL` $\iff \text{Hb} = 8,9\text{ mM}$ de sítios de ligação de $O_2$ no sangue total.
  - Saturação na entrada sinusoidal: **$S_{\text{in}} = 0,95$ (puramente arterial)**, com a ressalva explícita em `ASSUMPTIONS.md:65`: *"inlet saturation 0.95 (arterial-like, portal desaturation not represented)"*.
- Com $S_{\text{in}} = 0,95$ e consumo hepático calibrado em $VO_2 = 43\text{ mL/min}$ (`ATPM = 21,6`), a curva de Hill externa ($P_{50} = 26,8\text{ mmHg}$, $n = 2,7$; `og_balance.py:11`) estima $pO_2$ de **`62,6 → 45,2 mmHg`** (periportal → pericentral), deixando a região pericentral 10–15 mmHg acima da faixa clássica de `30–35 mmHg` (`fonte_numerada_pt.md:117-121`, Pergunta 3 aos revisores).

### 2.2 Limite superior de $S_{\text{in}}$ por balanço esplâncnico fechado (fontes primárias já abertas no projeto)
- **Medido (cateterismo esplâncnico humano pós-absortivo, `PROTOCOL_VO.md:10-14`):**
  - Consumo esplâncnico total (fígado + trato GI + baço + pâncreas): $VO_{2,\text{espl}} = 49\text{ mL/min}$ (mediana `2,18 mmol/min`, faixa `1,41–3,31`; Madsen et al., *Scand J Gastroenterol* 2006, DOI `10.1080/00365520510023882`) a $62 \pm 5\text{ mL/min}$ (Brundin & Wahren, *Metabolism* 1994, DOI `10.1016/0026-0495(94)90206-2`).
  - Consumo hepático isolado (gasto energético de órgão por RM + calorimetria): $VO_{2,\text{fígado}} = 43\text{ mL/min}$ (`40 mL/min` para `1,39 kg`, `43 mL/min` para `1,50 kg`; Wang et al., *Am J Clin Nutr* 2010, DOI `10.3945/ajcn.2010.29885`).
- **Calculado por conservação de massa pré-hepática:**
  - Os órgãos esplâncnicos pré-hepáticos drenados pela veia porta consomem $VO_{2,\text{pré}} = VO_{2,\text{espl}} - VO_{2,\text{fígado}} \in [6,\, 19]\text{ mL/min}$ antes de o sangue chegar ao sinusoide.
  - Com fluxo sanguíneo hepático total $Q_b = \frac{0,86\text{ L/min}}{1 - 0,421} = 1,485\text{ L/min}$ e capacidade de transporte de Hb $C_{\max} = 150\text{ g/L} \times 1,34\text{ mL/g} = 201\text{ mL O}_2/\text{L}$ (`298,5 mL O2/min` em $S=1$), a queda mínima de saturação antes do sinusoide é $\Delta S_{\text{pré}} \in [0,020;\, 0,064]$. Partindo de sangue arterial a $S_a = 0,95\text{–}0,97$, isso impõe $S_{\text{in}} \le 0,89\text{–}0,93$ (ponto médio `0,91`).

### 2.3 Intervalo fisiológico completo da mistura dual (70–80% Veia Porta + 20–30% Artéria Hepática)
- **Identificado via busca bibliográfica (textos primários integrais NÃO abertos localmente no sandbox offline; tratados como intervalo amplo conforme Regra 6 de `GEMINI.md`):**
  - Tygstrup N, Winkler K, Mellemgaard K, Andreassen M. *Determination of the hepatic arterial blood flow and oxygen supply in man by clamping the hepatic artery during surgery.* J Clin Invest. 1962;41(3):447–454. DOI: `10.1172/JCI104497`.
  - Eipel C, Abshagen K, Vollmar B. *Regulation of hepatic blood flow: The hepatic arterial buffer response revisited.* World J Gastroenterol. 2010;16(48):6046–6057. DOI: `10.3748/wjg.v16.i48.6046`.
  - Faixas reportadas nos resumos fisiológicos para humanos em jejum/repouso:
    - Fração portal do fluxo sanguíneo hepático total: $f_p \in [0,70;\, 0,80]$ (artéria hepática $1 - f_p \in [0,20;\, 0,30]$).
    - Saturação venosa portal em jejum: $S_{\text{pv}} \in [0,70;\, 0,85]$ (podendo cair até ~`0,60` no estado pós-prandial).
    - Saturação arterial hepática: $S_a \in [0,95;\, 0,98]$.
- **Propagação analítica do intervalo para a entrada sinusoidal bem-misturada ($S_{\text{in}} = f_p S_{\text{pv}} + (1 - f_p) S_a$):**
  - **Canto inferior (`dual_low_075`):** $f_p = 0,80,\; S_{\text{pv}} = 0,70,\; S_a = 0,95 \implies S_{\text{in}} = \mathbf{0,750}$ ($pO_{2,\text{in}} = 40,3\text{ mmHg}$).
  - **Ponto central (`dual_central_083`):** $f_p = 0,75,\; S_{\text{pv}} = 0,78,\; S_a = 0,97 \implies S_{\text{in}} = \mathbf{0,8275}$ ($pO_{2,\text{in}} = 47,9\text{ mmHg}$).
  - **Canto superior (`dual_high_089`):** $f_p = 0,70,\; S_{\text{pv}} = 0,85,\; S_a = 0,98 \implies S_{\text{in}} = \mathbf{0,889}$ ($pO_{2,\text{in}} = 57,9\text{ mmHg}$).

### 2.4 Consistência interna entre $C_{\text{in}}$ dissolvido, $\beta$ e $S_{\text{in}}$
- No motor original (`og_balance.py:10`), $C_{\text{in}} = 0,078686\text{ mM}$ era mantido fixo enquanto $S_{\text{in}} = 0,95$ (que por Hill corresponderia a $79,8\text{ mmHg} \times 0,00135\text{ mM/mmHg} = 0,1077\text{ mM}$).
- Nos braços de mistura portal–arterial do Protocolo `AQD`, tornamos o $O_2$ dissolvido de entrada fisicamente consistente com a própria pressão parcial de entrada de Hill ($\alpha_{O_2, 37^\circ\text{C}} = 0,00135\text{ mM/mmHg}$):
  $$pO_{2,\text{in}} = P_{50} \left(\frac{S_{\text{in}}}{1 - S_{\text{in}}}\right)^{1/n}, \qquad C_{\text{in}} = \alpha_{O_2} \, pO_{2,\text{in}}$$
  $$\beta_{\text{storage}} = \frac{\text{Hb} \cdot S_{\text{in}}}{C_{\text{in}}}, \qquad \beta_{\text{flow}} = \frac{\text{Hb} \cdot S_{\text{in}}}{(1 - \text{Hct}) C_{\text{in}}}$$
  Note que a entrega total molar de $O_2$ pelo sangue, $Q_{\text{pl}}(1 + \beta_{\text{flow}}) C_{\text{in}} = Q_{\text{pl}} \left(C_{\text{in}} + \frac{\text{Hb} \cdot S_{\text{in}}}{1 - \text{Hct}}\right)$, é governada diretamente por $S_{\text{in}}$, enquanto $C_{\text{in}}$ fixa a escala real da concentração tecidual dissolvida em $\text{µM}$!
