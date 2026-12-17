# Protocolo HC: zonação por enzima repetida no modelo calibrado (registrado ANTES de rodar, 2026-12-14)

Autorização do pesquisador (2026-12-14): "Ok, vamos fazer isso". Foi a resposta à proposta de repetir os braços de zonação enzimática do protocolo H (ATPM 5, antes da calibração e da correção do hematócrito) no modelo atual, antes do envio do artigo da RIC (prazo 18/12).
Exploratório. Não é calibração nem validação.

## Por que repetir
O protocolo H (`lobule_zonation_per_enzyme_2026_12_03`) rodou com:
- ATPM 5;
- a perfusão antiga, sem o sinusoide vascular em série 6×8;
- sem tarefa de ureia;
- sem a correção do hematócrito.

O artigo usa esses números para dizer que a zonação redistribui o fluxo sem criar produção. Este protocolo verifica se a conclusão vale no modelo calibrado.

## Base e mudanças (uma de cada vez, nada além disso)
**Base:** `lobule_hb_flow_correction_2026_12_09/inputs/FEL_U021_hb/control.xml`.
- ATPM 21,6, Hct 0,421 (buffer de O2 corrigido), sinusoide vascular 6×8, entradas felig.
- Tarefa de ureia 0,21, serina livre, sumidouro tumoral de serina como na base.
- dt 0,02, 400 passos (8 min), 3000 hospedeiros.
- A glicose da base é uma tarefa fixa (2,14 × perfil s=3 por hospedeiro).
- O gerador confirma, por asserção, que a base já tem tetos de PEPCK, FBP1 e G6Pase com s=3 e κ=1,5, e o perfil de glicogênio s=3.

**Motor:** `native_t3` (sha256 começa por c53a3364831bf316), copiado de T3 sem recompilar.

**Mudanças nos braços:**
- A família de glicose passa a ser emergente, exatamente como no H: glicose por hospedeiro em [0, 10], sem task_glucose, teto de glicogênio = perfil GP e `glucose_reward=200`.
- Os tetos de PEPCK, FBP1 e G6Pase passam a ser κ·E_s(x)·J/1000, com E_s(x) = 1+(1/s−1)x normalizado para média 1 sobre os hospedeiros.
- output e save/folder são redirecionados para esta pasta, e o rótulo do case passa a ser o nome do braço.

**Fonte dos s:** os mesmos valores do H (Berndt 2018, Fig. 2C, lidos visualmente, erro de cerca de 0,1).

## Braços
| braço | PEPCK | FBP1 | G6Pase | GP | κ |
|---|---|---|---|---|---|
| PAR20_base | cópia da base, 20 passos (paridade do motor) | | | | |
| C0_uniform_k15 | 1 | 1 | 1 | 1 | 1,5 |
| C3_s3_k15 | 3 | 3 | 3 | 3 | 1,5 |
| H1_central_k15 | 3,2 | 2,25 | 2,2 | 2,25 | 1,5 |
| H2_menosDP_k15 | 1,7 | 1,0 | 0,9 | 2,0 | 1,5 |
| H3_maisDP_k15 | 5,0 | 3,5 | 3,7 | 2,4 | 1,5 |
| C3_s3_k10 | 3 | 3 | 3 | 3 | 1,0 |
| H4_central_k10 | 3,2 | 2,25 | 2,2 | 2,25 | 1,0 |

H2 e H3 movem as quatro enzimas juntas para −1 DP ou +1 DP. São cantos e não separam o efeito de cada enzima.

## Referências para as previsões (já existentes, lidas antes de escrever)
- **H, com ATPM 5:**
  - glicose por hospedeiro 2,458 (uniforme), 2,453 (s3, κ1,5), 2,452 (H1), 2,448 (H2 e H3), 2,116 (s3, κ1) e 2,111 (H4);
  - razão PEPCK seg0/seg7: 1,03 (uniforme), 2,54 (s3), 2,61 (H1), 1,48 (H2), 3,65 (H3), 2,78 (s3, κ1) e 2,62 (H4).
- **Base calibrada com tarefa fixa (FEL_U021_hb, passo 400):**
  - glicose média 2,14;
  - razão PEPCK seg0/seg7 2,04;
  - FBP1 e G6Pase seguem o perfil da tarefa (razão 2,56);
  - consumo de O2 6,04 por hospedeiro.

## Previsões (escritas antes de rodar)
- **HC0 (alta):** PAR20_base é idêntico byte a byte nos 20 primeiros passos (states, fluxes e vessel) à corrida FEL_U021_hb do HB.
- **HC1 (média):** os 7 braços completam 400 passos sem rejeição, com balanço ≤ 1e-9 pmol. O risco é que a glicose emergente nunca rodou com ATPM 21,6 nem no sinusoide vascular.
- **HC2 (alta):** a forma do perfil quase não muda a glicose do órgão.
  - H1, H2 e H3 ficam a ±1% de C3_s3_k15, e C0_uniform_k15 também fica a ±1% de C3_s3_k15.
  - H4 fica a ±1% de C3_s3_k10.
  - Esta é a afirmação do artigo.
- **HC3 (média):** razão do fluxo de PEPCK seg0/seg7, com faixas de ±25% em torno dos valores do H:
  - C0 entre 0,8 e 1,3;
  - C3_s3_k15 entre 1,9 e 3,2;
  - H1 entre 2,0 e 3,3;
  - H2 entre 1,1 e 1,9;
  - H3 entre 2,7 e 4,6;
  - ordem estrita H2 < H1 < H3.
  - Razão das faixas: no H, a PEPCK seguiu o próprio teto, e as razões de capacidade nominais (1,59; 2,69; 3,80) estão dentro delas.
- **HC4 (média-baixa):** magnitude da glicose por hospedeiro.
  - C3_s3_k15 entre 2,2 e 2,7, e C3_s3_k10 entre 1,9 e 2,3.
  - Razão: a produção é limitada pelos tetos enzimáticos, o O2 não liga (OB/HB) e o ATP extra da gliconeogênese cabe no O2 disponível.
- **HC5 (alta):** a glicogenólise fica no teto (fluxo/teto ≥ 0,99) em todos os segmentos de todos os braços.
- **HC6 (média-alta):** a deriva entre os passos 300 e 400 fica abaixo de 1% para glicose, lactato e O2 do órgão.
- **HC7 (alta):** as pastas seladas (H, ZN0, HB, RH, T2–T5) e as entradas da base ficam inalteradas (mtime e tamanho; sha da base).

**Medidos sem previsão (descritivos):**
- lactato, O2, glicerol e alanina do órgão;
- razões FBP1 e G6Pase;
- fluxo sobre o teto por segmento;
- O2 de tecido PC/PP.

## Regras
- Uma previsão que falhar é reportada como falha. Não se ajustam s, κ, λ, ATPM, passos ou pesos depois de ver os resultados.
- Se HC1 falhar (rejeição), o braço rejeitado é reportado com o passo, o voxel e o campo limitante. Não há reparo, nem relaxamento de ATP, nem remoção de hospedeiros.

**Fora de escopo:**
- mudar a base calibrada, a tarefa de ureia ou o sumidouro tumoral;
- zonar ureia, GLUL, GK, PK ou PFK;
- tocar BioFVM/, core/ ou modules/;
- adotar parâmetros como fisiológicos;
- commit ou push;
- promoção formal de estágio.
