# Protocolo AP — resultados

Pasta `notebooks/lobule_assumption_propagation_2026_12_08`. Decisão
`assumption-propagation-nitrogen-budget-2026-12-08`, gate passou antes de rodar.
Previsões AP0–AP9 registradas em `PROTOCOL_AP.md`. Sete braços; **quatro completaram rc=0 e três
foram rejeitados exatamente como previsto**. Binário idêntico ao do KT por hash. Nenhum arquivo
protegido alterado. Placar em `SCORES_AP.json`.

| braço | aporte N | ureia | perfil | E | s_max anel | margem | previsto | obtido | foco |
|---|---|---|---|---|---|---|---|---|---|
| `FEL_U021`      | 190 | 0,21 | unif | 0,1709 | +0,1719 | **+0,6%** | completa | **rc=0** | 12,7608 µM |
| `FEL_U019`      | 190 | 0,19 | unif | 0,1709 | +0,2119 | +24,0% | completa | **rc=0** | 12,7608 µM |
| `VDP_U019`      | 185,5 | 0,19 | unif | 0,1709 | +0,1979 | +15,8% | completa | **rc=0** | 12,7608 µM |
| `VDP_U021`      | 185,5 | 0,21 | unif | 0,1709 | +0,1579 | −7,6% | rejeitado | **rc=42** | — |
| `LO_U019`       | 154 | 0,19 | unif | 0,1709 | +0,0998 | −41,6% | rejeitado | **rc=42** | — |
| `FEL_U021_Em`   | 190 | 0,21 | unif | 0,016 | +0,1719 | — | completa | **rc=0** | 1,1271 µM |
| `FEL_U021_NAGS` | 190 | 0,21 | NAGS | 0,1709 | −0,2493 | −245,9% | rejeitado | **rc=42** | — |

Erro de balanço máximo 8,7e-14 pmol. Réplica contra motor ≤ 1,1e-17 pmol.

## Placar: 9 passaram, 1 falhou

| | veredito | |
|---|---|---|
| AP0 | **passou** | as 7 previsões de completar/rejeitar acertaram, uma a uma |
| AP1 | **passou** | as três rejeições em `commits=0` |
| AP2 | **passou** | inviabilidade persiste com estoques irrelevantes nas três |
| AP3 | **passou** | dispersão **exatamente 0,0 µM** entre os três braços E=0,1709 |
| AP4 | **passou** | 1,1271 contra 1,127 do KT, a um orçamento de N 1,7× menor |
| AP5 | **FALHOU** | 86,5% do teto, previ ≥99% — erro de categoria meu |
| AP6 | **passou** | lactato/serina líquida 1,0000 · O₂/serina bruta 0,6103 |
| AP7 | **passou** | réplica ≤ 1,1e-17 pmol |
| AP8 | **passou** | ledger ≤ 8,7e-14 pmol, 3000 hospedeiros, sem reparo |
| AP9 | **passou** | analítico, `PROPAGACAO.json` |

## O resultado central: a questão é decidida na margem, e a medida não decide

`s_max = 0,4315·g − 2U` é o teto de serina **por hospedeiro**. `g` vem do aporte de N medido,
`U` da ureia medida. Cruzando os valores arteriovenosos publicados:

| aporte de N | ureia | s_max | contra E = 0,1709 | motor |
|---|---|---|---|---|
| 154 (van de Poll, baixo) | 0,19 | 0,0998 | falta 41,6% | **rejeita** |
| 185,5 (van de Poll, alto) | 0,19 | 0,1979 | +15,8% | **completa** |
| 185,5 | 0,21 | 0,1579 | falta 7,6% | **rejeita** |
| 190 (Felig+NH₃) | 0,19 | 0,2119 | +24,0% | **completa** |
| 190 | 0,21 | 0,1719 | **+0,6%** | **completa** |

**Dos pares plausíveis, uns cabem e outros não, e a margem no melhor caso é de 0,6%.**
A conclusão da tese não é "o fígado consegue" nem "não consegue". É que **a questão é decidida na
margem pelo orçamento hepático de nitrogênio, e a incerteza das medidas existentes atravessa a
fronteira**. Isso é afirmável, falsificável, e aponta o experimento que resolveria.

## AP3 e AP4: magnitude separada de viabilidade, de forma exata

Os três braços aceitos com E = 0,1709 deram serina no foco **idêntica, com dispersão 0,0 µM**,
apesar de g e ureia diferentes. E `FEL_U021_Em` deu 1,1271 µM contra 1,127 do braço `S_Em` do KT,
que rodou com **1,7× mais nitrogênio**.

**O nitrogênio decide se o braço existe; não decide quanto ele entrega.** Essa separação é limpa
porque a lei cinética impõe J a partir da concentração, e o campo de serina não depende do LP.

## AP2: duas inviabilidades diferentes, e a distinção importa

Nas três rejeições a inviabilidade **persiste com todos os estoques tornados irrelevantes** — é um
limite por hospedeiro no LP. Em todas, o voxel que falha é o **626, segmento 3**, com dois
hospedeiros: o do anel é inviável, o de fora é viável.

Isso é o **oposto** da assinatura do protocolo VO, onde todas as seis rejeições precisavam de
{oxigênio, amônia}, um estoque compartilhado. Duas rejeições que parecem iguais no `rc=42` têm
causas diferentes, e respondem de forma diferente à zonação:

- **estoque compartilhado** (VO/NH): redistribuir a ureia **resgata** — foi o resultado do ZU;
- **limite por hospedeiro** (AP): redistribuir **não resgata**, porque basta um exportador não caber.

## A zonação humana piora o mecanismo

Orçamento Felig, ureia média 0,21, hospedeiros do anel fora do teto:

| perfil | ureia no anel | s_max no anel | anel fora do teto |
|---|---|---|---|
| uniforme | 0,2100 | 0,1719 | **0 de 788** |
| ASS1 (periportal) | 0,1801 | 0,1201–0,3102 | 194 de 788 |
| CPS1 (pericentral) | 0,2225 | 0,1408–0,1562 | 788 de 788 |
| NAGS (pericentral) | 0,3137 | −0,2493–0,1867 | 746 de 788 |

NAGS, CPS1, OTC e ASL são **pericentrais em humanos** (Yakubovsky 2026) e o foco tumoral é
pericentral. **O perfil humano medido põe mais ureia exatamente onde a exportação precisa
acontecer.** O braço `FEL_U021_NAGS` foi rejeitado, como previsto, com total lobular de ureia
idêntico ao uniforme que completa.

Isso contraria a leitura que o ZU sugeria por analogia, e a razão é a distinção de AP2.

## AP5 — a previsão que falhou, e é a segunda vez da mesma classe

Previ que no fio da navalha o nitrogênio seria consumido até ≥99% do teto. Medi **86,5%** e
pontuei **FALHOU**.

A causa é minha: comparei uma **média lobular de captação bruta** contra um teto **por
hospedeiro**. Só 788 dos 3000 hospedeiros exportam serina; os outros 2212 só fazem ureia.
É a mesma classe de erro do KT8 — denominador errado — **duas vezes seguidas**.

Com a métrica certa (demanda de N do hospedeiro do anel = 2×ureia + serina líquida):

| braço | teto | demanda do anel | uso |
|---|---|---|---|
| `FEL_U021` (margem +0,6%) | 0,5919 | 0,5811 | **98,2%** |
| `VDP_U019` (+15,8%) | 0,5779 | 0,5411 | 93,6% |
| `FEL_U019` (+24,0%) | 0,5919 | 0,5411 | 91,4% |
| `FEL_U021_Em` | 0,5919 | 0,4351 | 73,5% |

Na ordem esperada, e a folga de 1,8% no fio da navalha tem explicação mecanística: é a própria
realimentação cinética, J = E − P·C < E, porque a serina acumulada reduz a exportação líquida.

Detalhe adicional: a captação **bruta** de N do hospedeiro do anel chega a 100,7–107,4% de
0,4315·g, porque existem carreadores de N fora do conjunto NIN e o excedente sai como ornitina.
**O teto restringe a retenção líquida, não a captação bruta** — algo que o projeto não havia
explicitado.

**Lição a aplicar:** antes de registrar qualquer previsão de razão, escrever qual é o denominador
e sobre que população ele é tomado.

## Propagação de escala (AP9, analítico)

Unidade de conversão 321 µmol/min, banda **226–384** (−30%/+20%), vinda de massa hepática
1,14–1,64 kg (o 1,5 kg **não tem fonte no projeto**; Wang 2010 dá 1,39 ± 0,25 kg por RM) e
99–117×10⁶ hepatócitos/g (Wilson 2003). A escala por host de 0,12 pmol/h é declarada **não
calibrada** pela própria suposição A02.

**Quase tudo é invariante**, porque são grandezas por hospedeiro ou razões: E de cruzamento, P,
limiar K, a superestimativa de 22,0% do KT5, a razão 1,0588 do KT6, lactato/serina e O₂/serina,
e a fronteira de ureia do NH/ZU.

**O que escala é a comparação com a literatura de ureia, e a conclusão sobrevive à banda inteira:**
no caso mais favorável, excreção urinária 0,78 · Vilstrup 0,87 · traçador 0,94 — **todos acima**
da fronteira de 0,60 que o motor sustenta; van de Poll vai a 0,159, **abaixo, sempre**.

## O que isto não resolve

Não escolhe entre a leitura do traçador e a arteriovenosa — mede a consequência das duas.
`E` continua parâmetro. Os perfis zonais continuam de mRNA. E o denominador de 0,016 continua
sendo uma densidade celular suposta (ADENDO A do `PROTOCOL_KT.md`).
