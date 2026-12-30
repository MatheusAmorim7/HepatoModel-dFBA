# Protocolo AP — propagação das suposições de escala, e o orçamento de nitrogênio medido

Pasta `notebooks/lobule_assumption_propagation_2026_12_08`. Registrado antes de rodar.
Decisão `assumption-propagation-nitrogen-budget-2026-12-08`.

## Por que este protocolo existe

Era o passo 2 do plano: propagar as suposições de escala não fontadas. Ao fazer a propagação,
descobri que ela **não é uma tabela de sensibilidade** — ela leva a uma pergunta que decide o
resultado da tese, e que eu não havia feito.

Os braços do protocolo KT rodaram a ureia 0,45 e g = 2,4818. Medindo o nitrogênio **realmente
consumido** (captação líquida por campo no órgão, que é o que o cateterismo arteriovenoso enxerga),
eles consomem **320–333 µmol N/min**, ou seja **1,69–1,75× o aporte que a medida AV reporta** —
e de 1,19× a 2,09× considerando toda a banda de escala. Esse nível de ureia foi herdado do
protocolo NH, onde foi escolhido por ser o que o motor sustenta, **não por ser o medido**.

## O que a propagação de escala dá (analítico, sem motor)

A unidade de conversão é `0,12 pmol/h × massa × células/g`. Suposições:

| | valor | banda | fonte |
|---|---|---|---|
| massa hepática | 1,5 kg | 1,14–1,64 | **sem fonte no projeto**; Wang 2010 dá 1,39 ± 0,25 kg por RM |
| hepatócitos/g | 107×10⁶ | 99–117×10⁶ | Wilson 2003 |
| escala por host | 0,12 pmol/h | — | definida no caso; A02 diz explicitamente **não calibrada** |

Unidade = **321 µmol/min**, banda **226–384** (−30% / +20%).

**Dois resultados da propagação:**

1. **Quase tudo que o projeto concluiu é invariante de escala**, porque são grandezas por
   hospedeiro ou razões: o E de cruzamento (0,161–0,182/host), o P do KT (calibrado por fração de
   extração, adimensional), o limiar K de 12,76 µM, a superestimativa de 22,0% da tarefa fixada,
   a razão 1,0588 do KT6, lactato/serina e O₂/serina, e a fronteira de ureia do NH/ZU.

2. **A comparação com a literatura de ureia escala com 1/unidade**, e a conclusão de
   inviabilidade **sobrevive à banda inteira**. No caso mais favorável possível (fígado maior):
   excreção urinária 0,78 · Vilstrup 0,87 · traçador 1,12 → 0,94 — **todos acima** da fronteira de
   0,60 que o motor sustentou. van de Poll (AV) vai a 0,159 — **abaixo**, sempre. Nenhum método de
   corpo inteiro se torna viável e o arteriovenoso nunca deixa de ser.

## A pergunta que a propagação revelou

`s_max = 0,4315·g − 2U` é o teto de serina **por hospedeiro** (protocolo Z; aqui confirmado pelo
LP real a 4 casas decimais, com o gargalo idêntico nos 3000 hospedeiros). `g` vem do aporte de N
medido; `U` da ureia medida. Logo o orçamento AV decide, por conta própria, quanta serina cabe.

| aporte de N (µmol/min) | ureia | s_max | contra E = 0,1709 |
|---|---|---|---|
| 154 (van de Poll, baixo) | 0,19 | 0,0998 | **falta 41,6%** |
| 154 | 0,21 | 0,0598 | **falta 65,0%** |
| 185,5 (van de Poll, alto) | 0,19 | 0,1979 | cabe, +15,8% |
| 185,5 | 0,21 | 0,1579 | **falta 7,6%** |
| 190 (Felig+NH₃) | 0,19 | 0,2119 | cabe, +24,0% |
| 190 | 0,21 | **0,1719** | cabe, **+0,6%** |

**A incerteza da medida atravessa a fronteira.** Dos seis pares plausíveis, três cabem e três não.
No melhor caso a margem é de 0,6%. Esta é a afirmação central da tese, e não é "o fígado consegue"
nem "não consegue": é que **a questão é decidida na margem pelo orçamento hepático de nitrogênio,
e a incerteza das medidas existentes não é pequena o bastante para decidir**.

## A zonação não resgata, e o perfil humano piora

O protocolo ZU mostrou que redistribuir a ureia resgatava um caso rejeitado. **Aqui não resgata**,
e a razão é uma distinção que precisa estar na tese: no ZU o limite era um **estoque compartilhado**
(O₂ e amônia, protocolo VO), que a redistribuição alivia; aqui o limite é um **limite por
hospedeiro no LP**, e basta um hospedeiro exportador não caber. O anel atravessa os segmentos 2 a 7.

No orçamento Felig, ureia média 0,21, hospedeiros do anel que **não** cabem:

| perfil | ureia no anel | s_max no anel | anel fora do teto |
|---|---|---|---|
| uniforme | 0,2100 | 0,1719 | **0 de 788** |
| ASS1 (periportal) | 0,1801 | 0,1201–0,3102 | 194 de 788 |
| CPS1 (pericentral) | 0,2225 | 0,1408–0,1562 | 788 de 788 |
| NAGS (pericentral) | 0,3137 | −0,2493–0,1867 | 746 de 788 |

**O perfil humano medido põe mais ureia exatamente onde a exportação precisa acontecer.**
NAGS, CPS1, OTC e ASL são pericentrais em humanos (Yakubovsky 2026) e o foco tumoral é pericentral.
Isso **dificulta** o mecanismo em vez de facilitar — o oposto do que o ZU sugeria por analogia.

## Braços (7)

Todos: dieta −SG (sem entrada de serina), 400 passos, motor `native_kt` do protocolo KT
(hash idêntico, verificado), P = 0,82629, anel N788, tumor de 60 células, Km 0,0128 mM.

| braço | aporte N | ureia | perfil | E | s_max no anel | margem | previsão |
|---|---|---|---|---|---|---|---|
| `FEL_U021`      | 190 | 0,21 | unif | 0,1709 | +0,1719 | **+0,6%** | completa |
| `FEL_U019`      | 190 | 0,19 | unif | 0,1709 | +0,2119 | +24,0% | completa |
| `VDP_U019`      | 185,5 | 0,19 | unif | 0,1709 | +0,1979 | +15,8% | completa |
| `VDP_U021`      | 185,5 | 0,21 | unif | 0,1709 | +0,1579 | −7,6% | **rejeitado** |
| `LO_U019`       | 154 | 0,19 | unif | 0,1709 | +0,0998 | −41,6% | **rejeitado** |
| `FEL_U021_Em`   | 190 | 0,21 | unif | 0,016 | +0,1719 | — | completa (referência casada) |
| `FEL_U021_NAGS` | 190 | 0,21 | NAGS | 0,1709 | −0,2493 | −245,9% | **rejeitado** |

Três rejeições são **previstas**, não toleradas. É a primeira vez neste projeto que uso rejeição
como instrumento de medida em vez de encontrá-la por acidente.

## Previsões registradas

**AP0.** `FEL_U021`, `FEL_U019`, `VDP_U019` e `FEL_U021_Em` completam 400 passos com rc=0;
`VDP_U021`, `LO_U019` e `FEL_U021_NAGS` são rejeitados.

**AP1.** As rejeições ocorrem no **passo 0** (`commits` = 0), porque em C=0 a lei cinética dá
J = E exatamente e a inviabilidade está nos limites do LP por hospedeiro, não na dinâmica.

**AP2 — o diagnóstico que separa AP de VO.** Nas três rejeições a inviabilidade **persiste com
todos os estoques tornados infinitos**, porque é um limite por hospedeiro e não disputa de recurso.
Isso é o oposto da assinatura do protocolo VO, onde toda rejeição precisava de {oxigênio, amônia}.

**AP3 — magnitude separada de viabilidade.** Os três braços aceitos com E = 0,1709 dão serina no
foco **idêntica entre si e igual a 12,761 µM** (diferença ≤ 1e-3 µM), porque o campo de serina não
depende do nitrogênio. O nitrogênio decide **se** o braço existe, não quanto ele entrega.

**AP4.** `FEL_U021_Em` dá 1,127 µM, o mesmo valor do braço `S_Em` do KT, que rodou a ureia 0,45 e
g = 2,4818 — confirmando AP3 por um segundo caminho, a um orçamento de N 1,7× menor.

**AP5 — o teto está apertado no fio da navalha.** Em `FEL_U021` o nitrogênio é consumido até o
limite: a captação líquida de N por hospedeiro fica em 0,4315·g = 0,5919 unidades, dentro de 1%.
Nos braços com margem (`FEL_U019`, `VDP_U019`) a captação fica **abaixo** do teto.

**AP6 — custo marginal, com os denominadores corrigidos pela lição do KT8.** `FEL_U021` contra
`FEL_U021_Em`: lactato por serina **líquida** = 1,000 ± 0,005 e O₂ por serina **bruta** =
0,610 ± 0,02.

**AP7.** A réplica prevê a serina pós-transporte do foco nos braços aceitos com erro ≤ 1e-9 pmol.

**AP8.** Erro de balanço ≤ 1e-9 pmol por campo e por passo; 3000 hospedeiros; nenhum reparo.

**AP9 — propagação de escala (analítico, já computado).** Nenhum método de corpo inteiro para a
ureia se torna viável, e o arteriovenoso nunca deixa de ser, em toda a banda 226–384 µmol/min.

## Fora de escopo

Reparo de estoque, concentração ou fluxo; afrouxamento de ATP; descarte de hospedeiros;
mudança do motor (o binário é o do KT, inalterado); tornar E emergente; decidir a questão
traçador-versus-arteriovenoso (o protocolo mede a consequência das duas leituras, não escolhe
entre elas); recalibração de ATPM ou VO₂; perfusão reduzida; ciclo da glutamina zonado; tumor
como agente; qualquer alegação de calibração ou validação do modelo; commit ou push; promoção
de estágio formal.
