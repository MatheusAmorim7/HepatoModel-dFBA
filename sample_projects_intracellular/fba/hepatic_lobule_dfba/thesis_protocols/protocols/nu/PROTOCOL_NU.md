# Protocolo NU — o par nitrogênio–ureia como eixo

**Pergunta.** O protocolo IL mostrou que a indução local medida (244 µm, 754 hepatócitos,
25% do lóbulo) entrega 4,35 µM, um fator de 3 abaixo do limiar de 13 µM. Esse teto veio do
cenário L, com g = 1,0 e ureia 0,19. **Mas g = 1,0 não vem de fonte nenhuma** — foi herdado.
Como s_max = 0,4315·g − 2U é a **diferença entre dois números grandes**, o aporte de N e a
ureia têm de vir da mesma fonte. Este protocolo trata o par como eixo e pergunta: **o fator
de 3 que falta cabe dentro da incerteza do nitrogênio?**

**Data:** 2026-12-08. **Pasta:** `notebooks/lobule_nitrogen_urea_pair_2026_12_08`.
**Motor:** `native_ts2`, idêntico byte a byte ao dos protocolos SZ, DS e IL. **Sem mudança
de motor.**

## Os pares, e de onde vêm

| Par | g | ureia | s_max | Procedência |
|---|---|---|---|---|
| A3 | 1,00 | 0,19 | 0,0515 | base herdada; **g = 1,0 não vem de fonte única** |
| vdP | 1,20 | 0,21 | 0,0978 | van de Poll 2008: N captado 0,5–0,6 unidades e ureia liberada 57 µmol/kg/h, **mesmo estudo** |
| vdPhi | 1,30 | 0,21 | 0,1410 | van de Poll 2008, extremo superior da faixa de N |
| felig | 1,40 | 0,19 | 0,2241 | Felig 1973 sem glutamina (~190 µmol N/min) + amônia de van de Poll; ureia arteriovenosa 0,19 |
| tracer | 5,10 | 1,10 | ~0 | ureia por traçador (Shangraw 1999, Young 2000); g = 5,1 é o N que ela exige |

**O par do traçador não será rodado**, e a razão é o próprio resultado: a ureia de 1,1
consome 2,2 unidades de N, enquanto o maior aporte arteriovenoso defensável fornece
0,4315 × 1,4 = 0,60. **O traçador exige 3,7 vezes mais N do que qualquer medida
arteriovenosa encontra.** Fixar g = 5,1 para fechar o balanço deixa s_max ≈ 0 por
construção: não sobra nitrogênio nenhum para serina. O cenário H já havia sido rejeitado
nos protocolos TS e SZ, inclusive com ureia zonada (SZ braço HZ, rejeitado a 2,92 min).

**Isto reformula a discrepância, em vez de resolvê-la:** não é preciso decidir quem está
certo. Se a serina exportada for compatível com a faixa arteriovenosa, o mecanismo do
artigo funciona sem o traçador; se exigir o traçador, exige também um aporte de N que
nenhuma medida arteriovenosa sustenta, e isso é uma inconsistência do conjunto, não do
modelo.

## Desenho

Cenário pós-absortivo, **serina plasmática zero** (como no IL, para isolar a contribuição
hepática). Tumor como sumidouro prescrito, 60 células, Km 0,0128 mM. Anéis concêntricos do
protocolo IL. Cada braço impõe a **própria** s_max do par como tarefa de serina nos
hepatócitos do anel; os de fora ficam em zero.

| Braço | Anel | Hepatócitos | s_max | Total | Previsto |
|---|---|---|---|---|---|
| vdP_N788 | 250 µm | 788 | 0,0978 | 77,1 | 8,5 µM |
| vdPhi_N788 | 250 µm | 788 | 0,1410 | 111,1 | 12,2 µM |
| felig_N788 | 250 µm | 788 | 0,2241 | 176,6 | **19,4 µM** |
| felig_N409 | 180 µm | 409 | 0,2241 | 91,7 | 10,1 µM |
| felig_N154 | 110 µm | 154 | 0,2241 | 34,5 | 3,8 µM |

**5 braços**, 400 passos (8 min) cada. A previsão usa o coeficiente de 0,110 µM por
unidade-host **medido** no braço N788 do protocolo IL. Referência já rodada: A3 no N788 deu
4,35 µM.

## Preflight estático (PREFLIGHT.json)

O LP confirma a fórmula de forma independente. Para cada par, o s_max obtido por bissecção
bate com 0,4315·g − 2U até a quinta casa, e **nenhum dos 3000 hepatócitos fica inviável** no
teto analítico:

| Par | s_max analítico | s_max pelo LP | Inviáveis em 3000 |
|---|---|---|---|
| A3 | 0,05150 | 0,05154 | 0 |
| vdP | 0,09780 | 0,09785 | 0 |
| vdPhi | 0,14095 | 0,14100 | 0 |
| felig | 0,22410 | 0,22415 | 0 |

## Previsões (registradas antes de rodar)

- **NU0 (alta):** balanço ≤ 1e-9 pmol; nenhuma rejeição; nenhum disparo dos guardas de estoque.
- **NU1 (alta):** os 5 braços sustentam 8 min. Motivo: o preflight não achou hepatócito
  inviável. Se algum for rejeitado, o limitante não é o nitrogênio estequiométrico e sim
  oxigênio ou amônia ao longo do sinusoide, como no cenário H — e aí o VO₂ entra na conta.
- **NU2 (alta, resultado central):** **felig_N788 cruza o limiar de 13 µM**; vdP_N788 e
  felig_N409 não cruzam. Ou seja, o fator de 3 que faltava no protocolo IL **cabe dentro da
  incerteza do par N–ureia**, e a questão deixa de ser geometria e passa a ser aporte de
  nitrogênio.
- **NU3 (média):** vdPhi_N788 fica entre 11 e 14 µM, ou seja **em cima do limiar**. É o
  braço mais informativo: define se a faixa de um único estudo (van de Poll) já basta.
- **NU4 (alta):** a serina de tecido continua aproximadamente linear no total exportado, com
  coeficiente entre 0,100 e 0,120 µM por unidade-host, como no IL. Se o coeficiente cair
  muito nos braços de total alto, há saturação do transporte, o que seria achado próprio.
- **NU5 (média):** os valores observados ficam **abaixo** da previsão analítica em todos os
  braços, por 2% a 12%, pelo mesmo viés de esgotamento local já visto em DS e IL.
- **NU6 (alta):** lactato por serina exportada = 1,0 ± 0,15 em todos os pares. Motivo: a
  troca serina/lactato é estequiométrica e não depende de g nem de U.
- **NU7 (média):** o número de hepatócitos necessário para cruzar o limiar cai de 2030–2390
  (par A3) para **580–760 no par felig**, ou seja de 68–80% para 19–25% do lóbulo — faixa
  que **contém a extensão medida de 25%**.
- **NU8 (média):** a ureia por hepatócito permanece exatamente no valor imposto em todos os
  braços (0,19 ou 0,21), sem desvio, confirmando que o par é imposto e não emergente.

## O que cada desfecho significa

- **Se NU2 passar:** a tensão entre o artigo e o modelo **se dissolve** dentro da incerteza
  do nitrogênio. A indução local medida basta, desde que o aporte de N esteja no extremo
  superior da faixa arteriovenosa. Perfusão estagnada e entrega por contato deixam de ser
  necessárias. O resultado da tese passa a ser: *o mecanismo é viável, e o parâmetro que o
  decide é o aporte hepático de nitrogênio, não a geometria*.
- **Se NU2 falhar:** nem o extremo superior defensável do nitrogênio basta, e as hipóteses
  de estagnação ou contato voltam a ser necessárias, agora com a faixa de N já esgotada
  como argumento.

Nos dois casos o protocolo entrega resultado.

## Fora do escopo

Adotar qualquer par como calibrado; decidir entre traçador e diferença arteriovenosa;
perfusão reduzida ou estagnada; entrega por contato; ciclo zonado de glutamina; calibração
de VO₂; tumor com rede própria; indução por CXCL5–CXCR2; captação de serina pelo
hepatócito; mudança do projeto; commit ou push; promoção de estágio.

## Limites conhecidos

- **Nenhum par é calibração.** São leituras de literatura convertidas com fígado de 1,5 kg
  (suposição sem fonte) e 107×10⁶ hepatócitos/g (Wilson 2003).
- Os estudos misturam homens jovens saudáveis, pacientes cirúrgicos e anestesia.
- A ureia arteriovenosa é uma diferença pequena sobre concentração de 4 mM, com erro grande.
- Nenhuma fonte dá valores por zona do lóbulo.
- O s_max é imposto como igualdade em todos os hepatócitos do anel, não emerge.
- **Nada aqui é calibração ou validação.**
