# Protocolo KT — resultados

Pasta `notebooks/lobule_serine_kinetic_exchange_2026_12_08`. Decisão `kinetic-serine-exchange-2026-12-08`,
gate passou antes de rodar. Previsões KT0–KT9 em `PROTOCOL_KT.md`, registradas antes da execução.
Seis braços, 400 passos cada, **todos rc=0, nenhuma rejeição**. Placar em `SCORES_KT.json`.

| braço | entrada | E | foco (µM) | previsão | desvio | cruza K | tumor | J líquido do anel |
|---|---|---|---|---|---|---|---|---|
| `N_E0`   | 0,0982 mM | 0      | 73,056 | 73,056 | +0,00% | sim | 85,1% | −0,06128 |
| `N_Em`   | 0,0982 mM | 0,016  | 74,339 | 74,339 | +0,00% | sim | 85,3% | −0,04624 |
| `S_E0`   | 0         | 0      |  0,000 |  0,000 | +0,00% | não  |  0,0% | 0 |
| `S_Em`   | 0         | 0,016  |  1,127 |  1,127 | +0,00% | não  |  8,1% | +0,01512 |
| `S_E141` | 0         | 0,141  | 10,454 | 10,454 | +0,00% | não  | 45,0% | +0,13295 |
| `S_Ex`   | 0         | 0,1709 | 12,761 | 12,761 | +0,00% | sim | 49,9% | +0,16109 |

Erro de balanço máximo: 7,2e-14 pmol. Réplica contra motor: ≤ 1,1e-16 pmol.

## Placar: 8 passaram, 1 falhou, 1 verificada antes do registro

| | veredito | |
|---|---|---|
| KT0 | verificada antes do registro | paridade byte a byte com o ZU sem o bloco cinético |
| KT1 | **passou** | réplica ≤ 1,1e-16 pmol (limite 1e-9) |
| KT2 | **passou** | 6/6 completaram |
| KT3 | **passou** | desvio 0,00% em todos os braços (banda ±2%) |
| KT4 | **passou** | `S_Em` não cruza, `S_Ex` cruza |
| KT5 | **passou** | superestimativa 1,2201 (banda 1,20–1,24) |
| KT6 | **passou** | razão 1,0588, monótona (banda 1,04–1,08) |
| KT7 | **passou** | J do anel −0,04624 (banda −0,049 a −0,044) |
| KT8 | **FALHOU** | O₂ por serina 0,6958 contra banda 0,61 ± 0,02 |
| KT9 | **passou** | ledger ≤ 7,2e-14 pmol, 3000 hospedeiros, sem reparo |

## O resultado principal: a magnitude, enfim

Na dieta −SG, com a **capacidade de exportação medida** no anel de 788 hepatócitos, o foco
pericentral chega a **1,127 µM** — **8,8% do limiar de 12,76 µM**. O tumor capta 8,1% da demanda.

Cruzar o limiar exige **0,1709 unidades/host**, confirmado pelo motor: `S_Ex` chega a 12,761 µM.

**Mas leia o ADENDO A antes de citar "10× o medido".** O denominador 0,016 não é uma medida: o
artigo de Ganguly não publica a densidade celular do ensaio, e a taxa é inversamente proporcional
à densidade suposta. A leitura correta é que **o mecanismo só fecha se o ensaio tiver sido feito a
≈ 10⁴ hepatócitos/mL**, cerca de dez vezes mais esparso que cultura primária típica. Isso é uma
pergunta de um número, dirigida aos autores.

## KT5 — o custo do meu erro de desenho no ZU, medido

`S_E141` é cinético e casado com a tarefa fixada do ZU: mesmo anel, mesmo 0,141, mesmo g.

| | serina no foco |
|---|---|
| ZU, tarefa fixada | 12,754 µM |
| KT, lei cinética  | 10,454 µM |

**A tarefa fixada superestimava em 22,0%.** A diferença é a captação dos outros 2212 hepatócitos,
que a tarefa fixada punha em zero por construção. O ZU cruzava o limiar; com a captação medida
incluída, o mesmo braço **não cruza**.

## KT7 — o hepatócito induzido na dieta normal é consumidor líquido

Em `N_Em`, com capacidade de exportação medida, o fluxo líquido médio do anel é **−0,04624**:
negativo. No plasma normal, a captação medida (P·C = 0,826 × 0,074) é **quatro vezes** a capacidade
medida de exportação (0,016). **A indução não transforma o hepatócito em exportador líquido.**

Isso reforça, por um caminho independente, por que o efeito do artigo depende da dieta −SG.
Com a tarefa fixada essa afirmação era inacessível.

## KT6 — heterogeneidade emergente, pela primeira vez

Captação por hospedeiro em `N_E0`, periportal (0) a pericentral (7):

```
0,06406  0,06334  0,06264  0,06202  0,06149  0,06102  0,06067  0,06050
```

Monótona decrescente, razão seg0/seg7 = **1,0588**. O gradiente é modesto (5,9%), mas **com a
tarefa fixada era exatamente zero por construção** — o protocolo IL havia registrado que "a
captação é imposta pelo teto, não emergente". Agora é emergente.

## KT8 — a previsão que falhou, e por quê

Previ lactato 1,000 ± 0,005 e O₂ 0,61 ± 0,02 por serina, com `S_Em` contra `S_E0`.
Obtive lactato **1,0000** e O₂ **0,6958**. O₂ ficou fora da banda: **falhou**.

A causa é minha formulação, não o motor. Com a lei cinética existem **dois** fluxos, e eles têm
denominadores naturais diferentes:

| | exportação bruta do anel | captação dos outros | líquido |
|---|---|---|---|
| | +11,9126 | −1,4649 | +10,4478 |

| | por líquido | por bruto |
|---|---|---|
| lactato / serina | **1,0000** | 0,8770 |
| O₂ / serina | 0,6958 | **0,6103** |

**O lactato acopla ao líquido; o oxigênio acopla ao bruto.** Faz sentido: quem capta serina troca
lactato 1:1 (achado do protocolo IL), então o lactato segue o saldo; o oxigênio é gasto na síntese,
então segue a exportação bruta. Com o denominador certo, ambos reproduzem DS8 e ZU6 (1,000 e 0,611).

O veredito registrado **permanece FALHOU**: a previsão que escrevi usava um denominador só.
Mas o número de 0,611 do projeto está confirmado, não contrariado.

## O que este protocolo removeu e o que não removeu

**Removeu:** a tarefa fixada. A magnitude da troca de serina agora é determinada pela concentração
local. As perguntas que ficaram inavaliáveis em ZU1, ZU3 e ZU7 passam a ser respondíveis.

**Não removeu:** `E`, a capacidade de exportação, continua sendo um parâmetro. Torná-la emergente
exigiria a via de síntese de serina regulada, não só transporte. E `J` continua **imposto** ao LP
como `lower=upper` — o que mudou é que o valor vem da concentração, não de mim.

## Limites que precisam estar na tese

1. **Km de rato, não humano, e não específico da serina.** 3–5 mM é faixa conjunta de alanina,
   serina e glutamina (Joseph 1978), lida do resumo. Não achei medida humana publicada.
2. **P é limite superior.** Cateterismo de veia hepática mede o leito esplâncnico, intestino
   incluído. Direção conservadora para a hipótese, mas é um limite superior.
3. **O denominador de 0,016 é uma densidade suposta**, não medida. Ver ADENDO A.
4. **Nada aqui é calibração nem validação do modelo.** São previsões registradas e pontuadas.
