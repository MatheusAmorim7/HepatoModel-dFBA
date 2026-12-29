# Protocolo AQ — resultados

Execução em 2026-12-18. Escopo e previsões registrados **antes** das execuções de produção
(`protocol.json`, `approval_record.json`, `registration.json`, `GATE.json` aprovado).
Exploratório. **Nenhuma alegação de calibração ou validação.** Números em `SCORES_AQ.json`.

**Placar: 5/6.** AQ-4 falhou.

## A pergunta

Os revisores externos perguntaram (comentário 1b de 18-09-2026) se um voxel de 20 µm em torno de um
hepatócito de 2.494 µm³ implica um microambiente extracelular de 8.000 − 2.494 µm³. No nosso código, não:
o motor guarda cada estoque extracelular sobre o voxel **inteiro**, 0,008 nL, de modo que a fração aquosa
implícita é 1,0. Com 1,59 hepatócitos por voxel ocupado, a fração celular geométrica é cerca de 0,50, e a
histologia do fígado põe o espaço extracelular extravascular bem abaixo disso (espaço de Disse em 4,9% do
parênquima de rato; lúmen sinusoidal em 10,6%, que no nosso modelo é o compartimento de sangue separado —
Blouin, Bolender e Weibel, 1977, J Cell Biol 72:441–455, segundo o PubMed, [DOI](https://doi.org/10.1083/jcb.72.2.441)).

Quantidades de matéria e os balanços de massa não dependem dessa escolha, porque o programa linear trabalha
com quantidades. Mas o volume aquoso é **a única** conversão entre quantidade e concentração, e a
concentração entra na dinâmica em três lugares: o transporte sangue–tecido e tecido–tecido, a lei cinética
de troca de serina dos hepatócitos (J = E − P·C) e a captação de serina do tumor por Michaelis–Menten, com
seu K = 12,8 µM medido. O resultado principal do protocolo T5 é justamente uma comparação contra esse
limiar, então a questão tinha de ser testada, não afirmada.

## Motor

`native_aq` = `t3` selado mais um atributo opcional, `<finite_resource_control aqueous_fraction="...">`,
padrão 1,0, que substitui 0,008 nL por VAQ = 0,008 × fração nos sete pontos de conversão e passa VAQ aos
dois objetos `SerialTransport`. `patch_engine.py` faz as edições como substituições de texto asseguradas;
`tumor_lp.h` e `cache_kt.h` continuam byte a byte idênticos às cópias do t3. Nada em `BioFVM/`, `core/`,
`modules/` ou no `src/` do projeto foi tocado. Estoques iniciais escalados pela mesma fração, para cada
braço **começar nas mesmas concentrações** da referência T5.

Hospedeiros não criados, declarados: os braços `pnh` não criam os 286 hepatócitos do foco (exclusão
autorizada a priori; geometria de foco, não remoção durante a execução).

**Extensão declarada:** a autorização nomeava a fração 0,50; os braços de 0,20 foram acrescentados por mim
como sonda de enquadramento da mesma pergunta, e estão assim declarados no escopo registrado.

## Previsões

| | previsão | resultado | |
|---|---|---|---|
| **AQ-0** | com fração 1,0, `native_aq` reproduz `native_t3` bit a bit | 12 arquivos numéricos idênticos; só tempo de CPU e pico de memória diferem | **passa** |
| **AQ-1** | serina do foco a 5% da referência de fração 1,0, nos dois braços | −2,6 e −4,2 ppm (0,00026% e 0,00042%) | **passa** |
| **AQ-2** | H2 = serina(perf2) − serina(pnh2) a 5% de 6,6276 µM, e veredicto contra K = 12,8 µM preservado | H2 = 6,6276063 contra 6,6276056 µM (+1,1 × 10⁻⁷); com hepatócitos 17,384 > K, sem 10,757 < K | **passa** |
| **AQ-3** | quantidade de serina nos 41 voxels do foco cai por fator 2,00 ± 10% de φ=1 para 0,50 | 2,0000051 (e 5,0000128 para φ=0,20, informativo) | **passa** |
| **AQ-4** | φ=0,20 é **rejeitado** antes do passo 200, porque o estoque de O₂ do voxel cai abaixo da demanda por passo | **aceito**, 600/600 passos, nos dois braços | **FALHA** |
| **AQ-5** | balanço global por campo abaixo de 1e-9 pmol; sem reparo, sem relaxar ATP, sem remover hospedeiro | máximo 1,2 × 10⁻¹² pmol nos quatro braços | **passa** |

Os quatro braços foram aceitos em 600 passos. Serina do foco: 17,384335 µM com hepatócitos e 10,756729 µM
sem, nas duas frações, contra 17,384380 e 10,756774 µM em φ=1.

## AQ-4: por que a previsão falhou

O raciocínio registrado era que, encolhendo o volume aquoso, um voxel passaria a guardar menos O₂ do que
seus 1,59 hepatócitos consomem num passo, e a restrição de disponibilidade por passo passaria a ser
inviável. A primeira metade está certa: a demanda média por voxel ocupado é 3,8 × 10⁻⁴ pmol por passo
(máximo 7,5 × 10⁻⁴), contra cerca de 9,8 × 10⁻⁵ pmol guardados em φ=0,20. **A segunda metade está errada**,
e o erro foi meu: eu havia esquecido a regra do *local blood pool* (`local_pool=1`, já ativa no T5). Quando
o tecido de um voxel ficaria negativo, o motor zera o tecido e saca o déficit do **nó de sangue adjacente**,
registrando o saque. Isso conserva massa — o balanço por campo continua em 1e-12 pmol — e não é reparo,
porque nada é inventado: a matéria sai do compartimento vascular. O saque máximo por nó subiu de
2,1 × 10⁻³ pmol (φ=1) para 1,0 × 10⁻² (φ=0,5) e 2,2 × 10⁻² (φ=0,2), sem nenhum reinício por arredondamento.

Ou seja: a inviabilidade que eu previ não ocorre porque existe uma via que **contorna a condutância da
parede**. Previsão falhada, e o mecanismo que a derrubou é ele próprio uma limitação do modelo.

## Observação não registrada: o oxigênio não é invariante

Isto foi medido **depois** que os braços `perf2` terminaram e **não era previsão registrada**; vale como
observação, não como previsão cumprida.

| | φ=1 | φ=0,50 | φ=0,20 |
|---|---|---|---|
| voxels esvaziados de O₂ num passo (de 1.884 ocupados) | 298 | 972 | 1.884 |
| voxels esvaziados de serina | 0 | 0 | 0 |
| O₂ do tecido no foco, relativo | — | +3,1% | +6,5% |
| O₂ médio do tecido, relativo | — | +1,7% | +3,9% |
| consumo total de O₂, relativo | — | +0,0075% | +0,033% |
| saída venosa de O₂, relativa | — | −0,0014% | −0,0061% |
| perfil de serina no sangue, desvio máximo | — | 3,7 ppm | 3,7 ppm |

A leitura: o que o fígado consome e o que sai pela veia praticamente não mudam (o balanço de entrada manda
nisso), mas **onde a matéria está** muda. Quanto menor o volume aquoso, mais voxels são esvaziados dentro de
um passo e mais O₂ passa pela via do nó de sangue em vez de atravessar a parede, o que eleva a concentração
de tecido calculada ao fim do passo. É um efeito do passo de tempo, não de biologia: em tempo contínuo
nenhum voxel esvaziaria, porque a parede precisa de no máximo 11 µM de gradiente (média 5,5 µM) contra um
sangue que não desce de 66 µM. A serina não é afetada porque nunca esvazia um voxel.

Isto é uma limitação real e **não corrigida** do modelo, agora quantificada: com a fração em 1,0, 298 dos
1.884 voxels ocupados já esvaziam de O₂ a cada passo e recorrem ao nó de sangue. Duas saídas, nenhuma
adotada aqui: manter 1,0 e declarar; ou tomar a fração da histologia e subdividir o passo do transporte de
O₂ para que nenhum voxel esvazie dentro de um passo.

## O que isto responde

O resultado principal do T5 — a perda de hepatócitos exportadores explica 92% da queda de serina no foco, e
o foco cai abaixo de K = 12,8 µM sob a lei cinética — **não depende** da fração aquosa: muda na sexta casa
decimal entre 1,0 e 0,20. O argumento registrado em AQ-1 se sustentou: no estado estacionário o volume
aquoso multiplica só o termo dC/dt, então ele cancela; a fração muda o transiente e a quantidade guardada,
não a concentração estacionária. O transiente de fato mudou — a serina do foco atinge 17,7 µM no passo 100
com φ=1 e 18,0 µM com φ=0,20 — e converge para o mesmo valor.

O que **não** sobrevive sem ressalva é o oxigênio, por um motivo numérico, declarado acima e levado aos
revisores como pergunta.

## Arquivos

`PROTOCOL_AQ.md` (previsões), `patch_engine.py` + `build.sh` (motor), `PARITY_AQ0.json` (prova de AQ-0),
`make_inputs_aq.py` (braços), `register_scope.py` (registro), `run.sh`, `analyze_aq.py`, `SCORES_AQ.json`.
Referências de φ=1 lidas do `SCORES_T5.json` selado, não recalculadas.
