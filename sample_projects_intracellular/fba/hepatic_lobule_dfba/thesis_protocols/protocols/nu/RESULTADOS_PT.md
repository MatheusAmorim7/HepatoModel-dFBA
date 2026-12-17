# Protocolo NU — o par nitrogênio–ureia decide, não a geometria (2026-12-08)

5 braços, 400 passos (8 min) cada, serina plasmática zero. Previsões NU0 a NU8 registradas
em `PROTOCOL_NU.md` antes de rodar (decisão `postabsorptive-nitrogen-urea-pair-2026-12-08`,
gate aprovado). Binário idêntico byte a byte ao dos protocolos SZ, DS e IL: **sem mudança
de motor**.

## Resposta curta

**Sim, o fator de 3 que faltava no protocolo IL cabe dentro da incerteza do nitrogênio.**
Com a mesma geometria de 788 hepatócitos, apenas trocando o par (g, ureia) por valores de
literatura coerentes entre si, a serina de tecido vai de 4,3 µM (par herdado) a **20,7 µM**
(par do Felig), cruzando o limiar de 13 µM.

## Placar das previsões

| | Previsão | Resultado |
|---|---|---|
| NU0 | balanço ≤ 1e-9 pmol, sem rejeição | **passou** — máximo 8,1×10⁻¹⁴ pmol |
| NU1 | os 5 braços sustentam 8 min | **passou** — 400/400, nenhuma rejeição |
| NU2 | **felig_N788 cruza; vdP_N788 e felig_N409 não** | **passou** — 20,7 / 8,7 / 10,7 µM |
| NU3 | vdPhi_N788 entre 11 e 14 µM | **passou** — 12,75 µM |
| NU4 | coeficiente entre 0,100 e 0,120 | **falhou por pouco** — 0,1131 a 0,1204 |
| NU5 | observado **abaixo** do previsto, 2% a 12% | **falhou, com o sinal invertido** — ficou 2,8% a 9,5% **acima** |
| NU6 | lactato por serina = 1,0 ± 0,15 | **não avaliável como registrado** (ver abaixo) |
| NU7 | 580–760 hepatócitos no par felig | **falhou** — o real é 473–504 |
| NU8 | ureia exatamente no valor imposto | **passou** — 0,19 ou 0,21 sem desvio |

Nenhum arquivo protegido mudou. Convergência entre 0,9987 e 0,9991. Em todos os braços os
hepatócitos do anel ficaram exatamente na tarefa (788/788, 409/409, 154/154).

## Resultados

| Braço | g | Ureia | s_max | Hepatócitos | Tecido | Captação |
|---|---|---|---|---|---|---|
| A3_N788 (do protocolo IL) | 1,0 | 0,19 | 0,0515 | 788 | 4,35 µM | 25,3% |
| vdP_N788 | 1,2 | 0,21 | 0,0978 | 788 | 8,71 | 40,5% |
| vdPhi_N788 | 1,3 | 0,21 | 0,1410 | 788 | **12,75** | 49,9% |
| felig_N788 | 1,4 | 0,19 | 0,2241 | 788 | **20,67** | 61,7% |
| felig_N409 | 1,4 | 0,19 | 0,2241 | 409 | 10,65 | 45,4% |
| felig_N154 | 1,4 | 0,19 | 0,2241 | 154 | 4,16 | 24,6% |

**O braço vdPhi caiu praticamente em cima do limiar**: 12,75 µM contra K = 12,76 µM. A
captação de 49,9% confirma de forma independente, porque Michaelis-Menten dá exatamente
50% quando a concentração iguala o K. É coincidência numérica, não resultado — mas mostra
que o extremo superior de um único estudo coloca o sistema no ponto de transição.

## Hepatócitos necessários para cruzar o limiar

| Par | Necessários | % do lóbulo | Contra a extensão medida (754) |
|---|---|---|---|
| A3 (herdado) | 2057–2191 | 69–73% | 2,8× mais do que o medido |
| van de Poll | 1083–1154 | 36–38% | 1,5× mais |
| van de Poll (topo) | 752–801 | 25–27% | **igual ao medido** |
| Felig | 473–504 | 16–17% | medido é **1,5× mais que o bastante** |

**Esta é a tabela central da tese.** A extensão de indução medida nas imagens do artigo
(244 µm, 754 hepatócitos) é insuficiente com o par herdado, exatamente suficiente no topo
da faixa de van de Poll, e mais do que suficiente com o par do Felig.

## As falhas, e o que elas dizem

**NU5 falhou com o sinal invertido, e isso é informativo.** Nos protocolos DS e IL o
observado ficou sistematicamente **abaixo** do preflight, pelo esgotamento local que o
cálculo estático ignora. Aqui ficou **acima**, de 2,8% a 9,5%. A causa é consistente com o
mesmo mecanismo: a previsão usou o coeficiente de 0,110 µM por unidade-host medido no
protocolo IL, onde a oferta era baixa e o esgotamento pesava mais. Com oferta maior, a
retirada do tumor representa uma fração menor do disponível e o coeficiente sobe — de
0,1131 a 0,1204, contra 0,110 suposto. **O esgotamento local não é constante; depende da
razão entre retirada e oferta.** Isso também explica NU4 e NU7, que falharam pelo mesmo
motivo e na mesma direção.

**NU7 falhou na direção favorável:** o par do Felig precisa de 473–504 hepatócitos, menos
que os 580–760 previstos. A exigência real é **menor** que a registrada.

**NU6 não é avaliável como foi registrado.** A previsão supunha o mesmo método de custo
marginal usado em DS e IL, que compara contra um braço sem exportação com o **mesmo** par
(g, U). Esses braços de referência não foram rodados; usar o D00_E0, que tem g = 1,0, dá
valores sem sentido (negativos), porque o metabolismo basal muda com g. Um substituto
dentro do próprio braço, comparando hepatócitos do anel com os de fora no mesmo segmento,
dá **1,03 a 1,16**, compatível com 1,0 — mas é um método diferente do registrado, e está
confundido com a posição do anel. **Fica como não avaliada**, e a referência correta deve
entrar em qualquer repetição.

## Sobre a discrepância do traçador

O par do traçador não foi rodado, e a razão é aritmética: ureia de 1,1 consome 2,2 unidades
de N, enquanto o maior aporte arteriovenoso defensável fornece 0,4315 × 1,4 = 0,60. **O
traçador exige 3,7 vezes mais nitrogênio do que qualquer medida arteriovenosa encontra.**
Fixar g para fechar esse balanço deixa s_max ≈ 0 por construção: não sobra nitrogênio para
serina nenhuma.

**A discrepância foi reformulada, não resolvida.** Não é preciso decidir quem está certo:
o mecanismo do artigo funciona dentro da faixa arteriovenosa, e o traçador — se estiver
certo — exige um aporte de N que nenhuma medida arteriovenosa sustenta, o que é uma
inconsistência entre as fontes, não do modelo.

## Consequência para a tese

A conclusão do protocolo IL muda de qualidade. **Não é a geometria que decide se o
mecanismo do artigo funciona, é o aporte hepático de nitrogênio.** Com a indução que o
artigo mostra, o sistema cruza ou não o limiar dependendo apenas de onde o par (g, ureia)
cai dentro da faixa da literatura — e a faixa inteira é defensável.

Isso torna **desnecessárias**, por enquanto, as hipóteses de perfusão estagnada e de
entrega por contato. Elas voltariam a ser necessárias apenas se o aporte de N ficar
confinado ao extremo inferior.

E transforma a pergunta aberta em algo mais nítido para os orientadores: **qual é o aporte
hepático de nitrogênio no estado pós-absortivo?** É esse número, e não a biologia espacial
do nódulo, que decide o resultado.

## Limites

- **Nenhum par é calibração.** São leituras de literatura convertidas com fígado de 1,5 kg
  (suposição sem fonte) e 107×10⁶ hepatócitos/g (Wilson 2003).
- O s_max é **imposto como igualdade**, não emerge da otimização.
- Os estudos misturam homens jovens saudáveis, pacientes cirúrgicos e anestesia; nenhum dá
  valores por zona do lóbulo.
- A ureia arteriovenosa é diferença pequena sobre concentração de 4 mM, com erro grande.
- A extensão de indução de 754 hepatócitos é limite inferior, de campo único de camundongo.
- **Nada aqui é calibração ou validação.**

## Execução

Os três braços do Felig foram truncados uma vez em 355 de 400 passos por reinício do WSL,
sem rejeição; as parciais estão em `runs_interrupted/tentativa1/` com nota. A segunda
tentativa completou.
