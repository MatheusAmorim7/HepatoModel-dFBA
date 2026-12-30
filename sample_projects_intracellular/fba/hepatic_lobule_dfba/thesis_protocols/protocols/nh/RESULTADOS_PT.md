# Protocolo NH — a ureia alta NÃO sobrevive no motor (2026-12-08)

6 braços, 400 passos (8 min), serina plasmática zero. Previsões NH0–NH9 registradas em
`PROTOCOL_NH.md` antes de rodar (decisão `postabsorptive-high-urea-engine-2026-12-08`, gate
aprovado). Binário idêntico ao dos protocolos SZ, DS, IL e NU: **sem mudança de motor**. Nenhum
arquivo protegido mudou. Nenhuma rejeição foi reparada.

## Resposta curta

**A ureia que o lóbulo sustenta fica entre 0,45 e 0,60 com exportação de serina, e entre 0,60 e
1,00 sem ela.** A ureia de ~1,0 apoiada por excreção urinária, pela depuração de Vilstrup e pelo
traçador **não é sustentável neste modelo**, nem mesmo sem exportar serina nenhuma.

| Braço | Ureia | g | N captado | Resultado |
|---|---|---|---|---|
| U045_on | 0,45 | 2,413 | 1,041 | **completou** — tecido 12,754 µM, captação 49,9% |
| U060_on | 0,60 | 3,108 | 1,341 | rejeitado no passo **349** de 400 |
| U080_on | 0,80 | 4,035 | 1,741 | rejeitado no passo 81 |
| U100_on | 1,00 | 4,962 | 2,141 | rejeitado no passo 53 |
| U060_off | 0,60 | 3,108 | 1,341 | **completou** (sem exportação) |
| U100_off | 1,00 | 4,962 | 2,141 | rejeitado no passo 57 |

## Placar

| | Previsão | Resultado |
|---|---|---|
| NH0 | balanço ≤ 1e-9 pmol, sem reparo | **passou** — 8,5×10⁻¹⁴ e 7,0×10⁻¹⁴ |
| NH1 | U045_on **e U060_on** completam | **falhou** — U060_on foi rejeitado |
| NH2 | U100_on rejeitado antes do passo 150 | **passou** — passo 53 |
| NH3 | U080_on é a fronteira, lado declarado como 50/50 | **resolvido: rejeitado** |
| NH4 | voxel que falha no segmento 5–7 | **passou** — seg 6, 6, 5, 5 |
| NH5 | amônia é o campo mais esgotado vs. mediana | **passou em 3 de 4** — em U060_on foi o glicerol |
| NH6 | tecido ≥ 11 µM nos braços aceitos com exportação | **passou** — 12,754 µM |
| NH7 | lactato por serina = 1,0 ± 0,15, referência casada | **inavaliável de novo** (erro meu de desenho, abaixo) |
| NH8 | O₂ do voxel que falha acima de 90% da mediana | **falhou** — 0,858 a 0,873 |
| NH9 | arquivos protegidos intactos | **passou** |

5 passaram, 2 falharam, 1 passou em parte, 1 ficou inavaliável, 1 era aposta declarada.

## O resultado central: a exportação de serina move a fronteira

Em ureia 0,60 o lóbulo **sobrevive sem exportar serina e é rejeitado exportando** 0,141 em 788
hepatócitos. Essa é a única comparação limpa do protocolo, e mostra que **a exportação de serina
não é gratuita perto da fronteira**: ela consome a margem de nitrogênio que faltava.

Em ureia 1,00 os dois braços caem, com e sem exportação, igual ao cenário H. Aí a ureia por si só
já é insustentável.

**E a folga de captação importava, como eu suspeitava.** O cenário H do protocolo TS (g = 6,0,
ureia 1,10) caiu no passo 56; o U100_off, com a mesma ureia mas g = 4,96 em vez de 6,0, caiu no
passo 57 — praticamente igual. Então, para a ureia de 1,1, a folga **não** era o fator decisivo.
Mas a comparação U060_on contra U060_off mostra que a demanda total de N é, e por pouco.

## O mecanismo

Em 3 das 4 rejeições a **amônia** é o campo mais esgotado em relação à sua mediana entre os 1884
voxels ocupados: razão 0,308 (U080_on), 0,416 (U100_on), 0,403 (U100_off). Nenhum outro portador
de N chega perto (alanina ~0,94, arginina ~0,96).

Em U060_on, que falhou só no passo 349, o campo mais esgotado foi o **glicerol** (razão 0,081),
com a amônia em 0,266. É uma falha de aproximação lenta e com assinatura diferente, o que é
coerente com estar na própria fronteira.

**A falha migra de posição com a ureia.** Em 0,60 e 0,80 o voxel que falha é o 1178 (segmento 6);
em 1,00 é o 922 (segmento 5), mais a montante. Quanto maior a demanda, mais cedo no caminho do
sangue o nitrogênio acaba.

## NH8 falhou, e reabilita a questão do VO₂

Eu previ que o oxigênio não teria papel. Em todas as quatro rejeições ele está entre **0,858 e
0,873 da mediana**, e nos dois braços de ureia mais baixa na **posição 6 de 1884** — quase o
mínimo do lóbulo. A rejeição acontece onde amônia e oxigênio estão esgotados ao mesmo tempo.

Isso dispara o gatilho que eu havia registrado: **o alvo de VO₂ (43 contra ~90 mL/min) deixa de ser
postergável.** Se o lóbulo consome metade do oxigênio do fígado humano, a margem de oxigênio nos
voxels distais pode estar subestimada, e com ela a fronteira de ureia. Não sei em que direção.

## O erro de desenho que preciso registrar

**NH7 ficou inavaliável pelo segundo protocolo seguido, e desta vez por minha escolha.** Eu coloquei
as referências sem exportação em ureia 0,60 e 1,00, os valores altos — justamente os que tinham
mais chance de ser rejeitados. O único braço com exportação que completou foi o de ureia 0,45, e eu
**não rodei o U045_off**. Bastaria ele para fechar o custo marginal.

A lição é de método: **a referência casada deve ir no braço com maior probabilidade de completar,
não no mais interessante.** Fica para o próximo protocolo, com registro próprio — não vou rodar
fora do escopo aprovado.

## Consequência para a tese

1. **As duas leituras da literatura não são mais simétricas.** A ureia arteriovenosa (0,21) roda; a
   ureia de 1,0 dos outros três métodos **não roda neste modelo**. O modelo rejeita um dos lados.
2. **Isso não decide quem está certo.** Pode significar que a ureia arteriovenosa é a correta, ou
   que o modelo está errado em algo que a ureia alta exige — e os dois candidatos são explícitos:
   o aporte de amônia e o consumo de oxigênio.
3. **A conclusão do protocolo NU sobrevive, com margem estreita.** O braço U045_on dá tecido de
   12,754 µM e captação de 49,9%, praticamente idêntico ao braço vdPhi do NU (12,75 µM, 49,9%),
   com ureia 0,45 em vez de 0,21. Então o resultado do NU não depende do valor exato da ureia
   arteriovenosa, mas **sim de a ureia estar abaixo de ~0,5**.
4. A margem é pequena: a ureia utilizável vai até algo entre 0,45 e 0,60, e a arteriovenosa é 0,21.
   **Um fator de 2 a 3, não de 5.**

## Limites

- A fronteira não foi localizada: só sei que está entre 0,45 e 0,60 (com exportação).
- Um ponto por ureia, sem repetição; 400 passos (8 min), não estado estacionário longo.
- O g foi fixado no mínimo analítico para cada ureia; outras combinações (g, U) com o mesmo s_max
  não foram testadas.
- A amônia e o oxigênio aparecem juntos nas rejeições e **não foram separados**.
- **Nada aqui é calibração nem validação.** A rejeição é um resultado do mapa de limites atual, não
  uma medida de fisiologia.
