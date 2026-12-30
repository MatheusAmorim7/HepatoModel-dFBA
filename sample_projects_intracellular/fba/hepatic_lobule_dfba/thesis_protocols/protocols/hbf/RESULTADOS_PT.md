# Protocolo HB: correção da oferta de O₂ pela hemoglobina (hematócrito), resultados (2026-12-09)

**Registro.** Decisão `hb-flow-haematocrit-correction-2026-12-09`, gate aprovado antes das corridas. Previsões em
`PROTOCOL_HB.md`, placar em `SCORES_HB.json`.
- 14 corridas: 3 de paridade e 11 braços de 400 passos.
- Os 52 arquivos protegidos e de entrada conferem por hash, exceto `analyze_hb.py`. Ele foi corrigido depois
  do registro por uma divisão por zero (`NOTA_CORRECAO_ANALISE.txt`); o critério não mudou.
- Hct da ELSA-Brasil (PMC13200561): 0,421, com faixa de 0,36 a 0,485.

**Placar: 8 de 8.**

| Previsão | Resultado |
|---|---|
| HB0, paridade | **passou**: `native_hb` reproduz byte a byte os 20 primeiros passos de FEL_U021 (`native_kt`) e U045_on (`native_ts2`) |
| HB1, VDP_U021 | **passou**: rejeitado, voxel 626, commits 0, como antes |
| HB2, serina | **passou**: desvio de **0,0** nos 4 braços aceitos (12,7608 / 12,7608 / 12,7537 / 0 µM) |
| HB3, gradiente | **passou**: extração do vaso de 0,264 para **0,153**; PO₂ estimada de 55,7 → 36,6 para **62,6 → 45,2** mmHg; O₂ no tecido PC/PP de 0,786 para 0,875 |
| HB4, consumo | **passou**: variação de **0,0** |
| HB5, NH | **passou**: U060_on, U080_on, U100_on e U100_off são rejeitados no **mesmo passo** (349, 81, 53, 57) e no mesmo voxel |
| HB6, faixa de Hct | **passou**: U060_on é rejeitado com Hct 0,36, 0,421 e 0,485 |
| HB7, balanço | **passou**: ≤ 8,1e-14 pmol |

## Leitura

**1. A correção altera o gradiente, mas não os resultados.**
- O O₂ entregue sobe 1,72×. Mesmo assim, o consumo de O₂, a serina do foco, todos os veredictos e até o
  **passo** de cada rejeição ficam idênticos.
- Isso só acontece se o O₂ **nunca for o limite ativo** do LP ao longo dessas trajetórias: o motor escolhe
  os mesmos fluxos com 1× ou 1,72× de O₂.
- AP, KT, OB e DT ficam intactos por corrida, não só por argumento.

**2. O O₂ deixa de ser candidato a limitante no NH.**
- O tempo de rejeição é fixado pelo esgotamento da amônia. No voxel que falha, a amônia está entre 0,27 e
  0,42 da mediana, e o O₂ entre 0,92 e 0,93. No U060_on, o glicerol está em 0,08.
- O VO tinha mostrado que, **no instante** da falha, tornar o O₂ irrelevante junto com a amônia restaurava
  a viabilidade. Agora sabemos que o O₂ não muda **quando** a falha acontece.
- A frase "O₂ co-limitante" precisa ser rebaixada para "O₂ necessário no estado que falha, sem efeito sobre
  o tempo da falha". Esclarecer se o O₂ ainda é necessário nos novos estados que falham pede rodar de novo o
  diagnóstico de leave-one-out do VO. Isso não foi feito aqui.
- A fronteira de ureia sustentável do NH (0,45–0,60, tarefa uniforme) **não** era artefato do erro de Hct.

**3. A discrepância do gradiente fica maior, como o OG previu.**
- A PO₂ periportal estimada (62,6) entra na faixa da literatura (60–65).
- A pericentral (45,2) fica 10–15 mmHg acima dos 30–35 da literatura.
- O OG mostrou que esse gradiente da literatura exigiria um VO₂ acima do medido em humanos.

## O que muda nos números já relatados

Nos protocolos anteriores, só as grandezas de **O₂ no sangue e no tecido** mudam: os gradientes de PO₂ e o O₂
do tecido. Fluxos, veredictos, serina, ureia, amônia e consumo não mudam. Os números de O₂ citados antes
(56 → 37 mmHg, PC/PP 0,786) passam a ter como correção 62,6 → 45,2 mmHg e PC/PP 0,875.

O ATPM 21,6 continua válido: ele foi calibrado ao consumo, e o consumo não mudou.
