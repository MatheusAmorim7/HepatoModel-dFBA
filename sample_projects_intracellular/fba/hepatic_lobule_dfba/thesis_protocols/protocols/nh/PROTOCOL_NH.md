# Protocolo NH — a ureia alta sobrevive no motor? (2026-12-08)

**Registrado antes de rodar.** Binário `native_ts2` copiado sem alteração dos protocolos SZ/DS/IL/NU.

## Por que este protocolo

O protocolo NV mostrou que a ureia de 1,0 (Vilstrup, traçador, excreção urinária) exige captação
hepática de N de ~690 µmol/min, 3,6 × o que a diferença arteriovenosa mede. Mas o NV é estático e
vê um hepatócito isolado: deu 0 de 3000 inviáveis. O motor tem estoques finitos compartilhados.

O **cenário H do protocolo TS (g = 6,0, ureia 1,10) já foi rejeitado** no passo 56, `local_LP_infeasible`
no voxel 1178, segmento 6, tanto com exportação quanto sem. Diagnosticando o estado rejeitado,
o voxel 1178 estava no fundo da distribuição em **todos os portadores de N ao mesmo tempo**
(amônia posição 31 de 1884 e 3 × abaixo da mediana; alanina, asparagina, tirosina, fenilalanina,
arginina e glutamina todas na posição ~30 de 1884), e no oxigênio na posição 8 de 1884.

**Mas o H confunde dois efeitos.** Com g = 6,0 e tarefa de só 0,22, o s_max era 0,589: a
*permissão* de captação estava muito acima do necessário, e os hospedeiros a montante podiam
drenar o estoque compartilhado antes de chegar ao voxel 1178. Não se sabe se o que matou o H foi
a ureia ou a permissão.

**Aqui g é o mínimo que entrega a tarefa**, g = (0,141 + 2U)/0,4315, conferido no NV4. Assim o eixo
testado é a ureia, e não a folga de captação.

## Braços

| Braço | Ureia | g | Tarefa (anel N788) | N captado |
|---|---|---|---|---|
| U045_on | 0,45 | 2,413 | 0,141 | 1,041 |
| U060_on | 0,60 | 3,108 | 0,141 | 1,341 |
| U080_on | 0,80 | 4,035 | 0,141 | 1,741 |
| U100_on | 1,00 | 4,962 | 0,141 | 2,141 |
| U060_off | 0,60 | 3,108 | 0 | 1,341 |
| U100_off | 1,00 | 4,962 | 0 | 2,141 |

Serina plasmática zero; tumor cinético de 60 células no foco pericentral, Km 0,0128 mM; 400 passos
(8 min). Os dois braços `_off` são as **referências sem exportação no mesmo par (g, U)** que faltaram
no protocolo NU e que tornaram a previsão NU6 não avaliável.

Âncoras já conhecidas: cenário M (g = 3,0, ureia 0,45, N captado 1,29) **completou** 600 passos;
cenário H (g = 6,0, ureia 1,10, N captado 2,59) **foi rejeitado** no passo 56.

## Previsões

| | Previsão | Critério |
|---|---|---|
| NH0 | Balanço por campo ≤ 1e-9 pmol em todo braço aceito; nenhum reparo | coluna 6 do ledger |
| NH1 | **U045_on e U060_on completam os 400 passos** | rc = 0 |
| NH2 | **U100_on é rejeitado**, `local_LP_infeasible`, antes do passo 150 | rejection.json |
| NH3 | U080_on é a fronteira e eu **não sei o lado**; registro 50/50 | declarado antes |
| NH4 | Se U100_on for rejeitado, o voxel que falha está no **segmento 5–7** (pericentral, a jusante) | rejection.json |
| NH5 | No braço rejeitado, a **amônia** é o campo mais esgotado em relação à sua mediana entre os ocupados | ranking |
| NH6 | Nos braços aceitos, serina de tecido no foco ≥ 11 µM (o par vdPhi deu 12,75 com a mesma tarefa e anel) | medido |
| NH7 | Custo marginal de lactato por serina, agora com referência casada: **1,0 ± 0,15** | (on − off)/serina em U060 e U100 |
| NH8 | A rejeição, se houver, **não** é por oxigênio: o oxigênio do voxel que falha fica acima de 90% da sua mediana | ranking |
| NH9 | Nenhum arquivo protegido muda | hash |

NH2 e NH3 são as apostas. Se **U100_on completar**, a conclusão se inverte: a ureia de 1,0 é
sustentável e o que matou o cenário H foi a permissão de captação excessiva, não a ureia — e aí o
protocolo NU precisa ser repetido inteiro com ureia alta.

## O que NÃO se conclui

Que a ureia correta seja 1,0 ou 0,21 · que o modelo esteja validado ou calibrado · que o limite
observado seja fisiológico e não do mapa de limites atual. Sem reparo de estoque ou fluxo, sem
relaxar ATP, sem descartar hospedeiros: rejeição é resultado e será relatada como tal.
