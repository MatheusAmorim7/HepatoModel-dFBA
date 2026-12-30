# Protocolo PF: posição do foco no eixo porto-central (2026-12-16)

**Motivação.** A discussão do artigo RIC afirma que "o foco foi posto na região pericentral, e a posição no
lóbulo pode importar", citando Cunningham, Kang e Porat-Shliom (2023), e declara isso como não testado. Todos
os braços T2–T5 usaram um único centro de foco.

**Autorização do pesquisador (2026-12-16):** "vamos agora seguir com essas duas recomendações de simulações"
e "Ok, pode seguir mesmo com as oscilações".

## Geometria do lóbulo, medida antes de desenhar os braços

O lóbulo do modelo é radial: o segmento 0 (periportal, entrada do sangue) ocupa a borda da malha e o segmento 7
(pericentral) o centro, com 1064 voxels no segmento 0 e 32 no 7. Duas medidas tiradas das corridas já seladas,
que orientam as previsões:

- **Os 788 exportadores de serina são pericentrais**, por construção do perfil felig (IL): 0% dos hosts nos
  segmentos 0 e 1 exportam, contra 100% nos segmentos 6 e 7.
- **A serina basal sobe ao longo do eixo** na corrida sem tumor: 13,74 µM no segmento 0 e 20,76 µM no 7
  (K = 12,8 µM).

## Braços

O mesmo foco (disco de raio 3,5 voxels = 70 µm, **40 voxels**, 2 células tumorais por voxel, lei cinética
J = E − P·C com E = 0,2241 e P = 0,82629, hepatócitos do foco não criados) em duas posições do mesmo raio
geométrico (y = 24,5). Motor `native_t3` inalterado, dt 0,02, 600 passos, tumor no passo 200.

| Braço | Centro | Segmentos | Raio médio | Hosts | Excluídos | Exportadores não criados | Serina basal sem tumor |
|---|---|---|---|---|---|---|---|
| `pf_pp_r075` | (8,0; 24,5) | 1–3 | 16,6 vx | 2932 | 68 | **0** | 14,93 µM |
| `pf_pc_r075` | (21,0; 24,5) | 5–7 | 4,0 vx | 2937 | 63 | **63** (todos) | 20,10 µM |

**Confundidor conhecido, declarado:** perto da veia central os 6 setores do sinusoide convergem, então o foco
pericentral ocupa três setores (8/24/8 voxels nos setores 2, 3 e 4) enquanto o periportal cabe dentro de um só
(setor 3). Isso é geometria do lóbulo, não escolha do braço, e não há posição pericentral que caiba em um
setor único. O efeito de posição medido aqui inclui esse componente.

**Construtor.** `build_pnh.py`, o mesmo do protocolo SX, cuja paridade caractere a caractere contra
`lobule_tumor_t5_2026_12_11/inputs/kin_pnh2_r150/control.xml` foi conferida antes de rodar.

## Medida, denominador e população

- Média da serina nos **40 voxels do próprio foco** de cada braço, último passo, em µM, sem ponderação. Os
  dois braços têm o mesmo número de voxels, a mesma densidade e a mesma lei: muda só a posição.
- **Razão** = pericentral ÷ periportal, os dois do mesmo passo e cada um na sua própria população de 40
  voxels. **Circularidade:** as duas corridas são independentes; a réplica entra só como previsão registrada.
- K = 12,8 µM, fixado no T2.

## Pré-voo (`preflight_pf.py`, `PREFLIGHT_PF.json`)

Réplica offline do campo serina, a mesma do T4/T5, conferida contra o motor no SX (|rel| = 4,6 × 10⁻⁶).

| Braço | Serina no foco |
|---|---|
| `pf_pp_r075` (periportal) | 11,9099 µM |
| `pf_pc_r075` (pericentral) | 15,2289 µM |

## Previsões

- **PF-0. Motor:** sha256 de `native_t3` igual ao do T3/T4/T5 (`c53a3364…`).
- **PF-1. Execução:** os 2 braços completam 600 passos.
  - Incerteza: **média**. As duas geometrias são novas e o foco periportal fica numa região pobre em serina,
    onde o LP do tumor precisa fechar o lactato fixo com cerca de 12 µM. Rejeição seria relatada, não reparada.
- **PF-2. Serina = réplica:** |rel| ≤ 1 × 10⁻⁵ contra 11,9099 e 15,2289 µM.
- **PF-3. Direção (o que pode falhar):** o foco **pericentral** termina com **mais** serina que o periportal,
  razão prevista 1,28 (intervalo 1,20–1,35), **apesar** de ter substituído 63 hepatócitos exportadores
  enquanto o periportal não substituiu nenhum. Se a razão for ≤ 1,00, a previsão falha e a leitura se inverte.
- **PF-4. Limiar:** o foco periportal fica **abaixo** de K (11,91 < 12,8) e o pericentral **acima**
  (15,23 > 12,8), ou seja a posição decide o lado do limiar.
- **PF-5. Integridade:** livro-razão ≤ 1 × 10⁻⁹ pmol; pastas seladas inalteradas (mtime e tamanho); exclusões
  declaradas (68 hosts, 0 exportadores, no periportal; 63 hosts, 63 exportadores, no pericentral).

**Leitura prevista, se as previsões se confirmarem.** O que sustenta o foco não é a proximidade da entrada do
sangue, e sim a **vizinhança exportadora**: a metástase pericentral destrói exportadores e ainda assim fica
mais bem suprida, porque o que resta ao redor dela exporta. Isso é uma afirmação sobre o modelo, não sobre o
fígado humano, e não é alegação de validação.

## Fora do escopo

- Ajustar posição, raio, densidade, E, P ou passos depois de ver os resultados.
- Reparos; relaxar ATP; remover hosts durante a corrida.
- Tocar em BioFVM/, core/ ou modules/; editar o src/ do projeto de exemplo.
- Alegar calibração ou validação biológica; commit ou push.
