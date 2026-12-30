# Protocolo SX: capacidade de exportação hepática de serina × tamanho do foco (2026-12-16)

**Motivação.** A discussão do artigo RIC declara como *não testada* a hipótese de que inibir a oferta
hepática de serina pesaria mais em focos pequenos, que dependem mais da vizinhança exportadora. O T4/T5
mostrou que a perda dos hepatócitos exportadores explica 92% da queda de serina no foco, mas nunca variou
a **capacidade** de exportação dos hepatócitos que restam.

**Autorização do pesquisador (2026-12-16):** "vamos agora seguir com essas duas recomendações de simulações"
e "Ok, pode seguir mesmo com as oscilações", em resposta à proposta de (a) variar a capacidade de exportação
de serina por tamanho de foco e (b) variar a posição do foco no eixo (protocolo PF, pasta separada).

## Braços

Todos: lóbulo felig do RH (hematócrito do HB), foco perfundido só-tumor (hepatócitos do foco **não criados**,
exclusão a priori já autorizada), 2 células tumorais por voxel, lei cinética J = E − P·C com P = 0,82629,
motor `native_t3` inalterado, dt 0,02, 600 passos, tumor no passo 200.

| Braço | Foco | Fator sobre E | E | Hosts | Excluídos | Exportadores |
|---|---|---|---|---|---|---|
| `sx_r075_E100` | 75 µm, 41 voxels | 1,00 | 0,2241 | 2933 | 67 | 721 |
| `sx_r075_E075` | 75 µm, 41 voxels | 0,75 | 0,168075 | 2933 | 67 | 721 |
| `sx_r150_E075` | 150 µm, 178 voxels | 0,75 | 0,168075 | 2714 | 286 | 502 |
| `kin_pnh2_r150` (T5, já rodado) | 150 µm, 178 voxels | 1,00 | 0,2241 | 2714 | 286 | 502 |

São os quatro cantos de um fatorial 2 × 2 (tamanho do foco × capacidade de exportação); o canto com fator
1,00 em 150 µm é o braço do T5, que não é repetido.

**E = 0 não é usado.** No regime felig a serina do plasma é **zero** (`<inlet>` confirmado), então desligar a
exportação leva todo o tecido a zero no pré-voo: braço degenerado, sem informação e provavelmente inviável.

**Construtor.** `build_pnh.py` compõe, sem nenhuma outra mudança, os três passos já usados: entradas do T2
(glicose 5,4 mM, `<tumor_network>`, exclusão a priori), do T3 (pnh = sem `<wall_off>`) e do T5 (tarefa fixa →
lei cinética). **Paridade conferida antes de rodar:** reconstruir o braço de 150 µm com fator 1,00 reproduz
`lobule_tumor_t5_2026_12_11/inputs/kin_pnh2_r150/control.xml` **caractere a caractere** (e o `cells.csv`),
depois de normalizar apenas os caminhos de pasta.

## Medida, denominador e população

- **Primária:** média da serina nos voxels **do próprio foco** do braço, no último passo, em µM
  (população: 41 voxels nos braços de 75 µm, 178 nos de 150 µm; sem ponderação).
- **Secundária:** média nos 41 voxels centrais fixos (F41), a mesma do T4/T5, para continuidade.
- **Razão de redução** = (serina do foco com fator 0,75) ÷ (serina do mesmo foco com fator 1,00), medida nos
  **mesmos voxels** nos dois termos. Para 150 µm o denominador vem da corrida do T5, relida nos 178 voxels do
  foco (não no F41). **Circularidade:** numerador e denominador vêm de corridas nativas independentes; a
  réplica entra só como previsão registrada e não participa do veredicto.
- K = 12,8 µM é o Km de serina da rede MCF7, fixado antes (T2), não ajustado aqui.

## Pré-voo (`preflight_sx.py`, `PREFLIGHT_SX.json`)

Réplica offline do campo serina, a mesma do T4/T5. **Conferida contra o motor** no braço já rodado
`kin_pnh2_r150`: réplica 10,7568 µM contra motor 10,7568 µM, |rel| = 4,6 × 10⁻⁶.

| Braço | Foco (µM) | F41 (µM) |
|---|---|---|
| `sx_r075_E100` | 16,0538 | 16,0538 |
| `sx_r075_E075` | 12,0196 | 12,0196 |
| `sx_r150_E075` | 8,0537 | 8,0174 |

Curva de E só na réplica (não roda no motor), para localizar o cruzamento de K:
75 µm → 16,054 (1,00), 14,439 (0,90), 12,826 (0,80), 12,020 (0,75);
150 µm → 10,800 (1,00), 9,699 (0,90), 8,601 (0,80), 8,054 (0,75).

## Previsões

- **SX-0. Motor:** sha256 de `native_t3` igual ao do T3/T4/T5 (`c53a3364…`).
- **SX-1. Construtor:** paridade caractere a caractere do braço de 150 µm fator 1,00 contra o T5. *(Conferida
  antes de rodar; registrada aqui como critério.)*
- **SX-2. Execução:** os 3 braços completam 600 passos.
  - Incerteza: **média a alta**. O motor impõe J = E − P·C como igualdade no limite da reação de troca; com E
    menor o hepatócito exporta menos, e o LP do tumor ainda precisa fechar o lactato fixo com menos serina.
    Uma rejeição é possível, seria **relatada e não reparada**, e seria por si um resultado.
- **SX-3. Serina = réplica:** serina do foco no último passo com |rel| ≤ 1 × 10⁻⁵ contra a tabela do pré-voo.
- **SX-4. Teste da hipótese (o que pode falhar):** como a serina do plasma é zero, a exportação é a única
  fonte e a serina do foco deve escalar quase linearmente com E. Logo prevejo que a **queda relativa seja a
  mesma nos dois tamanhos**: razão 0,749 em 75 µm e 0,746 em 150 µm, com |diferença| ≤ 0,01.
  - Isto **falsifica** a hipótese da discussão na forma relativa: inibir a exportação **não** pesa mais no
    foco pequeno em termos proporcionais.
  - Em termos absolutos o foco pequeno perde mais: −4,03 µM contra −2,75 µM.
- **SX-5. Limiar clínico:** com fator 1,00 o foco de 75 µm fica **acima** de K (16,05) e o de 150 µm **abaixo**
  (10,76, medido no T5); com fator 0,75 os dois ficam abaixo. A reserva do foco pequeno é de cerca de 20% da
  capacidade de exportação, com cruzamento de K entre os fatores 0,75 e 0,85 (intervalo, não ponto).
- **SX-6. Integridade:** livro-razão ≤ 1 × 10⁻⁹ pmol; nenhum arquivo das pastas seladas alterado (mtime e
  tamanho); contagens de hosts excluídos declaradas (67 e 286, todos exportadores no caso de 75 µm).

## Fora do escopo

- Ajustar E, P, células/voxel, passos ou geometria depois de ver os resultados.
- Reparos de estoque ou fluxo; relaxar ATP; remover hosts durante a corrida.
- Tocar em BioFVM/, core/ ou modules/; editar o src/ do projeto de exemplo.
- Alegar calibração ou validação biológica; mudar o modelo aceito; commit ou push.
