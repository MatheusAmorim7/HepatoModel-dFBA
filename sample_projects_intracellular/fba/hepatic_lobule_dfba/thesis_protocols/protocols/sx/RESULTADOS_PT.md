# Resultados do protocolo SX (2026-12-16): placar 7/7

Capacidade de exportação hepática de serina × tamanho do foco, lei cinética J = E − P·C, regime felig, foco
perfundido só-tumor, 2 células/voxel. Medida: serina média nos voxels do próprio foco, último passo.

| Braço | Foco | Fator sobre E | Serina no foco (µM) | Acima de K = 12,8? |
|---|---|---|---|---|
| sx_r075_E100 | 75 µm | 1,00 | 16,054 | sim |
| sx_r075_E075 | 75 µm | 0,75 | 12,020 | não |
| kin_pnh2_r150 (T5, relido) | 150 µm | 1,00 | 10,800 | não |
| sx_r150_E075 | 150 µm | 0,75 | 8,054 | não |

- Todos os braços completaram 600 passos, sem rejeição. Livro-razão ≤ 2,2e-13 pmol. 1046 arquivos selados inalterados.
- Hosts não criados (declarados): 67 (75 µm) e 286 (150 µm), todos exportadores no foco de 75 µm.
- **SX-4 (queda relativa):** razão 0,7487 (75 µm) e 0,7457 (150 µm), diferença 0,003. A hipótese "inibir a
  exportação pesa mais no foco pequeno" **não se sustenta em termos proporcionais**; a queda é a mesma.
- Em termos absolutos o foco pequeno perde mais (−4,03 µM contra −2,75 µM) e é o único acima de K com capacidade
  cheia. A reserva dele é de cerca de 20% da capacidade (cruzamento de K em fator ≈ 0,80).

## Leitura honesta
- SX-3 (|rel| ≈ 1e-13 contra a réplica) confere o motor, mas **não é evidência biológica**: com troca imposta por
  J = E − P·C, o campo de serina não depende do LP. O que o motor acrescenta é a **viabilidade**: nenhum braço
  foi rejeitado, e a incerteza média-alta registrada em SX-2 se resolveu a favor.
- A proporcionalidade (razão ≈ 0,75 nos dois tamanhos) é quase uma consequência do transporte linear com
  serina plasmática zero (a única fonte é a exportação). Era previsível, não é descoberta.
- Escopo: efeito dentro do modelo; sem calibração ou validação biológica; MCF7 como proxy do tumor.
