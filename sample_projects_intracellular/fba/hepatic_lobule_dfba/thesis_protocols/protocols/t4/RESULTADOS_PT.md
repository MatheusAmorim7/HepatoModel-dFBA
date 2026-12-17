# Resultados T4: hepatócitos do foco × densidade tumoral (2026-12-11)

Protocolo: `PROTOCOL_T4.md`, registrado antes de rodar (decisão
`tumour-t4-host-vs-density-factorial-2026-12-11`, GATE aprovado).
Motor `native_t3`, idêntico ao do T3. Rodadas de ~12:40 a 14:34. Pontuação em `SCORES_T4.json`.

**Placar: 6/6.**

| Previsão | Resultado | Valor |
|---|---|---|
| T4-0 motor idêntico ao do T3 | PASSA | sha256 igual |
| T4-1 execução | PASSA | 4 × 600 passos, sem rejeição (inclusive perf4, com 4 células tumorais junto dos hepatócitos) |
| T4-2 serina = réplica | PASSA | \|rel\| ≤ 1,2e-13 nos 4 braços |
| T4-3 decomposição em r150 | PASSA | H/(H + D) = **0,917** (≥ 0,85); I = 0,16 µM (≤ 0,5) |
| T4-4 O₂ no foco | PASSA | perf4: mínimo 59,6 e 60,3 µM (≥ 57); pnh2: 64,2 e 64,5 µM (≥ 63) |
| T4-5 balanço e procedência | PASSA | livro-razão ≤ 2,2e-13 pmol; 842 arquivos selados intactos |

## Fatorial (serina média nos 41 voxels centrais, último passo, µM)

| r150 | 2 células/voxel | 4 células/voxel |
|---|---|---|
| Com hepatócitos no foco | 21,26 (T2) | 20,45 (T4) |
| Sem hepatócitos no foco | 13,07 (T4) | 12,42 (T3) |

| r075 (exploratório) | 2 células/voxel | 4 células/voxel |
|---|---|---|
| Com hepatócitos | 21,87 | 21,65 |
| Sem hepatócitos | 19,68 | 19,46 |

Efeitos médios:

| Raio | Hepatócitos (H) | Densidade (D) | Fração H | Interação |
|---|---|---|---|---|
| r150 | 8,11 µM | 0,73 µM | 0,917 | 0,16 µM |
| r075 | 2,19 µM | 0,22 µM | 0,910 | 0,01 µM |

## Leitura

1. **A queda de serina do foco sem hepatócitos vem ~92% da perda dos hepatócitos exportadores que o tumor
   ocupa.**
   - Dobrar a densidade tumoral tira só 0,7 µM em r150.
   - O vaso tira ~0,3 µM (T3-5).
   - Os 286 hosts não criados em r150 eram todos exportadores. São 36% do anel.
2. Junto com o T3: **a oferta local de serina ao foco é feita pelos hepatócitos vizinhos, e não pelo sangue.**
   Isso é coerente com a seção 6: o que decide é a capacidade hepática (o N), não a geometria vascular.
3. **O motor confirmou as hipóteses da réplica** (rel ~1e-13):
   - o teto do tumor ficou ativo;
   - as LPs ficaram viáveis com 4 células tumorais dividindo o voxel com os hepatócitos;
   - o O₂ não interferiu.

## Ressalvas

- **A decomposição vale para a tarefa fixa de serina do RH**, em que o export de cada host não responde à
  concentração local. Com a lei cinética do KT (J = E − P·C), os hosts vizinhos exportariam mais quando a
  serina cai. A fração H pode mudar sob essa lei, e isso não foi testado.
- **fel_perf4 é contrafactual:** 4 células tumorais mais os hepatócitos no voxel de 8 pL dão φ > 1.
- O sentido "o tumor ocupa e remove exportadores" depende da geometria a priori do foco (anel induzido em
  volta do foco pericentral).
- Nada é calibração nem validação.
