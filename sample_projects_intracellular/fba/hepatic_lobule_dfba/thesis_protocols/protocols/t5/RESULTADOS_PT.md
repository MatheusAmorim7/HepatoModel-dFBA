# Resultados T5: o fatorial do T4 sob a lei cinética de serina (2026-12-11)

Protocolo: `PROTOCOL_T5.md`, registrado antes de rodar (decisão `tumour-t5-kinetic-law-factorial-2026-12-11`,
GATE aprovado). Motor `native_t3`, o mesmo do T3/T4. Rodadas de ~14:40 a 17:37. Pontuação em `SCORES_T5.json`.

**Placar: 6/6.**

| Previsão | Resultado | Valor |
|---|---|---|
| T5-0 motor idêntico | PASSA | sha256 igual ao do T3 |
| T5-1 execução | PASSA | 4 × 600 passos, sem rejeição (primeira vez com a lei cinética, a rede tumoral e captação de serina pelos hosts) |
| T5-2 serina = réplica | PASSA | \|rel\| ≤ 8e-14 |
| T5-3 decomposição independe da lei | PASSA | fração H = **0,920** (T4: 0,917; Δ = 0,003); I = 0,12 µM |
| T5-4 a tarefa fixa superestima | PASSA | 21,26 / 17,38 = **1,223** (faixa 1,18–1,26) |
| T5-5 integridade | PASSA | livro-razão ≤ 2,2e-13 pmol; 942 arquivos selados intactos |

## Fatorial em r150 (serina média nos 41 voxels centrais, µM)

| Lei cinética (T5) | 2 células/voxel | 4 células/voxel |
|---|---|---|
| Com hepatócitos no foco | 17,38 | 16,75 |
| Sem hepatócitos no foco | 10,76 | 10,25 |

| Tarefa fixa (T2/T3/T4) | 2 células/voxel | 4 células/voxel |
|---|---|---|
| Com hepatócitos no foco | 21,26 | 20,45 |
| Sem hepatócitos no foco | 13,07 | 12,42 |

| Lei | Hepatócitos H (µM) | Densidade D (µM) | Fração H |
|---|---|---|---|
| Fixa (T4) | 8,11 | 0,73 | 0,917 |
| Cinética (T5) | 6,57 | 0,57 | 0,920 |

**Troca dos hosts no último passo** (kin_perf2, unidades somadas):
- exportação 166,3 e captação −21,6;
- nos braços sem hepatócitos no foco: 108,1 e −15,1.

## Leitura

1. **A conclusão do T4 não depende da lei de troca.** Sob a lei cinética, a perda dos hepatócitos
   exportadores ocupados pelo tumor explica 92% da queda de serina no foco, igual à tarefa fixa. A
   compensação dos vizinhos (export E − P·C) é pequena: P·ΔC ≈ 0,005 contra E = 0,224.
2. **Os valores absolutos caem ~18%** sob a lei cinética, porque os hepatócitos fora do anel captam serina.
   A tarefa fixa superestimava a serina do foco em 22%, como o KT5 já tinha medido em outro desenho
   (20–24%).
3. **Com a lei cinética, a perda dos exportadores leva o foco para abaixo de K = 12,8 µM; com a tarefa fixa, só
   até a fronteira:**
   - cinética: 17,4 → 10,3–10,8, abaixo de K nos dois níveis de densidade;
   - fixa: 21,3 → 13,1 (2 células/voxel, acima de K) e 12,4 (4 células/voxel, abaixo de K).
   Na cinética, o foco com hepatócitos fica acima de K e o foco sem eles fica abaixo. A ocupação do anel
   pelo tumor muda o regime. *(Correção de 2026-12-14: a versão anterior deste texto dizia "abaixo de K nas duas
   leis", o que não vale para a tarefa fixa com 2 células/voxel.)*

## Ressalvas

- E = 0,2241 (o valor da tarefa fixa) está acima da faixa in vitro de Ganguly com densidade típica, mas
  dentro do intervalo da densidade publicada (0,20–0,54). P é limite superior (extração esplâncnica). A
  banda de P só foi rodada na réplica.
- Só r150 e felig.
- fel/kin_perf4 é contrafactual (φ > 1).
- Nada é calibração nem validação.
