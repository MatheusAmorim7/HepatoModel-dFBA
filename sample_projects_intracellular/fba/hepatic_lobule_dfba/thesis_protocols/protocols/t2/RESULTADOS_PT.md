# Resultados T2: rede tumoral MCF7 dentro do lóbulo (fase 2, 2026-12-11)

**Placar: 9/9 (v2).**
- Registro: `tumour-network-mcf7-lobule-v2-2026-12-11`; GATE passou antes da corrida.
- Pontuação: `SCORES_T2.json` (`analyze_t2.py`).

## Falha declarada da v1

A v1 (registro `tumour-network-mcf7-lobule-2026-12-10`) **falhou no T2-0**.
- **Sintoma:** states e vessel diferiram no último bit (2,3e-17 absoluto).
- **Causa:** contração FMA no transporte com multiplicador de parede.
- **Destino da v1:** nenhuma corrida foi interpretada. Foram interrompidas e estão arquivadas em
  `runs_v1_parity_failed/`.
- **Correção:** transporte reescrito com condutância efetiva por voxel e reregistrado com as previsões
  inalteradas (ver PROTOCOL_T2.md, "Versão 2").

## Placar

| Previsão | Resultado | Valor |
|---|---|---|
| T2-0 paridade com RH felig_N788_hb (20 passos) | PASSA | states, fluxes e vessel idênticos byte a byte |
| T2-1 glicose de 5,4 mM não muda hepatócitos | PASSA | Δ relativo máximo = **0,0** em fluxos (3000 × 225 × 400), campos ≠ glicose e vaso; glicose no foco 6,18 contra 0,79 mM |
| T2-2 8 braços completam 600 passos | PASSA | 8/8 aceitos, sem rejeição |
| T2-3 réplica offline da LP tumoral | PASSA | 6 voxels; \|Δobj\|/obj ≤ 4e-15 |
| T2-4 queda de O₂ no foco perfundido ≤ 5 µM | PASSA | r075 0,64 µM; r150 0,86 µM |
| T2-5 O₂ no foco avascular | PASSA | r075: média 54,8 µM (≥ 40); r150: mínimo 23,0 µM (faixa 5–35) |
| T2-6 serina no foco (41 voxels) | PASSA | fel perf 21,87 > 20,67; d98 perf 116,41 > 114,47; fel avas 19,47 < 21,87 |
| T2-7 serina tumoral no teto | PASSA | fel perf: 100% dos voxel-passos no teto MM; d98 perf: 0% |
| T2-8 livro-razão e pastas seladas | PASSA | erro ≤ 2,2e-13 pmol; 428 arquivos de RH, HB e TO intactos |

## Todos os braços (último passo; O₂ nos voxels tumorais do braço; serina nos 41 voxels centrais)

| Braço | O₂ média (µM) | O₂ mín (µM) | Queda de O₂ vs controle (µM) | Serina no foco (µM) |
|---|---|---|---|---|
| fel_perf_r075 | 61,4 | 60,7 | 0,6 | 21,9 |
| fel_perf_r150 | 61,5 | 60,3 | 0,9 | 21,3 |
| fel_avas_r075 | 54,8 | 51,3 | 7,1 | 19,5 |
| **fel_avas_r150** | **38,7** | **23,0** | **23,7** | **12,1** |
| d98_perf_r075 | 61,4 | 60,8 | 0,6 | 116,4 |
| d98_perf_r150 | 61,6 | 60,4 | 0,8 | 115,6 |
| d98_avas_r075 | 55,0 | 51,4 | 7,0 | 115,6 |
| d98_avas_r150 | 38,9 | 23,4 | 23,5 | 112,1 |

As referências do RH, com o sumidouro MM de PDAC e sem glicose de entrada, são serina 20,67 µM (felig) e
114,47 µM (D98).

**Verificação extra, não registrada** (feita depois, declarada como tal): o estado estacionário foi
atingido.
- Entre os passos 500 e 600, o O₂ mínimo do foco muda < 0,001 µM.
- A serina do foco muda < 0,02 µM (fel_avas_r150, fel_perf_r075 e d98_avas_r150).

## Leitura

1. **O O₂ não limita um foco perfundido.** Mesmo com 178 voxels tumorais, a queda é < 1 µM a partir de
   ~62 µM. Isso confirma o desenho do TO e a conclusão do capítulo: o O₂ não decide.
2. **No foco avascular, o O₂ cai, mas sem hipóxia.**
   - Com 150 µm de raio, o centro fica em 23 µM. É uma queda de 38%, mas ainda acima de ~10 µM.
   - O MCF7 sob L1 consome ~2× menos que o OCR de esferoides (TO3 falhou). Com OCR de esferoide, a queda
     seria maior. Isso continua em aberto.
3. **A serina só é sensível à geometria no regime de serina plasmática baixa.**
   - Em felig (sem serina na entrada), o foco avascular de 150 µm cai para **12,1 µM**, abaixo de
     K = 12,8 µM. São −45% contra o foco perfundido.
   - Em D98 (98 µM), a mesma geometria tira só 4% (112 contra 116 µM).
   - Isso confirma, com um tumor dinâmico, a mensagem central: a oferta hepática importa abaixo de
     ~15 µM, e acima disso a serina não limita.
4. **A captação de serina do MCF7 fica no teto cinético em 100% do tempo no regime felig e nunca no
   D98.** Ou seja, no regime baixo o tumor é limitado pela serina disponível, e não pela demanda.
5. **Glicose plasmática.** Entrar com 5,4 mM não mudou um único bit dos hepatócitos. A exportação de
   glicose é uma tarefa fixa; essa mudança só tornou a LP tumoral viável.

## Limitações

- **Confundimento no braço avascular.** Sem parede e sem hepatócitos (67 hosts em r075 e 286 em r150 não
  criados, geometria autorizada a priori), os efeitos de perder o vaso e de perder os hepatócitos
  exportadores do anel não se separam.
- **Hipóteses da rede tumoral.**
  - MCF7 (mama) é proxy de PDAC.
  - L1 com lactato fixo; sem proliferação nem crescimento do foco.
  - 2 e 4 células por voxel são hipóteses.
  - Trocas não mapeadas vêm de fora dos campos (aminoácidos essenciais, Pro, íons).
- **Tempo de tumor:** 600 passos (o tumor entra no 200). O estado estacionário foi verificado só depois
  da corrida (ver acima).
- Nada disto é calibração nem validação: é execução numérica de hipóteses declaradas.
