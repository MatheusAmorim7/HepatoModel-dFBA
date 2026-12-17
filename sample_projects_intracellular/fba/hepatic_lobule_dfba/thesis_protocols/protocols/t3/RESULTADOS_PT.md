# Resultados T3: vaso × hepatócitos e O₂ de esferoide forçado (2026-12-11)

Protocolo: `PROTOCOL_T3.md`, registrado antes de rodar (decisão
`tumour-t3-vessel-deconfound-forced-ocr-2026-12-11`, GATE aprovado).
Motor `native_t3` (sha c53a3364831bf316). Rodadas de 08:41 a 12:06. Pontuação em `SCORES_T3.json`
(`analyze_t3.py`).

**Placar: 8/9. T3-5 FALHOU.**

| Previsão | Resultado | Valor |
|---|---|---|
| T3-0 paridade com T2 v2 | PASSA | states, fluxes, vessel e tumor_fluxes idênticos byte a byte |
| T3-1 execução | PASSA | 4 pnh × 600 passos; dt005 e r075_ocr × 1600 |
| T3-2 rejeição no foco de 150 µm | PASSA | `tumor_LP_infeasible` em commits = 810 (10 passos ≈ 3 s após o início do tumor), voxel 1228 |
| T3-3 O₂ no foco de 75 µm forçado | PASSA | média 46,7 µM (faixa prevista 40–52); queda adicional 7,7 µM (4–12); mínimo 39,6 µM (≥ 30) |
| T3-4 sensibilidade a dt | PASSA | O₂ médio Δ = 0,83%; serina Δ = 0,005% |
| **T3-5 desconfundimento** | **FALHA** | f_vaso = **0,035** (previsto ≥ 0,5); d98_pnh_r150 = 112,68 µM (dentro de 111,1–116,6) |
| T3-6 O₂ no foco pnh | PASSA | mínimo 63,5–63,7 µM (≥ 55) |
| T3-7 réplica offline da LP forçada | PASSA | Δ relativo ≈ 7e-16 em 3 voxels; O₂ do motor = −1,17 |
| T3-8 balanço e procedência | PASSA | livro-razão ≤ 3,3e-13 pmol; 0 arquivos selados alterados |

## Valores por braço (último passo; serina = média nos 41 voxels centrais)

| Braço | O₂ médio no foco (µM) | O₂ mínimo (µM) | Serina41 (µM) |
|---|---|---|---|
| T2 fel_perf_r150 (vaso, hepatócitos, 2 tumorais/voxel) | 61,5 | 60,3 | 21,26 |
| **T3 fel_pnh_r150 (vaso, sem hepatócitos, 4/voxel)** | 65,4 | 63,7 | **12,42** |
| T2 fel_avas_r150 (sem vaso, sem hepatócitos, 4/voxel) | 38,7 | 23,0 | 12,10 |
| T3 fel_pnh_r075 | 64,4 | 63,5 | 19,46 |
| T2 fel_avas_r075 | 54,8 | 51,3 | 19,47 |
| T3 d98_pnh_r150 | 65,4 | 63,7 | 112,68 |
| T3 d98_pnh_r075 | 64,4 | 63,5 | 115,64 |
| T3 fel_avas_r075_dt005 | 54,4 | 50,8 | 19,46 |
| T3 fel_avas_r075_ocr (1,17 forçado) | 46,7 | 39,6 | 19,94 |
| T3 fel_avas_r150_ocr | rejeitado no passo 810 | — | — |

## Leitura

1. **A previsão de T3-5 estava errada. O vaso não explica a queda de serina do foco avascular.**
   - Com o vaso restaurado e o foco sem hepatócitos (pnh), a serina central fica em 12,42 µM, quase
     igual à do avascular (12,10). O perfundido do T2 tinha 21,26.
   - f_vaso = 0,035 em r150 e −0,004 (exploratório) em r075.
   - Logo, a perda vem do que pnh e avas têm em comum e o perf não tem: **ausência dos hepatócitos no
     foco e/ou o dobro de células tumorais por voxel (4 contra 2)**. Esses braços não separam os dois
     fatores. A ressalva já estava declarada no protocolo, mas a previsão apostou no vaso.
   - Consequência para o capítulo: a frase "geometria (vascularização) só pesa em serina baixa" precisa
     virar "a carga tumoral local / a perda de hepatócitos no foco pesa em serina baixa; a perfusão,
     não". O transporte de serina pelo sinusoide não é o gargalo. O gargalo é a fonte local e o sumidouro
     local.
2. **O O₂ do T2 avascular não era artefato de dt** (T3-4): em dt 0,005 o resultado muda 0,8%. O centro
   do avas r150 (23 µM) estava perto do limiar de estoque por passo, mas não foi afetado por ele.
3. **O₂ de esferoide forçado (1,17 mmol/gDW/h, cerca de 2× o L1):**
   - Foco de 75 µm: viável, com o O₂ médio caindo 7,7 µM. **A serina quase não muda** (19,94 contra
     19,46 µM). A conclusão de serina não depende de o tumor ser Warburg ou oxidativo.
   - Foco de 150 µm: rejeitado em ~3 s (10 passos) pela rede tumoral.
     - Verificação post hoc, não registrada: o voxel 1228 está no foco e tinha O₂ = 1,25e-7 µM, igual à
       reserva. O O₂ médio do foco no momento da rejeição era 16,2 µM.
     - É o núcleo anóxico previsto por Grimes (r_l ≈ 149 µm). O modelo não tem regra de hipóxia nem de
       necrose, então **não representa um foco avascular de 150 µm com OCR de esferoide**. Isso é
       limitação, não resultado biológico de inviabilidade.
4. **O foco pnh tem mais O₂ que o perf** (63,5 contra 60,3 µM), porque não há hepatócitos consumindo
   nesses voxels. Isso é coerente com T3-6.

## Vazamentos e desvios

- A verificação do voxel rejeitado (item 3) é post hoc.
- A exceção de remoção de hosts foi estendida aos braços pnh: 67 hepatócitos (r075) e 286 (r150) não
  criados, por geometria a priori.
- O T3-5 falho não foi ajustado nem reinterpretado para passar.
- Nada foi calibrado ou validado: são execuções numéricas.

## Próximo passo sugerido (não executado)

Separar **hepatócitos no foco** de **densidade tumoral**:
- braço perfundido com hepatócitos e 4 tumorais/voxel (φ ajustado), ou
- braço pnh com 2 tumorais/voxel.

Registrar a previsão antes.
