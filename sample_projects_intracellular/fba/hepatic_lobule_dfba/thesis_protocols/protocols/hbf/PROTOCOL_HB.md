# Protocolo HB: corrigir a oferta de O₂ pela hemoglobina (hematócrito) e testar de novo NH/VO, AP e KT (2026-12-09)

**Por quê.** O protocolo OG encontrou um erro de entrada. O β do O₂ é (c + 8,9×0,95)/c − 1, onde 8,9 mM é a
Hb **por volume de sangue**. Esse β multiplica a vazão **plasmática** de 0,86 L/min. Como a Hb viaja com o
sangue, a oferta de O₂ pela Hb está subestimada pelo fator 1/(1 − Hct). Em NH e VO, o O₂ apareceu como
co-limitante em todas as rejeições, então esses resultados precisam ser testados de novo. AP, KT, OB e DT
não deveriam mudar, e isto também é verificado aqui.

**Fonte do Hct.** ELSA-Brasil (Almeida et al., São Paulo Med J 2026, doi 10.1590/1516-3180.2025.3017.09122025,
PMC13200561), adultos: mediana **42,1%**, intervalo de referência **36–48,5%**. Mesma fonte: Hb mediana
14,2 g/dL, intervalo de 12,1 a 16,5. Os 15 g/dL do modelo ficam dentro do intervalo e **não** são alterados
aqui.

**Correção (motor `native_hb`).**
- É o `native_kt` mais **um** patch textual (`make_engine.py`, âncora única afirmada): o O₂ ganha um β só
  para o **fluxo**, `o2_buffer_flow` = (c + 8,9×0,95/(1 − Hct))/c − 1, igual a 185,58 com Hct 0,421.
- O armazenamento no vaso, o pool local e o livro-razão continuam com o β atual. O volume de 2 nL é volume
  de **sangue**, então o reservatório de Hb já está correto. Trocar só o atributo `o2_buffer` inflaria o
  reservatório em 1/(1 − Hct) e relaxaria artificialmente a co-limitação; por isso foi necessário separar.
- Nada em BioFVM/, core/ ou modules/.

**Braços.** Cada entrada é cópia exata do control.xml de origem e muda **uma** linha: o `<case>` ganha
`o2_buffer_flow` (nas corridas de paridade, também `steps`).
- Paridade, 20 passos:
  - PAR20_hb_default (FEL_U021, sem o atributo) e PAR20_hb_equal (FEL_U021, atributo = β atual);
  - PAR20NH_hb_default (U045_on, sem o atributo), comparado ao `native_ts2` do NH.
- Hct 0,421, 400 passos:
  - NH: U045_on, U060_on, U060_off, U080_on, U100_on, U100_off;
  - AP: FEL_U021, VDP_U021;
  - KT: S_Ex.
- Faixa de Hct no braço de fronteira: U060_on com Hct 0,36 e com Hct 0,485.

## Previsões (denominador e população explícitos)

- **HB0. Paridade.** Sem o atributo, ou com o atributo igual ao β atual, o `native_hb` reproduz **byte a
  byte** os 20 primeiros passos (states, fluxes, vessel) da corrida original correspondente: FEL_U021 do AP
  (`native_kt`) e U045_on do NH (`native_ts2`).
- **HB1. Rejeição por limite de host não muda.** VDP_U021_hb é rejeitado com `local_LP_infeasible`, voxel
  626, commits = 0.
- **HB2. A serina não depende do O₂.**
  - FEL_U021_hb, S_Ex_hb, U045_on_hb e U060_off_hb completam os 400 passos.
  - Serina no foco (bloco 1, último passo, média nos voxels do foco): igual à corrida original com desvio
    relativo ≤ 1e-9.
- **HB3. Gradiente.**
  - Métrica: extração de O₂ do vaso em FEL_U021_hb, 1 − (efluente/entrada em conteúdo total), último passo.
  - Critério: 0,151 ± 0,010 (OG2 analítico com Hct 0,421 ≈ 0,151; antes era 0,264).
  - Critério: a PO₂ pericentral estimada (Hill externa) fica entre 43 e 48 mmHg.
- **HB4. Consumo.** O consumo total de O₂ do lóbulo em FEL_U021_hb muda ≤ 1% em relação ao original. O ATPM
  é fixo, e o OB mostrou o O₂ perto do mínimo.
- **HB5. NH: a amônia continua necessária.**
  - U060_on, U080_on, U100_on e U100_off continuam **rejeitados** com Hct 0,421.
  - O passo da rejeição é ≥ o original em cada um (349, 81, 53, 57).
  - Motivo: no VO, o O₂ sozinho, mesmo a 1000×, não restaurava nenhuma rejeição; a amônia era necessária
    em todas.
  - Incerteza declarada: média. Se algum completar, a fronteira de ureia do NH era em parte artefato do
    erro de Hct, e isso será relatado.
- **HB6. Faixa de Hct.** U060_on tem o mesmo veredicto com Hct 0,36, 0,421 e 0,485.
- **HB7. Balanço.** Erro do livro-razão ≤ 1e-9 pmol em todos os braços aceitos.

## Fora do escopo

Mudar Hb, vazão, saturação de entrada, ATPM ou qualquer outra entrada; correção de estoques ou fluxos;
relaxamento de ATP; remoção de hosts; tocar em BioFVM/, core/ ou modules/; alegar validação; commit ou push.
Se HB0 falhar, nenhuma corrida de 400 passos é interpretada.
