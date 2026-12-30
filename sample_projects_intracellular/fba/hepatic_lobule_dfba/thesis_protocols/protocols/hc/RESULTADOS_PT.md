# Zonação por enzima no modelo calibrado (protocolo HC, 2026-12-14)
Exploratório. Não é calibração nem validação.

- **Escopo:** `zonation-per-enzyme-calibrated-rerun-2026-12-14`. O gate passou antes das corridas.
- **Fontes:** as previsões estão em `PROTOCOL_HC.md`, escrito antes de rodar, e os números em `SCORES_HC.json`.
- **Base:** FEL_U021_hb, com ATPM 21,6, Hct 0,421, sinusoide vascular 6×8, ureia 0,21, 400 passos e 3000 hospedeiros. A glicose é emergente como no H.
- **Motor:** native_t3 (sha256 c53a3364831bf316).

**Placar: 7/8.**

| Braço | glicose/hosp. | Δ vs controle | PEPCK seg0/seg7 | glicose exportada seg0/seg7 | O2 tecido PC/PP | H (ATPM 5): glicose; PEPCK |
|---|---|---|---|---|---|---|
| uniforme κ1,5 | 2,473 | 0,00% | 1,00 | 1,07 | 0,860 | 2,458; 1,03 |
| s=3 κ1,5 (controle) | 2,473 | — | 2,56 | 2,77 | 0,869 | 2,453; 2,54 |
| H1 central κ1,5 | 2,473 | 0,00% | 2,69 | 2,47 | 0,870 | 2,452; 2,61 |
| H2 −1 DP κ1,5 | 2,449 | **−1,01%** | 1,48 | 1,78 | 0,864 | 2,448; 1,48 |
| H3 +1 DP κ1,5 | 2,473 | 0,00% | 3,80 | 2,94 | 0,872 | 2,448; 3,65 |
| s=3 κ1 (controle) | 2,102 | — | 2,56 | 2,81 | 0,877 | 2,116; 2,78 |
| H4 central κ1 | 2,092 | −0,46% | 2,61 | 2,41 | 0,877 | 2,111; 2,62 |

Captação por hospedeiro, κ=1,5:
- **Lactato:** 2,019 (H2: 1,969).
- **O2:** 6,48 (H2: 6,44). A base com a glicose como tarefa fixa consome 6,04.

## Placar
- **HC0 CONFIRMADA:** PAR20_base é idêntico byte a byte à corrida FEL_U021_hb do HB nos 20 passos (states, fluxes e vessel).
- **HC1 CONFIRMADA:** os 7 braços completaram 400 passos sem rejeição, com balanço ≤ 7,9e-14 pmol.
- **HC2 FALHOU (por margem):**
  - H2 ficou em −1,007%, contra o limite de ±1%.
  - Os demais ficaram dentro: uniforme, H1 e H3 a 0,000% do controle (igualdade de até 1e-13), e H4 a −0,46%.
- **HC3 CONFIRMADA:**
  - Todas as razões de PEPCK caíram nas faixas, com a ordem H2 < H1 < H3.
  - Com κ=1,5, a razão é igual à razão nominal de capacidade (1,00 / 2,56 / 2,69 / 3,80).
  - A exceção é H2 (1,48 contra a capacidade de 1,59).
- **HC4 CONFIRMADA:** glicose 2,473 com κ=1,5 e 2,102 com κ=1.
- **HC5 CONFIRMADA:** a glicogenólise ficou no teto em todos os segmentos e braços.
- **HC6 CONFIRMADA:** a deriva entre os passos 300 e 400 ficou ≤ 7,4e-6.
- **HC7 CONFIRMADA:** 1341 arquivos selados e as entradas protegidas ficaram inalterados.

## Leitura
1. **A PEPCK limita no modelo calibrado.** Com κ=1,5, a PEPCK fica no teto (fluxo/teto = 1,000) em todos os segmentos e braços, exceto nos segmentos 0–1 de H2.
   - Como o total de capacidade de cada enzima é conservado por construção (perfil normalizado para média 1), a glicose do órgão fica fixada pelo total de PEPCK. Por isso uniforme, s=3, H1 e H3 dão a mesma glicose até 1e-13.
   - A insensibilidade do órgão à forma do perfil é, em boa parte, consequência do desenho (capacidade total conservada mais enzima limitante saturada). Ela não é uma descoberta independente e precisa ser escrita assim.
2. **O descasamento custa pouco, mas existe.** Só H2, que tem FBP1 (s = 1,0) e G6Pase (s = 0,9) planas ou levemente pericentrais e PEPCK periportal, perde produção: −1,0%.
   - Nos segmentos 0–1, a FBP1 fica no teto (1,000) e a PEPCK abaixo dele (0,93 e 0,98).
   - Com κ=1 (H4), o mesmo mecanismo custa −0,46%. Lá a G6Pase fica no teto nos segmentos 0–1 e a PEPCK abaixo (0,97–0,98).
3. **A previsão que tinha falhado no H agora passa.** A razão de PEPCK no caso central foi de 2,61 no H (fora da faixa prevista de 2,0–2,5) e é 2,69 no HC, igual à capacidade.
   - Com ATPM 21,6, a PEPCK segue o próprio teto. Com ATPM 5 ela ficava um pouco abaixo dele.
4. **Faixa de ±1 DP da razão de PEPCK:** 1,48 a 3,80 (no H era 1,48 a 3,65). A incerteza da abundância continua dominando o gradiente local.
5. **O2 de tecido PC/PP:** de 0,860 a 0,877 nos braços. Na base calibrada com a glicose como tarefa fixa é 0,875. O gradiente de O2 quase não depende do perfil enzimático.
6. **Glicose fixa vs emergente:** a base calibrada fixa a glicose em 2,14. A glicose emergente com κ=1 dá 2,10, muito próxima.

## Limites
- **Valores de s:** lidos visualmente da Fig. 2C (~0,1).
- **H2 e H3:** movem as quatro enzimas juntas.
- **Perfil e κ:** o perfil é linear e κ é hipótese.
- **Duração:** 8 min simulados, contra 30 min no H. A deriva é desprezível.
- **Tumor:** o sumidouro tumoral de serina da base foi mantido. Ele não interage com a glicose.
- **Fora da zonação:** ureia, GLUL, GK, PK e PFK não foram zonadas.
- **Revisão:** a revisão independente está pendente.
