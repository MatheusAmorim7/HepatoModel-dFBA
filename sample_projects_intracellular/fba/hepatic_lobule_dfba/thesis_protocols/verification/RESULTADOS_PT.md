# Resultados do protocolo PK — portabilidade do pacote de reprodução (2026-12-16)

**Placar: 8 de 9.** PK-1, PK-2, PK-3, PK-4, PK-5, PK-6, PK-7 e PK-9 passaram; **PK-8 (tamanho) falhou**. Números em `SCORES_PK.json`.
Isto verifica **a portabilidade e a fidelidade do pacote**, e não a biologia: nenhuma alegação de calibração ou validação.

## O que passou
| Item | Resultado |
|---|---|
| PK-1 fonte portada | Nos 5 motores (`t3`, `t2`, `ts2`, `hb`, `kt`) mudam **só** as linhas de `#include` com caminho absoluto (5 ou 6 linhas por motor); todas as outras linhas são idênticas. |
| PK-2 compilação do `t3` | rc 0 em 43 s. Binário **não** idêntico bit a bit ao original (informativo; ver abaixo). |
| PK-3 SX, 212 passos | `ledger.csv` (5.300 linhas) e `kinetic.csv` (212 linhas) com diferença **exatamente 0**; bloco de estado completo do passo 211 (3 × 2.500 × 25 valores) **idêntico**; 212 passos aceitos, sem rejeição. O tumor entra no passo 200, então o caminho do tumor foi exercido. |
| PK-4 HC, 30 passos | `ledger.csv` (750 linhas), `kinetic.csv` e o estado do passo 29: diferença **exatamente 0**. |
| PK-5 compilação | `ts2`, `hb`, `kt` e `t2` compilam (rc 0). Nenhum binário é idêntico ao original. **Comportamento não verificado.** |
| PK-6 ida e volta | **93 de 93** entradas (e todas as `cells.csv`) voltam byte a byte ao original. |
| PK-7 higiene | Nenhum arquivo com `<caminho local>`, e-mail ou usuário (inclusive dentro dos `.gz`). 18 scripts nossos que apontam para ferramenta local ficaram de fora. |
| PK-9 integridade | 1.816 arquivos das 13 pastas-fonte sem mudança de mtime ou tamanho; Git: **só** o diretório novo `thesis_protocols/` aparece como não rastreado. |

## O que falhou
**PK-8 (tamanho): 40,76 MB, acima dos 40 MB que fixei antes.** O maior arquivo tem 1,13 MB; o limite do GitHub é 100 MB por arquivo. O limite de 40 MB foi uma cota de conforto
arbitrária e foi mantido após a emenda A1, que previa relatar a falha caso fosse ultrapassado. Não cortei referências para "passar".

## Sobre o binário diferente
O hash do binário recompilado difere do `native_t3` original (`ac0f4b…` contra `c53a33…`; o mesmo vale para `ts2`, `hb`, `kt` e `t2`). A única diferença estrutural encontrada está na seção
`.comment`: o original traz uma identificação de compilador (`13.3.0-6ubuntu2~24.04.1`) e o novo traz duas (`~24.04.2` e `~24.04.1`). O `g++` do sistema foi atualizado em 2026-12-15
(`/var/log/dpkg.log`), depois da compilação original. Mesmo com a revisão de pacote diferente do compilador, as saídas do `t3` são idênticas bit a bit (PK-3, PK-4).

## O que **não** foi verificado
1. **O Colab em si.** O ambiente aqui é Ubuntu 24.04 sobre WSL2. O notebook só pode ser provado no Colab.
2. **O comportamento dos motores `t2`, `ts2`, `hb` e `kt`** (só compilação). São as fontes originais com os includes trocados, mas isso não substitui rodar.
3. **Corridas completas** de 400–600 passos: só foram refeitos os prefixos de 212 e 30 passos.
4. **Concordância entre CPUs diferentes.** Aqui o teste foi na mesma máquina; em outra CPU o `-march=native` pode mudar os últimos bits, e o critério padrão do verificador é 1e-9 relativo.
5. **As pastas NH e AP** (incluídas pela emenda A1) não estavam na fotografia de PK-9; foram só lidas, e nenhum arquivo delas é mais novo que o registro.

## Duas observações para quem usa o pacote
* No protocolo `hbf`, as **14** entradas são cópias de entradas de NH, AP e KT cujo `output=` não tinha sido redirecionado (apontava para a pasta de saída de outro protocolo). O motor usa a pasta passada na linha
  de comando; o pacote guarda esse caminho com o marcador `@OUT_FOREIGN@` (ida e volta exata) e o materializador o redireciona para a pasta de saída de quem reproduz.
* A emenda A1 ampliou o pacote de 10 para 14 protocolos (56 → 93 braços) **antes** de qualquer pontuação, e uma conta minha (T2 tem 10 braços, não 9) foi corrigida no mesmo momento; ambas estão registradas em `PROTOCOL_PK.md`.
