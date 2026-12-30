# Protocolo ZU — o perfil zonal da ureia, com dados humanos (2026-12-08)

**Registrado antes de rodar.** Binário `native_ts2` copiado sem alteração dos protocolos SZ/DS/IL/NU/NH.

## Por que, e o que mudou na premissa

Até aqui o modelo impôs a **mesma tarefa de ureia nos 3000 hepatócitos**. Eu havia recomendado
zoná-la no sentido **periportal**, pelo quadro clássico de rato e camundongo (Häussinger). O artigo
primário mostra que isso está errado para humanos:

> "With the exception of the periportal ASS1, key urea cycle enzymes, including NAGS, CPS1, OTC and
> ASL, shifted pericentrally in humans."
> — Yakubovsky et al., *Nature* **653**:1149 (28 mai 2026), 8 doadores vivos + 8 controles adjacentes.

E o desvio é específico de humanos, testado contra javali (n=2), porco (n=3) e vaca (n=2)
justamente para descartar tamanho de lóbulo e taxa metabólica.

**O ciclo da ureia humano não tem direção única.** Por isso o perfil entra como **eixo medido**, não
como premissa minha. Perfis digitalizados da Fig. 3b (`literature_human_zonation_2026_12_08`), 8 zonas
de percentis iguais — a mesma contagem dos nossos segmentos, então o mapeamento é direto.

Peso por segmento (0 = periportal → 7 = pericentral), normalizado para média 1 no lóbulo:

| Perfil | s0 | s1 | s2 | s3 | s4 | s5 | s6 | s7 | média no anel N788 |
|---|---|---|---|---|---|---|---|---|---|
| CPS1 | 0,86 | 1,02 | 1,04 | 1,06 | 1,05 | 1,07 | 1,07 | 1,04 | **1,06** |
| NAGS | 0,62 | 0,62 | 0,97 | 1,23 | 1,39 | 1,48 | 1,94 | 2,00 | **1,49** |
| ASS1 | 0,97 | 1,14 | 1,12 | 1,01 | 0,90 | 0,79 | 0,70 | 0,67 | **0,86** |

**A questão central da tese:** o anel de indução é pericentral. Se a ureia humana também for
pericentral, ureia e exportação de serina **competem nas mesmas células**. O NAGS carrega o anel com
49% mais ureia; o ASS1, com 14% menos.

## Braços — ureia média do lóbulo FIXA, só a distribuição muda

| Braço | Perfil | U média | g | U mín–máx | Export | U média no anel |
|---|---|---|---|---|---|---|
| CPS1_on | CPS1 | 0,45 | 2,567 | 0,386–0,483 | 0,141 em 788 | 0,477 |
| NAGS_on | NAGS | 0,45 | 4,504 | 0,278–0,901 | 0,141 | 0,672 |
| ASS1_on | ASS1 | 0,45 | 2,710 | 0,302–0,514 | 0,141 | 0,386 |
| **UNIg_on** | uniforme | 0,45 | **4,504** | 0,450 | 0,141 | 0,450 |
| UNI_off | uniforme | 0,45 | 2,413 | 0,450 | **nenhuma** | 0,450 |
| NAGS_off | NAGS | 0,45 | 4,504 | 0,278–0,901 | **nenhuma** | 0,672 |
| ASS1_060 | ASS1 | 0,60 | 3,505 | 0,402–0,686 | 0,141 | 0,515 |

Controle: **U045_on do protocolo NH** (uniforme 0,45, g 2,413, mesmo anel, mesmo binário, mesma base)
— 12,754 µM, captação 49,9%.

**O confundimento que não consigo remover, e o controle para ele.** O `capacity_maps` aceita
`urea_task` por célula, mas o fator g é do lóbulo inteiro (`bound_scales`). Cada braço precisa do g
mínimo que viabilize seu hepatócito de **maior** ureia, então o NAGS roda com g 4,504 contra 2,413 do
uniforme. Separar g por zona exigiria mexer no motor, o que está fora de escopo. Por isso existe o
braço **UNIg_on**: uniforme 0,45 no g do NAGS. A diferença NAGS_on − UNIg_on isola o perfil; a
diferença UNIg_on − U045_on isola o g.

`UNI_off` é a referência casada que faltou nos protocolos NU e NH e que deixou o custo marginal
inavaliável duas vezes.

## Previsões

| | Previsão | Critério |
|---|---|---|
| ZU0 | balanço por campo ≤ 1e-9 pmol em todo braço aceito; sem reparo | coluna 6 do ledger |
| ZU1 | CPS1_on completa e fica a ≤ 5% do U045_on em serina de tecido | perfil quase plano |
| ZU2 | **NAGS_on é rejeitado**, voxel pericentral (seg 5–7) | rejection.json |
| ZU3 | ASS1_on completa **e supera** o U045_on em serina de tecido | o anel carrega menos ureia |
| ZU4 | UNIg_on completa (controle de g) | rc = 0 |
| ZU5 | **ASS1_060 completa**, onde o uniforme 0,60 foi rejeitado no NH | resgate pelo perfil |
| ZU6 | lactato por serina = 1,0 ± 0,15, com UNI_off contra U045_on | referência finalmente casada |
| ZU7 | ordem da serina de tecido: ASS1 > CPS1 ≈ uniforme > NAGS | medido |
| ZU8 | nos braços rejeitados, o conjunto limitante é {oxigênio, amônia}, como no protocolo VO | deixar-um-de-fora |
| ZU9 | nenhum arquivo protegido muda | hash |

ZU2 e ZU5 são as apostas. **Se o ASS1_060 completar, a fronteira de ureia do protocolo NH não é uma
propriedade do lóbulo, e sim da suposição de uniformidade** — e o protocolo NH precisa ser relido.
Se o NAGS_on for rejeitado, a zonação humana da ureia **restringe** a capacidade de abastecer o tumor
pericentral, o que é um resultado contra o mecanismo do artigo do Ganguly.

## O que NÃO se conclui

Que qualquer perfil seja o correto para o fluxo (são dados de **mRNA**; o artigo valida proteína só
para PCK2 e GLUT2) · que a ureia correta seja 0,45 · que o modelo esteja calibrado ou validado.
Sem reparo de estoque ou fluxo, sem relaxar ATP, sem descartar hospedeiros: rejeição é resultado.

# ADENDO A (2026-12-08, escrito DEPOIS da falha da tentativa 1, ANTES da tentativa 2)

**Fato.** Os 7 braços falharam com rc=1 e `FAIL Scale_factor` antes do passo 0. O fator g era um
`numpy.float64` e `repr()` o serializou como `np.float64(4.504...)` no atributo `lower` de
`<bound_scales>`; o motor leu `as_double()` = 0 e a verificação `need(fl>0)` falhou.

**Erro de serialização, não resultado científico.** Correção: `repr(float(g))`. Parciais preservados
em `runs_failed_scalefactor/` com nota. **Nenhuma previsão muda**; os hashes de input são
re-registrados porque os XML mudaram.
