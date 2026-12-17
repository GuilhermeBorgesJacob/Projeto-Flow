# Solver RANS 2D compressível (k-ω SST) em volumes finitos

Solver de pesquisa e estudo, escrito em **C++17 + OpenMP**, para escoamentos **2D compressíveis** (faixa de projeto: **Mach 0,3 a 0,8**) em **malhas estruturadas de 1 bloco** (topologias O, H, C e similares), com o modelo de turbulência **Menter k-ω SST-2003** de parede resolvida.

> **Status:** código de pesquisa em desenvolvimento. O núcleo numérico foi verificado em casos simples (ver [Validação e limitações](#validação-e-limitações)), mas a versão SST **ainda não foi validada** contra os casos de referência da NASA. Não use os resultados para projeto ou certificação.

A teoria completa (equações, AUSM+, volumes finitos, modelo SST, condições de contorno, integração no tempo) está em **[`docs/TEORIA.md`](docs/TEORIA.md)**. Este arquivo cobre uso, parâmetros, malhas, saídas e interpretação dos resultados.

---

## Sumário

1. [Recursos](#recursos)
2. [Início rápido](#início-rápido)
3. [Estrutura sugerida do repositório](#estrutura-sugerida-do-repositório)
4. [Como o código funciona (visão geral)](#como-o-código-funciona-visão-geral)
5. [Arquivo de parâmetros](#arquivo-de-parâmetros)
6. [Malhas](#malhas)
7. [Condições de contorno](#condições-de-contorno)
8. [Escolha das condições do escoamento livre e da turbulência](#escolha-das-condições-do-escoamento-livre-e-da-turbulência)
9. [Saídas e visualização](#saídas-e-visualização)
10. [Como interpretar os resultados](#como-interpretar-os-resultados)
11. [Diagnóstico de problemas](#diagnóstico-de-problemas)
12. [Validação e limitações](#validação-e-limitações)
13. [Roteiro de desenvolvimento](#roteiro-de-desenvolvimento)
14. [Referências](#referências)

---

## Recursos

| Área | O que o código faz |
|---|---|
| Equações | Navier–Stokes compressível 2D (médias de Favre), gás caloricamente perfeito, viscosidade de Sutherland |
| Turbulência | Menter **k-ω SST-2003**, parede resolvida (`y+ ≈ 1`), distância à parede exata (BVH) |
| Discretização espacial | Volumes finitos centrados nas células, quadriláteros, geometria exata (vetores de face, centróide) |
| Fluxo convectivo | **AUSM+** (Liou, 1996) com reconstrução **MUSCL** (limitador de van Albada) |
| Fluxo viscoso | Gradientes por **mínimos quadrados** (com *fallback* para Green–Gauss) e correção na aresta |
| Tempo | **SSP-RK3** explícito; passo **global** (transiente) ou **local** (regime permanente) |
| Robustez | Rejeição de passos não físicos com redução automática do CFL; sumidouros de turbulência implícitos; turbulência transportada em 1ª ordem (positividade) |
| Malhas | 1 bloco estruturado: tipos **O, H, C** e afins; contornos por **segmento** de cada lado; formatos Tecplot (POINT/BLOCK) e Plot3D ASCII |
| Contornos | `wall`, `symmetry`, `farfield` (invariantes de Riemann), `outflow`, `periodic`, `cut` |
| Saída | `.vts` (XML) ou `.vtk` (legado) por instante + `solucao.pvd` (série temporal) + `historico.csv` |
| Configuração | Tudo em arquivo de texto; **não é preciso recompilar** para mudar o caso |

---

## Início rápido

### 1. Compilar

```bash
g++ -O3 -march=native -fopenmp -std=c++17 rans_fv_sst.cpp -o rans_sst
```

* Requer um compilador C++17 com OpenMP (GCC ≥ 9 recomendado). No Windows, use WSL; no macOS, `brew install gcc` e compile com `g++-14` (o compilador padrão da Apple não aceita `-fopenmp`).
* **Não use `-ffast-math`**: ele invalida os testes de `NaN`/`Inf` do código.

### 2. Executar

```bash
OMP_NUM_THREADS=8 ./rans_sst parametros.txt | tee log.txt
```

(Use o número de **núcleos físicos** em `OMP_NUM_THREADS`.)

### 3. Visualizar

Abra `saidas/<caso>/solucao.pvd` no **ParaView** → *Apply* → escolha `Mach`, `Cp`, `Pressure`, etc. na caixa de cores → ▶ para animar.

### 4. Teste de sanidade antes de qualquer caso novo

Defina todos os contornos como `farfield` (mantendo o par `periodic`/`cut`, se houver) e use `test_freestream = 1`. O escoamento uniforme deve se manter até o arredondamento de máquina (desvio relativo ≲ 1e-12). Isso testa a geometria da malha, a conectividade e as condições de contorno.

---

## Estrutura sugerida do repositório

```
.
├── README.md
├── LICENSE
├── src/
│   └── rans_fv_sst.cpp          # solver (arquivo único)
├── parametros.txt               # modelo comentado de configuração
├── exemplos/                    # um .txt por caso (cilindro, aerofólio, ...)
├── malhas/                      # arquivos .grid (Tecplot) ou Plot3D
├── scripts/                     # geradores de malha e pós-processamento (Python)
└── docs/
    └── TEORIA.md                # equações e métodos numéricos
```

---

## Como o código funciona (visão geral)

O programa é um único arquivo com uma estrutura `Solver`. O fluxo de execução é:

```
main
 ├─ readParams()          lê parametros.txt (chave = valor + linhas "boundary")
 ├─ validateParams()      verifica faixas físicas e numéricas
 ├─ readGrid()            Tecplot (POINT/BLOCK) ou Plot3D; aplica mesh_scale
 ├─ buildMesh()           geometria: áreas, centróides, vetores de face, GCL, checagem de células
 ├─ setupBoundaries()     segmentos de contorno, pares periodic/cut, faces de parede, BVH de parede
 ├─ allocate()            vetores (estado, fluxos, gradientes, campos SST)
 ├─ setConstants()        escoamento livre, escalas dos resíduos, distância à parede
 └─ run()                 laço no tempo (abaixo)
```

Um **passo de tempo** (`run` → `rk3Step`) executa três estágios Runge–Kutta; em cada estágio, `computeResidual()` faz:

```
primitives()            conservativas → primitivas (rho, u, v, p, T, k, ω); verifica admissibilidade
applyBC()               preenche 2 camadas de células fantasma conforme o tipo de contorno
computeGradients()      gradientes (u, v, T, k, ω, p, ρ) por mínimos quadrados
updateSSTProperties()   F1, F2, coeficientes combinados e viscosidade turbulenta μt
fluxos nas faces i      AUSM+ (reconstrução MUSCL) + viscoso   → Fi
fluxos nas faces j      AUSM+ (reconstrução MUSCL) + viscoso   → Fj
resíduo por célula      (soma dos fluxos)/volume + fontes do SST
```

`stageUpdate()` aplica a combinação de Shu–Osher do SSP-RK3 e trata os sumidouros de `k` e `ω` de forma **ponto-implícita**. Se algum estado ficar não físico (`ρ`, energia interna, `k` ou `ω` ≤ 0, ou valores não finitos), o passo inteiro é **descartado**, o estado anterior é restaurado e o CFL é reduzido pela metade (até 12 tentativas). Nenhum valor é "consertado" silenciosamente.

---

## Arquivo de parâmetros

Formato: linhas `chave = valor`; `#` inicia comentário; linhas `boundary ...` definem os contornos. Chaves desconhecidas geram aviso.

### Malha e saída

| Chave | Padrão | Significado |
|---|---|---|
| `grid_file` | `malha.grid` | arquivo da malha |
| `grid_format` | `auto` | `auto`, `tecplot` ou `plot3d` |
| `mesh_scale` | `1.0` | fator multiplicativo das coordenadas (ex.: `0.001` se a malha está em mm) |
| `output_dir` | `saidas` | pasta de saída (criada se não existir) |
| `output_format` | `vts` | `vts` (XML, recomendado) ou `vtk` (legado ASCII) |

### Gás e escoamento livre

| Chave | Padrão | Significado |
|---|---|---|
| `gamma`, `R_gas` | `1.4`, `287.0` | razão de calores específicos; constante do gás [J/(kg·K)] |
| `mu_ref`, `T_ref`, `S_suth` | `1.7894e-5`, `288.16`, `110.0` | lei de Sutherland: μ(T) = μ_ref (T/T_ref)^1,5 (T_ref+S)/(T+S) |
| `Pr` | `0.71` | número de Prandtl laminar |
| `mach` | `0.3` | Mach do escoamento livre (**deve ser > 0**) |
| `alpha_deg` | `0.0` | ângulo de ataque [graus] |
| `p_inf`, `T_inf` | `101325.0`, `288.2` | pressão e temperatura estáticas [Pa, K] |
| `T_wall` | `-1.0` | `> 0`: parede isotérmica nessa temperatura [K]; `≤ 0`: parede adiabática |
| `p_back` | `-1.0` | `> 0`: impõe pressão estática no contorno `outflow` [Pa] |

### Turbulência

| Chave | Padrão | Significado |
|---|---|---|
| `turbulence` | `1` | `0` = laminar; `1` = k-ω SST-2003 |
| `Tu` | `1e-4` | intensidade de turbulência do escoamento livre (define `k∞ = 1,5 (Tu·U∞)²`) |
| `visc_ratio` | `1e-2` | razão μt/μ do escoamento livre (define `ω∞`) |
| `turb_order` | `1` | ordem espacial de `k` e `ω`: `1` (upwind, recomendado) ou `2` |

### Numérica

| Chave | Padrão | Significado |
|---|---|---|
| `order` | `2` | ordem do escoamento médio: `1` (robusto, difusivo) ou `2` (MUSCL) |
| `gradient` | `lsq` | `lsq` (mínimos quadrados) ou `gg` (Green–Gauss) |
| `cfl` | `0.7` | CFL do RK3 (≲ 1,0) |
| `cfl_start`, `cfl_ramp` | `0.2`, `1000` | rampa de CFL: parte de `cfl_start` e chega a `cfl` em `cfl_ramp` iterações |
| `time_mode` | `global` | `global` = transiente (passo único); `local` = passo local por célula, **só regime permanente** |

### Parada, relatório e gravação

| Chave | Padrão | Significado |
|---|---|---|
| `max_iter` | `100000` | número máximo de iterações |
| `t_end_star` | `-1` | (só `global`) para em t* = t·U∞/l_ref; `≤ 0` desliga |
| `report_every` | `500` | intervalo (iterações) das linhas de acompanhamento (**≥ 1**) |
| `write_every_time` | `0.1` | (só `global`) grava um arquivo a cada este tempo físico [s] |
| `write_every_tstar` | `0.0` | alternativa em t* |
| `write_every_iter` | `0` | alternativa por iteração (a única opção em `time_mode = local`) |
| `l_ref` | `-1` | comprimento de referência para Cd, Cl, Re e t*; `≤ 0`: extensão em x das paredes |
| `test_freestream` | `0` | `1`: ao final, imprime o desvio máximo em relação ao escoamento uniforme |

Prioridade de gravação: `write_every_time` > `write_every_tstar` > `write_every_iter`.

> ⚠️ **Atenção:** o padrão `write_every_time = 0.1` s é muito maior que o tempo físico simulado em casos típicos (passos de 1e-8 a 1e-6 s). Em `time_mode = global`, defina `write_every_time` (ou `write_every_tstar`) de acordo com o seu caso, senão só serão gravados o primeiro e o último quadro.

---

## Malhas

### Formatos aceitos

* **Tecplot ASCII**, com linha `ZONE I=<NI>, J=<NJ>` e dados em `POINT` (pares `x y`) ou `BLOCK` (todos os `x`, depois todos os `y`). O índice **I varia mais rápido**.
* **Plot3D ASCII 2D**, 1 bloco (`NI NJ`, depois `x` e `y`).

Não há suporte a malhas não estruturadas, multibloco ou com nós pendentes.

### Convenções

* Os nós formam `NI × NJ`; as células, `(NI−1) × (NJ−1)`.
* Os lados são `imin`, `imax` (i = 0 e i = máx) e `jmin`, `jmax` (j = 0 e j = máx).
* A **orientação** (direita ou esquerda) é detectada automaticamente; células com área de sinal oposto (dobradas) interrompem a execução com mensagem de erro, e células **não convexas** geram apenas um aviso.
* Em malhas fechadas (tipo O), o **último nó de cada linha repete o primeiro**.
* No terminal aparece o erro de fechamento geométrico (GCL); valores próximos de 1e-14 indicam geometria consistente.

### Exemplos por topologia

**Tipo O** (corpo no centro; `i` ao redor do corpo, `j` do corpo ao campo distante):

```
boundary imin all periodic
boundary imax all periodic
boundary jmin all wall
boundary jmax all farfield
```

**Tipo C** (aerofólio; `i` percorre esteira inferior → corpo → esteira superior; os dois trechos de esteira se encontram no corte):

```
boundary jmin 0:39   cut        # esteira inferior (40 células)
boundary jmin 40:159 wall       # corpo
boundary jmin 160:end cut       # esteira superior (mesmo tamanho do 1º cut)
boundary jmax all farfield
boundary imin all outflow
boundary imax all outflow
```

**Tipo H** (canal, placa plana, lombada):

```
boundary imin all farfield
boundary imax all farfield
boundary jmin all wall          # ou symmetry (escorregamento)
boundary jmax all symmetry
```

### Regras dos segmentos

* Sintaxe: `boundary <lado> <faixa> <tipo>`; `faixa` é `all` ou `a:b` (células ao longo do lado, base 0; `end` = última).
* **Cada célula de cada lado deve ser coberta exatamente uma vez.**
* `periodic`: liga `imin↔imax` (ou `jmin↔jmax`) com mesma numeração e mesmo tamanho.
* `cut`: o 1º segmento `cut` de um lado é ligado ao 2º, em ordem **invertida** (célula `a+k` ↔ `b−k`).

### Requisito de malha para o SST de parede resolvida

O modelo integra até a parede, **sem função de parede**. Isso exige `y+ ≈ 1` na primeira célula. Estimativa:

```
Re_L = ρ∞ U∞ L / μ∞
Cf  ≈ 0,058 Re_L^(-0,2)
u_τ ≈ U∞ sqrt(Cf/2)
y1  = y+ μ∞ / (ρ∞ u_τ)         (use y+ = 1)
```

Exemplo: ar a Mach 0,3 (U∞ ≈ 102 m/s) e L = 2 m (Re_L ≈ 1,4·10⁷): u_τ ≈ 3,4 m/s e **y1 ≈ 4·10⁻⁶ m** para y+ = 1. Use razão de crescimento ≲ 1,2 na camada limite. O código **imprime o y+ mínimo/médio/máximo** a cada relatório.

> Uma malha com `y+ ≈ 30–50` (de funções de parede) **não** é adequada a este modelo.

---

## Condições de contorno

| Tipo | Comportamento |
|---|---|
| `wall` | Não-deslizamento; `k = 0`; `ω_w = 60 ν_w / (β₁ y₁²)`. Isotérmica (`T_wall > 0`) ou adiabática. Fluxo de parede calculado a partir de `τ_w = μ u_t / y₁` |
| `symmetry` | Parede de escorregamento: reflete a componente normal da velocidade |
| `farfield` | Não reflexivo: invariantes de Riemann (entrada/saída, subsônica/supersônica) |
| `outflow` | Extrapolação de ordem zero; `p_back > 0` impõe a pressão estática |
| `periodic` | Copia as duas camadas de células do contorno oposto |
| `cut` | Copia as duas camadas do segmento pareado (corte de esteira de malha C) |

Detalhes e fórmulas em [`docs/TEORIA.md`](docs/TEORIA.md#8-condições-de-contorno).

---

## Escolha das condições do escoamento livre e da turbulência

* **Escoamento:** `mach`, `p_inf`, `T_inf` e o tamanho da malha determinam o número de Reynolds `Re_L = ρ∞ U∞ L / μ(T∞)`. O solver imprime `Re/m` e `Re_ref` na partida.
* **Turbulência livre** (SST-2003): a prática recomendada pela NASA (Turbulence Modeling Resource) é `ω∞ ≈ 1 a 10 · U∞/L` e `μt/μ∞ ≈ 1e-5 a 1e-2`. No código:
  * `k∞ = 1,5 (Tu · U∞)²`
  * `ω∞ = ρ∞ k∞ / (visc_ratio · μ∞)`
  * O programa emite **avisos** se `visc_ratio`, `k∞` ou `ω∞ L/U∞` caírem fora das faixas de referência. Ajuste `Tu` e `visc_ratio` até os avisos desaparecerem.
* **Mach baixo:** o AUSM+ não é preciso abaixo de Mach ≈ 0,2 e o passo explícito fica limitado pela velocidade do som. Para velocidades baixas, prefira aumentar o Mach mantendo o número de Reynolds (por exemplo, reduzindo o tamanho do corpo).

---

## Saídas e visualização

Em `output_dir/`:

| Arquivo | Conteúdo |
|---|---|
| `campo_00000.vts`, `campo_00001.vts`, … | um arquivo por instante gravado (campos nas células **e** nos nós) |
| `campo_final.vts` | estado final (apenas em `time_mode = local`) |
| `solucao.pvd` | índice da série (tempo → arquivo); abra este arquivo no ParaView |
| `historico.csv` | `it, t, tstar, dt, cfl_scale, Cd, Cl, res_*, y+min, y+med, y+max, Mach_max` |
| `falha.vts` | gravado só se o cálculo for interrompido por estado não físico persistente |

Campos gravados: `Pressure`, `Density`, `Temperature`, `Velocity`, `Mach`, `TKE`, `Omega`, `MutOverMu`, `SST_F1`, `SST_F2`, `WallDistance`, `Vorticity`, `Schlieren` (|∇ρ|/ρ) e `Cp = (p − p∞)/(½ρ∞U∞²)`.

### `.vts` × `.vtk` × `.pvd`

* **`.vts`** é o formato XML atual do VTK, com verificação de erros de leitura (recomendado).
* **`.vtk`** é o formato legado: simples, mas o leitor para silenciosamente no primeiro `nan`, mostrando só parte dos campos. O solver **nunca grava `nan`/`inf`** (substitui por zero na saída).
* **`.pvd`** é só um índice de texto "tempo → arquivo"; não guarda dados.

### ParaView, passo a passo

1. *File → Open* → `saidas/<caso>/solucao.pvd` → *Apply*.
2. Na barra de cores, selecione o campo (`Mach`, `Cp`…). Use *Rescale to Custom Range* para fixar a escala.
3. Linhas de corrente: filtro **Stream Tracer** (campo `Velocity`, tipo *Line*, linha atravessando a malha à frente do corpo).
4. Cp na parede: filtro **Plot Over Line** ao longo do corpo, ou **Extract Block/Edges** nas linhas `j = 0`.
5. Vídeo: *File → Save Animation*.

---

## Como interpretar os resultados

### 1. Linha de acompanhamento

```
it=6000 t*=0.000 dt=... cflx=1.0 res=r1,r2,r3,r4,r5,r6  Cd=... Cl=...  y+=min/med/max  Mmax=...  clipsTurb=... backoffs=...
```

* **`res`**: resíduos adimensionais (ρ, ρu, ρv, ρE, ρk, ρω), `rms(dU/dt)·t_ref/escala`, com escalas **fixas** e `t_ref = h_min/(U+c)`. Em regime permanente esperam-se quedas de 3 a 4 ordens de grandeza (ou mais); um platô indica oscilação física, limite-ciclo numérico ou malha inadequada.
* **`Cd`, `Cl`**: calculados no estado **final** do passo (`evalWalls`), por unidade de envergadura, normalizados por `½ρ∞U∞² · l_ref`. Só valem quando estabilizam.
* **`y+`** (mín/méd/máx): para o SST de parede resolvida o alvo é **y+ ≲ 1** em toda a parede; valores ≫ 5 indicam que a malha não resolve a subcamada viscosa.
* **`Mmax`**: Mach máximo do domínio; valores supersônicos súbitos no início costumam ser transitórios do arranque impulsivo.
* **`clipsTurb`**: quantas vezes `k` ou `ω` foram elevados ao piso numérico (deve ser ~0). **`backoffs`**: quantas vezes um passo foi descartado (deve ser pequeno).
* Em `time_mode = local`, **`t*` fica em zero** (o tempo local não é físico).

### 2. Campo de Mach com linhas de corrente

* **Mach ≈ M∞** longe do corpo (verifique no contorno externo).
* **Mach ≈ 0** na ponta do corpo que o escoamento atinge primeiro (**ponto de estagnação**) e dentro da **esteira**.
* **Aceleração** (Mach > M∞) sobre superfícies convexas (dorso, ombros).
* **Descolamento**: onde as linhas de corrente deixam de acompanhar a parede e surge uma **região de recirculação** (linhas fechadas, vórtice) atrás do corpo.
* Atenção: as linhas de corrente do gráfico são interpoladas numa grade regular grossa; **não representam a camada limite**. Use o ParaView (Stream Tracer) para examinar a vizinhança da parede.

### 3. Coeficiente de pressão `Cp`

`Cp = (p − p∞)/q∞`, com `q∞ = ½ρ∞U∞²`. **Uma unidade de Cp equivale a q∞ em pascal** (por exemplo, 6384 Pa a Mach 0,3 ao nível do mar).

* `Cp ≈ +1` (ligeiramente maior em escoamento compressível): **estagnação**.
* `Cp < 0`: sucção. Picos negativos junto à parede ocorrem onde o escoamento acelera (ombros, topo da cabeça).
* **Núcleo de vórtice** na esteira: região isolada de `Cp` muito negativo.
* **Arrasto de pressão** = diferença entre a alta pressão à frente (`Cp > 0`) e a sucção atrás (`Cp < 0` na base). Em corpos rombudos domina o arrasto total.
* Escalas de cor com limites fixos **saturam**: valores além do limite aparecem com a mesma cor. Consulte os extremos reais antes de concluir.

### 4. Campos específicos do SST

* **`MutOverMu`** (μt/μ): mostra onde a turbulência é modelada; deve ser pequeno no escoamento livre (`≈ visc_ratio`) e grande na esteira e na camada limite turbulenta. Valores próximos de `1e5` indicam que o limitador foi atingido.
* **`SST_F1`**: `≈ 1` perto da parede (modelo k-ω) e `≈ 0` longe dela (k-ε transformado). A transição deve ocorrer dentro da camada limite.
* **`WallDistance`**: distância exata à parede mais próxima; use para conferir a camada de células junto à parede.
* **`Vorticity`** (ωz): destaca camadas cisalhantes e vórtices; **`Schlieren`**: realça gradientes de densidade (choques).

### 5. Exemplo ilustrativo

Os números abaixo vêm de um caso **ilustrativo e ainda não convergido** (silhueta 2D de uma vaca, Mach 0,3, versão anterior do solver com k-ε e função de parede), apenas para mostrar como ler as figuras:

| Observação | Valor | Leitura |
|---|---|---|
| Mach no contorno externo | 0,300 | condição de escoamento livre corretamente recuperada |
| Cp máximo na parede | ≈ 1,25 | estagnação na face frontal (peito) |
| Cp mínimo na parede | ≈ −2,5 | pico de sucção sobre o topo da cabeça |
| Cp médio frontal / traseiro | ≈ 0,3 / ≈ −1,45 | grande sucção na base: arrasto de pressão dominante |
| Cp mínimo no campo | ≈ −2,7 | núcleo de um vórtice grande na esteira |
| Nós com Cp < −1,5 (escala saturada) | 12,6 % | parte da região de sucção aparece sem gradação nas figuras |

Esse caso ainda oscilava em Cd e Cl, então a esteira assimétrica é compatível com um escoamento **em evolução**, não com uma solução permanente.

### Cuidados gerais

* Cada figura é um **instantâneo**; em `time_mode = local` ele é um estado de pseudo-tempo, não um instante físico.
* Os campos **nos nós** (`PointData`) são médias dos valores das células vizinhas; os **valores nas células** (`CellData`) são os exatos do solver. Máximos e mínimos nos nós são levemente suavizados.
* Não conclua nada quantitativo sem estudo de independência de malha, convergência de Cd/Cl e comparação com dados de referência.

---

## Diagnóstico de problemas

| Sintoma | Causas prováveis | O que fazer |
|---|---|---|
| `FALHA: estado nao-fisico persistente` (grava `falha.vts`) | CFL alto, malha ruim, contorno mal definido | reduza `cfl`; teste com `order = 1`; confira orientação e faixas `boundary`; abra `falha.vts` e procure células vizinhas de `k`/`ω` negativos |
| Erro de malha ("dobradas") | células com área de sinal oposto | corrija/regenere a malha; verifique a ordem dos pontos |
| `AVISO: células não-convexas` | quadriláteros muito enviesados | tolerável em poucas células; evite em camadas junto à parede |
| `y+` muito acima de 1 | primeira célula grossa para SST resolvido | refaça a malha (veja a seção de malhas) |
| Só 2 quadros gravados | `write_every_time` grande demais | ajuste o intervalo ao tempo físico simulado, ou use `write_every_iter` |
| Resíduos em platô, Cd/Cl oscilando | escoamento instacionário ou caso não convergido | rode mais iterações; em corpos rombudos considere `time_mode = global` |
| Teste de escoamento uniforme com desvio > 1e-10 | erro de malha/contorno (par periodic/cut incompatível) | confira faixas e a coincidência geométrica dos pares |

---

## Validação e limitações

### O que foi verificado

* **Escoamento uniforme** preservado até ~1e-15 em malhas O, H e C (conectividade, métricas e LSQ corretos), inclusive numa malha com células de ângulo mínimo ≈ 3,5° e razão de aspecto ≈ 400.
* **Núcleo laminar** (herdado da versão anterior, mesmos fluxos AUSM+/MUSCL/viscoso): cilindro a Re = 40, Mach 0,3: `Cd ≈ 1,60`, bolha de recirculação `L/D ≈ 2,20`, separação a ≈ 53,6° do ponto de estagnação traseiro (compatíveis com a literatura, em torno de 1,5–1,6; 2,1–2,4; 53°–56°).
* **AUSM+**: contato estacionário preservado exatamente (fluxo de massa nulo) e fluxo *upwind* exato em escoamento supersônico.

### O que **não** foi verificado

* O **modelo SST** desta versão **não foi validado**. Faltam os casos de referência da NASA TMR (placa plana de gradiente de pressão nulo, aerofólio NACA 0012, lombada em canal, etc.) e estudos de independência de malha.
* A resolução com `y+ ≈ 1` em malhas realistas com integração **explícita** é muito cara; o desempenho em malhas grandes e a escalabilidade OpenMP não foram medidos.

### Limitações conhecidas

* **Física:** 2D; sem transição laminar-turbulenta; sem correções de compressibilidade, curvatura/rotação ou *sustaining terms*; a energia cinética turbulenta **não entra** na energia total (e há a parcela `−2/3 ρ k` apenas nas tensões), o que é razoável para Mach moderado e `k` pequeno, mas não é um fechamento energético completo.
* **Numérica:** AUSM+ impreciso abaixo de Mach ≈ 0,2; MUSCL aplicado nos índices da malha (perde precisão em malhas muito esticadas ou distorcidas); `k` e `ω` em 1ª ordem por padrão; tratamento dos sumidouros em cada estágio é uma aproximação de 1ª ordem no acoplamento.
* **Malhas:** apenas 1 bloco estruturado; o pareamento `periodic`/`cut` assume correspondência por translação.
* **Uso:** sem *restart*; a lista de resíduos não substitui um critério de convergência baseado em forças.

---

## Roteiro de desenvolvimento

1. Validar contra a NASA TMR (placa plana, NACA 0012, bump) e fazer estudo de malha.
2. Passo de tempo **implícito** (LU-SGS ou Newton–Krylov) para malhas com `y+ ≈ 1`.
3. Incluir `ρk` na energia total e a difusão turbulenta de `k` no fluxo de energia.
4. AUSM+-up (todas as velocidades) e/ou pré-condicionamento de baixo Mach.
5. Transição (γ-Reθ), correções de curvatura (SST-RC) e termos de sustentação (SST-sust).
6. Reinício (*restart*), contorno de saída não reflexivo e suporte a multibloco.
7. Testes automatizados (Sod, contato estacionário, solução manufaturada) e integração contínua.

---

## Referências

* Liou, M.-S. (1996). *A Sequel to AUSM: AUSM+*. Journal of Computational Physics, 129, 364–382.
* Liou, M.-S.; Steffen, C. J. (1993). *A New Flux Splitting Scheme*. Journal of Computational Physics, 107, 23–39.
* Menter, F. R. (1994). *Two-equation eddy-viscosity turbulence models for engineering applications*. AIAA Journal, 32(8), 1598–1605.
* Menter, F. R.; Kuntz, M.; Langtry, R. (2003). *Ten years of industrial experience with the SST turbulence model*. Turbulence, Heat and Mass Transfer 4.
* NASA Langley Research Center, *Turbulence Modeling Resource* — SST-2003: <https://turbmodels.larc.nasa.gov/sst.html>
* van Albada, G. D.; van Leer, B.; Roberts, W. W. (1982). *A comparative study of computational methods in cosmic gas dynamics*. Astronomy & Astrophysics, 108, 76–84.
* Shu, C.-W.; Osher, S. (1988). *Efficient implementation of essentially non-oscillatory shock-capturing schemes*. Journal of Computational Physics, 77, 439–471.
* Gottlieb, S.; Shu, C.-W. (1998). *Total variation diminishing Runge–Kutta schemes*. Mathematics of Computation, 67, 73–85.
* Wilcox, D. C. (2006). *Turbulence Modeling for CFD*, 3ª ed. DCW Industries.
* Blazek, J. (2015). *Computational Fluid Dynamics: Principles and Applications*, 3ª ed. Elsevier.
* Toro, E. F. (2009). *Riemann Solvers and Numerical Methods for Fluid Dynamics*, 3ª ed. Springer.

---

## Licença

Defina a licença do projeto (por exemplo MIT ou BSD-3) em um arquivo `LICENSE`.
