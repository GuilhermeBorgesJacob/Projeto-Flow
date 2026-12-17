# Fundamentação técnica

Este documento descreve **o que o solver resolve e como**: as equações, o modelo de turbulência k-ω SST-2003, o método dos volumes finitos, o esquema convectivo AUSM+, a reconstrução MUSCL, os fluxos viscosos, as condições de contorno e a integração no tempo. O uso do programa está em [`../Readme(1).md`](../Readme(1).md).

## Sumário

1. [Escopo e hipóteses](#1-escopo-e-hipóteses)
2. [Equações governantes](#2-equações-governantes)
3. [Modelo de turbulência k-ω SST-2003](#3-modelo-de-turbulência-k-ω-sst-2003)
4. [Método dos volumes finitos](#4-método-dos-volumes-finitos)
5. [Fluxo convectivo: AUSM+](#5-fluxo-convectivo-ausm)
6. [Reconstrução MUSCL](#6-reconstrução-muscl)
7. [Gradientes e fluxos viscosos](#7-gradientes-e-fluxos-viscosos)
8. [Condições de contorno](#8-condições-de-contorno)
9. [Integração no tempo](#9-integração-no-tempo)
10. [Robustez, diagnósticos e forças](#10-robustez-diagnósticos-e-forças)
11. [Mapa teoria → código](#11-mapa-teoria--código)
12. [Limitações e extensões naturais](#12-limitações-e-extensões-naturais)
13. [Referências](#13-referências)

---

## 1. Escopo e hipóteses

* Escoamento **2D**, **compressível**, **viscoso**, turbulento, **gás caloricamente perfeito** (γ constante).
* Turbulência modelada por **médias de Favre** (RANS) com a hipótese de **Boussinesq** (viscosidade turbulenta isotrópica).
* Malhas **estruturadas** de **um bloco**, de quadriláteros arbitrários (curvilíneas).
* Faixa de projeto: **Mach 0,3 a 0,8**. Abaixo de Mach ≈ 0,2 o esquema convectivo perde precisão (seção 5.5).

Notação: ρ densidade, **u** = (u, v) velocidade média, p pressão, T temperatura, e energia interna específica, μ viscosidade molecular, μₜ viscosidade turbulenta, k energia cinética turbulenta, ω taxa específica de dissipação. Variáveis sem til são médias de Favre.

---

## 2. Equações governantes

### 2.1 Estado termodinâmico

$$p=\rho R T,\qquad e=c_vT,\qquad c_v=\frac{R}{\gamma-1},\qquad c_p=\gamma c_v,\qquad E=e+\tfrac12|\mathbf u|^2 .$$

Viscosidade molecular (lei de Sutherland):

$$\mu(T)=\mu_{\mathrm{ref}}\left(\frac{T}{T_{\mathrm{ref}}}\right)^{3/2}\frac{T_{\mathrm{ref}}+S}{T+S}.$$

### 2.2 Tensões e fluxo de calor (Boussinesq)

$$\tau_{ij}=(\mu+\mu_t)\left(\frac{\partial u_i}{\partial x_j}+\frac{\partial u_j}{\partial x_i}-\frac23\,\delta_{ij}\,\nabla\!\cdot\mathbf u\right)-\frac23\,\rho k\,\delta_{ij},$$

$$q_i=-c_p\left(\frac{\mu}{Pr}+\frac{\mu_t}{Pr_t}\right)\frac{\partial T}{\partial x_i},\qquad Pr=0{,}71,\quad Pr_t=0{,}9 .$$

O termo $-\tfrac23\rho k\delta_{ij}$ é a parte isotrópica do tensor de Reynolds; equivale a somar $\tfrac23\rho k$ à pressão.

### 2.3 Forma conservativa

Com $\mathbf U=[\rho,\ \rho u,\ \rho v,\ \rho E,\ \rho k,\ \rho\omega]^{T}$:

$$\frac{\partial\mathbf U}{\partial t}+\frac{\partial\mathbf E}{\partial x}+\frac{\partial\mathbf F}{\partial y}=\mathbf S,$$

$$\mathbf E=\begin{bmatrix}\rho u\\ \rho u^2+p-\tau_{xx}\\ \rho uv-\tau_{xy}\\ (\rho E+p)u-u\tau_{xx}-v\tau_{xy}+q_x\\ \rho u k-(\mu+\sigma_k\mu_t)\,\partial_x k\\ \rho u\omega-(\mu+\sigma_\omega\mu_t)\,\partial_x\omega\end{bmatrix},\qquad
\mathbf F=\begin{bmatrix}\rho v\\ \rho uv-\tau_{xy}\\ \rho v^2+p-\tau_{yy}\\ (\rho E+p)v-u\tau_{xy}-v\tau_{yy}+q_y\\ \rho v k-(\mu+\sigma_k\mu_t)\,\partial_y k\\ \rho v\omega-(\mu+\sigma_\omega\mu_t)\,\partial_y\omega\end{bmatrix},$$

$$\mathbf S=\begin{bmatrix}0\\0\\0\\0\\ P_k-\beta^*\rho k\omega\\ \dfrac{\gamma\rho}{\mu_t}P_k-\beta\rho\omega^2+CD_{k\omega}\end{bmatrix}.$$

> **Nota sobre a energia.** Nesta versão, $\rho k$ **não** é somado à energia total $E$ e a difusão de $k$ não entra no fluxo de energia (aproximação de Mach moderado, em que $k\ll c_pT$). A parcela $-\tfrac23\rho k$ está nas tensões, portanto aparece no momento e no trabalho viscoso. Uma formulação totalmente consistente incluiria $\rho k$ em $E$ (ver seção 12).

---

## 3. Modelo de turbulência k-ω SST-2003

O SST (*Shear Stress Transport*) de Menter combina o **k-ω** de Wilcox (excelente junto à parede, integra até a subcamada viscosa) com um **k-ε** reescrito em ω (insensível à turbulência do escoamento livre), por meio de uma função de mistura $F_1$. Além disso, limita a viscosidade turbulenta para modelar o efeito do transporte da tensão cisalhante em gradientes adversos de pressão. A implementação segue a versão **SST-2003** da NASA (*Turbulence Modeling Resource*).

### 3.1 Equações

$$\frac{\partial(\rho k)}{\partial t}+\nabla\!\cdot(\rho\mathbf u k)=P_k-\beta^*\rho k\omega+\nabla\!\cdot\big[(\mu+\sigma_k\mu_t)\nabla k\big],$$

$$\frac{\partial(\rho \omega)}{\partial t}+\nabla\!\cdot(\rho\mathbf u \omega)=\frac{\gamma\rho}{\mu_t}P_k-\beta\rho\omega^2+\nabla\!\cdot\big[(\mu+\sigma_\omega\mu_t)\nabla \omega\big]+CD_{k\omega},$$

com a **difusão cruzada**

$$CD_{k\omega}=2(1-F_1)\,\rho\,\sigma_{\omega 2}\,\frac{\nabla k\cdot\nabla\omega}{\omega}.$$

### 3.2 Viscosidade turbulenta

$$\mu_t=\frac{\rho\,a_1\,k}{\max(a_1\omega,\ S\,F_2)},\qquad S=\sqrt{2S_{ij}S_{ij}},\qquad S_{ij}=\tfrac12\Big(\frac{\partial u_i}{\partial x_j}+\frac{\partial u_j}{\partial x_i}\Big).$$

O código limita $\mu_t\le 10^5\mu$.

### 3.3 Produção e limitador

$$P_k=\mu_t\Big(2S_{ij}S_{ij}-\tfrac23(\nabla\!\cdot\mathbf u)^2\Big)-\tfrac23\rho k\,\nabla\!\cdot\mathbf u,\qquad P_k\leftarrow\min\big(P_k,\ 10\,\beta^*\rho k\omega\big).$$

O limitador evita o acúmulo anômalo de turbulência em pontos de estagnação. A produção exata é preservada (inclusive valores negativos em dilatações fortes).

### 3.4 Funções de mistura

Com $d$ a distância à parede mais próxima e $\nu=\mu/\rho$:

$$CD_{k\omega}^{\ast}=\max\!\Big(2\rho\sigma_{\omega2}\frac{\nabla k\cdot\nabla\omega}{\omega},\ 10^{-10}\Big),$$

$$\arg_1=\min\!\left[\max\!\Big(\frac{\sqrt{k}}{\beta^*\omega d},\ \frac{500\nu}{d^2\omega}\Big),\ \frac{4\rho\sigma_{\omega2}k}{CD_{k\omega}^{\ast}d^2}\right],\qquad F_1=\tanh\!\big(\arg_1^4\big),$$

$$\arg_2=\max\!\Big(\frac{2\sqrt{k}}{\beta^*\omega d},\ \frac{500\nu}{d^2\omega}\Big),\qquad F_2=\tanh\!\big(\arg_2^2\big).$$

Cada coeficiente é combinado como $\phi=F_1\phi_1+(1-F_1)\phi_2$, onde o índice 1 é o conjunto "interno" (k-ω) e o 2, o "externo" (k-ε).

### 3.5 Constantes

| Constante | Valor | | Constante | Valor |
|---|---|---|---|---|
| $\beta^*$ | 0,09 | | $\sigma_{k1}$ | 0,85 |
| $a_1$ | 0,31 | | $\sigma_{k2}$ | 1,0 |
| $\beta_1$ | 0,075 | | $\sigma_{\omega1}$ | 0,5 |
| $\beta_2$ | 0,0828 | | $\sigma_{\omega2}$ | 0,856 |
| $\gamma_1$ | 5/9 | | $\gamma_2$ | 0,44 |

### 3.6 Escoamento livre

$$k_\infty=\tfrac32\,(Tu\,U_\infty)^2,\qquad \omega_\infty=\frac{\rho_\infty k_\infty}{(\mu_t/\mu)_\infty\,\mu_\infty}.$$

A NASA recomenda $\omega_\infty\approx1$–$10\,U_\infty/L$ e $(\mu_t/\mu)_\infty\approx10^{-5}$–$10^{-2}$. O programa emite avisos fora dessas faixas.

### 3.6.1 Parede (parede resolvida)

* $k_w=0$.
* $\omega_w=\dfrac{60\,\nu_w}{\beta_1\,y_1^2}$, onde $y_1$ é a distância do centro da primeira célula à parede (valor assintótico $6\nu/(\beta_1y^2)$ multiplicado por 10, como na referência da NASA).
* **Requer $y^+\approx1$.** Não há função de parede.

### 3.7 Distância à parede

$d$ é a distância **euclidiana exata** de cada centro de célula ao segmento de parede mais próximo. Para evitar custo $O(N_{\text{células}}N_{\text{faces}})$, os segmentos são organizados em uma **árvore de volumes limitantes (BVH)** com consulta por ramo e poda; o custo cai para aproximadamente $O(N\log M)$ e é pago uma única vez.

---

## 4. Método dos volumes finitos

### 4.1 Ideia

Integra-se a lei de conservação sobre cada **volume de controle** $\Omega_c$ e aplica-se o teorema da divergência:

$$\frac{d}{dt}\int_{\Omega_c}\mathbf U\,dV+\oint_{\partial\Omega_c}\big(\mathbf E,\mathbf F\big)\cdot\mathbf n\,dS=\int_{\Omega_c}\mathbf S\,dV .$$

Em cada célula, com o valor médio $\mathbf U_c$ e quatro faces (malha estruturada):

$$\frac{d\mathbf U_c}{dt}=\mathbf L_c=\frac{1}{V_c}\Big(\mathbf F_{i}-\mathbf F_{i+1}+\mathbf G_{j}-\mathbf G_{j+1}\Big)+\mathbf S_c,$$

em que $\mathbf F_i=(\mathbf E,\mathbf F)\cdot\mathbf S_f$ é o **fluxo numérico** através da face $f$ com vetor de área $\mathbf S_f=A_f\mathbf n_f$ (orientado no sentido crescente do índice).

**Por que volumes finitos?** A forma integral garante a **conservação discreta**: o fluxo que sai de uma célula entra exatamente na vizinha (a mesma face é usada pelas duas). Isso permite capturar choques corretamente e vale para **qualquer malha** (curvilínea, esticada, enviesada), sem transformação de coordenadas.

### 4.2 Geometria

Para a célula com nós $P_0\ldots P_3$ (ordem $(i,j)$, $(i{+}1,j)$, $(i{+}1,j{+}1)$, $(i,j{+}1)$):

* **Área** (fórmula das diagonais): $A=\tfrac12\big[(x_2-x_0)(y_3-y_1)-(x_3-x_1)(y_2-y_0)\big]$; o volume por unidade de envergadura é $|A|$.
* **Centróide**: divide-se o quadrilátero em dois triângulos $(P_0P_1P_2)$ e $(P_0P_2P_3)$ e pondera-se pelas áreas: $\mathbf x_c=(A_1\mathbf x_{c,1}+A_2\mathbf x_{c,2})/(A_1+A_2)$. (Não é a média dos vértices.)
* **Vetores de face**: para a aresta entre nós de uma face $i$, com $\Delta x,\Delta y$ a diferença das coordenadas dos nós extremos: $\mathbf S_i=\sigma(\Delta y,\,-\Delta x)$; para face $j$: $\mathbf S_j=\sigma(-\Delta y,\,\Delta x)$. O fator $\sigma=\pm1$ (sinal da área total) faz com que todos os vetores apontem no sentido **crescente do índice**, de modo que **malhas de orientação direita ou esquerda** funcionam sem intervenção.
* **Lei de conservação geométrica (GCL):** como cada nó é compartilhado entre células vizinhas, $\sum_f\mathbf S_f=0$ em cada célula com precisão de máquina. Isso garante que um **escoamento uniforme seja preservado** exatamente. O programa mostra o maior erro de fechamento na partida.
* **Checagens**: células com área de sinal oposto ao da malha (dobradas) interrompem a execução; células **não convexas** (algum canto de sinal oposto) geram aviso.

### 4.3 Células fantasma

São usadas **2 camadas** de células fantasma em cada lado, necessárias para a reconstrução MUSCL de 2ª ordem (4 células por face). Os valores nas fantasmas são definidos pelas condições de contorno (seção 8). Os **centros** das fantasmas são obtidos por reflexão do centro da célula interior em relação à **reta da face** (e, nos pares `periodic`/`cut`, pelo centro da célula parceira acrescido da diferença entre as faces).

---

## 5. Fluxo convectivo: AUSM+

### 5.1 Contexto

O fluxo convectivo precisa de um **fluxo numérico** na face a partir de dois estados (esquerdo L e direito R). As famílias clássicas:

* **FVS** (*Flux Vector Splitting*: Steger–Warming, van Leer): separam o fluxo em partes que se propagam em cada sentido. Robustas, mas **difusivas** em camadas limite e contatos.
* **FDS** (*Flux Difference Splitting*: Roe): resolvem (aproximadamente) o problema de Riemann. Precisas, mas exigem correções (*entropy fix*) e podem falhar (carbuncle).
* **AUSM** (*Advection Upstream Splitting Method*, Liou & Steffen, 1993): separa o fluxo em **parte convectiva** (transportada com o Mach da interface) e **parte de pressão**, tratadas separadamente. É simples, econômico, preserva bem contatos e camadas limite, e captura choques.

O **AUSM+** (Liou, 1996) melhora o AUSM com polinômios de ordem superior para a separação do Mach e da pressão, e com uma velocidade do som de interface consistente.

### 5.2 Definição

Seja $u_n=\mathbf u\cdot\mathbf n$ a velocidade normal à face, $H=\frac{\gamma}{\gamma-1}\frac p\rho+\tfrac12|\mathbf u|^2$ a entalpia total do escoamento médio e $a^{*2}=\frac{2(\gamma-1)}{\gamma+1}H$ a velocidade crítica do som (em cada lado).

**Velocidade do som na interface** (versão reduzida):

$$\tilde a_L=\frac{a_L^{*2}}{\max(a_L^*,\,u_{n,L})},\qquad \tilde a_R=\frac{a_R^{*2}}{\max(a_R^*,\,-u_{n,R})},\qquad a_{1/2}=\min(\tilde a_L,\tilde a_R).$$

**Números de Mach nos lados:** $M_L=u_{n,L}/a_{1/2}$, $M_R=u_{n,R}/a_{1/2}$.

**Polinômios de separação:**

$$\mathcal M^{\pm}_{(1)}=\tfrac12(M\pm|M|),\qquad \mathcal M^{\pm}_{(2)}=\pm\tfrac14(M\pm1)^2,$$

$$\mathcal M^{\pm}_{(4)}=\begin{cases}\mathcal M^{\pm}_{(1)}, & |M|\ge1\\[2pt] \mathcal M^{\pm}_{(2)}\big(1\mp16\beta\,\mathcal M^{\mp}_{(2)}\big), & |M|<1\end{cases}\qquad\beta=\tfrac18,$$

$$\mathcal P^{\pm}_{(5)}=\begin{cases}\tfrac12\big(1\pm\mathrm{sgn}(M)\big), & |M|\ge1\\[2pt] \mathcal M^{\pm}_{(2)}\big[(\pm2-M)\mp16\alpha\,M\,\mathcal M^{\mp}_{(2)}\big], & |M|<1\end{cases}\qquad\alpha=\tfrac{3}{16}.$$

**Mach e pressão da interface:**

$$M_{1/2}=\mathcal M^{+}_{(4)}(M_L)+\mathcal M^{-}_{(4)}(M_R),\qquad p_{1/2}=\mathcal P^{+}_{(5)}(M_L)\,p_L+\mathcal P^{-}_{(5)}(M_R)\,p_R.$$

**Fluxo de massa** (a densidade é tomada a **montante**, segundo o sinal de $M_{1/2}$):

$$\dot m_{1/2}=a_{1/2}\,M_{1/2}\times\begin{cases}\rho_L,& M_{1/2}>0\\ \rho_R,& M_{1/2}\le0\end{cases}$$

**Fluxo numérico** com $\Phi=(1,\,u,\,v,\,H+k,\,k,\,\omega)$, avaliado no estado a montante de $\dot m$ (L se $\dot m\ge0$, R caso contrário):

$$\mathbf F_{c}=A\Big[\dot m_{1/2}\,\Phi+p_{1/2}\,(0,\,n_x,\,n_y,\,0,\,0,\,0)^{T}\Big]$$

(na implementação atual, a componente de energia usa $H$ sem $k$, conforme a nota da seção 2.3).

### 5.3 Propriedades

* **Contato estacionário exato.** Se $u=0$ e $p$ é uniforme mas $\rho$ salta, então $M_L=M_R=0$ ⇒ $M_{1/2}=0$ ⇒ $\dot m=0$ e o fluxo vale $p\,\mathbf n$: nenhuma massa ou energia atravessa o contato. (Uma forma "soma das contribuições", $\dot m=a\,[\mathcal M^+\rho_L+\mathcal M^-\rho_R]$, **não** tem essa propriedade: gera fluxo espúrio.)
* **Upwind exato em escoamento supersônico**: para $M_L,M_R\ge1$, o fluxo reduz-se ao fluxo físico do estado esquerdo (e simetricamente para $\le-1$).
* **Consistência**: se $L=R$, o fluxo é o físico.
* Sem *entropy fix*, sem autovetores, custo baixo.

### 5.4 Pressão e velocidade de som críticas

A velocidade crítica $a^*$ depende só da entalpia total e **não** muda através de choques, o que torna $a_{1/2}$ bem comportada. A forma "reduzida" garante um tratamento *upwind* correto em regimes supersônicos locais (por exemplo, o bolsão supersônico sobre o dorso de um aerofólio).

### 5.5 Limitação em baixo Mach

A dissipação numérica do AUSM+ escala com a **velocidade do som**, não com a velocidade do escoamento. Em Mach $\lesssim0{,}2$ ela domina a física e as pressões ficam ruidosas. A versão **AUSM+-up** (Liou, 2006) e o pré-condicionamento de baixo Mach corrigem isso. Por isso a faixa de projeto deste solver é Mach $\ge0{,}3$.

---

## 6. Reconstrução MUSCL

Com apenas valores médios por célula, o AUSM+ seria de 1ª ordem (muito difusivo). Para obter **2ª ordem espacial**, os estados nas faces são **reconstruídos** a partir de quatro células ($i-1,\ i,\ i+1,\ i+2$ para a face entre $i$ e $i+1$), para cada variável primitiva $q\in\{\rho,u,v,p,k,\omega\}$:

$$q_L=q_i+\tfrac12\,\phi\big(q_i-q_{i-1},\ q_{i+1}-q_i\big),\qquad q_R=q_{i+1}-\tfrac12\,\phi\big(q_{i+1}-q_i,\ q_{i+2}-q_{i+1}\big),$$

com o limitador suave de **van Albada**:

$$\phi(a,b)=\frac{a\,(b^2+\varepsilon)+b\,(a^2+\varepsilon)}{a^2+b^2+2\varepsilon},\qquad \varepsilon=10^{-6}(|q_L|+|q_R|)^2+10^{-30}.$$

* Em regiões suaves, $\phi\approx a\approx b$ (2ª ordem). Em extremos ($a\cdot b<0$), $\phi\to0$ e a reconstrução cai para 1ª ordem (sem oscilações).
* O termo absoluto $10^{-30}$ evita $0/0$ em campos uniformes (por exemplo, $v=0$).
* **Proteção de positividade:** se $\rho$ ou $p$ reconstruídos forem $\le0$, ou $k,\omega<0$, a face volta para os valores de 1ª ordem.
* **Turbulência em 1ª ordem** (`turb_order = 1`, padrão): $k$ e $\omega$ são transportados com *upwind*, o que preserva a positividade. A reconstrução de 2ª ordem em $k$ e $\omega$ produziu valores negativos nos testes.
* A reconstrução é feita **nos índices da malha** (espaçamento tratado como uniforme); em malhas muito esticadas perde-se parte da precisão.

---

## 7. Gradientes e fluxos viscosos

### 7.1 Gradientes nas células

São necessários os gradientes de $u,v,T,k,\omega,p,\rho$. O padrão é o **método dos mínimos quadrados ponderados** (LSQ): para cada célula, com os 4 vizinhos $n$, $\Delta\mathbf x_n=\mathbf x_n-\mathbf x_c$, $\Delta\phi_n=\phi_n-\phi_c$ e peso $w_n=1/|\Delta\mathbf x_n|^2$, minimiza-se $\sum_nw_n(\Delta\phi_n-\nabla\phi\cdot\Delta\mathbf x_n)^2$:

$$\begin{bmatrix}\sum w\Delta x^2&\sum w\Delta x\Delta y\\ \sum w\Delta x\Delta y&\sum w\Delta y^2\end{bmatrix}\nabla\phi=\begin{bmatrix}\sum w\,\Delta x\,\Delta\phi\\ \sum w\,\Delta y\,\Delta\phi\end{bmatrix}.$$

O LSQ reproduz **exatamente campos lineares** em qualquer malha, inclusive esticadas e enviesadas, ao contrário do Green–Gauss com médias aritméticas nas faces. Se o sistema for mal condicionado ($\det<10^{-12}(a_{11}+a_{22})^2$), a célula usa **Green–Gauss**:

$$\nabla\phi\approx\frac1{V}\sum_f\phi_f\,\mathbf S_f,\qquad\phi_f=\tfrac12(\phi_L+\phi_R).$$

### 7.2 Gradientes nas faces (correção na aresta)

Na face entre as células L e R, com $\mathbf d=\mathbf x_R-\mathbf x_L$ e $\mathbf t=\mathbf d/|\mathbf d|$:

$$\nabla\phi_f=\overline{\nabla\phi}+\Big[\frac{\phi_R-\phi_L}{|\mathbf d|}-\overline{\nabla\phi}\cdot\mathbf t\Big]\mathbf t,\qquad \overline{\nabla\phi}=\tfrac12(\nabla\phi_L+\nabla\phi_R).$$

A correção "compacta" a derivada ao longo da aresta (evita o desacoplamento par-ímpar) mantendo a derivada transversal da média.

### 7.3 Fluxo viscoso na face

Com valores de face dados pela média aritmética ($\mu_f,\ \mu_{t,f},\ \mathbf u_f$ etc.), o fluxo viscoso adicionado ao convectivo é

$$\mathbf F_v\cdot\mathbf S=\begin{bmatrix}0\\ -\boldsymbol\tau\cdot\mathbf S\\ -\mathbf u\cdot(\boldsymbol\tau\cdot\mathbf S)+\mathbf q\cdot\mathbf S\\ -(\mu+\sigma_k\mu_t)_f\,\nabla k\cdot\mathbf S\\ -(\mu+\sigma_\omega\mu_t)_f\,\nabla\omega\cdot\mathbf S\end{bmatrix},$$

com $\sigma_k,\sigma_\omega$ também obtidos por média das duas células (são coeficientes combinados pelo $F_1$), e $\tfrac23\rho k$ calculado com a média de $\rho$ e a média de $k$.

---

## 8. Condições de contorno

Cada **lado** da malha (`imin`, `imax`, `jmin`, `jmax`) é dividido em **segmentos** de células; cada segmento recebe um tipo. As condições são impostas nas **células fantasma** (2 camadas) e, no caso de parede, por um **fluxo de parede** dedicado.

### 8.1 Parede (`wall`)

Na face de parede, com $\mathbf n$ unitária apontando do fluido para a parede e $y_1=(\mathbf x_f-\mathbf x_c)\cdot\mathbf n$:

* Pressão da parede: $p_w=p_c+\nabla p\cdot(\mathbf x_f-\mathbf x_c)$, limitada a $[0{,}5\,p_c,\ 2\,p_c]$.
* Velocidade tangencial da célula: $\mathbf u_t=\mathbf u-(\mathbf u\cdot\mathbf n)\mathbf n$; tensão de parede resolvida $\tau_w=\mu_f|\mathbf u_t|/y_1$, com $\mu_f=\tfrac12[\mu_c+\mu(T_w)]$.
* Fluxo de momento: $p_w\mathbf S+\sigma\tau_w\hat{\mathbf t}A$, com $\hat{\mathbf t}=\mathbf u_t/|\mathbf u_t|$ e $\sigma=\pm1$ (parede no lado de índice crescente ou decrescente).
* Energia (parede isotérmica): fluxo $-\sigma\Gamma_T(T_w-T_c)A/y_1$, $\Gamma_T=c_p(\mu_f/Pr+\tfrac12\mu_t/Pr_t)$; parede adiabática: fluxo nulo.
* Turbulência: $k_w=0$ e $\omega_w=60\nu_w/(\beta_1y_1^2)$ impostos por **fluxos de difusão** com gradiente normal entre o centro e a parede.
* Células fantasma (para reconstrução e gradientes): $\mathbf u_g=-\mathbf u_i$, $p_g=p_i$, $T_g=2T_w-T_i$ (isotérmica, com piso de $0{,}2T_w$) ou $T_i$ (adiabática), $\rho_g=p_g/(RT_g)$, $k_g=-k_i$, $\omega_g=2\omega_w-\omega_i$ (antissimetria: o valor na face é o valor imposto).
* **Forças** sobre o corpo: $\mathbf F_{\text{corpo}}=\sum(p_w\mathbf n+\tau_w\hat{\mathbf t})A$.

### 8.2 Simetria / escorregamento (`symmetry`)

$\mathbf u_g=\mathbf u-2(\mathbf u\cdot\mathbf n)\mathbf n$; as demais variáveis são copiadas.

### 8.3 Campo distante (`farfield`)

Condição **não reflexiva** pelos **invariantes de Riemann** linearizados na direção normal externa $\mathbf n$. Com o estado interior $i$ e o escoamento livre $\infty$:

$$R^+=u_{n,i}+\frac{2c_i}{\gamma-1},\qquad R^-=u_{n,\infty}-\frac{2c_\infty}{\gamma-1},\qquad u_{n,b}=\tfrac12(R^++R^-),\qquad c_b=\tfrac14(\gamma-1)(R^+-R^-).$$

* Se $u_{n,b}>0$ (**saída**): entropia $s=p_i/\rho_i^\gamma$, velocidade tangencial, $k$ e $\omega$ vêm do **interior**.
* Se $u_{n,b}\le0$ (**entrada**): vêm do **escoamento livre**.
* Estado de contorno: $\rho_b=\big(c_b^2/(\gamma s)\big)^{1/(\gamma-1)}$, $p_b=\rho_bc_b^2/\gamma$, $\mathbf u_b=\mathbf u_t+u_{n,b}\mathbf n$.
* Se $|u_n|/c\ge1$ (supersônico): estado de contorno = interior (saída) ou escoamento livre (entrada).

### 8.4 Saída (`outflow`)

Extrapolação de ordem zero; com `p_back > 0`, impõe-se a pressão estática (e $\rho=p/RT$ com $T$ do interior).

### 8.5 Periodicidade e corte (`periodic`, `cut`)

* `periodic`: as duas camadas fantasma de um lado copiam as duas primeiras camadas interiores do lado oposto (mesma numeração).
* `cut`: usado no **corte de esteira** de malhas tipo C; os dois trechos do mesmo lado são ligados em **ordem invertida** (célula $a+k$ ↔ $b-k$).
* Na partida, o programa verifica a coerência dos pares; a copia de estados pressupõe correspondência por translação.

---

## 9. Integração no tempo

### 9.1 Semi-discreto e Runge–Kutta SSP de 3 estágios

Com $\mathbf U_t=\mathbf L(\mathbf U)$, o método **SSP-RK3** (Shu & Osher, 1988) é

$$\begin{aligned}
\mathbf U^{(1)}&=\mathbf U^n+\Delta t\,\mathbf L(\mathbf U^n),\\
\mathbf U^{(2)}&=\tfrac34\mathbf U^n+\tfrac14\big[\mathbf U^{(1)}+\Delta t\,\mathbf L(\mathbf U^{(1)})\big],\\
\mathbf U^{n+1}&=\tfrac13\mathbf U^n+\tfrac23\big[\mathbf U^{(2)}+\Delta t\,\mathbf L(\mathbf U^{(2)})\big].
\end{aligned}$$

Cada estágio é uma combinação convexa de passos de Euler, o que preserva propriedades de estabilidade/limitação do passo de Euler (TVD/positividade) com $\mathrm{CFL}\lesssim1$.

### 9.2 Sumidouros implícitos (ponto-implícito)

Os termos de destruição de $k$ e $\omega$ são **rígidos** perto da parede. Em cada estágio, com coeficientes $(a,b)$ do esquema acima, as variáveis $\rho k$ e $\rho\omega$ são atualizadas por

$$(\rho\phi)^{\text{novo}}=\frac{a\,(\rho\phi)^n+b\big[(\rho\phi)^{(s-1)}+\Delta t\,\mathcal L_\phi\big]}{1+b\,\Delta t\,\lambda_\phi},\qquad\lambda_k=\beta^*\omega,\quad\lambda_\omega=\beta\omega,$$

onde $\mathcal L_\phi$ contém convecção, difusão e produção (explícitas) e o sumidouro entra de forma linear implícita. Isso preserva a positividade da parte de sumidouro para qualquer $\Delta t$. (A difusão cruzada $CD_{k\omega}$ permanece explícita.)

> Observação de ordem: esse tratamento é de 1ª ordem no acoplamento com os sumidouros; o nome SSP-RK3 vale para a parte convectiva/difusiva.

### 9.3 Passo de tempo

Para cada célula, com vetores de área médios $\bar{\mathbf S}_i,\bar{\mathbf S}_j$ e $c=\sqrt{\gamma p/\rho}$:

$$\lambda_i=|\mathbf u\cdot\bar{\mathbf S}_i|+c|\bar{\mathbf S}_i|,\qquad \lambda_j=|\mathbf u\cdot\bar{\mathbf S}_j|+c|\bar{\mathbf S}_j|,$$

$$\Delta t_c=\frac{\mathrm{CFL}\;V}{\lambda_i+\lambda_j+2\nu_{\max}\big(|\bar{\mathbf S}_i|^2+|\bar{\mathbf S}_j|^2\big)/V},\qquad \nu_{\max}=\max\!\Big[\frac{\mu+\mu_t}{\rho},\ \frac{\gamma}{\rho}\Big(\frac\mu{Pr}+\frac{\mu_t}{Pr_t}\Big)\Big].$$

* **`time_mode = global`** (transiente): $\Delta t=\min_c\Delta t_c$, o mesmo para todas as células (tempo físico consistente; use para vídeos).
* **`time_mode = local`** (regime permanente): cada célula avança com seu $\Delta t_c$ (**pseudo-tempo**); o estado final estacionário não depende do caminho, mas o transiente **não** é físico.

> **Nota de implementação.** O termo de $\mu_t$ em $\nu_{\max}$ só tem efeito se $\mu_t$ estiver preenchido quando `computeDt` for chamada. Na versão atual, `primitives()` zera `mut` imediatamente antes do cálculo do passo; o termo turbulento fica fora da estimativa até que isso seja corrigido (basta não zerar `mut` em `primitives()`, já que ele é recalculado a cada estágio em `updateSSTProperties()`).

### 9.4 Rampa de CFL e rejeição de passos

* **Rampa:** $\mathrm{CFL}(n)=\mathrm{CFL}_0+(\mathrm{CFL}-\mathrm{CFL}_0)\,\min(1,n/N_{\text{rampa}})$, para evitar choques numéricos na partida impulsiva.
* **Admissibilidade:** após cada passo exige-se $\rho>\rho_{\min}$, energia interna $e>e_{\min}$, $k>0$, $\omega>0$ e todos os valores finitos.
* **Rejeição:** se o estado ficar não físico, o passo é **descartado**, restaura-se o estado anterior e o fator de CFL é **dividido por 2** (até 12 tentativas); após cada passo bem-sucedido o fator volta a crescer 5 %. Se não houver solução, o programa grava `falha.vts` e termina. **Não há "conserto" silencioso de ρ ou da energia.**

---

## 10. Robustez, diagnósticos e forças

### 10.1 Resíduos adimensionais

$$\mathrm{res}_a=\frac{\mathrm{rms}_c\!\big(L_{c,a}\big)\;t_{\mathrm{ref}}}{\text{escala}_a},\qquad t_{\mathrm{ref}}=\frac{h_{\min}}{U_\infty+c_\infty},\quad h_{\min}=\min_c\frac{V_c}{e_{\max,c}},$$

com $e_{\max,c}$ a maior aresta da célula e escalas **fixas**: $\rho_\infty$; $\rho_\infty\max(U_\infty,0{,}1c_\infty)$ (momento); $\rho_\infty c_\infty^2$ (energia); $\rho_\infty k_s$ ($k$); $\rho_\infty\omega_s$ ($\omega$). Para $k$ e $\omega$, o resíduo inclui a **destruição** (para zerar em regime permanente).

### 10.2 Coeficientes aerodinâmicos

Por unidade de envergadura, com $q_\infty=\tfrac12\rho_\infty U_\infty^2$ e ângulo de ataque $\alpha$:

$$C_D=\frac{\mathbf F_{\text{corpo}}\cdot\hat{\mathbf e}_\infty}{q_\infty\,l_{\mathrm{ref}}},\qquad C_L=\frac{\mathbf F_{\text{corpo}}\cdot\hat{\mathbf e}_\perp}{q_\infty\,l_{\mathrm{ref}}},\qquad C_p=\frac{p-p_\infty}{q_\infty}.$$

### 10.3 $y^+$

$$y^+=\frac{\rho\,u_\tau\,y_1}{\mu},\qquad u_\tau=\sqrt{\tau_w/\rho}.$$

### 10.4 Tempo adimensional

$t^*=tU_\infty/l_{\mathrm{ref}}$ (número de "comprimentos de referência percorridos").

---

## 11. Mapa teoria → código

| Conceito | Função / estrutura |
|---|---|
| Leitura de parâmetros e validação | `readParams`, `validateParams` |
| Leitura de malha (Tecplot, Plot3D) | `readGrid` |
| Área, centróide, vetores de face, GCL, checagem de células | `Solver::buildMesh` |
| Segmentos de contorno, pares `periodic`/`cut`, faces de parede | `Solver::setupBoundaries` |
| Distância à parede (BVH) | `buildWallDistanceTree`, `queryWallTree`, `computeWallDistances` |
| Escoamento livre, escalas dos resíduos | `Solver::setConstants` |
| Conservativas → primitivas, admissibilidade | `Solver::primitives` |
| Células fantasma e invariantes de Riemann | `Solver::applyBC`, `Solver::farfieldState` |
| Gradientes (LSQ / Green–Gauss) | `Solver::computeGradients` |
| $F_1$, $F_2$, coeficientes combinados, $\mu_t$ | `Solver::updateSSTProperties` |
| Reconstrução MUSCL (van Albada) | `Solver::reconstruct`, `vanAlbada` |
| AUSM+ | `Solver::ausmPlus`, `M1p … P5m` |
| Fluxo numérico de uma face (convectivo + viscoso) | `Solver::faceFlux` |
| Fluxo de parede (SST resolvido) | `Solver::wallFlux` |
| Resíduo, fontes do SST | `Solver::computeResidual` |
| Passo de tempo | `Solver::computeDt` |
| Estágio RK com sumidouro implícito | `Solver::stageUpdate` |
| Passo completo SSP-RK3 | `Solver::rk3Step` |
| Laço principal, rejeição de passos, relatório | `Solver::run` |
| Saída `.vts` / `.vtk` / `.pvd` | `buildArrays`, `writeVTS`, `writeLegacyVTK`, `writeFrame`, `writePVD` |
| Forças e $y^+$ | `evalWalls`, `forces` |

---

## 12. Limitações e extensões naturais

| Item | Situação | Extensão sugerida |
|---|---|---|
| Energia total sem $k$ | aproximação para Mach moderado | incluir $\rho k$ em $E$ e a difusão de $k$ no fluxo de energia (formulação consistente) |
| Integração explícita | passo limitado por $y_1$ (parede resolvida) | LU-SGS ou Newton–Krylov (implícito) |
| AUSM+ em baixo Mach | impreciso para $M\lesssim0{,}2$ | AUSM+-up, pré-condicionamento |
| $k$, $\omega$ em 1ª ordem | difusão numérica na turbulência | reconstrução limitada de 2ª ordem após garantir positividade |
| Sem transição | camada limite turbulenta desde o início | γ-Reθ (Langtry–Menter) |
| Sem correções | curvatura/rotação, compressibilidade, termos de sustentação | SST-RC, SST-sust, correção de Sarkar |
| MUSCL nos índices | perde precisão em malhas distorcidas | reconstrução baseada em gradientes (LSQ) nas faces |
| 1 bloco | topologias O, H, C | multibloco com interfaces conformes |
| Sem *restart* | execuções longas não podem ser retomadas | gravar/ler estado conservativo |

---

## 13. Referências

1. Liou, M.-S. (1996). A sequel to AUSM: AUSM+. *J. Comput. Phys.*, 129, 364–382.
2. Liou, M.-S.; Steffen, C. J. (1993). A new flux splitting scheme. *J. Comput. Phys.*, 107, 23–39.
3. Liou, M.-S. (2006). A sequel to AUSM, Part II: AUSM+-up for all speeds. *J. Comput. Phys.*, 214, 137–170.
4. Menter, F. R. (1994). Two-equation eddy-viscosity turbulence models for engineering applications. *AIAA J.*, 32(8), 1598–1605.
5. Menter, F. R.; Kuntz, M.; Langtry, R. (2003). Ten years of industrial experience with the SST turbulence model. *Turbulence, Heat and Mass Transfer 4*.
6. NASA Langley Research Center. *Turbulence Modeling Resource — SST-2003*. <https://turbmodels.larc.nasa.gov/sst.html>
7. van Albada, G. D.; van Leer, B.; Roberts, W. W. (1982). A comparative study of computational methods in cosmic gas dynamics. *Astron. Astrophys.*, 108, 76–84.
8. Shu, C.-W.; Osher, S. (1988). Efficient implementation of essentially non-oscillatory shock-capturing schemes. *J. Comput. Phys.*, 77, 439–471.
9. Gottlieb, S.; Shu, C.-W. (1998). Total variation diminishing Runge–Kutta schemes. *Math. Comp.*, 67, 73–85.
10. Wilcox, D. C. (2006). *Turbulence Modeling for CFD*, 3ª ed. DCW Industries.
11. Blazek, J. (2015). *Computational Fluid Dynamics: Principles and Applications*, 3ª ed. Elsevier.
12. Toro, E. F. (2009). *Riemann Solvers and Numerical Methods for Fluid Dynamics*, 3ª ed. Springer.
13. Anderson, J. D. (1995). *Computational Fluid Dynamics: The Basics with Applications*. McGraw-Hill.
