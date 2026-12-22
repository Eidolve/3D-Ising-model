# Locating the transition from a finite prefix of the high-field series

Use the simple cubic nearest-neighbour model with weight $\exp(K\sum_{ij}\sigma_i\sigma_j+h\sum_i\sigma_i)$, each bond once. Write $m_c(h)=m(K_c,h)$. The input beyond classical Ising results is [Huang, Theorem 4.2, equation (15)](https://hexagonmath.org/pdf/2612.01421v1#page=9), a finite-graph inequality in a recent preprint. The deductions here depend on that inequality. They require no scaling limit or exponent hypothesis.

Put
$$
 \kappa=(1+1/\sqrt3)/3,\quad A_*=12/5,\quad
 D=18\kappa\,\frac{\pi^2 A_*^{3/2}}{8\sqrt2},\quad
 C=(4\cdot 5^{5/2}D)^{2/5}=34.24762094\ldots .
$$
We get
$$
 m_c(h)\le C h^{1/5},\qquad
 \boxed{\quad K^-_n\le K_c\le K^+_n,\qquad K^+_n-K^-_n=O(n^{-2/5}) .\quad}
$$
The endpoints in Section 4 use the first $2n-1$ [lattice coefficients](../series/README.md). This is an effective convergence statement in the number of moments. The constant makes the rate uncompetitive at current orders. Section 5 recovers the critical field response at a diverging range of scales without supplying $K_c$.

## 1. How the field enters the fourth cumulant

Work first on an even periodic cube of volume $V$ and side $L\ge4$. Write $m=m_L(K,h)$, $\chi=\partial_h m$, $C_h(x-y)=\langle\sigma_x;\sigma_y\rangle_h$, $G_0=C_0$. Use two independent sourceless random currents with an extra vertex $\mathfrak g$ linked to each site with coupling $h>0$. Remove its component in the union. Let $H$ be the induced graph on the remaining sites and $G_H$ its zero-field pair, extended by zero. Define
$$
 q_x=\sum_y G_H(x,y),\quad X_H=\sum_x q_x,\quad
 B_H=\sum_{x,y} G_H(x,y)^2,\quad
 U_H=-\operatorname{cum}_{4,H}\left(\sum_{x\in H}\sigma_x\right).
$$
The ghost decomposition of [Li, Mei and Xia, Lemma 4.1](https://arxiv.org/pdf/2612.27027#page=14) gives
$\mathbb E G_H(x,y)=C_h(x-y)$, hence $\mathbb E X_H=V\chi$ and $\mathbb E|H|=V(1-m^2)$. Keeping the multiplicity of the ghost contacts gives
$$
 \frac{h^3}{3}\mathbb E U_H\le V(m-h\chi). \tag{1}
$$

Here are the counting details. Normalize each two-current mass by the square of the sourceless current sum. For each $x$ use sources $\{x,\mathfrak g\},\varnothing$, of total mass $m$. In the union, delete the ghost edges to define the physical component of $x$. The number of ghost edge **copies** incident on this component is odd in the first current and even in the second. Call the total $J$. The sector $J=1$ has mass $h\sum_y C_h(x-y)$, since deleting the single copy at $y$ leaves sources $\{x,y\},\varnothing$ with the component disjoint from the ghost. The last restricted mass is the covariance by switching. Source lists throughout are taken modulo two.

For $J=3$ with one copy in the first current and two in the second, deleting them leaves sources $\{x,y\},\{u,v\}$ with the four marks connected away from the ghost. The inverse operation contributes $h^3/2$ when summing over ordered $u,v$. For distinct sites this divides out the two orders, and for coincident sites it is the current factorial. Conditioning on the vertex set of the ghost component leaves all crossing currents zero. The outside weights cancel against the sourceless normalization, leaving the zero-field current ratios on the induced graph. The sum of the connected restricted masses over $x,y,u,v$ is $\mathbb E U_H/2$ by switching for the zero-field fourth cumulant on $H$. Thus this colour pattern summed over $x$ has mass $h^3\mathbb E U_H/4$.

Condition on the union with labelled edge copies. Splits between currents with the required sources are equiprobable by the factorial weights. For any two of the three ghost copies, reverse their colours and those of a fixed physical path between their endpoints. This preserves the sources even for the empty path. It maps the four possible odd first-colour assignments transitively onto each other. Three of them have one copy in the first current. Thus the full $J=3$ mass summed over $x$ is $h^3\mathbb E U_H/3$. Dropping $J\ge5$ proves (1). For one isolated spin the coefficient of $h^3$ on both sides is $2/3$.

Apply Huang's finite-graph inequality to $H$ with four constant functions 1 and weights $q_x^{-2}$ on $H$. Each of the three pairings supplies $(2q_x q_y)^2$ before multiplication by the site weights. Therefore
$$
 \left(\sum_x q_x^2\right)^2\le 6\kappa U_H B_H .
$$
Two applications of Cauchy–Schwarz give
$(\mathbb E X_H)^4\le6\kappa(\mathbb E |H|)^2\mathbb E U_H\,\mathbb E B_H$.
By Griffiths monotonicity $G_H\le G_0$, so $\mathbb E B_H\le V\sum_x G_0(x)C_h(x)$. Substitution gives
$$
 h^3\chi^4\le18\kappa(1-m^2)^2(m-h\chi)
 \,\frac1V\sum_k\widehat G_0(k)\widehat C_h(k). \tag{2}
$$
Fourier transforms here are sums, so $\widehat C_h(0)=\chi$.

## 2. A susceptibility-dependent infrared estimate

We use the transfer argument of [Hübner, Lemma 4](https://hexagonmath.org/pdf/2612.04854v1#page=8) with a uniform field and **centred** insertions. For $K>0$ let $A_h=\coth(2K)-\langle\sigma_0\sigma_{e_1}\rangle_h$. We claim
$$
 0\le f(k)=\widehat C_h(k)\le
 (\chi^{-1}+\epsilon(k)/A_h)^{-1},\qquad
 \epsilon(k)=\sum_{i=1}^3 (1-\cos k_i). \tag{3}
$$
Indeed take $T=D_0 W^{\otimes L^2}D_0$, $W_{st}=e^{Kst}$, with $D_0$ diagonal including half the field and transverse interactions. At transverse momentum $p$ let $Z=L^{-1}\sum_x e^{ip\cdot x}(\sigma_x-m)$ on the layer, and let
$a_j=\operatorname{tr}(T^{L-j}ZT^jZ^*)/\operatorname{tr}T^L$.
For $u=1-\cos k_1$ Fourier summation for $0\le j<L$ gives
$$
 f(k)=\sum_b\frac{w_b}{u+b}+d\,1_{u=0},\qquad w_b,d\ge0,\qquad
 \sum_b w_b=(a_{-1}-a_1)/2=A_h.
$$
In a real orthonormal eigenbasis $Z$ is complex symmetric. Each $\lambda_i>\lambda_j>0$ gives $b=(\rho+\rho^{-1}-2)/2$ and weight
$(\lambda_i^L-\lambda_j^L)|Z_{ij}|^2(\rho^{-1}-\rho)/(2\operatorname{tr}T^L)$, $\rho=\lambda_j/\lambda_i$. Equal eigenvalues contribute only to the atom. The sum uses the actual inverse at $j=-1$. Factoring out $T^{L-1}$ in the trace leaves $TZT^{-1}Z^*T-Z^*TZ$. The diagonal factors commute with both insertions. The centring terms and terms at distinct sites cancel. For the same site and $J=\operatorname{diag}(1,-1)$ the remaining identity is
$(WJW^{-1}JW-JWJ)_{st}=2W_{st}(\coth(2K)-st)$.
This proves the mass formula, including at positive field.

For $u>0$, Cauchy–Schwarz gives $\partial_u(1/f)\ge 1/A_h$. The atom only lowers $1/f$ at zero. Apply the inequality along each coordinate from zero to its target value, keeping the others fixed. Cubic symmetry gives (3). By Griffiths $A_h\le\coth(2K)-\tanh K=1/\sinh(2K)$. At $K_c$ this is bounded by $A_*$ since the self-avoiding path sum converges for $5\tanh K<1$.

## 3. Taking the bulk limit

At fixed $h>0$ the magnetization and its derivative converge by Lee–Yang analyticity (equivalently by the moment representation in [Pressure.md](Pressure.md)). At criticality $\widehat G_0(0)/V\to0$ by [critical continuity](https://arxiv.org/abs/1311.1937). Indeed the second moment of the full spatial mean is bounded by that of any fixed cube mean by averaging its translates. Take $L\to\infty$ using uniqueness and then the cube size to infinity by ergodicity.

The zero Fourier term in (2) thus vanishes. For the other modes use (3). The singularity at zero is integrable, with the normalized sum in $0<|k|\le r$ bounded by $O(\chi r)$ uniformly for large $L$. In bulk notation,
$$
 \limsup_L \frac1V\sum_k\widehat G_0(k)\widehat C_h(k)
 \le A_*^2\int_{[-\pi,\pi]^3}
 \frac{d^3 k/(2\pi)^3}{\epsilon(k)(\epsilon(k)+A_*/\chi)}
 \le\frac{\pi^2 A_*^{3/2}}{8\sqrt2}\sqrt\chi .
$$
The last inequality uses $\epsilon(k)\ge 2|k|^2/\pi^2$ and extends the radial integral to infinity. Hence for $m=m_c(h)$ and $\chi=m_c'(h)$,
$$
 h^3\chi^{7/2}\le D(1-m^2)^2(m-h\chi). \tag{4}
$$
First drop the two improvements on the right to obtain $(m^{5/7})'\le(5/7)D^{2/7}h^{-6/7}$. Integration from zero gives a uniform bound on $R=m/h^{1/5}$. To get the stated constant, put $t=h\chi/m$. Then $R^{5/2}t^{7/2}\le D(1-t)$. Wherever $R>C$, $t<1/5$ and $d\log R/d\log h=t-1/5<0$. If $R(h_0)>C$, then throughout $0<h\le h_0$ we have $R(h)\ge R(h_0)$ and $t$ bounded strictly below $1/5$. This contradicts boundedness of $R$ at zero. Monotonicity in $K$ extends the envelope to all $K\le K_c$.

## 4. Finite two-sided endpoints

Set $n\ge2$, $h_n=\operatorname{arctanh}(1/n)\le1/(n-1)$ and $Y_n(K)=m_G(K,h_n)$ for the $n$-node [Gauss rule](Pressure.md). The uniform Chebyshev estimate gives
$$
 q\,m(K,h_n)\le Y_n(K)\le m(K,h_n),\qquad
 q=929/1000<\tanh^2(2)\le \tanh^2(2nh_n).
$$
All queries are rational at rational $X=e^{-4K}$. Indeed put $M_i=\int t^i\,d\mu_K$, $v_i=M_i$, $A_{ij}=M_{i+j}+(n^2-1)M_{i+j+1}$ for $0\le i,j<n$. Then $Y_n=n\,v^\mathsf T A^{-1}v$. In the Gaussian node basis this just divides each weight by $1+(n^2-1)t$ and multiplies by $n$. Exactness through degree $2n-1$ justifies the change of basis. Stop at the support size if the Gram matrix has smaller rank.

Take $T=(48\,000\,000/(n-1))^{1/5}$, using $C^5<48\,000\,000$ (already from $\pi<22/7$, $\sqrt3>1.73$ in the squared expression). A query has the following implications.
$$
 \begin{aligned}
 Y_n(K)>T &\implies K>K_c,\\
 Y_n(K)\le T &\implies K_c\ge K\sqrt{(1-(T/q)^2)_+}.
 \end{aligned}
$$
The first uses Section 3. For the second, $m_+(K)\le Y_n(K)/q$, and [Duminil-Copin–Tassion, Theorem 2.1](https://arxiv.org/pdf/1502.03050#page=9) gives $m_+(K)^2\ge 1-(K_c/K)^2$ for $K>K_c$. For $K\le K_c$ the claimed lower bound holds directly.

Start with $l=1/16$, $r=1$ in $X$, so $K(r)=0$, $K(l)=\log 2>K_c$ by comparison with independent square layers. If $T<q$, query at $X=(l+r)/2$ and replace $l$ when $Y_n>T$, $r$ otherwise. Do this $\lfloor\log_2 n\rfloor+1$ times. With $s$ equal to $(T/q)^2$ rounded **up** to a multiple of $1/n^2$, return
$$
 K_n^-=K(r)\sqrt{1-s},\qquad K_n^+=K(l).
$$
If $T\ge q$ use the initial interval and $s=1$. The two implications apply to the last update of each endpoint. The uncorrected $K(r)$ may exceed $K_c$. No ordering of the $Y_n$ is used. Since $|K'(X)|\le4$, for $T<q$ the width is at most
$$
 \frac{4}{n}+\log(2)\left[\frac1{q^2}\left(\frac{48\,000\,000}{n-1}\right)^{2/5}+\frac1{n^2}\right].
$$
One may always intersect with independently known bounds.

[Exact arithmetic implementation](../series/envelope.py). At order 25 ($n=13$), $T=20.91\ldots$ and even $Y_n\le1$. At $X=0.42$ the rational calculation gives $Y_n=0.6859472637\ldots$, so even using the exact $\tanh^2(2nh_n)$ gives only $K_c\ge0.14642626\ldots$ at that sample. The rounded uniform threshold first satisfies $T<q$ at $n=69\,368\,560$. This measures the loss in the proof, not a physical onset scale. No high-order data beyond the table were generated.

## 5. Reading the critical response without a supplied temperature

Let $j\to\infty$ with $j=o(\sqrt n)$ and let $T_j$ now denote any coupling in the interval at order $2n-1$. By Section 3,
$$
 j\,m_c(1/j)|T_j-K_c|=O(j^{4/5} n^{-2/5})=o(1).
$$
The [moving-coupling lemma](Intrinsic.md) gives $R_j(T_j)/R_j(K_c)\to1$ and $\widehat q_j(T_j)-\widehat q_j(K_c)\to0$. For instance use $n=j^2\lceil\log(j+1)\rceil$. No magnetic or thermal exponent is needed for this transfer. Even the uncorrected point $K(r)$ in Section 4 lies in the interval, so the transferred means can be evaluated over the rationals.

For a quantitative field statement take $T_j=K_n^-$. GHS gives $|\partial_K(1/m)|\le6/h$. At $h=1/j$ this implies
$$
 \frac{\tanh^2(2n/j)}{1+6C j^{4/5}(K_n^+-K_n^-)}
 \le\frac{m_G(K_n^-,1/j)}{m_c(1/j)}\le1 .
$$
Thus a field scale that is too small compared with the uncertainty in temperature can invalidate an inference from accurate magnetizations. A [strict dilation inequality](Dilation.md) for the transferred means would control the critical spatial bubble and the error of a finite slab.

