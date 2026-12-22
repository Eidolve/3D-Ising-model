# Locating the critical window and reading two exponents from integer polynomials

Use the infinite simple-cubic ferromagnet and the positive polynomials of [Phase.md](Phase.md). Define
$$
 U_n(K)=\frac{R_{2n}(K)}{R_n(K)},\qquad
 L_n=\min\{K:U_n(K)=3/4\},\qquad
 H_n=\max\{K:U_n(K)=9/10\}.
$$
The symbol $L_n$ here denotes a level crossing, distinct from the lower bound in Section 4 of Phase.md. Both equations have solutions since $U_n(0)=1/2$ and $U_n(\infty)=1$. Every root can be obtained from an integer polynomial in $X=e^{-4K}$ using moments only through $2n-1$. No monotonicity is required.

**Unconditional statement.** For every fixed $1/2<\tau<1$, all solutions of $U_n(K)=\tau$ converge to $K_c$.

**Conditional statement.** Use the critical and near-critical lattice estimates specified below. Write $\Delta$ for the spin dimension and $E$ for the lowest nonconstant spin-even dimension, and put
$$
 y_h=3-\Delta,\qquad \nu=\frac1{3-E},\qquad
 p=\frac{\Delta}{y_h},\qquad \lambda=\frac1{\nu y_h}.
$$
Then for all sufficiently large $n$,
$$
 \boxed{L_n<K_c<H_n,\qquad K_c-L_n=n^{-\lambda+o(1)},\qquad
 H_n-K_c=n^{-\lambda+o(1)}.} \tag{1}
$$
In fact the same logarithmic rate holds for the absolute displacement of **any** root with fixed $\tau\ne2^{-p}$ in $(1/2,1)$. For **any** choice $\bar K_n\in[L_n,H_n]$ take $j=\lfloor n^b\rfloor$ with any fixed $0<b<1$. Then
$$
 \boxed{-\frac{\log U_j(\bar K_n)}{\log 2}\ \longrightarrow p,\qquad
 \widehat q_j(\bar K_n)\ \longrightarrow p,\qquad
 -\frac{\log(H_n-L_n)}{\log n}\ \longrightarrow\lambda.} \tag{2}
$$
Here $\widehat q$ is the [weighted slope](Weighted.md). The two different index scales are essential to this argument. At the outer index a root forces a prescribed ratio, whereas the inner index probes the critical isotherm regardless of the root selected. The measured limits would give
$$
 \Delta=\frac{3p}{1+p},\quad E=3-\frac{3\lambda}{1+p},
 \quad \nu=\frac{1+p}{3\lambda},\quad
 \beta_{\rm mag}=\frac{p}{\lambda},\quad \gamma=\frac{1-p}{\lambda}.
$$
This recovers the parameters as limits from magnetic polynomials. It supplies no explicit onset of (1), finite-order error bars, or closed evaluations of these constants.

## 1. A moving-coupling argument

For any sequence $K_N$, suppose $a_N>0$ and
$$
 m(K_N,t/N)/a_N\to t^\rho \quad\text{for every } t>0,\qquad 0\le\rho\le1.
$$
Then for every $x>0$,
$$
 R_{\lfloor xN\rfloor}(K_N)/a_N\longrightarrow
 \frac{2^{1-\rho}}{\Gamma(3-\rho)}x^{-\rho},\qquad U_N(K_N)\to2^{-\rho}. \tag{3}
$$
If $Na_N\to\infty$, also $\widehat q_N(K_N)\to\rho$.

Indeed, in the notation of Weighted.md use the positive measure
$\sum_{k\ge1} b_k(K_N)\delta_{k/N}/(N^2 a_N)$. Its Laplace transform at $s>0$ is
$$
 \frac{e^{-s/N}}{N^2(1-e^{-s/N})^2}\frac{m(K_N,s/(2N))}{a_N}
 \longrightarrow 2^{-\rho}s^{\rho-2}.
$$
Multiplication of the measures by $e^{-x}$ gives finite measures whose masses and Laplace transforms converge to those of $2^{-\rho}e^{-x}x^{1-\rho}dx/\Gamma(2-\rho)$. Equivalently push the tilted measures to $[0,1]$ by $u=e^{-x}$ and apply polynomial approximation. Undo the tilt on compact intervals. Hence
$$
 B_{\lfloor xN\rfloor}/(N^2a_N)\to A x^{2-\rho},\quad
 F_N/(N^3a_N)\to A/(3-\rho),\quad
 A=2^{-\rho}/\Gamma(3-\rho).
$$
The second follows by integrating $(1-x)_+$ against the untilted measures. The identities $k b_k\le 4 B_k$, $k^2R_k=2B_k-b_k$ and (4) in Weighted.md prove the assertions. Fixed-coupling regular variation alone would not permit this change of $K$.

### Exclusion of the two outer regimes

Below $K_c$ write $\chi=\partial_h m(K,0)$, $\chi_4=\partial_h^3m(K,0)$. If
$$
 \frac{2-\chi_4/\chi}{N^2}\longrightarrow0, \tag{4}
$$
then (3) applies with $\rho=1$ and $a_N=\chi/N$. In fact $I_1=\chi$ and $I_2=(4\chi-\chi_4)/6$ for the first two inverse moments in [Susceptibility.md](Susceptibility.md). The second identity follows by subtracting the positive-field Stieltjes formula from its zero-field value, dividing by $\sinh^2 h$, and using monotone convergence. Jensen and the trivial upper estimate give
$$
 \frac{1}{1+\sinh^2(h) I_2/\chi}
 \le \frac{m(K,h)}{\chi\sinh h\cosh h}\le 1 .
$$
This proves the required linear response. For $K\le K_0<K_c$ the [tree bound](Susceptibility.md) and bounded susceptibility imply (4) uniformly.

Above $K_c$, put $m_+=m(K,0+)$ and $\chi_+=\sum_x\mathrm{Cov}_+(\sigma_0,\sigma_x)$. GHS gives $m_+\le m(K,h)\le m_++h\chi_+$, by integration in finite plus boxes or by monotone convergence of the nonnegative field-dependent covariances as the field drops to zero. Thus
$$
 \frac{\chi_+}{N m_+}\longrightarrow0 \tag{5}
$$
implies (3) with $\rho=0$ and $a_N=m_+$. Also, on every sequence $K_N\to K_*>K_c$ the limit $m(K_N,t/N)\to m_+(K_*)$ follows by squeezing between $m_+(K_*-\epsilon)$ and $m(K_*+\epsilon,t/N)$, using [Raoufi, Corollary 1](https://www.ihes.fr/~/raoufi/papers/AmenableIsing.pdf#page=4). For $K_N\to\infty$ use $m_+(K_N)\to1$. This and the preceding subcritical argument prove unconditional convergence of every fixed interior level.

## 2. Zero-field inputs for the quantitative claims

The following are hypotheses taken from recent manuscripts. We use no numerical value of a critical parameter, correction exponent, or predicted crossover function.

1. Assume $1/2<\Delta<3/4$, $0<E<3$. As $t=|K-K_c|\downarrow0$, on the disordered side assume $\chi=t^{-\gamma+o(1)}$, $-\chi_4=t^{-\nu(4y_h-3)+o(1)}$ with $\gamma=(3-2\Delta)\nu$. On the ordered side assume $m_+=t^{\nu\Delta+o(1)}$ and $\chi_+=t^{-\gamma+o(1)}$. See [Goel, high-temperature Theorem 1.1](https://hexagonmath.org/pdf/2612.03280v1#page=2), [ordered magnetization Theorem 1.1](https://hexagonmath.org/pdf/2612.04098v1) and [ordered susceptibility Theorem 1.2](https://hexagonmath.org/pdf/2612.04100v1#page=2).
2. For $R\ge1$ put $s_R^2=\mathrm{Var}_{K_c}(\sum_x e^{-|x/R|_2^2}\sigma_x)$, $b(R)=R^3/s_R$. Assume $s_R$ regularly varying with index $y_h$. Under the free zero-field law at $K$ write $X_R(f)=s_R^{-1}\sum_x f(x/R)\sigma_x$. For fixed smooth compactly supported tests assume joint convergence in moments to the same critical field $\Phi$ whenever $R\to\infty$ and $R\le t^{-\nu+\epsilon}$ for some fixed $0<\epsilon<\nu$, including $t=0$. Take $\Phi$ nontrivial on nonnegative tests. Assume also that the central mean in a plus box of radius $R$ is at most $C/b(R)$ throughout this regime. Fixed enlargements of $R$ are permitted by reducing $\epsilon$.

For the second input see [Huang, Theorem 1.1 and Section 14](https://hexagonmath.org/pdf/2612.02399v2), [Goel, disordered Lemmas 2.1 and 4.1 and Section 1.1](https://hexagonmath.org/pdf/2612.03280v1), and [Goel, ordered Theorem 2.5(i), Propositions 2.7 and 2.10 and Remark 2.13](https://hexagonmath.org/pdf/2612.04098v1). On the disordered side the plus bound follows by increasing the coupling to criticality. In the quoted window estimates any fixed positive tolerance is eventually allowed, which suffices for the joint limiting statement. These inputs are external to the argument and have not been independently proved here.

## 3. Passing from a zero-field window to the moving magnetic response

Under input 2, as $R\to\infty$ in its regime,
$$
 b(R)m(K,u/s_R)\ \longrightarrow M u^p \qquad(u>0) \tag{6}
$$
with a single $M>0$ for both sides. The fixed-critical version and the corresponding Lee–Yang measure scaling are stated in [Goel, magnetic Theorem 1.3](https://hexagonmath.org/pdf/2612.03270v2#page=3). Here is the argument needed for varying $K$.

Choose $f\ge0$ smooth in the unit cube with $\int f=1$ and $\mathrm{Var}(\Phi(f))>0$. Let $g_L$ be smooth cutoffs increasing in $L\ge2$, one on the cube of radius $L$, zero outside the cube of radius $2L$, between zero and one. The tilted expectation
$$
 \frac{\mathbb E_{K,0}[X_R(f)e^{uX_R(g_L)}]}
 {\mathbb E_{K,0}[e^{uX_R(g_L)}]}
 \longrightarrow A_L(u)=
 \frac{\mathbb E[\Phi(f)e^{u\Phi(g_L)}]}
 {\mathbb E[e^{u\Phi(g_L)}]} \tag{7}
$$
follows from the moment assumption. Indeed GHS and symmetry give sub-Gaussian exponential moment bounds for each nonnegative test in terms of its bounded zero-field variance, allowing termwise approximation by polynomials. Monotonicity gives $A_L(u)$ increasing in $L$ and positive by comparison with a small positive multiple of $f$.

For every site in the support of $f(x/R)$, compare the tilted and the uniform-field means by pinning the exterior of the radius-$LR$ cube to plus. The uniform mean dominates the tilted one and is bounded by the pinned one. The gain from adding these pins is largest at zero background field by GHS, by integrating covariances while turning on the exterior fields. The free zero-field mean vanishes, and a closer plus shell at distance $\lfloor (L-1)R\rfloor$ dominates the distant pins. All comparisons hold first in free boxes, then by exhaustion. Consequently the difference between $b(R)m(K,u/s_R) R^{-3}\sum_x f(x/R)$ and the left side of (7) is nonnegative with limsup at most
$$
 \limsup_{R\to\infty} C b(R)/b(\lfloor (L-1)R\rfloor)=C(L-1)^{-\Delta}.
$$
Thus the left side of (6) has the universal limit $A(u)=\lim_{L\to\infty}A_L(u)$ for the given normalization. At $K_c$ compare $R$ with $u^{-1/y_h}R$ and squeeze the fields by monotonicity, or use the inverse of the continuous strictly increasing $s_R$. This gives $A(u)=u^p A(1)$. In particular (7) gives the amplitude up to a cutoff error $C(L-1)^{-\Delta}$. No control of the speed of the lattice scaling limit at fixed $L$ is inferred.

## 4. Why the two scales separate

For any root sequence write $t=|K_N-K_c|$. If $t\ge N^{-\lambda+\eta}$ along a subsequence for some fixed $\eta>0$, then input 1 implies either (4) or (5) on a further subsequence. Indeed $(4\chi-\chi_4)/\chi=t^{-2\nu y_h+o(1)}$ on the disordered side and $\chi_+/m_+=t^{-\nu y_h+o(1)}$ on the ordered side. Both limits of $U_N$ contradict a fixed interior threshold. Thus $t\le N^{-\lambda+o(1)}$ in the upper-bound sense.

Conversely, if $t\le N^{-\lambda-\eta}$, choose $R$ by $s_R=N$. Then $R=N^{1/y_h+o(1)}\le t^{-\nu+\epsilon}$ for sufficiently small fixed $\epsilon>0$. Equations (6) and (3) give $U_N\to 2^{-p}$. This excludes any fixed threshold unequal to $2^{-p}$ in the inner region. At $K=K_c$ itself we have $3/4<2^{-1/3}<2^{-p}<2^{-1/5}<9/10$. Continuity from both ends proves the strict inequalities in (1), and the two exclusions give the claimed logarithmic rate. Finally $|\bar K_n-K_c|\le n^{-\lambda+o(1)}$ is at most $j^{-\lambda-\eta}$ for some $\eta>0$ at $j=\lfloor n^b\rfloor$. Apply (6) and (3) there, with $a_j=M/b(R)$, $s_R=j$, so $j a_j\to\infty$. This proves (2).

## 5. How far the available orders reach

[Computed table](../series/window.csv) from [window.py](../series/window.py). The root brackets are rational in $X$ by integer arithmetic. The displayed $K$ and inner ratios are rounded, and the inner index is $\lfloor\sqrt n\rfloor$.

| $n$ | $L_n$ | $H_n$ | Midpoint | Inner estimate of $p$ | $U_n(0.221654626)$ |
|---:|---:|---:|---:|---:|---:|
| 4 | 0.16338722 | 0.21540414 | 0.18939568 | 0.16144 | 0.91083 |
| 6 | 0.17788287 | 0.22078893 | 0.19933590 | 0.13952 | 0.90190 |
| 7 | 0.18234689 | 0.22204848 | 0.20219768 | 0.13379 | 0.89905 |
| 13 | 0.19599929 | 0.22455353 | 0.21027641 | 0.14847 | 0.88994 |

At $n=4$ the upper crossing lies below the conditional [plaquette lower endpoint](ResponseBound.md), and the ordering relative to the [Monte Carlo reference](https://arxiv.org/abs/1806.03558) switches between $n=6$ and $n=7$. The order-25 table supplies only $n=13$ and hence an inner index of three under this choice. These data do not establish the asymptotic exponent numerically. The construction isolates a part of the problem left open by a local fit of consecutive moments, namely how a moment scale can probe the critical law while the coupling is still moving.
