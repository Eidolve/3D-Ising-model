# A zero-free region from the entrywise square root of the two-point function

Consider a finite ferromagnetic pair Ising model with no fixed spins or background field. Write $G_{ij}=E_0\sigma_i\sigma_j$ and $F_{ij}=\sqrt{G_{ij}}$ **entry by entry**. There is no positive-semidefiniteness assumption on $F$. For a vector of complex site fields $z$ let $D=\operatorname{diag}(|z_i|)$. Then

$$
 \boxed{\ \rho(D^{1/2} F D^{1/2})<1\quad\Longrightarrow\quad Z(z)\ne0.\ } \tag{1}
$$

Here $\rho$ is the spectral radius. Only sites supporting the field enter the matrix. The expectation defining it includes all the other spins. At a purely imaginary starting field the same comparison holds for additional purely imaginary increments, with $G$ replaced by the truncated pair there. Section 2 uses zero-field ferromagnetic signs to allow general complex increments from zero.

## 1. A quadratic with no negative values

At arbitrary angles $\theta$ with $Z(i\theta)\ne0$ put
$$
 M_i=-i\langle\sigma_i\rangle,\qquad C_{ij}=\partial_{\theta_j} M_i,\qquad
 T_{ijk}=\partial_{\theta_k}C_{ij}.
$$
$C$ is the truncated pair and $T$ is symmetric. Spin reversal makes all three real. For distinct sites let $a,b,\bar b,\bar a$ be the four partial sums in the order $++,+-,-+,--$. The multivariate Lee–Yang theorem gives $|b|\le |a|$. Indeed pin $i$ plus by setting its negative-spin fugacity to zero. With other fugacities strictly inside the unit disk the polynomial in the fugacity of $j$ has constant term at least as large in modulus as its linear coefficient. Take the remaining fugacities to the circle by continuity. Thus
$$
 C_{ij}=\frac{|a|^2-|b|^2}{(\operatorname{Re}(a+b))^2}\ge0,\qquad C_{ii}=1+M_i^2 .
$$
Shift the angle at $k$ by $\phi$. The partition ratio is $\cos\phi-M_k\sin\phi$. For $u=\sin\phi/(\cos\phi-M_k\sin\phi)$ the new mean is $M_i+uC_{ik}$. Since $\partial_{\theta_j}u=u^2 C_{kj}$ at fixed $\phi$, the new pair equals
$$
 C_{ij}+u T_{ijk}+u^2 C_{ik}C_{kj}.
$$
All real $u$ occur with nonzero partition ratio. Take $(\cos\phi,\sin\phi)$ proportional to $(1+uM_k,u)$. Nonnegativity for every $u$ proves
$$
 |T_{ijk}|\le 2\sqrt{C_{ij} C_{ik} C_{kj}} . \tag{2}
$$
This includes repeated indices and applies on either side of any zero wherever the initial observables are defined.

## 2. Comparison with a matrix resolvent

Along $\theta(s)=\theta(0)+s v$, $v$ real, use $D=\operatorname{diag}(|v_i|)$ and $F(s)_{ij}=\sqrt{C_{ij}(s)}$. Until a first zero, (2) yields the entrywise integral inequality
$$
 F(s)\le F(0)+\int_0^s F(t)D F(t)\,dt .
$$
At possible zeros of entries, first differentiate $\sqrt{C_{ij}+\varepsilon}$, bound its derivative by the same unregularized product sum, then pass to the limit. The solution of $R'=RDR$ starting at $F(0)$ gives
$$
 F(s)\le R(s)=F(0)\sum_{j\ge0}(sD F(0))^j,\qquad
 s\rho(D^{1/2} F(0)D^{1/2})<1. \tag{3}
$$
Indeed on each compact interval where both sides exist the largest positive entry of $F-R$, or zero if none, is bounded by a constant times its own integral. The series has nonnegative terms and the nonzero eigenvalues of $DF(0)$ and $D^{1/2}F(0)D^{1/2}$ coincide. A first zero within this interval is impossible. All $M_i$ stay bounded by the diagonal estimate, whereas $d\log|Z|/ds=-\sum v_iM_i$ must have a pole.

Now start at zero and set $v_i=|z_i|$. By univariate Lee–Yang with nonnegative weights, all zeros in the $s$ plane of $Z(isv)$ are real. Zero weights follow by approximation and Hurwitz. Under (1) the Taylor series of $-\log[Z(isv)/Z(0)]$ has radius greater than one. The even signed joint cumulants of spins are nonnegative by [Camia, Jiang and Newman, (6) and Theorem 1](https://arxiv.org/pdf/2207.12247) with [erratum](https://arxiv.org/abs/2611.09151). Thus this series at $s=1$ majorizes the absolute multivariate log series at $z$. Exponentiating gives (1). The argument passes to fields supported on finitely many sites of a free infinite-volume state by convergence of the finite spin law and Hurwitz, or by applying the same proof to the marginal, whose Lee–Yang and cumulant properties pass to the limit.

## 3. Consequences for the bulk and for field profiles

On the simple cubic lattice with $0<K<K_c$, write $g(r)=G(re_1)$, $L=\max(1,\lceil \xi\rceil)$ for the axial exponential length rounded up, $\chi=\sum_x G(x)$ and $S_0=\sum_x\sqrt{G(x)}$. Then
$$
 \boxed{\quad \alpha\ge S_0^{-1}\ge c(\chi L^3)^{-1/2}.\quad} \tag{4}
$$
Here $\alpha$ is the radius in the **field**, half the angle of $e^{-2h}$. In any free subgraph with interactions bounded by $K$, the maximum row sum is bounded by $S_0$ by Griffiths. Take the free exhaustion using [Jiang and Newman, Theorem 1](https://arxiv.org/pdf/2210.03602). In $Q_L$ use Cauchy–Schwarz. Outside, use the axial comparisons and reflection log convexity, $G(x)\le g(\|x\|_\infty)$ and $g(L+k)\le g(L)e^{-k/\xi}$. The inner one-norm ball gives $L^3 g(L)\lesssim\chi$. Summing the outer shells proves (4). The argument works in any fixed dimension with the corresponding volume. For $K=0$ the bound gives $1$ versus the exact $\pi/2$.

More generally, let $P(t)=\log E_0\exp(t\sum w_i\sigma_i)$ for nonnegative weights of finite support, $R=\rho\big((\sqrt{w_iw_jG_{ij}})_{i,j}\big)$ where the spectral radius is taken on the whole displayed matrix. The paired Lee–Yang product yields, for $j\ge1$,
$$
 0\le \frac{(-1)^{j-1}P^{(2j)}(0)}{(2j-1)!}\le P''(0)\,R^{2j-2}.
$$
Indeed every positive imaginary zero $ia$ satisfies $a^{-1}\le R$. For the bulk, replace $P$ by the pressure and $R$ by $S_0$ using the moment limit in [LeeYang, Section 5](LeeYang.md). No arm or bubble estimate enters these upper bounds. In a free cube of side $n\le L$, the variance bound $\alpha_n^{-2}\le n^3\chi_n/2$ already suffices. The older arbitrary-real-background strip in [LeeYang, Section 2](LeeYang.md) has a different scope.

For comparison, importing [Huang's one-bubble inequality, Theorem 1.1](https://hexagonmath.org/pdf/2612.01421v1#page=2) supplies the other direction in different spatial quantities. With $B=\sum G^2$,
$$
 \frac{(3-\sqrt3)\chi^4}{4B}\le -p^{(4)}(0)\le6\chi/\alpha^2,\qquad
 S_0^{-1}\le\alpha\le \sqrt{\frac{24B}{(3-\sqrt3)\chi^3}} .
$$
The upper estimate matches (4) to a constant if $B\lesssim\chi^2/L^3$, the separate step discussed in [Bubble](Bubble.md). The angular argument alone need not give comparable upper and lower estimates.

On $n$ sites set all bonds to $b/n$ for fixed $0<b<1$. The direct bond gives $G_{ij}\ge\tanh(b/n)$, hence $R\gtrsim\sqrt n$ for unit weights. Yet the first angle is uniformly bounded below. To see this without invoking a mean-field solution, eliminate one spin with a cavity ratio. If the half log odds at a neighbour are $h$, its contribution on telescoping a shift from $-J$ to $+J$ in the remaining graph is $\operatorname{arctanh}(\tanh J\tanh h)$. For $|\operatorname{Im}h|\le u<\pi/2$ its imaginary part has modulus at most $\arctan(\tanh J\tan u)$, by the argument difference of $\cosh(h\pm J)$, maximized at zero real part. Choose $u$ small enough that $d=u-b\tan u>0$. Induction on the remaining spins shows all half log odds have imaginary parts at most $u$ for input fields of imaginary parts at most $d$, allowing arbitrary real shifts. The sum of neighbour contributions is at most $b\tan u$. At each induction step the two conditioned sums are nonzero by the smaller graph result and their ratio cannot be $-1$. This proves the uniform bound. Spatial control matters for a converse.

## 4. The spatial response at a moving imaginary field


Use the notation of [EdgeResponse](EdgeResponse.md). Fix $0<K<K_c$, $0<y<\alpha$ and $s=\alpha-y$. Write $C(x,z)$ for the truncated pair at uniform field $iy$, $M=-ip'(iy)$ and $\chi=p''(iy)$. Let $T_{ijk}=\partial_{y_k}C(i,j)$, so $T$ is symmetric. All imaginary-angle derivatives below are real. In particular $T\ge0$ and $\sum_{j,k}T_{0jk}=\chi'$ by the signed cumulant property in Section 7 of that note. These statements follow first on finite boxes from the nonnegative Taylor series and then by monotone convergence. Derivatives can be passed to the limit by the same series at any larger angle strictly below $\alpha$.

Put $t=\tan y/(1+M\tan y)$. Then

$$
 2t\max\{C(i,k)C(j,k),C(i,j)C(k,j),C(j,i)C(k,i)\}
 \le T_{ijk}\le 2\sqrt{C(i,j)C(j,k)C(k,i)}.
 \tag{5}
$$

For the lower bound take a finite box and shift the angle at $k$ by $-\theta$. With $u=\sin\theta/(\cos\theta+M_k\sin\theta)$ the shifted pair is $C(i,j)-u T_{ijk}+u^2 C(i,k)C(j,k)$. As $\theta$ increases from zero to $y$ all angles remain nonnegative, and the covariance is nonincreasing by the signed joint cumulant expansion, dominated by its convergent homogeneous expansion. Since $u$ increases, the quadratic has nonpositive derivative at $\tan y/(1+M_k\tan y)$. Pass to the bulk and permute indices. In particular
$$
 C(i,j)\ge t^2 C(i,k)C(k,j).
$$
Thus $-\log(t^2 C(0,x))$ is subadditive in displacement. Its value at zero need not be zero.

### A differential inequality for the square root of the pair

Write $D_x=\sqrt{C(0,x)}$ and $S=\sum_x D_x$. By the exponential tail in [EdgeResponse, (9)](EdgeResponse.md), $S$ is finite and locally bounded for $y<\alpha$. Since $K>0$, every $D_x$ is strictly positive. Equation (5) gives
$$
 0\le D'_x\le(D*D)_x,\qquad S'\le S^2.
$$
The convolution at any larger angle inside the gap dominates the derivative series. Since $S^2\ge\chi\to\infty$, integration gives
$$
 \boxed{\quad S\ge(\alpha-y)^{-1}.\quad} \tag{6}
$$

Define $\ell_q=(1+\sum_x |x|^q C(0,x)/\chi)^{1/q}$. Cauchy–Schwarz with weight $1+(|x|/\ell_q)^q$ for $q>3$ implies $S^2\le C_q\chi\ell_q^3$. Hence
$$
 \chi\ell_q^3\ge c_q s^{-2}\quad(q>3),\qquad
 \ell_q\ge c_K s^{-1/4}\quad(q>3).
$$
The second inequality uses $\chi\le C_K s^{-5/4}$.

### A bound at the second moment

By Young's convolution inequality and Hölder,
$$
 \chi'\le2\sum_{i,j}D_i D_j D_{i-j}
 \le2\Big(\sum_i C(0,i)^{3/4}\Big)^2
 \le C\chi^{3/2}\ell_2^{3/2}.
$$
Indeed use $W_i=1+(|i|/\ell_2)^2$ and $\sum W_i^{-3}\le C\ell_2^3$. If $\chi\asymp s^{\sigma-1}$ with $\sigma<1$, convexity gives $\chi'\gtrsim s^{\sigma-2}$ by comparison with the value at $\alpha-As$ for large fixed $A$. Consequently
$$
 \ell_2\gtrsim s^{-(1+\sigma)/3}.
$$
This is one direction of the expected edge hyperscaling relation. In particular it applies under a density comparable to a power $\sigma\in[-1/4,1/2]$. With only the logarithmic exponent of $\chi$, replace $As$ by $s^{1-\epsilon}$ and let $\epsilon\downarrow0$ to get the corresponding lower logarithmic exponent for $\ell_2$.

Without an exponent assumption let $R=As^{-1/2}\log(1/s)$, $A$ a sufficiently large constant. By Cauchy–Schwarz on dyadic annuli and the exponential tail in [EdgeResponse, (9)](EdgeResponse.md), the contribution to $S$ outside this ball is bounded by $C_K\sqrt\chi R^{3/2}e^{-c_K R\sqrt s}=o(s^{-1})$. Inside it,
$$
 S/2\le\Big(\sum_{|x|\le R}(1+|x|^2)^{-1}\Big)^{1/2}
 \Big(\sum_x(1+|x|^2)C(0,x)\Big)^{1/2}
 \le C R^{1/2}\chi^{1/2}\ell_2 .
$$
Combine this with (6) and $\ell_2\ge c_K\chi^{1/5}$ from the nearest-neighbour shift. Since $\chi\le C_K\ell_2^5$, one obtains
$$
 \boxed{\quad \xi_2(iy)\ge c_K s^{-3/14}\log^{-1/7}(1/s).\quad}
$$
If $M$ is bounded, $\chi\le C_K\ell_2^3$ gives $\xi_2(iy)\ge c_K s^{-3/10}\log^{-1/5}(1/s)$.

### An exponential length without reflection positivity at imaginary field

Set $b(x)=-\log(t^2 C(0,x))$. Subadditivity and $b(0)\ge0$ give
$m(x)=\lim_{n\to\infty}b(nx)/n=\inf_n b(nx)/n$. This is positive for nonzero lattice vectors by the exponential tail, finite by $C\ge G$, symmetric, subadditive and homogeneous for integer multiples. It extends by rational homogeneity and continuity to a norm. Reflection in the coordinate axes and the triangle inequality imply $m(x)\ge m(e_1)\|x\|_\infty$ by averaging over the signs of the other coordinates. Put $\xi_{\exp}=1/m(e_1)$. Thus
$$
 D_x\le (M+\cot y)e^{-\|x\|_\infty/(2\xi_{\exp})},\qquad
 s^{-1}\le S\le C_K(1+M)(1+\xi_{\exp})^3
$$
near the edge. For $M\ge2D_K$, [EdgeResponse, (12)](EdgeResponse.md) gives $m(e_1)\le\log((M+D_K)/(M-D_K))\le C_K/M$. Therefore $1+M\le C_K(1+\xi_{\exp})$. Together with the upper tail,
$$
 c_K s^{-1/4}\le \xi_{\exp}\le C_K s^{-1/2}.
$$
Bounded $M$ improves the lower power to $1/3$. This argument does not identify the exponential and second-moment lengths.
