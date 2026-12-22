# A magnetic line in the three-dimensional critical Ising model

The host is the full zero-field cubic lattice at $K_c$. Apply a magnetic field only on the $n$ consecutive sites $I_n=\{e_1,\ldots,ne_1\}$. No bonds are removed. Define
$$
 X_n=\sum_{x\in I_n}\sigma_x,\quad V_n=E X_n^2,\quad P_n(t)=\log E e^{tX_n},\quad
 g(r)=E\sigma_0\sigma_{re_1},\quad s_r=r\sqrt{g(r)}.
$$
Let $N_n(t)$ count imaginary zeros $ia$ of $E e^{zX_n}$ with $0<a\le t$, including periodic translates and multiplicity. The first such angle is $a_{1,n}$. The nontrivial regime is one in which $V_n$ grows linearly but the scale of the nearest zeros is **larger** than $n^{-1/2}$. The variance alone then gives the wrong power.

## Conclusions and inputs

The finite-scale estimates below assume the following two real, zero-field bounds.

* For $1\le u\le r$, $c(r/u)^{p_-}\le g(u)/g(r)\le C(r/u)^{p_+}$ with $1<p_-\le p_+<3/2$.
* For two segments of length $b$ separated by at least $b$ intervening sites, the interaction of equal positive fields on them is bounded above by a constant $J$ independent of $b$ and field strength. In formulas, for their sums $X,Y$, $I(t)=\log E e^{t(X+Y)}-\log E e^{tX}-\log E e^{tY}\le J$. Only this aligned case of [LeeYang, (7)](LeeYang.md) is used. It can also be imposed directly.

Then
$$
 a_{1,n}\asymp s_n^{-1},\qquad
 N_n(B/s_r)\asymp n/r\quad (1\le r\le n) \tag{1}
$$
for one fixed sufficiently large $B$. For every $j\ge2$, $|\kappa_{2j}(X_n)|\asymp_j s_n^{2j}$. The line pressure $P(t)=\lim_n P_n(t)/n$ satisfies
$$
 \chi_\parallel=\sum_{k\in\mathbb Z}g(|k|)<\infty,\qquad
 \chi_\parallel t^2/2-P(t)\asymp 1/r\quad\text{at } t=1/s_r. \tag{2}
$$
Here $g(0)=1$. The upper bound on $p_+$ is the important short-distance condition for fourth and higher orders. The lower bound on $p_-$ is used to control the variance across large intervals.

**For limits with amplitudes** additionally assume the normalized bulk spin moments at pairwise distinct macroscopic points on the axis converge locally uniformly at every fixed even order. Divide a $2j$-point function at lattice spacing $1/r$ by $g(r)^j$. Assume $g(\lfloor ar\rfloor)/g(r)\to a^{-2\Delta}$ for $a>0$ with $1/2<\Delta<3/4$. These are specific inputs from the proposed full-space limit in [Huang, Theorem 1.1, Section 3.5 and Corollary 6.3](https://hexagonmath.org/pdf/2612.02399v2). The normalization here divides out the axial two-point amplitude. The two-power bounds follow also by regular variation with slack. The separated-field bound is a separate hypothesis, available from an arm estimate as in [Odds](Odds.md). We do not assume the existence of a continuum restriction of the spin field to a line.

Put $q=1/(1-\Delta)\in(2,4)$. There is a nonconstant entire function $\mathcal F$ and $0<A<\infty$ such that
$$
 \begin{aligned}
 \mathcal F_r(z)&=\exp[-z^2 V_r/(2s_r^2)]\,E\exp(z X_r/s_r)
       \longrightarrow \mathcal F(z),\\
 r\,[\chi_\parallel (t/s_r)^2/2-P(t/s_r)]&\longrightarrow A |t|^q,\\
 \frac{r}{n}N_n(t/s_r)&\longrightarrow
     \frac{A\sin(\pi(q-2)/2)}{\pi}\, t^q\qquad(t>0,\ r\to\infty,\ n/r\to\infty).
 \end{aligned} \tag{3}
$$
The first limit is locally uniform on the complex plane. Every fixed ordered positive zero, multiplied by $s_r$, converges to the corresponding zero of $\mathcal F$. The third limit counts zeros in a joint large-volume and small-field window. No differentiation of a zero count is asserted. The logarithmic slope $1-\Delta$ of the line field agrees with the renormalization-group prediction of [Parisen Toldin, Assaad and Wessel, Eq. (17)](https://arxiv.org/pdf/1607.04270#page=5). In contrast to the bulk-field Stieltjes transform in [Goel, Section 7](https://hexagonmath.org/pdf/2612.03270v2#page=15), here the quadratic response survives at zero field and must be removed before taking a scaling limit.

## 1. A short-distance bound for every connected order above two

This step applies on any ferromagnetic pair graph at zero field, with repeated insertions allowed. For a list of $2j$ labelled spins let $U$ be their joint cumulant. Choose any two labels $i,j$ and call the remaining list $D$, nonempty and even. Then
$$
 |U(i,j,D)|\le
 \sum_{\substack{E\subset D\\ |E|\ \mathrm{odd}}}
 |U(i,E)|\, |U(j,D\setminus E)|. \tag{4}
$$
Indeed differentiating $U(D)$ in a bond between the two sites gives $U(i,j,D)$ plus the products on the right with their original signs. This follows by taking field derivatives of $\partial_{K_{ij}}\log Z=\partial_{h_i}\partial_{h_j}\log Z+\partial_{h_i}\log Z\,\partial_{h_j}\log Z$. Insert a missing bond at strength zero if necessary. For equal sites the derivative is zero because $\sigma_i^2=1$. All products have the sign of $U(D)$, opposite to that of $U(i,j,D)$. The bond derivative has the weak sign of $U(D)$ by [Camia, Jiang and Newman, corrected Theorem 1](https://arxiv.org/abs/2611.09151). This proves (4), including coincidences. Pass to finite lists in the full lattice by exhaustion.

To restrict the cumulants to a line, at each application of (4) choose a **closest pair** in the current list. In a given term of the recursion draw an edge between those two labels and recurse on the two child lists, which contain one chosen label each. On a two-label leaf draw its pair edge. This produces a tree on all labels, since each split joins two disjoint child trees by one edge. Only the leaf edges contribute pair factors to the product.

Use continuum coordinates $x_i$ in a fixed bounded interval, rounded to sites $\lfloor r x_i\rfloor$, and $d_e=(1+|\lfloor r x_i\rfloor-\lfloor r x_j\rfloor|)/r$ for each edge. A normalized leaf pair is bounded by $C d_e^{-p_+}$, also for coincident sites. When the original order is at least four, every leaf has an immediate parent with splitting edge $f$ of length $d_f\le d_e$. Consequently
$$
 d_e^{-p_+}\le d_e^{-2p_+/3} d_f^{-p_+/3}.
$$
A splitting edge has at most two immediate leaf children. Every edge now carries exponent at most $2p_+/3<1$. Since $d_e\ge|x_i-x_j|$, a finite sum over all possible trees of products of $C(1+|x_i-x_j|^{-2p_+/3})$ dominates the normalized cumulant away from continuum diagonals. Each tree product is integrable by removing a degree-one vertex at a time. This also controls lattice coincidences in the step functions even though the limiting pair kernel alone is nonintegrable on the line.

Thus $|\kappa_{2j}(X_r)|\le C_j s_r^{2j}$ for $j\ge2$, without the separated-field input. Under the additional limit hypothesis, for every fixed $j\ge2$,
$$
 s_r^{-2j}\kappa_{2j}(X_r)\ \longrightarrow\
 \int_{[0,1]^{2j}} U_{2j}^{\rm cont}(x_1e_1,\ldots,x_{2j}e_1)\,d^{2j}x . \tag{5}
$$
Use rounding up for $I_r$, or translate by one lattice step. The integrand is the cumulant formed from the off-diagonal moment limits. The argument proves that no extra contact terms at collisions contribute at these orders. The same tree proof works for integration on a support of dimension $d$ with measure of each radius-$u$ ball at most $Cu^d$ if $2p_+/3<d$ and the pair has the corresponding distance bound.

## 2. Detecting the first zero when most of the variance is local

For any field support with spin sum $W$, all zeros are purely imaginary by the multivariate Lee–Yang theorem, approximation of inactive fields and passage to the limit. The paired product, with $a>0$ ranging over all the positive angles, gives
$$
 \log E e^{tW}=\sum_a\log(1+t^2/a^2),\qquad
 |\kappa_{2j}(W)|=2(2j-1)!\sum_a a^{-2j}.
$$
The same formulas hold after rescaling $W$. Uniformly on the real axis the error of the quadratic-plus-quartic Taylor polynomial is nonnegative and at most $|\kappa_6(W)|t^6/720$, by integrating the corresponding bound on $1/(1+u)$ for $u\ge0$.

For a long interval choose $b=\lfloor n/3\rfloor$ and the two separated segments in the hypothesis. Rescale their sums by $s_n$ and call them $X,Y$ in this paragraph. Then $v=E XY\ge c>0$, since all cross distances are at most $n$. By FKG and the interaction bound, $0\le I(t)\le J$. Write $k=\kappa_6(X+Y)$. Positivity of all sixth joint cumulants bounds the sum of the two individual sixth cumulants by $k$. The preceding remainder estimate yields
$$
 I(t)=vt^2+d t^4+E(t),\qquad |E(t)|\le k t^6/720 .
$$
In $16 I(t)-I(2t)$ the quartic term cancels. Hence $12 c t^2\le16J+C k t^6$. Fix $t$ large enough that the left side exceeds $16J+1$. It follows that $k\ge c'>0$. This argument does not require tightness of either rescaled sum. Monotonicity in the list of insertions by the cumulant signs now gives $\kappa_6(X_n)\ge c' s_n^6$. Bounded $n$ uses individual spins.

By Section 1, $\sum a^{-4}\le C s_n^4$, whereas $\sum a^{-6}\ge c s_n^6$. Their ratio is at most $a_{1,n}^{-2}$ and $a_{1,n}^{-4}\le\sum a^{-4}$. This proves the first-zero assertion of (1) and both bounds for each higher order via the paired product. Independently, [the matrix bound](RootFlow.md) gives $a_{1,n}\ge1/\rho((\sqrt{g(|i-j|)})_{i,j\le n})\gtrsim s_n^{-1}$ already for $p_+<2$.


## 3. From a finite interval to an arbitrary number of correlation scales

For real $t$ put
$$
 D_n(t)=V_nt^2/2-P_n(t)=\sum_a d(t^2/a^2),\qquad
 d(u)=u-\log(1+u)\asymp\min(u^2,u).
$$
For disjoint sets $B,C$, write $I_{B,C}(t)$ for their log interaction as above. Its quotient by $t^2$ equals the integral over $[0,1]^2$ of the covariance of the two sums at fields $ut$ on $B$ and $vt$ on $C$. FKG and GHS make this quotient nonnegative and nonincreasing for $t\ge0$. Thus
$$
 0\le D_{B\cup C}(t)-D_B(t)-D_C(t)
 \le t^2 E(X_B X_C). \tag{6}
$$
The observable $2P_n(t)-P_n(\sqrt2t)$ is also superadditive, since its cross term is $2I(t)-I(\sqrt2t)\ge0$. It removes the quadratic term without measuring $V_n$. Its single-zero kernel is $\log[(1+u)^2/(1+2u)]$.

Both $P_n$ and $D_n$ are superadditive on consecutive intervals with linear upper bounds at fixed real $t$. Their per-site limits are $P(t)$ and $D(t)=\chi_\parallel t^2/2-P(t)$, since $V_n/n\to\chi_\parallel$. Tile an interval of length $kn$ with $k$ intervals of length $n$, sum (6), divide by $kn$ and send $k$ to infinity. This gives the quantitative approximation
$$
 0\le D(t)-D_n(t)/n
 \le \tfrac12 t^2(\chi_\parallel-V_n/n)
 \le C t^2 n g(n). \tag{7}
$$
Indeed the missing variance per site is $2\sum_{d\ge n}g(d)+(2/n)\sum_{d<n}d g(d)$, summing positive distances. The two powers control the two sums separately.

At $t=1/s_r$, Section 2 gives $c\le D_r(t)\le C$ by the first zero and the fourth moment sum. Hence (7) proves (2). For $n\ge r$, superadditivity and $\lfloor n/r\rfloor\ge n/(2r)$ give
$$
 c n/r\le D_n(1/s_r)\le C n/r . \tag{8}
$$
To see that a comparable number of zeros must actually be present, write $a_-=1-p_+/2>1/4$ and $a_+=1-p_-/2<1/2$, so $c(v/u)^{a_-}\le s_v/s_u\le C(v/u)^{a_+}$ for $v\ge u$. For any large fixed $H$ and $r\ge 2H$ let $r'=\lfloor r/H\rfloor$. Angles $a\ge 1/s_{r'}$ contribute at most
$$
 C(s_{r'}/s_r)^4 D_n(1/s_{r'})\le C H^{1-4a_-} n/r
$$
to (8). For the small-angle tail set $r''=\lceil Hr\rceil$. Those $a\le1/s_{r''}$ contribute at most $C(s_{r''}/s_r)^2 D_n(1/s_{r''})\le C H^{2a_+-1} n/r$ by (7) and (2), even when $r''>n$. Take $H$ large. The remaining angles contribute a fixed fraction of (8), with each summand bounded by a constant depending only on $H$. Hence $N_n(B/s_r)\ge c_H n/r$ for fixed large $B$. The reverse follows directly from (8), as each counted zero contributes at least $d(1/B^2)$. For the bounded remaining $r$, enlarge $B$ so that the interval contains a full period with $n$ zeros. This proves (1).

## 4. The compensated entire function

Now assume the additional convergence inputs. The paired product gives
$$
 \mathcal F_r(z)=\prod_a (1+z^2/(a s_r)^2)e^{-z^2/(a s_r)^2}.
$$
For any complex $u$, $|(1+u)e^{-u}|\le e^{|u|^2/2}$ by $1+x\le e^x$. Section 1 gives a common bound $e^{C|z|^4}$. These functions form a normal family. The Taylor coefficients at zero of their logarithms converge by (5), with the first two orders removed, and thus those of the functions converge as well. Uniqueness of the entire subsequential limit proves convergence. At every real $t$, $\mathcal F_r(t)\ge\exp(-C t^4)$ by $d(u)\le u^2/2$, so
$$
 D_r(t/s_r)\to F(t):=-\log\mathcal F(t).
$$
In particular $F(1)>0$ by Section 2. For each fixed $k$, the first $k$ rescaled angles are bounded away from zero and infinity by (1), using there an interval scale equal to a sufficiently small fixed fraction of the sample length. Hurwitz or the argument principle on disjoint circles gives convergence of the ordered zeros including multiplicities. This proves the first part of (3).

No distributional convergence of $X_r/s_r$ is needed. Its variance is asymptotic to $\chi_\parallel/(r g(r))\to\infty$. In fact $X_r/\sqrt{V_r}$ converges to a standard normal by the cumulant bounds, the method of moments and Gaussian moment determinacy. The compensated function retains the nonquadratic part lost on that scale.

## 5. A common amplitude for the line pressure and the zero count

For $u>0$, apply (7) at $t=u/s_r$, $n=\lfloor Mr\rfloor$, with fixed $M\ge1$. It gives
$$
 0\le rD(u/s_r)-(r/n)D_n(u/s_r)
 \le C u^2 M^{1-p_-}.
$$
The second term on the left tends to $F(u M^{1-\Delta})/M$. Since $p_->1$, upper and lower limits of the first term agree. For $u=1$ call the limit $A\in(0,\infty)$ by (2). Replacing $M$ by $u^q M$ in the expression for $A$ gives
$$
 \lim_{r\to\infty}rD(u/s_r)=A u^q,\qquad
 A=\lim_{M\to\infty} F(M^{1-\Delta})/M,\quad
 0\le A-F(M^{1-\Delta})/M\le C M^{1-p_-}.
$$
The same limit holds for $(r/n)D_n(u/s_r)$ along **every** sequence $n/r\to\infty$ by (7). This proves the second part of (3) and controls the order of limits.

For the count, let $\nu=(r/n)\sum_a\delta_{(a s_r)^2}$ and $\beta=q/2\in(1,2)$. For $z>0$ the last result implies
$$
 \int d(z/x)\,d\nu(x)\to A z^\beta,\qquad
 \int\frac{d\nu(x)}{x(x+z)}\to A\beta z^{\beta-2}.
$$
The second follows by differentiating the convex functions of $z$ and dividing by $z$. Secant slopes on both sides justify convergence of derivatives. For fixed $n,r$ the series differentiates by summability of the fourth inverse powers. The finite measures $d\lambda=d\nu/[x(1+x)]$ on the compactified half-line have bounded mass by the value at $z=1$. The integrals of $(1+x)/(x+z)$ determine any weak limit uniquely by expansion around $z=1$, which gives every moment in $1/(1+x)$. The beta integral identifies that limit as
$$
 \frac{A\beta\sin(\pi(\beta-1))}{\pi}
 \frac{x^{\beta-2}}{1+x}\,dx
$$
with no endpoint atoms. Multiply back by $x(1+x)$ on $[0,t^2]$ and integrate to obtain (3). This transformation retains the first nonanalytic term even when the unsubtracted susceptibility is finite.

One consequence is the field response along the critical line,
$$
 \lim_{r\to\infty}\frac r{s_r}
 \big[\chi_\parallel u/s_r-P'(u/s_r)\big]=q A u^{q-1}\quad (u>0).
$$
Indeed $D_n$ is convex for real positive field by GHS and the variance maximum at zero. The limit $P$ is differentiable away from zero by Lee–Yang, for example by locally uniform convergence of the normalized derivatives in the right half-plane. For the latter, factor the degree-$n$ fugacity polynomial, whose roots have unit modulus. Its log derivative per site is uniformly bounded on compact subsets of that half-plane. Real convergence fixes every subsequential analytic limit. Apply the same secant argument to $rD(u/s_r)$.

The tree estimate and the variance subtraction express $A$ in terms of normalized zero-field continuum correlations. The value of $\Delta$ and the bulk free energy remain undetermined here. See the [finite periodic measurements](../layers/Line.md) for a different geometry.


## 6. Isolating the end correction and recovering the amplitude from the zeros

A slow convergence in Section 5 comes from the missing variance of pairs cut by the two ends. It can be subtracted explicitly. Set $p=2\Delta$ and $B_p=1/[(p-1)(2-p)]$. Then for real $u\ge1$,
$$
 \boxed{\quad 0\le F(u)+B_p u^2-Au^q\le C(1+\log u).\quad} \tag{9}
$$
In particular the estimator $[F(u)+B_p u^2]/u^q$ has error $O((1+\log u)/u^q)$, versus an error of leading order $B_p u^{2-q}$ for $F(u)/u^q$.

**Real fields across one cut.** For two touching length-$m$ intervals let $J_m(t)=P_{2m}(t)-2P_m(t)$. For $m=2d$, split each interval into halves. The interaction between the two unions is bounded by the sum of the four pair interactions. To see this, telescope first in the left pieces and then the right pieces. Each mixed difference is the integral of a covariance in the presence of nonnegative fields on the pieces previously added. Removing those fields increases it by GHS. The inner pair gives $J_d(t)$. The other three pairs have gap at least $d$ and each costs at most $\min(J,t^2d^2 g(d))$ by the second hypothesis and (6). A single pair of sites costs at most $t^2$. Consequently, for dyadic $n$ and integer $k\ge0$,
$$
 J_{2^kn}(u/s_n)\le C(1+\log u+k)\quad(1\le u\le s_n).
$$
Indeed each scale above $n$ costs at most a constant, while scales $d\le n$ contribute a sum bounded by $C\sum_{j\ge0}\min(1,u^2 2^{-j(2-p_+)})$. Doubling the interval therefore gives
$$
 0\le nP(t)-P_n(t)=\sum_{k\ge0}2^{-k-1}J_{2^kn}(t)\le C(1+\log u),\qquad t=u/s_n .
$$

**The exact missing variance.** Along the same sequence, regular variation and the two powers at zero and infinity yield
$$
 \frac{n\chi_\parallel-V_n}{2s_n^2}=
 \frac{\sum_{d\ge1}\min(d,n)g(d)}{n^2 g(n)}
 \longrightarrow\int_0^\infty\min(x,1)x^{-p}dx=B_p .
$$
Use $D_n(t)-nD(t)=nP(t)-P_n(t)-(n\chi_\parallel-V_n)t^2/2$ at fixed $u$ and send $n\to\infty$. Sections 4 and 5 already established full-sequence limits. The dyadic calculation thus proves (9) for the same $F,A$.

**The entire function has no residual quartic factor.** Let $b_k$ be the ordered positive angles of $\mathcal F$. At finite $n$, $\sum_k (s_n a_{k,n})^{-4}$ has a finite limit by (5). Fatou bounds $\sum b_k^{-4}$ by that limit. The difference $c_4\ge0$ would give
$$
 F(u)=c_4 u^4/2+\sum_k d(u^2/b_k^2).
$$
Indeed truncate after $k$ terms and use $|d(v)-v^2/2|\le v^3/3$. The remainder of this replacement on the tail is bounded by a constant times $u^6/(s_n a_{k+1,n})^2$, vanishing in the iterated limit because the zeros of an entire function with value one at zero cannot accumulate at a finite point. Since $F(u)\le A u^q$ and $q<4$, $c_4=0$. The identity theorem now gives
$$
 \mathcal F(z)=\prod_{k\ge1}(1+z^2/b_k^2)e^{-z^2/b_k^2}.
$$
Finally apply the convexity and Stieltjes argument of Section 5 to $T^{-q}\sum_k\delta_{(b_k/T)^2}$ as $T\to\infty$. Its $d(z/x)$ integral is $T^{-q} F(T\sqrt z)\to A z^{q/2}$. Hence
$$
 \#\{k:b_k\le T\}\sim\frac{A\sin(\pi(q-2)/2)}{\pi}T^q .
$$
Taking a continuum segment first and going far out in its zero sequence gives the same constant as going directly to the mesoscopic lattice window in (3).

### A two-point measurement without a short-distance subtraction constant

For even $n$, divide the interval into two touching halves with magnetizations $X_L,X_R$. At the lattice level
$$
 W_n=\operatorname{Cov}(X_L,X_R)=V_n/2-V_{n/2}
     =\sum_{d=1}^{n-1}\min(d,n-d)g(d).
$$
Already the two-power bounds imply $W_n\asymp s_n^2$, by the middle third for the lower bound and summing $d\,g(d)$ for the upper. In the regular variation limit the missing-variance identity gives
$$
 W_n/s_n^2\to B_p(2^{p-1}-1),\qquad
 a_{1,n}\sqrt{W_n}\to b_1\sqrt{B_p(2^{p-1}-1)} .
$$
In contrast $a_{1,n}\sqrt{V_n}\sim b_1\sqrt{\chi_\parallel/(ng(n))}\to\infty$. A cross covariance thus supplies a direct field scale even when the total variance is dominated by short distances. The limiting geometric factor here is for an interval in full space. A closed line winding around a finite torus has different pair counts and includes long-distance images.
