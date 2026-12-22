# Three observed spins and the thermal derivative of susceptibility

For a cubic Ising ferromagnet the response of the nearest-neighbour correlation to a uniform field admits a strictly stronger local upper bound than the two-site estimate. The improvement comes from keeping one more site when conditioning two replicas. The local result below involves no computer-assisted shell input. Applying it to the numerical critical coupling uses a separate, explicitly stated hypothesis.

## 1. The finite-volume inequality

Use the nearest-neighbour Ising model on an even cubic torus of side $L\ge6$, coupling $K>0$ and uniform dimensionless field $h$. Let $i,j,s,r$ be cyclically ordered corners of a unit plaquette. Write
$$
 m(h)=\langle\sigma_i\rangle_h,\quad
 G(h)=\langle\sigma_i\sigma_j\rangle_h,\quad
 D(h)=\langle\sigma_j\sigma_r\rangle_h,\quad
 T(h)=\langle\sigma_i\sigma_j\sigma_r\rangle_h .
$$
Set $g=G(0)$, $d=D(0)$, $\chi=m'(0)$, $z=T'(0)/\chi$, $\beta=G''(0)/(2\chi^2)$ and $y=D''(0)/(2\chi^2)$. Commuting derivatives of the per-site log partition function gives
$$
 \frac{d}{dK}(-1/\chi)=6\beta .
$$

**Proposed inequality.** For every $K>0$,
$$
 \boxed{\displaystyle
 \beta\le \frac{1-g}{1+g}
 -\frac{(g^2-d^2)(d-g^2)(1-g)}{g(1-d)^2(1+d)(1+g)}
 -\frac{g(d-g^2)}{(1-d)^2(1+d)}
       \left(z-\frac{d}{g}\right)^2.}
 \tag{1}
$$
Both denominators are positive. The second term subtracts a strictly positive amount by Section 2. Thus the bound gains information even if the three-spin response $z$ is unknown.

**Proof.** Draw independent replicas $\sigma,\tau$. For the disagreement set $A=\{v:\sigma_v\ne\tau_v\}$, its weight is proportional to
$$
 Z_A(2K,0)\, Z_{A^c}(2K,2h)
$$
on the respective induced graphs. Given $A$, the first spin configuration has independent restrictions to these two graphs with the displayed couplings and fields.

This law on sets is log-supermodular. In a common ambient box, put zero fields and interactions on missing sites. The log partition function is supermodular in nonnegative edge and site parameters by the second Griffiths inequality. The coordinatewise minimum corresponds to the intersection, and the coordinatewise maximum is dominated by the union's parameters. The isolated-spin factors cancel. This argument also applies on taking complements and to the product. Fixing any membership bits preserves the lattice condition.

Whenever $i,j\in A$, the conditional pair mean is the correlation on $A$ at coupling $2K$ and zero field, increasing with $A$. The derivative in $h$ of the log weight before normalization is twice the expected total spin on $A^c$ at field $2h$, decreasing with $A$ for $h\ge0$ by Griffiths monotonicity. Their covariance is nonpositive by FKG **also after fixing the membership of $r$ either way**. This extends the two-site argument of Hübner [1, Lemma 3].

To see the gain explicitly, write $m,G,D,T$ for the four observables at $h$. Expanding the indicators $(1\pm\sigma_v\tau_v)/2$ gives
$$
\begin{aligned}
 Q&=\mathbb E[\sigma_i\sigma_j\mid i,j\in A]
 =\frac{2(G-m^2)}{1+G^2-2m^2},\\
 Q_0&=\mathbb E[\sigma_i\sigma_j\mid i,j\in A,\ r\notin A]
 =\frac{2(G-GD-m^2+mT)}{1-D^2-m^2+T^2},\\
 Q_1&=\mathbb E[\sigma_i\sigma_j\mid i,j,r\in A]
 =\frac{2(G+GD-m^2-mT)}{1+2G^2+D^2-3m^2-T^2}.
\end{aligned}
$$
For example, the numerator of $Q_1$ before cancellation of the common factor $1/8$ is the sum of two copies each of $G$, $GD$, $-m^2$ and $-mT$. All three quotients are nonincreasing at nonnegative field.

Let $w=m(h)^2$. By spin flip and analyticity in finite volume,
$$
 G=g+\beta w+O(w^2),\quad D=d+yw+O(w^2),
 \quad mT=zw+O(w^2),\quad T^2=z^2w+O(w^2).
$$
The linear coefficient of $Q$ is nonpositive, giving $\beta\le(1-g)/(1+g)$. Put $c=1+2g^2+d^2$. The corresponding conditions for $Q_0,Q_1$ are $a_k\beta+b_k y\le R_k$ with
$$
\begin{aligned}
 a_0&=1-d, & b_0&=-g(1-d)/(1+d),
 &R_0&=1-z-g(1-z^2)/(1+d),\\
 a_1&=(1+d)(1-4g^2/c), & b_1&=g(1-2d(1+d)/c),
 &R_1&=1+z-g(1+d)(3+z^2)/c.
\end{aligned}
$$
By Section 2, $d\le g$ and $1+2g^2-2d-d^2\ge(1-g)^2>0$, hence $b_1>0$ and $b_0<0$. Multiply the first row by $b_1$ and the second by $-b_0$. The coefficient of $y$ cancels. The coefficient of $\beta$ is $a_0b_1-b_0a_1=2g(1-d)^2/c$. Completing the square in $z$ in the resulting quotient $(b_1R_0-b_0R_1)/(a_0b_1-b_0a_1)$ gives (1).

### Removing the three-spin response without discarding its sign

One can make (1) sharper than the estimate obtained by simply omitting its last square. In fact
$$
 \boxed{\displaystyle
 \beta\le \frac{1-g}{1+g}
 \left(1-\frac{g(1-d)(d-g^2)}{(1+d-2g^2)^2}\right).} \tag{1a}
$$
To see this, condition on $i,j\in A$, $r\notin A$. Given $A$, the pair $\sigma_i\sigma_j$ and the common spin $\sigma_r=\tau_r$ live on separate graphs. Their means respectively increase and decrease with $A$ when $h\ge0$. By FKG the covariance is nonpositive, so additionally fixing the common spin at $+1$ gives a pair mean $Q_+$ at most the mean $Q_-$ for $-1$.

For $s=\pm1$, set $U=1+sm$, $V=m+sG$, $W=m+sD$, $X=G+sT$. The unnormalized law of the pair at fixed $\sigma_r=s$ in a single replica is $U+V\sigma_i+W\sigma_j+X\sigma_i\sigma_j$. Multiplying by its simultaneous spin flip in $i,j$ gives
$$
 Q_s=\frac{2(UX-VW)}{U^2-V^2-W^2+X^2}.
$$
At $h=0$ both means agree. Comparing the coefficients of $m$ yields
$$
 z\le z_*:=\frac{d(1+d-2g)+2g(1-g)}{1+d-2g^2},\qquad
 \frac{d}{g}-z_*=
 \frac{(1-g)[d(1+d)-2g^2]}{g(1+d-2g^2)}\ge0
$$
by (2). Substituting $z_*$ for $z$ in the last square of (1) and collecting factors proves (1a).

The right-hand side is attainable if one retains only the observed correlations and the common linear response of the three sites. Indeed, the three-spin marginal at $h=0$ is proportional to $1+g\sigma_i(\sigma_j+\sigma_r)+d\sigma_j\sigma_r$. It is a pairwise ferromagnet: the logarithm contains only constant and pair terms by spin reversal, and all three conditional odds ratios are at least one by $d\ge g^2$ and $g(1-d)\ge0$. On this triangle apply fields
$$
 (h_i,h_j,h_r)=\frac{t}{1+d-2g^2}(1+d-2g,\ 1-g,\ 1-g).
$$
All three magnetizations are $t+O(t^3)$, and the triple mean is $z_*t+O(t^3)$. In each of $Q_0,Q_1$ the set $A$ is now completely specified. The two conditional pair means are constant in $t$. Thus both rows used to obtain (1) hold with equality to second order, and (1a) is attained. This example allows site-dependent fields and does not assert sharpness on cubic tori. Further improvement requires some information about the discarded environment or additional lattice constraints.

## 2. Two geometric constraints

The square supplies
$$
 \boxed{d(1+d)\ge 2g^2,\qquad
 g-d\ge\tfrac12\tanh(2K)(1-g)^2.} \tag{2}
$$
For the first, condition on $\sigma_i=+1$. Then the covariance of $j,r$ equals $d-g^2$. Further conditioning on the binary spin $s$ gives nonnegative residual covariance by FKG. The covariance of the two conditional means is the product of their covariances with $s$ divided by the variance of $s$. By spin reversal and square symmetry this is $g^2(1-d)^2/(1-d^2)$. Rearrangement proves the first assertion.

For the second, reflect across the perpendicular midplane of $ij$, exchanging $i,j$ and $r,s$. In an even torus this involution splits the sites into pairs. Fix their products and retain one half. A reflected pair of noncrossing bonds induces coupling $K(1+\epsilon_x\epsilon_y)$ between the retained spins, where $\epsilon$ denotes the prescribed pair sign. Crossing bonds give constants. If both specified pairs disagree, the retained edge $ir$ has coupling $2K$. Conditional on all pair signs with those two disagreements, its correlation is at least $\tanh(2K)$ by Griffiths. Therefore
$$
 g-d=\tfrac12\langle(\sigma_i-\sigma_j)(\sigma_r-\sigma_s)\rangle
 \ge 2\tanh(2K)\Pr(\sigma_i\ne\sigma_j,\ \sigma_r\ne\sigma_s).
$$
The joint probability is at least $(1-g)^2/4$ by the second Griffiths inequality for the products $\sigma_i\sigma_j$ and $\sigma_r\sigma_s$. This proves (2).

## 3. Conditional numerical application

[Shell.md](Shell.md) replaces the even part of the input below. It gives $H=282100$ with the same slope and a target constant $428000$ for Section 4, conditional on the upstream odd argument. Both parameter pairs are computed in `square_bound.py`. The original comparison is retained here to isolate the gains.

The **only external numerical hypothesis** in this application is the following zero-field infinite-volume inequality from [1, Section 3.1, equation (4), pp. 6–7], at the exact coupling specified in its Section 2.3:
$$
 a=\frac12\log\frac{1703471429734}{2^{40}},\qquad
 \chi(a)\le H+B g(a),\qquad
 H=309560.670002439,\quad B=1785838 .
 \tag{3}
$$
Here $g(a)$ is the nearest-neighbour pair mean and $\chi(a)$ includes the self term. The cited calculation uses the binary64 and contraction assumptions of [1, Section 2.5, pp. 4–5]. This hypothesis is stronger than knowing a quoted lower endpoint for $K_c$. The argument does not directly improve a result supplied only in the form of an interval.

For $K\ge a$, $\tanh(2K)/2\ge1/5$ by rational comparison. For an additional constraint on $d$, take a free $4\times4\times9$ cuboid. In every layer index the sites by $x+4y$ with $0\le x,y\le3$. Along each of the four sides retain the middle edge and add a three-edge detour one step straight outwards, one step along that edge and one step back. All added sites are distinct. Keep no other bonds outside the box. At coupling $K_0=\tfrac12\log(110/71)<a$ this finite graph embeds with no repeated vertices for $L\ge10$. By Griffiths monotonicity, its central face-diagonal correlation is a lower bound on $d$ for all $K\ge a$.

An ordinary edge has equal and unequal spin weights $p=110,q=71$, up to a constant. Summing each isolated detour gives the weights $(p+q)^3\pm(p-q)^3$, again up to a constant. Write $W$ for the resulting vector of in-layer weights and $V$ for the tensor power of 16 matrices with diagonal $p$ and off-diagonal $q$. Starting at $x=W$, apply $x\gets Vx$ four times, multiplying pointwise by $W$ between successive applications. The central law is proportional to $W x^2$ by reflection. Grouping this law by agreement of bits 5 and 10 gives a face-diagonal correlation whose floor to twelve places is $0.160231785312$. The calculation uses integers and gives $d>4/25$.

On every even torus of side $L\ge10$ and $K\ge a$,
$$
 (H+B g)\beta\le447000. \tag{4}
$$
The exact [rational calculation](response_bound.py) uses (2), the first two terms of (1), and the ordinary two-site estimate where it suffices. Here is the complete interval argument. Cover $(g,d)$ by $[l,r]\times[u,v]$ starting with $[0,1]\times[4/25,1]$. Decrease $v$ to at most $r-(1-r)^2/5$. Discard empty rectangles and those with $v(1+v)<2l^2$. The excess allowed by the two-site bound after multiplying by $1+g$ is
$$
 (H+B g)(1-g)-447000(1+g).
$$
This concave quadratic attains its maximum on the interval at its clamped vertex. If the maximum is positive, require $u>r^2$ and $l>v$. Then a lower bound on the subtracted improvement after weighting is
$$
 \frac{(H+B l)(1-r)(l^2-v^2)(u-r^2)}
 {r(1-u)^2(1+v)} .
$$
If this covers the maximum, (4) follows. Otherwise bisect the longer side, also when the requirements for the improvement fail. The calculation ends after 232 terminal rectangles using rational arithmetic only.

Write $g_L(K),\chi_L(K)$ for the finite-torus values. Since $g_L$ is nondecreasing, integration from $a$ to $K_c$ gives
$$
 \frac1{\chi_L(a)}-\frac1{\chi_L(K_c)}
 \le\frac{6\cdot447000}{H+B g_L(a)}(K_c-a).
$$
For clarity, finite $\chi(a)$ in (3) implies $a<K_c$. The free susceptibility is finite below criticality and diverges at criticality [2, Theorem 2.1 and Proposition 2.2, together with critical continuity in [3]]. For the corresponding periodic limits one may use [1, Section 3.3]. A finite cube whose Simon–Lieb exit sum is below one exists by summability at $a$. For sufficiently large periodic cubes it embeds with all exit edges, and iteration controls the tails of the two-point sum uniformly. Local convergence follows by uniqueness, giving $\chi_L(a)\to\chi(a)$ and $g_L(a)\to g(a)$. At $K_c$, bond monotonicity bounds $\chi_L(K_c)$ below by each fixed embedded free-box sum, giving divergence.

Taking these limits and applying (3) yields the proposed implication
$$
 \boxed{\quad K_c\ge a+\frac1{6\cdot447000}>0.2189014128559430.\quad}
$$
The decimal comparison uses the positive Taylor sum for $\operatorname{arctanh}((1703471429734-2^{40})/(1703471429734+2^{40}))$ through degree 31. No binary64 arithmetic enters this last comparison. The input (3) remains conditional on the external calculation. With the geometric inequalities (2) alone, starting the same calculation at the unit square with constant $449000$ gives $0.2189014111951142$. Thus the local three-spin inequality already yields an improvement independently of the cuboid calculation, given (3).

Hübner used $455444.512849196$ in place of $447000$, giving $0.2189014059427234$. The gain is about $6.91\times 10^{-9}$ in $K_c$, or $1.89\%$ of the small extension beyond $a$. The near-critical uncertainty is still dominated by establishing (3) closer to the transition. No optimality, priority or record claim is made.

## 4. Retaining the entire plaquette

The fourth corner gives a further gain. Under the same geometry and $K\ge a$, the stronger result is
$$
 \boxed{(H+Bg)\beta\le442000.} \tag{5}
$$
The calculation reuses $d\ge4/25$ from the integer transfer in Section 3. The rest of this section is a finite-volume argument independent of the external shell estimate.

Label the cyclically ordered sites $0,1,2,3$ by bits $1,2,4,8$. Put $E=\langle\sigma_0\sigma_1\sigma_2\sigma_3\rangle_h=e+u w+O(w^2)$. The new zero-field constraint is
$$
 e\ge g^2,\quad
 (1-e)^4\ge\big[(1+2d+e)^2-16g^2\big](1-2d+e)^2. \tag{6}
$$
The first follows from Griffiths. For the second fix the membership of the four sites so that $0,1\in A$ and $2,3\notin A$. The two edge products then have nonpositive covariance. Indeed they are conditionally independent given $A$, and their conditional means vary in opposite directions under inclusion. Write the logarithm of the zero-field four-spin marginal as a constant plus edge, diagonal and four-spin terms with coefficients $J,F,\lambda$, respectively. Multiplying this marginal by its flip on $0,1$ leaves weights proportional to
$$
 \exp(2J(P+R)+2\lambda PR),\quad P=\sigma_0\sigma_1,\quad R=\sigma_2\sigma_3 .
$$
The multiplicity of each $(P,R)$ is four. Hence nonpositive covariance implies $\lambda\le0$. Expanding the marginal as $[1+g\sum_{\rm edges}\sigma_i\sigma_j+d\sum_{\rm diagonals}\sigma_i\sigma_j+ePR]/16$ gives $\exp(8\lambda)$ equal to the right side of (6) divided by $(1-e)^4$.

For a subset $S$ of the plaquette let $M_S$ be the single-replica expectation of the spin product. For a fixed mask $I$ of disagreements within the plaquette and observable mask $T\subseteq I$, define
$$
 N_{I,T}=\sum_S(-1)^{|S\cap I|}M_S M_{S\triangle T},
 \qquad D_I=N_{I,\varnothing}.
$$
Expanding the four membership indicators shows that $N_{I,T}/D_I$ is the conditional mean of the first replica's product on $T$. As in Section 1, this mean is nonincreasing for $h\ge0$ by Griffiths and FKG. This holds for the four-spin product too.

Use just three choices of $(I,T)$ in decimal mask notation,
$$
 (3,3),\quad(7,3),\quad(15,15).
$$
The even moments by type are $1,g+\beta w,d+yw,e+u w$ through first order. The odd moments are $m$ and $zm+O(m^3)$. Taking the coefficient of $w$ in $D_I(0)N_{I,T}(h)-N_{I,T}(0)D_I(h)$ yields rows
$$
 A_k\beta+B_k y+C_k u+a_k z+b_k z^2-t_k\le0.
$$
This coefficient extraction is implemented in [square_bound.py](square_bound.py). Multiply the rows by the entries of the cross product $v=(B_k)_k\times(C_k)_k$. Write $\Delta=v\cdot A$, $\alpha=v\cdot a$, $b=v\cdot (b_k)_k$ and $t=v\cdot(t_k)_k$. This removes both unknown even responses. Set
$$
 L_0=1+d-2g^2,\quad Z=d(1+d-2g)+2g(1-g),\quad W=309561+Bg.
$$
In the region where neither the two-site bound nor (1a) suffices, the integer calculation below proves
$$
 v_k>0,\quad\Delta>0,\quad b>0,\quad -\alpha L_0-2b Z>0,
$$
$$
 442000\Delta L_0^2-W(tL_0^2-\alpha Z L_0-b Z^2)>0.
$$
Thus $\Delta\beta\le t-\alpha z-bz^2$ and its right side is increasing up to $z_*=Z/L_0$. The upper bound on $z$ from Section 1 proves (5), since $W\ge H+Bg$ and $\beta\ge0$ by Griffiths applied to the two-spin terms of the squared total spin at zero field.

**Integer polynomial calculation.** If $g\ge2/5$, the decreasing quadratic $W(1-g)-442000(1+g)$ on that interval is already negative at $2/5$. By (2) and $d\ge4/25$, $g>1/4$. For $g\le2/5$ we have $d\le2/5-(3/5)^2/5<1/3$ and $e\ge g^2$. Cover the box
$$
 [1/4,2/5]\times[4/25,1/3]\times[1/16,1].
$$
On each subbox discard if one of the following polynomials is strictly negative throughout:
$$
\begin{aligned}
 &5(g-d)-(1-g)^2,\quad d(1+d)-2g^2,\quad e-g^2,\\
 &(1-e)^4-\big[(1+2d+e)^2-16g^2\big](1-2d+e)^2,\\
 &P=W(1-g)-442000(1+g),\\
 &P L_0^2-W(1-g)g(1-d)(d-g^2).
\end{aligned}
$$
The first four exclude infeasible boxes. The last two already prove (5) by the two-site estimate or (1a). Otherwise establish strict positivity of the seven polynomial expressions above or bisect the longest side and repeat. The script terminates with 405 leaves.

Signs use tensor-product Bernstein coefficients. On $[l/q,r/q]$ the degree-$n$ coefficients of $x^j$, scaled by $n!q^n$, are
$$
 q^{n-j}\sum_{s=0}^{\min(j,k)}
 \binom js l^{j-s}(r-l)^s\binom ks\frac{n!}{\binom ns},\qquad 0\le k\le n.
$$
After bisection the left child's coefficients, scaled by a further $2^n$, are $2^{n-k}\sum_{j=0}^k\binom kj c_j$. Reversing the input and output gives the right child. All scalings are positive. Bernstein basis functions are nonnegative and sum to one, justifying the coefficient comparisons. The script uses NumPy object arrays for exact Python integers and SymPy polynomial rings over the integers.

Using (5) in the integration of Section 3 yields, **conditional on (3)**,
$$
 \boxed{K_c\ge a+\frac1{6\cdot442000}>0.2189014170737720.}
$$
This improves the quoted Hübner endpoint by about $1.11\times10^{-8}$, or $3.04\%$ of the extension beyond $a$. The remaining distance to the predicted critical point comes overwhelmingly from where the susceptibility estimate (3) is available.

## References

1. K. Hübner, [Two finite certificates for the critical coupling of the simple-cubic Ising model](https://hexagonmath.org/pdf/2612.04854v1), 20 December 2026, Sections 2.3, 2.5, 3.1–3.3. [Accompanying programs](https://github.com/huebner21/cubic-ising-bounds).
2. H. Duminil-Copin and V. Tassion, [A new proof of the sharpness of the phase transition for Bernoulli percolation and the Ising model](https://arxiv.org/abs/1502.03050).
3. M. Aizenman, H. Duminil-Copin and V. Sidoravicius, [Random currents and continuity of Ising model's spontaneous magnetization](https://arxiv.org/abs/1311.1937).

Run `python response_bound.py` for the plaquette diagonal input and `python square_bound.py` for the four-spin bound, with NumPy and SymPy installed. The program for the four-spin bound uses the proved rational lower bound on the diagonal. It does not repeat the larger susceptibility calculation of [1].
