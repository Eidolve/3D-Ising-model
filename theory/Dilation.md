# A single dilation of the high-field means and the spatial bubble

Use the critical, nearest-neighbour simple cubic model. Write $m(h)=m(K_c,h)$, $G(x)=\langle\sigma_0\sigma_x\rangle$, $g(r)=G(\lfloor r\rfloor e_1)$ and $B(r)=\sum_{\|x\|_\infty\le r}G(x)^2$. Put $r=(h m(h))^{-1/3}$ and $q(r)=m(h)^2$. This change of variables is continuous and invertible. The volume $r^3$ is the reciprocal of the field energy per spin in dimensionless units. We use [Li–Mei–Xia, Proposition 3.5](https://arxiv.org/pdf/2612.27027#page=10), which uses [Huang's finite-graph inequality](https://hexagonmath.org/pdf/2612.01421v1#page=9). We do not assume existence of a critical exponent.

Let $R_n$ be the [positive polynomial mean](Phase.md). Use either $Y_n=R_n(K_c)$ or $Y_n=R_n(T_n)$ with $n\,m(1/n)|T_n-K_c|\to0$. The [finite intervals](Envelope.md) give such a sequence from the coefficients alone. The following three properties are equivalent.

1. For **some fixed integer** $b\ge2$,
   $$\limsup_{n\to\infty}Y_n/Y_{bn}<b^{1/3} . \tag{D}$$
2. For some $0<p<1/3$ and $C<\infty$, for all $0<h\le H\le h_0$,
   $$m(H)/m(h)\le C(H/h)^p . \tag{M}$$
3. For all large $r$,
   $$B(r)\le C r^3 g(r)^2 . \tag{B}$$

The same conditions are equivalent to a [lower bound on the second-moment length of the centred overlap](Overlap.md). They imply a [two-sided cubic pressure loss for aligned caps](CapRate.md) after the transverse area limit. A recent independent input, [Chang, Liu, Ma and Xu, Theorem 2.11](https://hexagonmath.org/pdf/2612.02172v1#page=9), asserts a uniform bubble estimate equivalent to (B), as shown in CapRate.md. Accepting that input gives (D). The argument below also runs from the coefficient side to the spatial statement without assuming that input. It gives no prescribed value of $b$, no onset order, and no value of the magnetic exponent.

## Two bounds at the scale selected by the field

For large $r$,
$$
 \boxed{\qquad g(r)\lesssim q(r),\qquad r^3 q(r)^2\lesssim B(r).\qquad} \tag{1}
$$
Indeed $G(x)\le C_h(x)+m^2$ by Griffiths, where $C_h$ is the connected pair in field $h$. By GHS, $\sum_x C_h(x)\le m/h$ (sum first over a finite set, using a torus and then take limits). The [axial comparison](https://arxiv.org/pdf/2309.05797#page=15) gives $G(x)\ge g(r)$ on $\|x\|_1\le\lfloor r\rfloor$. Sum there and use $m/h=r^3m^2$. This proves the first bound. For the second, use the cited Proposition 3.5 at $\lambda=1$,
$$
 m(h)\lesssim (h B(r))^{1/3}+\sqrt{g(\lfloor r\rfloor+1)}
 \lesssim(hB(r))^{1/3}+(B(r)/r^3)^{1/4}.
$$
Divide by $m(h)$ and put $z=B(r)/(r^3m^4)$. Then $1\lesssim z^{1/3}+z^{1/4}$, proving (1).

## Equivalence

By the [moving-coupling result](Intrinsic.md), $Y_n/R_n(K_c)\to1$. Uniformly in $n$, $R_n(K_c)\asymp m(1/n)$ by Phase.md. Thus (M) gives (D) by choosing a sufficiently large integer $b$. Conversely (D) gives $Y_n/Y_{bn}\le b^p$ eventually for some $0<p<1/3$. Iterate this inequality **before** replacing the two endpoints by field values. For $k\ge n$ choose the first $j$ with $b^j n\ge k$. By monotonicity of $m$,
$m(1/n)/m(1/k)\lesssim Y_n/Y_{b^j n}\le b^{jp}\lesssim(k/n)^p$.
Rounding the field scales gives (M).

Next suppose (M). For $s\le r$ let $H,h$ be their fields, $v=m(H)/m(h)$. Then $H/h=(r/s)^3/v$ and
$$
 q(s)/q(r)=v^2\lesssim(r/s)^{a},\qquad a=6p/(1+p)<3/2 .
$$
Extend to $s\ge1$ by increasing the constant. By $G(x)\le g(\|x\|_\infty)$ and (1), summing shells gives $B(r)\lesssim r^3 q(r)^2$, since $2a<3$. Moreover $B(\epsilon r)\lesssim \epsilon^{3-2a}r^3 q(r)^2$. Choose fixed $\epsilon$ so this is at most $B(r)/2$, by (1). The rest of the cube contributes at most $C r^3 g(\epsilon r)^2$. Hence $B(\epsilon r)\le B(r)\lesssim r^3g(\epsilon r)^2$, giving (B) at all large scales.

Finally assume (B). By (1) and the axial comparison,
$$
 q(r)\asymp g(r),\qquad B(r)\asymp r^3g(r)^2 .
$$
The annulus $r/8<\|x\|_\infty\le r/3$ contributes at least $c r^3g(r)^2$ to $B(r)$. Thus $B(r/8)\le(1-c')B(r)$. Iteration gives $B(s)/B(r)\lesssim(s/r)^\epsilon$ for some $0<\epsilon<1$. Consequently $q(s)/q(r)\lesssim (r/s)^{a}$ with $a=(3-\epsilon)/2<3/2$. Since $(r/s)^3=(H/h)v$, solving for $v$ gives (M) with $p=a/(6-a)<1/3$.

## What the first 25 orders can incorrectly suggest

At **every** $K\ge K_0=-\tfrac14\log(87/200)=0.20810231197\ldots$, the table gives
$$
 \frac{\log(R_n(K)/R_k(K))}{\log(k/n)}<\frac13
 \qquad(1\le n<k\le26). \tag{2}
$$
But $K_0<K_c$, and at $K_0$ the slope along $k=bn$ tends to **one** for every fixed integer $b>1$. This is a subcritical example on the actual infinite simple cubic lattice. It uses the same coefficient table, field convention and observable as (D).

Here is the integer proof in [dilation.py](../series/dilation.py). With a first oriented bond fixed, there are 64,661 self-avoiding walks of length eight, counted by extending the bond one step at a time. In consecutive blocks of seven new steps, retaining just the last oriented bond can only enlarge the number of continuations. Since $\tanh K_0<2053/10000$ and $64661(2053/10000)^7<1$, the high-temperature path sum converges even slightly above $K_0$. Indeed in the graph expansion of a pair, remove a simple path between the marks, leaving an even graph whose weight sum is bounded by the denominator. Summing all such paths bounds susceptibility. Then $nR_n(K_0)\to\chi(K_0)$ by Phase.md.

For (2) it suffices to prove $nR_n^3<(n+1)R_{n+1}^3$. Write $P_n=n^2R_n$ as a polynomial in $X=e^{-4K}$. For each $1\le n\le25$ all coefficients of
$$
 200^{9n}(1+y)^{9n}
 [n^5P_{n+1}^3-(n+1)^5P_n^3]\bigg|_{X=87y/[200(1+y)]}
$$
are strictly positive by integer expansion. This includes both endpoints by the constant and leading coefficients. The 25 strict adjacent inequalities imply all 325 pairwise bounds. The largest observed slope at $K_0$ is $0.3080130033\ldots$ from 25 to 26. Even simultaneous strict slopes at every available separation do not control the limit superior in (D).


## What if the magnetic slope oscillates?

Use (1) alone, without assuming (D). Let $p_-,p_+$ be the lower and upper limits of $\log m(h)/\log h$ and $a_-,a_+$ those of $-\log g(r)/\log r$. By MMS one obtains the same pair for all directions. Set $A(p)=6p/(1+p)$.

If $p_-<1/3$, then
$$
 a_-=A(p_-).
$$
If also $p_+<1/3$, then
$$
 A(p_+)\le a_+\le \frac{2p_+(3-2a_-)}{1-3p_+}.
$$
In particular the existence of the magnetic logarithmic exponent $p<1/3$ forces a spatial logarithmic exponent $A(p)$. This conclusion alone is also in [Li–Mei–Xia, Section 2.2](https://arxiv.org/pdf/2612.27027#page=4). Here it follows without a priori control of spatial bubbles at all scales. The inequalities quantify how far the spatial slopes could spread if there were no limiting exponent.

Indeed $-\log q(r)/\log r=A(\log m(h)/\log h)$, and rounding $r$ to an integer changes neither limit by field concavity. The first bound gives $a_\pm\ge A(p_\pm)$. Because $G(x)\le g(\|x\|_\infty)$, summation gives $B(r)\le r^{(3-2a_-)_++o(1)}$. Along a sequence attaining the lower magnetic slope, the second bound gives $B(r)\ge r^{3-2A(p_-)+o(1)}$. This proves equality for $a_-$ if $p_-<1/3$. If $p_+<1/3$, choose $\theta>(3-2a_-)/(3-2A(p_+))$. Then
$$
 B(r)=o(B(r^\theta)),\qquad
 r^{3\theta}g(r)^2\gtrsim B(r^\theta)-B(r)
 \gtrsim r^{\theta(3-2A(p_+))+o(1)} .
$$
Consequently $a_+\le\theta A(p_+)$. Let $\theta$ decrease to the threshold and simplify.
