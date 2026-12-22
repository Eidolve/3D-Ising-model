# The thickness needed to resolve the critical magnetic response

Let $K=K_c$ on the simple cubic lattice. Take the transverse area to infinity first. Let $F_q(h)$ be log partition sum per unit area of a free slab of **$q$ layers**, $p(h)$ the bulk pressure per site, $m(h)=p'(h)$ and $\bar m_q(h)=F_q'(h)/q$ the mean over the full slab. Put
$$
 P(h)=p(h)-p(0),\qquad R=R(h)=[h m(h)]^{-1/3}.
$$
We assume only the two bulk pair comparisons and the plus-shell bound in [FreeGap.md, (1)](FreeGap.md). A route to these hypotheses from recent preprints is described in [CapRate.md, Section 5](CapRate.md). We give a derivation conditional on these estimates, without assuming a finite-size scaling function or existence of exponents.

For $0<h\le h_0$ and every $q\ge1$,
$$
 \boxed{\begin{aligned}
 1-\frac{\bar m_q(h)}{m(h)}
   &\asymp \min(1,R/q),\\
 1-\frac{F_q(h)-F_q(0)}{qP(h)}
   &\asymp \min(1,R/q).
 \end{aligned}} \tag{1}
$$
The constants are independent of $q,h$. Thus $q/R\to\infty$ is necessary and sufficient for either relative error to vanish. At fixed $q/R$ the loss persists. This is the free energy **change with field**, with the zero-field surface term subtracted. The rate in (1) describes the average over layers. A central layer has the same condition for relative convergence, but (1) does not give its large-$q$ error rate.

## 1. Surface pressure and its field derivative

Write the lost response per unit area as
$$
 A_q(h)=qP(h)-[F_q(h)-F_q(0)],\qquad
 D_q(h)=A_q'(h)=q[m(h)-\bar m_q(h)] .
$$
Griffiths gives $0\le D_q\le q m$. Let $e_j(h)=p(h)-[F_{j+1}(h)-F_j(h)]$. The cap comparison in [FreeGap.md, Section 6](FreeGap.md) gives $0\le e_j(h)\le C j^{-3}$ **uniformly** for $h\ge0$. Hence for $q\le s\le2q$,
$$
 A_s(h)-A_q(h)=\sum_{j=q}^{s-1}[e_j(h)-e_j(0)],\qquad
 |A_s(h)-A_q(h)|\le C_0 q^{-2}. \tag{2}
$$
Bounds on the right of (2) alone would not justify differentiating them. The needed extra information comes from GHS for the individual systems. For $u\ge h>0$, each magnetization (bulk or layer average) is increasing and concave, with slope at most $m(h)/h$ to the right of $h$. This follows first in finite volume and passes to the limit at positive field. Thus
$$
 |D_k(u)-D_k(h)|\le 2 k\,m(h)(u-h)/h .
$$
Compare the right difference quotient of (2) over a step $t>0$ to its derivative. For $q\ge R$ this yields
$$
 |D_s(h)-D_q(h)|\le \frac{2C_0}{q^2t}+C_1q m(h)\frac{t}{h}.
$$
Balance the terms by $t=h(R/q)^{3/2}$, using $h m(h)=R^{-3}$. It follows that
$$
 |D_s(h)-D_q(h)|\le C_2\,R m(h)(R/q)^{1/2}. \tag{3}
$$
The right side is summable on doubling $q$. Start at $\lceil R\rceil$ using $D_{\lceil R\rceil}\le\lceil R\rceil m(h)$ and double, with a final partial step as needed. Thus $D_q\le C R m(h)$ for every $q\ge R$. This removes the power loss obtained by summing the zero-field shell bound at each depth.

## 2. A matching surface contribution

Set $r=\lfloor R\rfloor$, with $h_0$ small enough to make $r$ large. From [FreeGap.md, Section 5](FreeGap.md), $g(r)\asymp m(h)^2$ and $h\asymp1/(r^3\sqrt{g(r)})$. For any site within $r$ layers of one free face, restore the missing bonds to the infinite lattice at zero exterior field. The mean can only increase. Now turn on the field from zero to $h$ on an exterior cube of $r^3$ sites adjacent to this face and within $\ell^1$ distance $5r$ of the site. The local covariance lower bound [FreeGap.md, (11)](FreeGap.md) applies throughout, giving an increase of at least
$$
 c h r^3 g(r)\ge c' m(h).
$$
The final bulk mean is larger still. These comparisons can be done first in finite boxes. There are at least $\min(q,r)$ such layers. Thus $D_q\ge c\min(q,R)m(h)$, proving the magnetic estimate.

For the pressure estimate, integrate $D_q$ from zero to $h$. The last half of the interval already gives the required lower bound, since $m(h/2)\ge m(h)/2$ and $R(t)\ge R(h)$ for $t\le h$. For the upper bound use both $D_q(t)\le q m(t)$ and
$$
 \int_0^h D_q(t)\,dt\le C\int_0^h t^{-1/3}m(t)^{2/3}\,dt
 \le C' h^{2/3}m(h)^{2/3}.
$$
Since $h m(h)/2\le P(h)\le h m(h)$ by concavity, (1) follows.

For a middle site, sufficiency follows from [FreeGap.md, (7)](FreeGap.md). If $q/R$ stays bounded along a subsequence, the same exterior cube construction applies to the middle site with a larger fixed distance constant. There is then a nonzero relative deficit along that subsequence as well.

## 3. The singular surface term

With both free faces counted, $A_\infty(h)=\lim_q A_q(h)$ exists by (2), and $D_\infty(h)=\lim_q D_q(h)$ exists by (3). The latter estimate is locally uniform for $h>0$. On each compact positive-field interval differentiating the limit is therefore justified. We obtain
$$
 A_\infty(h)\asymp [h m(h)]^{2/3},\qquad
 A_\infty'(h)=D_\infty(h)\asymp h^{-1/3}m(h)^{2/3}. \tag{4}
$$
The respective truncation errors are $O(q^{-2})$ and $O(Rm(h)\sqrt{R/q})$ for $q\ge R$. In particular if $m(h)=h^{p_*+o(1)}$, the log powers in (4) are $2(1+p_*)/3$ and $(2p_*-1)/3$, and either log power recovers $p_*$. These are comparisons and exponent equivalences. They give no limiting amplitude.

## 4. Reading the finite-size requirement from the high-field coefficients

Let $Y_n=R_n(T_n)$ be the [positive mean](Phase.md) of the first $n-1$ cosine moments, evaluated at $K_c$ or at any $T_n$ satisfying $n\,m(1/n)|T_n-K_c|\to0$. For the latter one may use the [finite bracket](Envelope.md) at a higher order. By [Intrinsic.md](Intrinsic.md), $Y_n\asymp m(1/n)$ and $R(1/n)\asymp (n/Y_n)^{1/3}$. For any sequence of thicknesses $q_n$,
$$
 \boxed{\quad
 \bar m_{q_n}(1/n)/m(1/n)\to1
 \ \Longleftrightarrow\
 \frac{F_{q_n}(1/n)-F_{q_n}(0)}{q_n P(1/n)}\to1
 \ \Longleftrightarrow\
 q_n^3 Y_n/n\to\infty .
 \quad} \tag{5}
$$
The same equivalence holds for a middle layer. Only the coefficient evaluation is permitted to move in temperature here. The slabs in (1) and (5) are at the true bulk critical coupling.


## 5. Half spaces and aligned faces

There is an exact representation of $D_\infty$. Let $m_d^{\rm half}(h)$ be the magnetization at depth $d$ in the half space with free face, starting at $d=1$. Then
$$
 D_\infty(h)=2\sum_{d\ge1}[m(h)-m_d^{\rm half}(h)] .
$$
Indeed the mean at each fixed depth tends to its half-space value by exhaustion. The [pointwise estimate (13)](FreeGap.md) bounds the deficit by $C m(h)\min(1,(R/d)^{3/2})$, summable at fixed $h$. Split at the middle and apply dominated convergence. This also gives a second proof of the upper estimate in (1).

For a slab with both caps plus write $F_q^+$ for the log sum per area. Define the excess $D_q^+=(F_q^+)'(h)-q m(h)$ and $A_q^+=F_q^+(h)-F_q^+(0)-qP(h)$. Put $s=\min(q,R)$. Then
$$
 D_q^+(h)\asymp s\sqrt{g(s)},\qquad A_q^+(h)\asymp h s\sqrt{g(s)} . \tag{6}
$$
For the lower bound choose an exterior cube of side $\lfloor s\rfloor$ at the nearest face to a site of depth at most $s$. Increase its field from $h$ by $1/(\lfloor s\rfloor^3\sqrt{g(s)})$. Since $h\lesssim 1/(s^3\sqrt{g(s)})$, [FreeGap.md, (11)](FreeGap.md) gives a gain of at least $c\sqrt{g(s)}$. Pinning the two bounding planes to plus can only raise that mean. At bounded $s$ the same conclusion follows from a single adjacent exterior site for the first layer and boundedness of $s$. For the upper bound the excess at depth $d$ is at most $C\sqrt{g(d)}$ by imposing a closer plus shell and applying GHS to the gain. Sum to depth $s$ using $p_+<2$, and sum the $3/2$ bound of FreeGap.md for depths beyond $R$. This gives the first comparison. Integrate up to $h$ for the second, using $s(t)\sqrt{g(s(t))}\lesssim R(t)m(t)$ and the integral in Section 2 when $q\ge R$. For $q<R$ use $s(t)=q$ throughout. The final half of the field interval gives the matching lower bound in both cases.

For $q/R\to0$, the free slab average divided by $m$ tends to zero by [FreeGap.md, Section 5](FreeGap.md). The corresponding aligned ratio diverges by (6) and $g(q)/g(R)\gtrsim(R/q)^{p_-}$. The two pressure increments $b_q^{00},b_q^{++}$ can have errors of the same order even when the magnetizations of the slabs differ in this way.

## 6. Cancelling the surface contribution before differentiating

Take the pressure approximation $S_q(h)=[F_{2q}(h)-F_q(h)]/q$, or the same expression with aligned caps. One can also take the mixed difference in all three dimensions on **finite cuboids** of sides $q,2q$ as in [Boxes.md](Boxes.md), with free or aligned faces. Let $E_q=p-S_q$. Use $q\ge R$, and write $\delta=(R/q)^3$.

The cap estimate gives $|E_q(t)|\le C q^{-3}$ at every real $t\ge0$. For the finite cuboid, apply the one-direction estimate successively, multiplying preceding errors by at most three per direction by the triangle inequality. Uniformity in the transverse sides and their fields follows from [SlabBounds.md, Section 5](SlabBounds.md). Mixed differences here need no prescribed error sign. Thus
$$
 \frac{|S_q(h)-S_q(0)-P(h)|}{P(h)}\le C\delta .
$$
For either magnetization or susceptibility the derivative error satisfies
$$
 \boxed{\quad
 \frac{h^{k-1}|E_q^{(k)}(h)|}{m(h)}
 \le C_k\delta [1+\log(1/\delta)]^k,\qquad k=1,2 .
 \quad} \tag{7}
$$
For $k=2$ the normalization is comparable to the actual $\chi(h)$ by GHS and by summing [FreeGap.md, (11)](FreeGap.md) over a cube of side $\lfloor R\rfloor$.

**Proof.** At the real field $h$ each constituent magnetization per site is $O(m(h))$. For free faces this is Griffiths. For plus faces use the depth bound $C\sqrt{g(d)}$ on the excess from Section 5, which also works for any box by pinning a closer shell. The fraction at each depth is at most $6/q$, so the mean excess is $O(\sqrt{g(q)})=O(m(h))$. The sum of absolute weights on per-site quantities is at most $3^3$.

For a finite ferromagnet including nonnegative boundary fields, write the partition sum as $e^{Vt}$ times a polynomial in $z=e^{-2t}$. The [multivariate Lee–Yang theorem](https://theory.epfl.ch/vishnoi/Publications_files/ZerosIntro.pdf#page=15) puts each zero $\zeta$ at $|\zeta|\ge1$ in this variable. Hence the magnetization per site at complex $t$ is an average of $(\zeta+z)/(\zeta-z)$ and has positive real part for $\Re t>0$. If its real value at $h$ is $M$, the map $(m(t)-M)/(m(t)+M)$ takes the disk $|t-h|<h$ to the unit disk and vanishes at $h$. Schwarz's lemma gives $|m(t)|\le3 M$ at radius $h/2$. Normal convergence on compact subsets extends this to the bulk and slab limits, by uniqueness of the analytic limit on the real axis.

Now $f(u)=[E_q(h(1+u))-E_q(h)]/[hm(h)]$ is bounded by a constant on $|u|\le1/2$ by integration of the derivative. On the real interval $[-1/4,1/4]$ it is bounded by $C\delta$. Its degree-$N$ Taylor polynomial has uniform error at most $C'2^{-N}$ there by Cauchy's estimate. Choose $N=\max(2,\lceil\log_2(1/\delta)\rceil)$. If this polynomial is $P_N$, the trigonometric polynomial $P_N(\sin\theta/4)$ has supremum at most $C''\delta$. Bernstein's trigonometric inequality bounds its $k$th derivative by $N^k C''\delta$. At $\theta=0$ those derivatives are $4^{-k}f^{(k)}(0)$ for $k=1,2$, proving (7).

The same argument for $q<s\le2q$ with the difference normalized by $q$ and target $(s-q)p/q$ sharpens (3). Doubling and summing gives
$$
 |D_\infty-D_q|\lesssim R m(h)(R/q)^2[1+\log(q/R)] .
$$
The derivative bound concerns the fixed linear combination of log sums. Taking maxima or minima among different formulas while differentiating would require a separate argument.


## 7. Field derivatives on actual cubic boxes

[Calculations](../pressure/field_boxes.csv) using [field_boxes.cpp](../pressure/field_boxes.cpp) at the fixed decimal $K=0.221654626$, which is a numerical reference near the transition. No equality with $K_c$ is used. Compare the direct magnetization in the largest cube to the derivative of the four-box formula. With $G(a,b,c)$ denoting the **total** magnetization on that cuboid, the two outputs are
$$
 m_{\rm plain}=G(b,b,b)/b^3,\quad
 m_{\rm mix}=\frac{G(b,b,b)-3G(a,b,b)+3G(a,a,b)-G(a,a,a)}{(b-a)^3}.
$$
All faces are free or all have fixed external plus neighbours. The table below uses $(a,b)=(4,5)$. Equation (7) was proved for $(q,2q)$, and extends to bounded aspect ratios with $(b-a)/a$ bounded below by a positive constant, with constants depending on that bound. The small boxes illustrate cancellation, without estimating the asymptotic rate.

| $h$ | Bulk [moment interval](../pressure/pressure.csv), rounded out | Free direct | Free mixed | Plus direct | Plus mixed |
|---:|---:|---:|---:|---:|---:|
| 0.01 | [0.16151170, 0.69955458] | 0.07079014 | 0.25932942 | 0.74670063 | 0.59329803 |
| 0.05 | [0.59669847, 0.73230407] | 0.31214641 | 0.77261403 | 0.78373559 | 0.69269184 |
| 0.10 | [0.75595814, 0.77232254] | 0.49603968 | 0.79147366 | 0.81885136 | 0.76559534 |
| 0.20 | [0.84428888, 0.84438945] | 0.67975759 | 0.84637481 | 0.86739877 | 0.84445420 |
| 0.50 | [0.935361483020, 0.935361483041] | 0.87460419 | 0.93539963 | 0.93911679 | 0.93536184 |
| 1.00 | [0.979582480931, 0.979582480934] | 0.96186320 | 0.97958276 | 0.97994510 | 0.97958248 |

At $h=0.2$, dividing the smallest admissible direct error by the largest admissible mixed error gives factors of 78.87 and 139.18 respectively using the unrounded CSV entries. These comparisons use the arithmetic assumptions of the reference table and ordinary double precision for the boxes. At $h=0.01$ the moment interval alone cannot order the errors. [Coupled chains](Reversal.md) resolve both comparisons and locate a sign reversal of the free mixed error. At $h=0.05$ the free mixed answer overshoots even the top of the reference interval. The derivative of the mixed difference has no presumed sign of error. At $h=0.2$ the existing moment interval is already narrower than the error of the free mixed answer.

Each transverse bond contraction acts on both the partition sum and its derivative. Reflection halves the length of the transfer. Direct enumeration through side two agrees to within $5\cdot10^{-15}$ for the mixed means over the fields and both boundaries. The cost of adding the other three shapes is small here because taking the longest side as the transfer direction reduces their cross sections from 25 sites to at most 20. Across the 12 field and boundary choices, the largest cube took 27.32 s in total. Summing the measured costs of all four shapes gave 27.61 s on the same CPU run, without credit for reusing shapes across choices of $a$. This timing does not include the independent generation of the bulk reference. The exponential dependence on cross section remains.

Run in `pressure/` with a C++17 compiler.

```sh
g++ -O3 -march=native -std=c++17 field_boxes.cpp -o field_boxes
./field_boxes > field_boxes.csv
```
