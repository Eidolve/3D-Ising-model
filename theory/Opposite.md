# Opposite walls and a repulsive critical force

Place one positive and one negative pinned plane around $q$ dynamic simple-cubic layers at $K_c$. With the convention of [Aligned.md](Aligned.md), write
$$
 U_q(h)=F_{q+1}^{+-}(h)-F_q^{+-}(h)-P(h),\qquad
 y=3-\Delta,\qquad p=\Delta/y .
$$
Use the hypotheses of that note, [Screening.md, Sections 1–2](Screening.md) including the conditional-odds and homogeneous mixing inputs, and the signed-field comparisons of [Ding, Song and Sun, Theorem 1.1 and Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2).

We obtain a continuous, strictly positive, even function $\Theta_{\rm rep}$ such that, uniformly for $t$ in compact real intervals,
$$
 \boxed{\displaystyle q^3 U_q(t/s_q)\longrightarrow\Theta_{\rm rep}(t),\qquad
 \Theta_{\rm rep}(t)=\Theta_{\rm rep}(0)
 -\frac{M}{1+p}|t|^{1+p}+O(t^2)\quad(t\to0).} \tag{1}
$$
In particular $\Theta_{\rm rep}(0)\ge\Theta(0)$, with $\Theta$ the magnitude for two positive walls. The reflection combined with spin reversal removes the linear term of the film response. The noninteger term in the repulsive force then leads the variation at the origin. We give an integral expression for $\Theta_{\rm rep}(0)$ below.

[Vasilyev and Dietrich, Figs. 3–4](https://arxiv.org/pdf/1309.7302#page=6) studied the opposite and aligned peaks by Monte Carlo. Here the claims concern a conditional lattice derivation, the coefficients, the location on the opposing side for aligned walls, and a local maximum at zero for opposite walls. No uniqueness of either extremum is asserted.

## 1. Stresses with both signs

Write $e_q^{ab}=P-(F_{q+1}^{ab}-F_q^{ab})$ for $a,b\in\{+,-\}$. The two matching $e$ sequences and $U_q=-e_q^{+-}$ are nonnegative and nonincreasing in $q$. Indeed start with $q+2$ layers and the indicated outer pins, and additionally force the first dynamic layer to sign $a$ and the last to sign $b$. The two events correlate nonnegatively for matching signs and nonpositively for opposite signs. Each frozen layer simply shifts its matching wall one unit inward, with constants cancelling in the probability ratio. This gives log convexity or log concavity, first at finite transverse area. The common slope limit is the bulk pressure by the surface estimate.

Let $G_q=F_q^{++}+F_q^{--}-2F_q^{+-}$. For $h\ge0$ small and $\ell$ given by $h=1/s_\ell$ (take $\ell=\infty$ at zero),
$$
 0\le G_q(h)\le C q^{-2}\exp(-c q/\ell),\qquad
 G_q=\sum_{j\ge q}\big(e_j^{++}+e_j^{--}+2U_j\big). \tag{2}
$$
To see the bound, use the finite free slab and telescope the left cap field from $-K_c$ to $K_c$ in patches of side $q$. For each patch use as base law the current left fields, including the old negative field on that patch, and the negative cap field on the whole right face. Let $W,F$ be the normalized exponentials of the increments $2K_c$ on that patch and on the whole right face respectively. Each term is $\log E[WF]\ge0$. For $q\le C_0\ell$ it is bounded by a constant by conditional odds. For larger $q$ apply [Screening.md, (3)–(5)](Screening.md) to this base law. The lateral estimate there permits arbitrary fields and further pins, and the cube at a middle patch away from the side still has the homogeneous bulk field. Thus the expected absolute increment estimate uses no condition on earlier patch assignments. Summing the lateral weights over left patches for each middle patch gives a constant. The resulting bound after the area limit is $C\ell^{-2} e^{-cq/\ell}$, which implies (2) by reducing $c$. This telescoping uses no subadditivity for negative fields. Differencing $G_q$ and summing gives the identity in (2).

Put $W_q^{ab}=\sum_{j\ge q} e_j^{ab}$. At $h\ge0$ we have
$$
 -W_q^{+-}(h)\ge W_q^{++}(h). \tag{3}
$$
For a finite graph at nonnegative background $h$ and disjoint nonnegative fields $A,B$, denote by $J(A,B)$ the mixed log partition difference from adding $A$ and $B$. The signed-field comparison gives
$$
 m(h+sA+B)+m(h+sA-B)\le2m(h+sA), \qquad s\ge0,
$$
componentwise, by comparing the response to $h+sA$ in background $B$ with zero background and using spin reversal. Integrate against $A$ from $s=0$ to $1$. Thus $J(A,B)+J(A,-B)\le0$.

Apply this with distant exterior positive planes (encoded as nonnegative fields) and pin the two observed planes at separation $q+1$ with the indicated signs. Leave $d$ dynamic layers between each observed and nearest exterior plane. Take the area limit first. The mixed difference per area for inner signs $a,b$ is
$$
 F_q^{ab}-F_{d+q+1}^{a+}-F_{d+q+1}^{+b}+F_{2d+q+2}^{++}
$$
because the exterior fragments cancel separately. For $a=+$ the limit as $d\to\infty$ is $W_q^{+b}$ by the summability in (2), proving (3).

## 2. The integrated spin profile without assuming mixed boundary convergence

Use coordinates in which the walls are at $0,q+1$ and set
$$
 A_q(t)=\frac{b_q}{q}\,\partial_h F_q^{+-}(t/s_q).
$$
This is the scaled layer average of the spin means. Differentiation and the area limit commute here. The signed-field comparison bounds every pair covariance by its zero-field free-film value, with susceptibility per site at most $C q^3 g(q)$ by [FreeGap.md, (2)](FreeGap.md), uniformly in the finite transverse section. Local limits exist by the same comparison with distant plus and minus shells. Thus the layer averages converge with the area and the scaled $A_q$ are uniformly Lipschitz, since $b_q q^3 g(q)/s_q$ is bounded. Reflection and spin flip give $A_q(0)=0$.

We show that $A_q(t)\to A(t)$ for every $t\ge0$. For fixed $\lambda>t$ use the **full lattice** with field $t/s_q$ in the open film, $\lambda/s_q$ at and below the first wall and $-\lambda/s_q$ at and above the second. At a fraction $x\in(0,1)$ of the film height the mean multiplied by $b_q$ has a continuous limit $L(x;t,\lambda)$, locally uniformly in $x$. This is the soft construction of [Aligned.md, (4)](Aligned.md) with signed tests. Specifically, the signed-field covariance comparison controls the error of moving a jump by the zero-field pair sum on the changed strip. For a compact signed test the zero-field moment generating function is bounded by that for absolute weights by spin positivity, and the latter has the Gaussian bound. For truncation at scaled distance $D$ the response to any change outside is bounded by twice the plus-shell mean by the signed-field comparison. Thus the unbounded exterior is recovered at scaled cost $O(D^{-\Delta})$ as $D\to\infty$.

Fix $0<\epsilon<\delta/2<1/4$. To bound the hard mean at $x\in[\delta,1-\delta]$ from above, translate **both soft jumps** upwards by $\epsilon q$ sites and pin the original lower plane positive. With this pin the dynamic region has field at least $t/s_q$, and the actual upper wall is the minimal possible spin assignment. This gives the upper bound by monotonicity. For the lower bound translate both soft jumps down and pin the original upper plane negative. In each comparison only a single plane must be pinned in the soft law. It lies strictly inside a homogeneous region of matching sign.

Here is the cost of that pin, accounting for signed exterior fields. Restrict the pin to a square extending $Dq$ laterally about the observation column, at scaled cost $O(D^{-\Delta})$ by the signed-field comparison. Take a closed rectangular lattice shell around this entire square with clearance $\lfloor\epsilon q/3\rfloor$. It lies in the homogeneous region and separates the pin from the observation. For the pin indicator normalized by its probability, all conditional means during a reveal of that shell are bounded by $C_{D,\epsilon}$ by conditional odds. Use patches of radius at most $\ell$ with $s_\ell=s_q/\lambda$. For large fixed $\lambda$ each has a surrounding cube of radius at least $\epsilon q/8$ in homogeneous field. By homogeneous mixing and conditioning on the cube boundary, any patch assignment changes the law outside that cube by a density factor $1+O(e^{-c\epsilon q/\ell})$. The spin at the observation has conditional mean of magnitude at most $m(t/s_q)+\pi(\lfloor\delta q/4\rfloor)$ given its own disjoint shell of radius $\lfloor\delta q/4\rfloor$, by the signed comparison or by bracketing between the two uniform boundary signs. Thus its **scaled** unconditional range on a patch is $O_{\delta,t}(e^{-c\epsilon q/\ell})$. By the expected conditional range inequality of [Screening.md, Section 1](Screening.md) this bounds the expected absolute martingale increment also. Conditional independence after the reveal and summation over $O_D((1+q/\ell)^2)$ patches bound the scaled pin cost, in the limit superior, by
$$
 C D^{-\Delta}
 +C_{D,\epsilon,\delta,t}(1+\lambda^{1/y})^2 e^{-c\epsilon\lambda^{1/y}} .
$$
First send $\lambda$ to infinity, then $D$ to infinity. This estimate avoids applying GHS in a field of mixed signs.

On the central interval the two soft bounds integrate $L(x-\epsilon;t,\lambda)$ and $L(x+\epsilon;t,\lambda)$. Their integrals differ by at most $C_{\delta,t}\epsilon$ uniformly in $\lambda$, since they differ only by endpoint strips and the interior means are bounded by the shell estimate. The omitted hard and unshifted soft endpoint strips of width $\delta$ have scaled integral bounded by $C_t\delta^{1-p_+/2}$, by the same shell estimate at the local depth and the exponent $p_+<2$ in [FreeGap.md, (1)](FreeGap.md). Let $\epsilon\downarrow0$, then $\delta\downarrow0$. This proves
$$
 A(t)=\lim_q A_q(t)=\lim_{\lambda\to\infty}\int_0^1 L(x;t,\lambda)\,dx .
$$
Only the integrated profile is used. No separate monotonicity in a simultaneous positive and negative tilt has been assumed. The limit is odd in the interior field and Lipschitz.

## 3. Cancel both surfaces before taking the field derivative

For $t\ge0$ set $B(t)=A(t)-Mt^p$. For $0<a<b$ write $n_x=\lfloor xq\rfloor$, $h=t/s_q$ and
$$
 R_{q;a,b}(t)
 =q^2\big[F_{n_b}^{+-}(h)-F_{n_a}^{+-}(h)-(n_b-n_a)P(h)\big]
 =q^2\sum_{j=n_a}^{n_b-1}U_j(h).
$$
By regular variation and the convergence of the scaled means its derivative tends locally uniformly to
$$
 b^{1-\Delta} B(b^y t)-a^{1-\Delta}B(a^y t).
$$
Indeed $q^2n_x/(s_q b_{n_x})\to x^{1-\Delta}$ and $s_{n_x}/s_q\to x^y$. By (2) the limit superior of $R_{q;a,b}(T)$ is bounded by $C_a\exp(-c a T^{1/y})$ at fixed large $T$. Therefore $R_{q;a,b}(0)$ converges by integrating from $0$ to $T$ first, then letting $T\to\infty$. This requires no bound on the individual negative-wall surface derivatives at infinity.

For $a=1,b=2$, sum the same difference over successive dyadic thicknesses at zero field. The remainder after $k$ terms is at most $C4^{-k}$ by (2). Hence
$$
 Q_0=\lim_q q^2(-W_q^{+-}(0))=
 \frac43\int_0^\infty [B(u)-2^{1-\Delta}B(2^y u)]\,du. \tag{4}
$$
The integral is taken as a single improper integral. In particular $Q_0\ge\Theta(0)/2$ by (3) and [Aligned.md, (11)](Aligned.md).

Write $H(t)=\int_0^t B(u)\,du$. The limit at zero field for arbitrary $a,b$ and the derivative limit imply, along every $t_q\to t\ge0$,
$$
 R_{q;a,b}(t_q)\longrightarrow
 a^{-2}[Q_0-H(a^y t)]-b^{-2}[Q_0-H(b^y t)] .
$$
Average the decreasing $U_j$ on either side of thickness $q$, then let the two relative widths tend to zero. Differentiating the last expression in $b$ at $b=1$ gives
$$
 \boxed{\displaystyle
 \Theta_{\rm rep}(t)=2Q_0-2 H(t)+ y t B(t).} \tag{5}
$$
This proves compact-uniform convergence. Positivity also holds at finite $t>0$. By (3) and the positive aligned tail in [Aligned.md](Aligned.md), $-q^2 W_q^{+-}$ has strictly positive limit inferior at fixed $t$. The corresponding tail beyond $bq$ is at most $C/b^2$ by (2). Take $b$ large and use monotonicity of $U_j$. Finally $A(0)=0$ and $A(t)=O(t)$ give (1).

## 4. The aligned attraction attains its global maximum at a nonzero opposing field

Under the same assumptions the aligned scaling function of [Aligned.md](Aligned.md) extends continuously to $t<0$, with the same convention $q^3 e_q^{++}(t/s_q)\to\Theta(t)$. In this extension
$$
 \boxed{\displaystyle
 \Theta(t)=\Theta(0)-(1-\Delta)B_0t+
 \frac{M}{1+p}|t|^{1+p}+O(t^2)\quad(t\to0^\pm).
 }
$$
The magnitude increases as one starts to apply a small field opposing both walls. Since $\Theta(t)\to0$ as $t\to-\infty$, its maximum on $(-\infty,0]$ is attained at a strictly negative scaled field. No uniqueness claim is needed.

**Extending the profile.** Allow negative internal $t$ and positive exterior $\lambda$ in the soft construction in [Aligned.md, Section 1](Aligned.md). The signed-test argument of Section 2 gives the limit $L(u,v;t,\lambda)$ at depths $u,v>0$. It increases with $\lambda$ to a finite value $L_\infty(u,v;t)$ by monotonicity and the shell bound, and scales as
$$
 L_\infty(au,av;t')=a^{-\Delta} L_\infty(u,v;a^y t').
$$
This soft limit is a lower bound for the scaled hard mean in the limit inferior, by conditioning on the two wall planes.

For the upper bound choose $a<1$ near one and $t'=t/a^y$. Move both soft walls towards the observation, to depths $au,av$. Pin both original planes positive. The resulting mean is at least the hard mean with original depths and interior parameter $t'$. The scaled pinning cost tends to zero by the rectangular-shell argument of Section 2, first in lattice scale, then exterior field strength, then lateral cutoff. Use disjoint shells for the two planes. A pin on one truncated plane leaves the homogeneous cubes and conditional odds comparison on the other intact. The cost of changing the hard interior from $t'$ back to $t$ is at most $C_{u,v}|t-t'|$ by the free-film susceptibility and signed covariance comparison. The limit superior at $t$ is thus bounded by
$$
 a^{-\Delta}L_\infty(u,v;t)+C_{u,v}|t-t'|.
$$
Let $a\uparrow1$. The same squeeze works with converging depths using the same strict inward shift. This proves convergence for the hard profile without first assuming continuity of the infinite-tilt limit in the internal field.

**Force.** Use the integrated profile $B(t)$ of [Aligned.md, (7)](Aligned.md) at $t<0$, replacing the bulk term by $-M|t|^p$. The same integrable shell bound and susceptibility estimate give
$B(t)=B_0+M|t|^p+O(|t|)$.
The signed extension of (2) follows by spin reversal. Thus the finite-thickness differences of Section 3 can be applied to $e^{++}$, reversing sign relative to the convention $U=-e^{+-}$. Their zero-field limit is known from [Aligned.md, (11)](Aligned.md). Integration and monotone differentiation in relative thickness give
$$
 \Theta(t)=\Theta(0)+2\int_0^t B(u)\,du-y t B(t).
$$
This yields the stated expansion. Averaging $e^{++}$ over the preceding half of the thickness and using the exponential tail of (2) gives $0\le\Theta(t)\le C e^{-c|t|^{1/y}}$ at large $|t|$, giving decay at both ends.

**The favourable field cannot give a larger maximum.** In a finite transverse cylinder put positive pin planes $A,B,C$ at successive heights $0,q+1,q+2$ in the homogeneous law at field $h$. Let $J_h(A,B)$ be the log ratio for the two pin events per unit transverse area, and use $B\cup C$ for the joint event. By the Markov property $J_h(A,B\cup C)=J_h(A,B)$. Consequently
$$
 J_h(A,B)-J_h(A,C)= J_h(A,B\mid C),
$$
the interaction of the positive pins on $A,B$ conditional on pinning $C$. This conditional interaction decreases with $h\ge0$ by GHS, as is seen by integrating the two pin fields from zero in the graph conditioned on $C$. Take distant positive ends and the area limit as in the proof of (3), then send the ends away. The left side tends to $W_q^{++}(h)-W_{q+1}^{++}(h)=e_q^{++}(h)$. Thus $\Theta$ is nonincreasing on $[0,\infty)$. Combined with the strict initial increase on the opposing side and decay at both ends, every global maximizer lies at a strictly negative scaled field.

## 5. A pointwise comparison of the three forces

The comparison can be made at the level of a single layer increment. For all $h\ge0$,
$$
 \boxed{\displaystyle
 U_q(h)\ge e_q^{++}(h),\qquad
 e_q^{++}(-h)\ge e_q^{++}(h).
 } \tag{6}
$$
The same inequalities hold for the scaling functions. This gives strict attraction also on the opposing side at every finite scaled field. The finite-width comparison used to prove (6) needs only ferromagnetism.

**Covariance comparison.** On any finite ferromagnetic Ising graph with edge couplings $J$, if $|f_i|\le g_i$ at every site, then
$$
 {\rm Cov}_f(\sigma_x,\sigma_y)\ \ge\ {\rm Cov}_g(\sigma_x,\sigma_y).
 \tag{7}
$$
Here $g$ is nonnegative. We include a derivation to specify the direction of the inequality. First every spin product has expectation in field $f$ at most the corresponding expectation in $g$, in absolute value. Indeed take independent replicas in fields $g,f$ and condition on their disagreement set. The first replica has couplings $2J$ inside each part of this partition and no cross edges, with fields $g-f$ on the disagreement set and $g+f$ on the agreement set. Both are nonnegative. Hence the assertion by Griffiths, since the two spin products agree up to a fixed sign given the set.

Now use two replicas with the **same** field $f$. Their disagreement set $D$ has law proportional to
$$
 w_f(D)=Z_D(2J,0) Z_{D^c}(2J,2f),
$$
where each partition function uses the induced subgraph. Therefore
$$
 {\rm Cov}_f(\sigma_x,\sigma_y)=
 2\,\mathbb E_{w_f}\!\left[1_{\{x,y\in D\}}\langle \sigma_x\sigma_y\rangle_{D,2J,0}\right].
$$
The integrand increases with $D$ by Griffiths. The law $w_g$ is positively associated. Indeed for a nonnegative field on an induced subgraph, the partition function is log supermodular in its vertex set. Adding a vertex contributes its isolated factor, then the integrals of the incident pair correlations as its bonds are activated. All these correlations increase if the original set is enlarged, by Griffiths. Complementation preserves log supermodularity, so FKG applies to the product defining $w_g$.

Finally $w_f(D)/w_g(D)$ is increasing in $D$. When a vertex is added to $D^c$, the ratio of isolated factors is $\cosh(2f_i)/\cosh(2g_i)\le1$. Activating each incident bond can only decrease the ratio further by the spin product comparison in the first paragraph. Thus (7) follows by positive association under $w_g$.

**Applying (7).** Take a slab with $d+q+2$ dynamic layers, a positive left boundary and right boundary $b\in\{+,-\}$. Let $A$ be layer $d+1$ and $B$ the final dynamic layer. Forcing $A$ to sign $a$ and $B$ to sign $b$, the mixed log partition difference per area after the transverse limit equals
$$
 J_{ab}=F_q^{ab}-F_{q+1}^{ab}
       +F_{d+q+2}^{+b}-F_{d+q+1}^{+b}
       \ \longrightarrow\ e_q^{ab}
       \quad(d\to\infty).
$$
The piece of length $d$ cancels. At finite transverse area implement the pins by fields $a u$ on $A$ and $b v$ on $B$, treating signs as numbers, and integrate the mixed derivative for $u,v\ge0$. After taking out the factor $ab$ the integrand is a sum of pair covariances. Every field in this signed system is bounded in absolute value by the one in the $++$ system at the same $u,v$. Hence $ab\,J_{ab}\ge J_{++}$ by (7) and passage to the limits. Use $e_q^{--}(h)=e_q^{++}(-h)$ and $e_q^{+-}(h)=-U_q(h)$ to obtain (6).
