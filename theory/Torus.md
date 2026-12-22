# From local spin measurements in space to a periodic scaling law

Consider the nearest-neighbour simple cubic Ising ferromagnet at its bulk critical coupling. Let the three lattice periods $n_i$ satisfy $n_i/q\to a_i>0$. Write $\mathbb T_a=\prod_i(\mathbb R/a_i\mathbb Z)$ and
$$
 s_q^2=\operatorname{Var}_{\mathbb Z^3,0}\sum_z e^{-|z/q|^2}\sigma_z,\qquad
 X_q(f)=s_q^{-1}\sum_{z\in\mathbb T_n} f(a_1 z_1/n_1,a_2 z_2/n_2,a_3 z_3/n_3)\sigma_z.
$$
At first the field is zero. We give a **conditional proof** of the following statement.

* The joint laws of all smooth smears converge, with all moments, to a unique periodic field $\Phi_a$. The limit is determined by the full-space spin law through conditional predictions across small embedded collars.
* At uniform lattice field $t_q/s_q$ with $t_q\to t$ real, tilt the limiting probability by $\exp[t\Phi_a(1)]$ and normalize. The same holds for a bounded piecewise continuous spatial profile approximated in mean square on the cells. All finite vectors of smears have converging exponential moments locally uniformly in complex arguments.
* The same conclusions hold on an infinite cylinder of fixed rescaled transverse periods for constant $t$, by taking a long periodic direction after the continuum limit.

The distinction between a local law and a law on a torus matters. Local absolute continuity alone does not rule out different weights for a global event. The proof compares **two possible limits at once**, including after observations on an arbitrary open set.

## 1. Precisely which external results enter

We use the following as hypotheses from [Huang's preprint, v2](https://hexagonmath.org/pdf/2612.02399v2). Its underlying proof is not independently established here. No convergence on a torus, convergence of boundary states or near-critical scaling ansatz is assumed.

1. In full space the normalized fields converge on compact smooth tests to $\Phi$, with the pair estimates of [Spectrum.md](Spectrum.md), $s_q\asymp q^3\sqrt{g(q)}$ and regular variation $s_{bq}/s_q\to b^{y_h}$, $y_h=3-\Delta$. These are the spin convergence and normalization statements of Theorem 1.1 and the pair bounds in the preprint. The proof below also works along any meshes with the same full-space limit and the other stated uniform inputs.
2. For two separated sets inside a free finite subgraph with arbitrary fields and additional pins, the ratio of joint probabilities to products is bounded above and below if the diameter of the smaller set is at most a fixed multiple of the separation. This is the bounded-ratio part of Corollary 14.10. See also [Odds.md](Odds.md).
3. Two **full-space** measurement results, [Lemma 15.4](https://hexagonmath.org/pdf/2612.02399v2#page=87) and [Lemma 15.7 with Corollary 15.8](https://hexagonmath.org/pdf/2612.02399v2#page=90). On a bounded window, observe the cell spin field $q^3\sigma_z/s_q$ in independent white noise at fixed precision, i.e. $Y=\sqrt u\, X+W$ in cell notation. The data densities against the white-noise law, unweighted and weighted by a fixed bounded Lipschitz cylinder of smooth smears, converge in $L^2$. Secondly, across a fixed gap one finite binned noisy reading of a separating collar makes the mean conditional covariance small uniformly for tests of first norm at most one at both ends. The estimate is uniform even when the exterior test is the indicator of an exact shell assignment divided by its probability. This last uniformity is essential.

An embedded box and a slightly larger box around it can be unwrapped by translation on the covering lattice. At finite mesh we center charts at lattice sites. In chart coordinates we may use mesh $1/q$ exactly. The nominal coordinates above differ by $o(1)$ in each fixed chart, and the inconsistency on overlaps is $o(1)$ on test functions in mean square. For box cuts, boundary strips of vanishing width are harmless by the estimates below. The noisy experiments can first be made on fixed finite unions of smaller boxes, then exhausted. They do not require comparing white noise under a change of mesh.

## 2. Compactness and comparison in a chart

Inside any embedded cube with a fixed positive margin, the torus law of **all the spins there** has density between two positive constants relative to the full-space law. Surround it by a larger unwrapped cube and condition on the latter's outer neighbours. The interior kernel given those spins is identical for the two geometries. Any two outer assignments give comparable probabilities on the inner cube by input 2 applied to a free graph containing the shell. Averaging over arbitrary laws of the shell proves the claim. This proof is unchanged with any common fields on the chart. The constant is independent of their values, and of any exterior reweighting.

In a bounded cube the full-space variance of a test with cell coefficients $f_z$ is at most $C q^{-3}\sum f_z^2$ by the pair row sum estimate and the normalization. The same estimate for the second moment at zero field holds on the torus by a finite cover and Cauchy–Schwarz. Uniform exponential moments on every bounded family in this norm follow in full space for nonnegative tests by GHS, then on the torus by chart comparison, splitting signed tests and applying Hölder over a fixed cover. Thus smooth approximations, cell averages and deletion of thin boundary strips have the stated accuracy. In particular the field on the two open sides of a box boundary generates the full field, up to completion. No claim about the absence of a boundary trace as a random variable is needed.

Take subsequential limits on a countable dense set of tests and extend by the second moment estimate. Equivalently these laws are tight as distributions in $H^{-m}$ for any $m>3/2$, by the summable Fourier second moment bound and compact embedding from a slightly stronger norm. On each smaller chart any limit is locally comparable to the Euclidean field, with the same constants. Weighted limits follow at the end by exponential integrability.

## 3. A possible global discrepancy is measurable outside every small box

Let $\mu,\nu$ be two such limits, $M=(\mu+\nu)/2$, $L=d\mu/dM$. Thus $0\le L\le2$, without assuming $\mu$ and $\nu$ equivalent. For an open set $O$, let $\mathcal F(O)$ denote the completed sigma field generated by compactly supported smooth smears there under $M$. Fix a small axis-aligned closed cube with interior $B$ whose closure lies in a chart with room to spare, and put $E=\mathbb T_a\setminus\overline B$. We prove
$$
 L=\mathbb E_M[L\mid\mathcal F(E)]. \tag{1}
$$

Let $F$ be a bounded Lipschitz cylinder inside $B$, $G$ one inside $E$, both of modulus at most one. In the free space between $\partial B$ and the support of $G$, put a separating collar **outside** $\overline B$, and a slightly larger separating shell still in the chart. Input 3 gives a common predictor $Z$ on this collar with $|Z|\le1$ and, for either limit $\xi=\mu,\nu$,
$$
 |\mathbb E_\xi[(F-Z)G]|\le\epsilon . \tag{2}
$$
It works for every exterior multiplier beyond the shell, with error multiplied by its supremum norm.

Here are the details that make the predictor common. At finite mesh average the full-space conditional prediction given the finite reading over its added noise, holding the spins fixed. This is a finite sum of the bin probabilities at the observed field times the full-space conditional means of $F$ in the bins. The coefficients converge because the binned measurements are continuous Gaussian convolutions of fixed box smears, and each bin has positive limiting probability. The bin probabilities themselves are bounded continuous functions of the collar smears. Against the normalized indicator of any outer shell assignment the residual of this predictor has expectation at most $\epsilon$ in absolute value by (15.24) of the preprint. By the spatial Markov property, the same conditional error holds on the torus for that shell assignment, even given all farther spins. Integrate, then pass to either limit. The limiting predictor depends only on the full-space law. If desired, it can be approximated by smooth-test cylinders within any fixed enlarged collar. In particular $Z$ is $\mathcal F(E)$-measurable.

Write $L_E=\mathbb E_M[L\mid\mathcal F(E)]$. Approximate it in $L^1(M)$ by a cylinder $G_0$ in $E$ with $0\le G_0\le2$. Choose the collar *after* this approximation, before both exterior supports. Then
$$
 \mathbb E_M[(L-L_E)FG]=\mathbb E_M[(L-L_E)(F-Z)G].
$$
Use (2) for $\mu$ on the term with $L$, and for $M$ with the multiplier $G_0G$ on the other term, at an extra cost at most $2\|L_E-G_0\|_1$. Let both errors vanish. Products $FG$ are determining by Section 2. This proves (1).

## 4. Conditional comparison that survives taking a mixture

For two separated open patches $U,V$ with $U$ small enough to lie with margin in a chart, and **any** open $O$, we claim that some $c>0$ satisfies
$$
 \mathbb E_M[F G\mid\mathcal F(O)]\ \ge\
 c\,\mathbb E_M[F\mid\mathcal F(O)]\,
    \mathbb E_M[G\mid\mathcal F(O)]
 \tag{3}
$$
for bounded nonnegative $F$ on $U$ and $G$ on $V$. We will need this also when $O$ intersects both patches. A bound of this form for $\mu$ and $\nu$ separately would not by itself justify (3).

Choose nested neighbourhoods of $\overline U$ in the chart, with positive margins and avoiding $V$. Split $O$ into an open local part $O_1$ inside the larger neighbourhood and a part $O_2$ outside the smaller one, allowing overlap. Leave chart space around $O_1$. Use neighbourhoods formed of finite unions of small cubes if the shape of $U$ requires it. In the application $\overline U$ lies strictly inside a single small chart. Take $Y$ to be the full noisy data at fixed precision on a finite union of boxes compactly inside $O_1$. Write $K_q(Y)$ for the **full-space** conditional expectation of a fixed nonnegative bounded Lipschitz cylinder $F$ on $U$ given these data.

On the lattice, given $Y$, the likelihood adds only single-site fields because the squared spin is one, including on a partially observed cell. Around $U$ use an inner separating shell at positive distance from $U$, strictly before $V,O_2$. Condition also on the shell and outside. Inside the shell the full-space and torus conditional kernels coincide with these fields. Input 2 therefore compares the resulting expectation of $F$ with $K_q(Y)$ between fixed factors $c_0,C_0$. For a nonrectangular shell take the lattice boundary of a small fixed neighbourhood of $\overline U$ in the chart. Its separation and diameter ratio suffice. This argument permits every nonnegative bounded multiplier measurable in $Y$ and in the spins of $V\cup O_2$. The constants are independent of the precision, the observed subwindow, its readings and the multiplier.

To pass this inequality to each limit, the weighted and unweighted full-space data densities converge in $L^1$ by input 3. Their ratio $K_q$ consequently converges to the corresponding full-space prediction $K$ in mean under the mesh data law, by subtracting the numerator and denominator separately and using boundedness of $K$. By the marginal chart comparison in Section 2 this replacement costs $o(1)$ under either torus sequence too. Approximate $K$ by bounded continuous functions of finitely many data coordinates under the limiting full-space data law. The errors transfer by total variation convergence of the full-space data laws and chart comparison. The remaining joint expectations with bounded continuous cylinder multipliers converge by weak convergence of smears plus the independent noise. Extend to measurable multipliers by bounded approximation. Thus the inequalities with the **same** $K$ hold also under $M$.

Now let the precision increase. The full-space noisy prediction converges in mean to prediction given the field on the subwindow. Indeed approximate the latter by a finite continuous cylinder and divide its noisy inputs by the square root of the precision. Conditional expectation minimizes the squared error. Local absolute continuity transfers this convergence to $M$ for the joint law with the added noise. In the inequalities the multipliers can likewise use the rescaled noisy coordinates. Exhaust $O_1$ by such subwindows and use martingale convergence. With $K_\infty$ the full-space prediction given $\mathcal F(O_1)$, the result is
$$
 c_0 K_\infty\le
 \mathbb E_M[F\mid\mathcal F(O)\vee\mathcal F(V)]
 \le C_0 K_\infty.
$$
Here the open cover generates $\mathcal F(O)$ by partition of unity. The same comparison holds given $\mathcal F(O)$ alone. This proves (3) with $c=c_0/C_0$, first for cylinders and then by approximation. Extension to the two fields enlarged by $\mathcal F(O)$ follows by multiplying indicators from $\mathcal F(O)$ and taking monotone limits.

## 5. Removing the possible discrepancy

Suppose $L$ is measurable off each of two closed sets $A,B$, with $B$ in a small chart. Let $K$ be any compact subset of $\operatorname{int} A\cup\operatorname{int} B$. Put $O=\mathbb T_a\setminus K$. Inside $K$ the two compact sets
$$
 K\setminus\operatorname{int} A,\qquad K\setminus\operatorname{int} B
$$
are separated, with the first inside the small chart. Take disjoint open neighbourhoods $U,V$ with positive separation. If one set is empty the conclusion below is immediate. Otherwise $L$ is measurable both on $O\cup U$ and on $O\cup V$. For any rational threshold use (3) with the event $\{L>w\}$ from the first description and its complement from the second. Their intersection is null, so the conditional probability given $\mathcal F(O)$ is zero or one. Hence $L$ is measurable off $K$.

Take a finite cover by small box interiors as in (1). For precision, assign to each a compact core still covering the torus, with finitely many nested enlargements strictly inside its box, one per remaining induction step. Begin with the first closed box. Each time a box is added, choose $K$ to contain the current cores with enough room for the remaining steps, shrinking earlier enlargements once. At the final step take $K=\mathbb T_a$. It follows that $L$ is constant, hence $\mu=\nu$. This proves convergence. It also explains why merely comparing each marginal to bulk within constant factors would have left a gap.

The same proof shows that the limiting law is characterized by local comparison, the common predictions (2) for arbitrarily chosen gaps, and the uniform conditional comparison to the local bulk reference of Section 4. These properties pass to mixtures, so no selection among distinct topological weights is necessary.

## 6. Infinite cylinder

Take two fixed positive limiting transverse periods. For any fixed rescaled observation window, close a cylinder periodically in the third direction with a spare length of $Aq$ steps. In stationarity the added closing density on the observed path is $R_{\lfloor Aq\rfloor}(X_{\rm last},X_{\rm first})/S_{\rm total}$, with the notation of [Spectrum.md](Spectrum.md). The diagonal bound at order $q$ and the gap lower bound give $|R_{\lfloor Aq\rfloor}-1|\le C e^{-cA}$ uniformly in both arguments, by the spectral expansion. The normalization has the same bound. These estimates hold at all fixed scaled fields and with transverse aspect in compact subintervals of $(0,\infty)$, using the smaller side as unit. First pass to the torus limit at fixed $A$, then let $A\to\infty$. The resulting cylinder spin law is unique on every bounded window.

The next two issues are different. [Pressure and the transfer spectrum](Shape.md) require a normalization of the partition sum. [Observation of the modes](Modes.md) concerns whether a macroscopic field detects every finite rescaled transfer energy.
