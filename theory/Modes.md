# Recovering every bounded-energy transfer mode from the spin field

A low rank between two layers leaves open the cost of storing a vector on a single layer. There is also a question of principle. Could some of the transfer spectrum survive the continuum limit while becoming invisible to measurements of the spin field? The following conditional argument rules that out for all modes of bounded rescaled energy. It does not assume a lower bound on the gap between consecutive excitations.

## 1. What is recovered

Use the stationary infinite cylinder with square transverse period $q$ at $K_c$, spin field $h=t/s_q$ with $|t|\le H$, and the magnetic normalization $b_q=q^3/s_q$ in [Aligned.md](Aligned.md). The cell field $X_q$ equals $b_q \sigma_z$ on each mesh cell of side $1/q$. Let $L_j$ denote the entire spin layer at integer time $j$, $\pi_q$ its stationary law, $P_q$ the Perron transition matrix, and
$$
  P_q u_{i,q}=e^{-\omega_{i,q}/q}u_{i,q},\qquad
  \langle u_{i,q},u_{j,q}\rangle_{\pi_q}=\delta_{ij},\qquad u_{1,q}=1.
$$
Use real orthonormal eigenfunctions and include multiplicities.

**Uniform observability.** For every $B,\epsilon>0$ and every open time interval about zero, there is a *finite* list of bounded Lipschitz functions of finitely many smooth field smears supported in that interval. For every large $q$, any normalized eigenfunction with $\omega_{i,q}\le B$ admits a member $f$ of this list with
$$
     \mathbb E\,|u_{i,q}(L_0)-f(X_q)|^2<\epsilon. \tag{1}
$$
The list may depend on $B,\epsilon,H$ and the interval, but is independent of $q$. Linear combinations in the same energy window have the same property, with a changed tolerance, by the uniform bound on the dimension. The observables use a thin **spacetime** collar. The statement gives neither a cost bound for finding the list nor an approximation from a fixed number of microscopic spins.

**Consequences.** Given cylinder spin convergence at fixed $t$ as derived under the hypotheses of [Torus.md](Torus.md), the rescaled ordered transfer energies converge to the spectrum of the conditional time-translation operator on the continuum field germ of a section. The limiting eigenfunctions are functions of this germ. Isolated eigenvalue clusters have joint convergence up to orthogonal basis changes within limiting eigenspaces. For a simple limiting first excitation its increasing orientation fixes the sign. Sections 2–4 prove (1) before assuming cylinder convergence. Section 5 gives the spectral argument.

**Inputs.** We use the spatial estimates, bounded diagonal, trace bounds and conditional odds of [Spectrum.md](Spectrum.md). For (1) we additionally assume [Huang, Theorem 15.1 and Lemmas 15.3–15.4](https://hexagonmath.org/pdf/2612.02399v2#page=83) in the **full-space zero-field law**, with $1<p_-\le p_+<3/2$ as in that work. These are recent preprint inputs. We state their roles at each use. The transfer to periodic geometry and a bounded magnetic tilt is part of the argument.

## 2. From an embedded cube to a separating slab

First put the field equal to zero throughout the slab $|j|\le4\delta q$ for small fixed $\delta>0$, allowing the original field outside. Denote this modified law by $\mu$. The observation in the smaller slab $O=\mathbb T^2\times(-\delta,\delta)$ is $Y=W+\sqrt{\tau}X_q$ where $W$ is independent white noise. On a whole cell this means Gaussian observation of one spin at precision $\tau b_q^2/q^3$. On a partially observed cell take the corresponding reduced precision. The posterior is ferromagnetic, since a complete white-noise observation adds only single-site fields.

We claim that for bounded increasing functions $F,G$ of the layers at $-\lfloor2\delta q\rfloor,+\lfloor2\delta q\rfloor$, respectively, with sup norms at most one,
$$
 \lim_{\tau\to\infty}\limsup_{q\to\infty}
   \sup_{F,G}\mathbb E_\mu|\operatorname{Cov}_\mu(F,G\mid Y)|=0 . \tag{2}
$$

### Local oscillation

For a spin test $F$ let $D(F,B)$ denote the difference between its conditional means with all the spins in $B$ fixed to plus or to minus. A subscript denotes observations already made. In an embedded cube $Q_{4R}$ of radius $4R$, take the local readings $Y_0$ on $Q_R$ at precision at least $1/\chi_l$ in the notation of Huang. Here $\chi_l$ is the critical pair sum at scale $l$. For $B=Q_l$ with $l\le R/4$, and $F$ bounded by one supported outside $Q_{4R}$, we need
$$
 \mathbb E_\mu |D_{Y_0}(F,B)|\le C_N(l/R)^N \qquad(N>0). \tag{3}
$$
The zero field throughout $Q_{4R}$ is essential in this application. We now eliminate the exterior in (3).

In the zero-field full-space law $\mu_0$, let $I=\partial Q_{4R}$, $J=\partial Q_{2R}$ and $w_i=\mathbf1_{\{\sigma_I=i\}}/\mu_0(\sigma_I=i)$. The conditional expectation $r_i(\sigma_J)=\mathbb E_0[w_i\mid\sigma_J]$ is uniformly bounded above and below by the separated-set odds. It is a difference of two increasing functions of bounded norm, uniformly even for a rare assignment $i$. To see this, for $j'\ge j$ the ratio $r_i(j')/r_i(j)$ increases with $i$ by the ferromagnetic lattice condition. The extreme ratios bracket one by normalization. If all $r_i$ lie in $[e^{-b},e^b]$, then
$$
 e^{2b}\Delta r_-\le\Delta r_i\le e^{2b}\Delta r_+,\qquad
 \Delta r_i=r_i(j')-r_i(j).
$$
Thus $e^{2b} r_+$ and $e^{2b}r_+-r_i$ suffice. This is the order comparison used in [Huang, (15.22)](https://hexagonmath.org/pdf/2612.02399v2#page=90).

By separation replace $w_i$ by $r_i$ in
$m_i^\pm(Y_0)=\mathbb E_0[w_i\mid Y_0,B^\pm]$.
Huang's full-space Theorem 15.1 applies to the two increasing functions just constructed with no initial field. Their initial oscillations are bounded by twice their norms. It follows that
$$
 \mathbb E_0|m_i^+-m_i^-|\le C_N(l/R)^N,\qquad
 e^{-b}\le m_i^\pm\le e^b .
$$
In $\mu$ put $p_i=\mu(\sigma_I=i)$ and $f_i=\mathbb E_\mu[F\mid\sigma_I=i]$. Given $I$ the interior law is identical to that under $\mu_0$. Hence
$$
 \mathbb E_\mu[F\mid Y_0,B^\pm]=
 \frac{\sum_i p_i f_i m_i^\pm}{\sum_i p_i m_i^\pm}.
$$
The difference is bounded by $C_b\sum_i p_i|m_i^+-m_i^-|$. The local data law of $\mu$ has density at most $e^b$ relative to that of $\mu_0$ by the same comparison, omitting the pins. Averaging proves (3).

### Entire section

Take $R=\lfloor\delta q/16\rfloor$. For large $\tau$ choose
$l=\lceil C q\tau^{-1/(3-p_-)}\rceil$ with $C$ sufficiently large. The pair-sum comparison $\chi_q/\chi_l\le C'(q/l)^{3-p_-}$ and $\chi_q\asymp q^3/b_q^2$ give the required precision, as in [Huang, proof of Theorem 15.5](https://hexagonmath.org/pdf/2612.02399v2#page=88). For fixed $\delta$ we have $l\le R/4$ at large $\tau$ and then large $q$.

Reveal the central layer in $O((q/l)^2)$ disjoint patches, each contained in some $Q_l$ as in (3). After this reveal $F,G$ are conditionally independent. Starting with $Y$, the martingale covariance formula bounds the expected absolute posterior covariance by twice the sum of the expected absolute increments of the conditional mean of $F$. Each increment is bounded by the conditional oscillation of $F$ on its patch. The expected oscillation can only increase upon dropping the earlier pins and the readings outside the local $Q_R$. Indeed given the local data, conditioning on the patch being all plus stochastically increases the remaining readings and revealed spins. The conditional mean with that plus assignment is increasing in those extra observations by association. Averaging under their ordinary law therefore gives an upper bound by the plus-conditioned mean with only the local data. Reverse for minus. This is the argument of Huang (15.2). Enlarge the patch to $Q_l$ only **after** dropping the other pins. Equation (3) bounds the result by $C_N(l/R)^N$. Summing with $N>2$ proves (2).

## 3. Compactness of the noisy predictors

Under $\mu$ the weighted data densities
$$
 T_qF=\frac{\mathbb E_\mu[F\mathbf1_{\{Y\in dy\}}]}{\gamma(dy)},
 \qquad |F|\le 1 ,
$$
at fixed $\tau,\delta$ form a relatively compact set in $L^2(\gamma)$, where $\gamma$ is white noise on $O$. Here $F$ may depend on any spins of the cylinder. We prove the assertion because local compactness of field laws alone need not control the joint high-frequency data of adjoining patches.

In the Gaussian expansion the squared norm of degree $j$ is
$$
 \frac{\tau^j}{j!}\left\|\mathbb E_\mu[F X_q^{\otimes j}]\right\|_{L^2(O^j)}^2 .
$$
First fix $j$. Cover $\overline O^j$ by finitely many product neighbourhoods. At a given tuple put coincident points into one small embedded cube, using **separated** cubes for the distinct points, with disjoint larger zero-field cubes. Allow many coordinates in one cube. Such product neighbourhoods cover by compactness, without requiring a gap between any two coordinates in the same cube.

On each such product the joint law of the spins in those cubes is bounded above by a fixed multiple of the product of the corresponding full-space laws, by successive conditioning and separated odds to the boundary of each larger cube. Periodic charts may be shifted by integer lattice translations into fixed larger Euclidean cubes. When a chart crosses the coordinate seam of the unit torus use a lift by one full period, exactly $q$ sites. Conditioning $F$ on the small cubes and multiplying by the joint density thus gives a uniformly bounded $L^2$ weight for independent full-space copies. The local moment kernels are precompact in their $L^2$ spaces by Huang Lemma 15.4 for these independent copies, projecting the Gaussian expansion onto the specified degree in each copy. Equivalently, the full-space moment operators of each fixed degree have uniformly small operator-norm tails outside finite-dimensional ranges, and so do their finite tensor products. Restriction to a finite disjoint refinement of the product cover gives precompactness on $O^j$.

To bound the tail, take an independent copy $X_q'$ under $\mu$. The squared norm of the weighted moment kernel is at most $\mathbb E|\int_O X_q X_q'|^j$. Partition $O$ into a fixed number of small embedded boxes with room for the zero-field comparison. On each box the $L^j$ norm of the overlap is at most $Cj^{p_+/3}$ by local domination in two copies and [Huang, Lemma 15.3, (15.11)](https://hexagonmath.org/pdf/2612.02399v2#page=86), rounding up to even order. For a subbox one can bound the unweighted even moment in full space by enlarging the domain in the squared moment integral. Minkowski's inequality gives the same order for the sum. Since $p_+/3<1$, the Gaussian series tails vanish uniformly. This proves the compactness claim.

Consequently, at any fixed precision, $\mathbb E_\mu[F\mid Y]$ for $|F|\le1$ is uniformly approximable in $L^2$ of the data by functions bounded by one on **one finite binning** of finitely many noisy smooth smears. Indeed take increasing finite partitions generating the white noise, using smooth tests compactly supported in $O$, and let $P$ denote the partition average with respect to $\gamma$. For $p=T_q1$ and $n=T_q F$, the mean absolute prediction error of replacing $n/p$ by $Pn/Pp$ is at most $\|n-Pn\|_1+\|p-Pp\|_1$ since $|Pn|\le Pp$. This tends uniformly to zero by compactness. Boundedness gives the $L^2$ assertion. Averaging any binned function back over the independent noise gives a bounded Lipschitz function of the spin smears by finite-dimensional Gaussian convolution, using linearly independent tests. Rounding the bin values gives a finite family.

## 4. Predicting the low modes

The diagonal bound in [Spectrum.md](Spectrum.md) gives $\|u\|_\infty\le C_B$ for every mode $u=u_{i,q}$ with $\omega_{i,q}\le B$, by retaining that one term in the expansion of $P_q^q(x,x)/\pi_q(x)$. Such a mode is a difference of bounded increasing functions on its own layer, with bounds depending only on $B$ and the spatial constants. Indeed
$$
 u(x)=e^{\omega_{i,q}}\sum_y \pi_q(y)u(y)\frac{P_q^q(x,y)}{\pi_q(y)}.
$$
The row densities inside this formula satisfy the same order comparison as the $r_i$ in Section 2, with $x$ playing the role of $j$, by the ferromagnetic lattice condition and the two-sided density bound. Integrate their increasing-function decompositions separately against the positive and negative parts of $u(y)$. Thus (2) applies to the two translates of $u$ by linearity with a fixed factor.

Write $\mathbb P$ for the stationary law before deleting the field. We have
$$
 \lim_{\delta\downarrow0}\limsup_{q\to\infty}
       \|\mu-\mathbb P\|_{\rm TV}=0. \tag{4}
$$
To see this, $\mu$ is obtained by tilting by $\exp(-t V_\delta)$ where $V_\delta=s_q^{-1}\sum_{|j|\le4\delta q}\sum_{z\in L_j}\sigma_z$ with the inner sum over sites in layer $j$. A smooth or piecewise constant test bounded by one in a fixed compact time window has, in the **zero-field stationary cylinder**, variance of its rescaled spin sum at most a constant times its squared spatial $L^2$ norm. In fact partition the window into a fixed number of embedded boxes and apply the bounded density comparison on each one with zero-field full space. The row integral of the rescaled full-space pair is bounded, and Cauchy–Schwarz handles the cross terms between boxes. For the slab indicator this gives $O(\delta+q^{-1})$. At field $h$, GHS gives the same variance bound and centred exponential moment control by the signed-field covariance comparison of [Ding–Song–Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2) integrated along the slab tilt. This comparison applies on finite cylinders before the length limit. The mean cancels in normalization. Thus the second moment of the normalized density is at most $\exp(C_H(\delta+q^{-1}))$ by Jensen in the denominator. This proves (4) without any uniform control of the microscopic spin means after adding the field.

Put $A=u(L_{-\lfloor2\delta q\rfloor})$, $D=u(L_{\lfloor2\delta q\rfloor})$. Stationarity gives
$$
 \mathbb E_\mathbb P (A-D)^2=2(1-e^{-2\lfloor2\delta q\rfloor\omega_{i,q}/q})
 \le 4B\delta ,
$$
and the same upper bound holds with $D$ replaced by $u(L_0)$. By (4) and boundedness, these errors tend to zero also in $\mu$ as $\delta$ decreases after taking a large-$q$ upper limit. Now
$$
 \mathbb E_\mu\operatorname{Var}(A\mid Y)
 \le 2\mathbb E_\mu|\operatorname{Cov}(A,D\mid Y)|
      +\mathbb E_\mu(A-D)^2 .
$$
This follows by writing the conditional variance of $A-D$ and dropping the variance of $D$. Choose $\delta$ small, then $\tau$ large in (2), and then $q$ large. The predictor $\mathbb E_\mu[A\mid Y]$ is arbitrarily close in mean square to $u(L_0)$. Section 3 approximates it by a binned function. Averaging the independent noise away cannot increase the mean-square error against a spin observable. The resulting finite family is uniformly bounded, so (4) transfers the conclusion back to the physical law. This proves (1).

## 5. The intrinsic spectrum on a continuum section

Suppose the spin fields converge on compact time windows to a stationary field $X$ for a fixed scaled field $t$. We require joint convergence on smooth compact smears, together with the local moment bounds used above. Write $\mathcal G$ for the intersection of the completed sigma fields of the collars $|x_3|<\delta$, $\delta>0$. Let $\theta_a$ shift observables forward by time $a$. This unitary group is strongly continuous on $L^2$ of the field. Indeed the assertion holds for bounded Lipschitz cylinders by continuity under translation of smooth tests of a random distribution, and such cylinders are dense. Lattice translations by integers divided by $q$ tending to a fixed $a$ give the same limit on those cylinders. For the latter claim, the variance estimate in Section 4 applies to the difference of shifted tests by bounding the absolute values of their weights. The constant stationary mean cancels when comparing integer translates. Equivalently use tightness of the spin fields as distributions. For bounded scaled fields the mean density is bounded as well, by comparison with a positive shell at a small fixed fraction of $q$ and the full-space mean.

For each fixed $i$, $\omega_{i,q}$ stays bounded by the counting lower bound of [Spectrum.md](Spectrum.md), and the uniform count at bounded energy implies divergence of the limiting ordered list. Pass to a subsequence on which all the energies converge to $\omega_i$. By (1) and a diagonal extraction all modes converge jointly with the field in the following sense. For each $i$ and each integer $m\ge1$ use a list for squared error $2^{-2m}$ and collar width $1/m$, selecting the same list member along a tail of the subsequence. The selected functions of $X$ are Cauchy in $L^2$ by passing finite comparisons to the limit. Denote their limit by $u_i$. Then $u_i\in L^2(\mathcal G)$ and the $u_i$ form an orthonormal family with $u_1=1$. Joint convergence holds for finite lists of these coordinates and their time translates, since approximation errors are uniform under stationary time translation. This construction works on any initial subsequence and for any orthonormal choice within each lattice eigenspace.

For $a>0$ define $K_a g=\mathbb E[\theta_a g\mid\mathcal G]$ on $L^2(\mathcal G)$. We claim
$$
 \boxed{\quad \langle f,K_a g\rangle =
  \sum_{i=1}^\infty e^{-a\omega_i}\langle f,u_i\rangle\langle u_i,g\rangle
  \qquad(f,g\in L^2(\mathcal G)).\quad} \tag{5}
$$
Approximate $f,g$ in $L^2$ by bounded Lipschitz cylinders $f_\eta,g_\eta$ in collars of half-width $\eta<a/8$, with errors tending to zero as $\eta\downarrow0$. For each fixed $\eta$, place the two corresponding lattice observables at times zero and $\lfloor aq\rfloor$. Insert transfer layers at times $\lceil2\eta q\rceil$ and $\lfloor aq\rfloor-\lceil2\eta q\rceil$. Conditioning on these layers and using the Markov chain gives the spectral sum with lattice factors
$$
 e^{-(\lfloor aq\rfloor-2\lceil2\eta q\rceil)\omega_{i,q}/q}
 \mathbb E[f_\eta(X_q)u_{i,q}(L_{\lceil2\eta q\rceil})]\,
 \mathbb E[u_{i,q}(L_{-\lceil2\eta q\rceil})g_\eta(X_q)] .
$$
The omitted tail after $n$ terms is bounded by the product of the two $L^2$ norms times $\exp(-a\omega_{n+1,q}/2)$ by Bessel and Cauchy–Schwarz. First pass to the subsequential limit at fixed $n,\eta$. Then let $\eta\downarrow0$ by strong continuity, with the limiting norms bounded. Finally let $n\to\infty$. This proves (5).

As $a\downarrow0$, $K_a$ tends strongly to the identity. Taking $f=g$ in (5) proves completeness by Parseval. Thus the $K_a$ form a positive self-adjoint Markov semigroup with a common intrinsic eigenbasis and no missing modes. Their traces are finite by the lattice trace bound. In particular the ordered list of all $\omega_i$, with multiplicities, is fixed by the limiting spin law. Since this construction applies on every subsequence, the full sequence of ordered energies converges. The traces converge as well, using the uniform tail bound
$$
 \sum_{i>n}e^{-\lfloor aq\rfloor\omega_{i,q}/q}
 \le e^{-a\omega_{n+1,q}/3}
     \operatorname{tr} P_q^{\lfloor aq/2\rfloor}
$$
for large $q$. For a limiting multiple eigenvalue the orthogonal projector is intrinsic. The joint law of a basis together with the spin field is determined up to an orthogonal transformation of that whole cluster. No assertion about a canonical choice among lattice levels that merge is needed.

For a **simple** limiting first excitation, use the [increasing orientation](../layers/Phi.md). Its covariance with any nonnegative smooth spin smear is nonnegative by FKG and moment convergence. At least one is strictly positive. Otherwise every bounded Lipschitz cylinder would have zero covariance as well, since an appropriate nonnegative linear smear plus or minus that cylinder is increasing on the lattice. For a cylinder with coordinate Lipschitz constants $c_i$ on smooth tests $f_i$, take a smooth nonnegative majorant of $\sum_i c_i|f_i|$. Pass both inequalities to the limit. Zero covariance with a dense class contradicts the unit norm and centring of $u_2$. Thus the orientation determines the sign in every subsequential limit and gives full joint convergence. This conclusion about an individual eigenfunction requires simplicity **in the limit**, unlike (1) and (5).

