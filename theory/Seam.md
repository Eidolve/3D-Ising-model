# Comparing one reversed sheet with doubling the period

Let $G=(V,E)$ be any finite loopless graph with zero magnetic field and ferromagnetic couplings $K_e\ge0$. Choose a set of edges $J$ and put $d_e=\mathbf1_{e\in J}$. Write $Z_{\rm P}$ for the ordinary partition sum and $Z_{\rm A}$ for that with couplings $(-1)^{d_e}K_e$. The two-sheeted cover $\widetilde G$ has edges from $(u,b)$ to $(v,b+d_e)$ for $e=uv$ and $b\in\mathbb F_2$. Its two lifted edges both have coupling $K_e$. Then
$$
 \boxed{\quad Z_{\rm A}Z_{\rm P}\le Z_{\widetilde G}.\quad} \tag{1}
$$
In fact the difference has nonnegative Taylor coefficients in all the individual $K_e$. Equality holds precisely when every cycle in the positive-coupling graph meets $J$ evenly.

For the short-direction seam of a periodic Ising film the cover doubles the short period $s$. With the notation of [FilmSpectrum.md](FilmSpectrum.md),
$$
 A=\frac{Z_{\rm A}(s)}{Z_{\rm P}(s)}
 \le B=\frac{Z_{\rm P}(2s)}{Z_{\rm P}(s)^2}.
$$
Both comparisons are exact on the finite graph. Given the scaling limits derived there, this implies
$$
 \boxed{\quad \delta_{\rm tw}\ge\frac74\theta,\qquad
   \lim_{s\to\infty}s^3(p_s^{\rm A}-p)
     =\theta-\delta_{\rm tw}\le-\frac34\theta<0.\quad} \tag{2}
$$

## Matching the multiplicity of each bond

Expand each exponential and sum its endpoint spins. A term survives only when every spin occurs to even degree. In each model combine the two multiplicities of edge $e$ into $n_e$ and label the $n_e$ copies. The binomial number of ways to assign labels to the two edges gives exactly the factorials of the exponential series. The common weight is
$$
 2^{2|V|}\prod_e K_e^{n_e}/n_e!
$$
times a sum over assignments. Write $N=\sum_e n_e$ and $c$ for the number of connected components, including isolated vertices, of the multigraph $G_n$ made of the labelled copies. Only even-degree $G_n$ can contribute in either model, by adding the two parity constraints over each base vertex.

Orient the copies arbitrarily. Let $x\in\mathbb F_2^N$ assign to each copy the sheet at its tail and let $\partial$ be incidence modulo two on $G_n$. In the product $Z_{\rm P} Z_{\rm A}$ each copy ends on the same sheet where it starts. Sheet one has the reversed bonds. The constraints and sign give the sum
$$
 \sum_{\partial x=0}(-1)^{d\cdot x}.
$$
Here $d$ is repeated on each copy. The kernel is the cycle space and has size $2^{N-|V|+c}$. If any cycle meets $J$ oddly, toggling that cycle pairs opposite signs. Otherwise all terms are positive.

On $\widetilde G$ the head sheet is $x_e+d_e$. There are no negative signs. The parity constraints become
$$
  \partial x=b,\qquad b_v=\sum_{e\text{ ending at }v}d_e \pmod 2.
$$
They are soluble if and only if each component contains an even number of copies of edges from $J$. Indeed the image of incidence is the space of vectors with even sum on each component, as one can see by solving on a spanning forest. When soluble the number of assignments is again $2^{N-|V|+c}$. If every cycle meets $J$ evenly, this solvability follows from an edge decomposition of each Eulerian component into cycles. Thus every coefficient from the product is included in the cover. For strictness take two copies of every edge of a positive-weight cycle meeting $J$ oddly and no other edges. This multigraph contributes strictly to the cover alone.

Equivalently, sample one sourceless current on $\widetilde G$ with the above positive exponential weights and project its occupied edges to $G$. Then
$$
 \frac{Z_{\rm A}Z_{\rm P}}{Z_{\widetilde G}}
 =\Pr(\text{every cycle in the projection meets }J\text{ evenly}).
$$
It is the cycle condition on the **projection** that matters. Even total seam multiplicity in each projected component is already automatic. Strictness of the finite inequality alone does not imply strict inequality between the two coefficients in the first comparison of (2).


## A sharp multiplicative bound from disjoint edges

For any collection $\mathcal C$ of **edge-disjoint** simple cycles crossing $J$ oddly, put $x_\gamma=\prod_{e\in\gamma}\tanh K_e$. The cycles may share vertices. Then
$$
 \boxed{\displaystyle
 \frac{Z_{\rm A}Z_{\rm P}}{Z_{\widetilde G}}
 \le\prod_{\gamma\in\mathcal C}\frac{1-x_\gamma^2}{1+x_\gamma^2}.} \tag{3}
$$
For a disjoint union of these cycles this is an equality, for arbitrary couplings on them.

Indeed work with the sourceless current on the cover and fix the entire current outside the lift of one cycle. Assume all couplings on that cycle are positive, since a zero factor allows us to omit it. Its lift is one cycle of twice the length. The exterior prescribes vertex parities on this cycle, so there are just two possible parity patterns, complements of each other. For fixed parities the multiplicities are independent Poisson variables of means $K_e$ conditioned on their individual parities. The weights of the patterns are proportional to the products of $t_e=\tanh K_e$ over their odd edges, counting both lifts.

Pair the two lifts of every edge. When they have different parities, the projection is occupied and their weight factor $t_e$ is the same in both patterns. Discard these pairs from the calculation. On the remaining pairs let $a$ be the product of $t_e^2$ over odd-odd pairs and $b$ the product over even-even pairs of the first pattern. The two weights are proportional to $a,b$. Given an even-even pair, its projected edge is occupied with probability $1-\operatorname{sech}^2 K_e=t_e^2$. Conditional on the whole exterior, the probability that the projection contains the entire cycle is therefore
$$
 \frac{ab+ba}{a+b}\ \ge\ \frac{2ab}{1+ab}
 \ \ge\ \frac{2x_\gamma^2}{1+x_\gamma^2}.
$$
The first inequality uses $(1-a)(1-b)\ge0$. The second uses $ab\ge x_\gamma^2$. Previously considered cycles are measurable outside the current lift, so iteration proves (3). On a single isolated cycle the two patterns are all even and all odd and there is only one possible projected obstruction, giving equality.

## A sign at every positive coupling and finite thickness

Take all $q^2$ straight axial circuits in the $q\times q\times s$ torus, $s\ge3$, with common axial coupling $K>0$. Write
$$
 \kappa_s=\log\frac{1+\tanh^{2s} K}{1-\tanh^{2s} K}>0.
$$
The comparison yields
$$
 \log Z_{\rm A}(q,q,s)
 \le \log Z_{\rm P}(q,q,2s)-\log Z_{\rm P}(q,q,s)-q^2\kappa_s
 \le s\log\lambda_1(q)-q^2\kappa_s . \tag{4}
$$
The last step is $\sum_i\lambda_i^{2s}\le\lambda_1^s\sum_i\lambda_i^s$. In the area limit $\log\lambda_1(q)/q^2\to p$ by the ordinary surface-to-volume estimate, applied first to an arbitrarily long cylinder and then to its cross section. Hence for every such thickness,
$$
 \boxed{\displaystyle p_s^{\rm A}\le 2p_{2s}^{\rm P}-p_s^{\rm P}-\kappa_s/s
             \le p-\kappa_s/s <p\le p_s^{\rm P}.} \tag{5}
$$
The final inequality follows by keeping the Perron term. No critical estimates are used. The first inequality of (5), including its correction $\kappa_s/s$, becomes equality if the transverse couplings vanish. The weaker bound relative to $p$ alone can have slack. For a fixed finite coupling it is exponentially small at large $s$.

The sign in (5) concerns the excess **free energy** per area, $s(p-p_s^{\rm A})$ in thermal units. A sign for its discrete derivative in thickness would require another argument. If $s^3(p_s^{\rm P}-p)\to\theta>0$, (5) alone already gives $\liminf s^3(p-p_s^{\rm A})\ge3\theta/4$, even without existence of a twisted limit. In [FilmSpectrum.md](FilmSpectrum.md) this lower bound is also the coefficient of $\log D_\epsilon$ per rescaled area. The explicit finite-thickness correction does not survive that rescaling.

For an independent finite-spin calculation with rational weights see [seam.py](../layers/seam.py).

The direct sum over spin configurations for all $3^6=729$ assignments of absent, positive or reversed edges on four labelled vertices at the inhomogeneous couplings in the code gives 336 strict comparisons in (1). The cycle factor in (3) is attained on two disconnected triangles. For two triangles sharing one vertex we get $9801/10601$ against the upper bound $9801/10201$ with the same couplings.

### Why the cycles cannot simply be multiplied when they share edges

Join two terminals by three paths of two edges each. Reverse one edge on just the first path. There are two frustrated simple cycles sharing the first path. At $\tanh K=7/8$, the exact ratio is $19151805/65270213$. Multiplying both cycle penalties gives $121273284132225/508142530428289$, strictly **below** that ratio. The disjoint-edge hypothesis is used in the exterior conditioning, and dropping it changes the answer.

## Critical order without a limiting amplitude

The sign estimate also gives a power law under just the pair and shell bounds in [Spectrum.md](Spectrum.md). Put $L(s)=s(p_s^{\rm P}-p)$ and $M(s)=s(p-p_s^{\rm A})$. Then
$$
 L(s)\asymp M(s)\asymp s^{-2},\qquad
 M(s)\ge L(s)-L(2s)+\kappa_s .
$$
Indeed $L(s)$ is the limit of $q^{-2}\log S_s$ and the two-sided trace bounds give the first estimate for $L$. It is decreasing and convex by the positive spectrum, with linear interpolation on integer intervals. Choose a fixed integer $k>2$ so large that $L(ks)\le L(s)/2$ uniformly in $s$. Then $L(s)-L(2s)\ge [L(s)-L(ks)]/(k-1)$ by convexity. This proves the lower bound for $M$ from (5). For the upper bound, the log ratio $-\log A(q,s)$ is at most $C(q/s)^2$ by the two-sided endpoint density bound of Spectrum.md, evaluated at opposite and equal endpoints. Divide by $q^2$ and let $q$ increase. In particular no spin-field convergence, limiting amplitude or assumed exponent is used in this order estimate.

## The opposite aspect limit at fixed section

Fix a finite connected transverse ferromagnet with positive axial bonds and zero field. Put $\rho=(\lambda_2/\lambda_1)^s$. For the two ratios at length $s$ we have
$$
 \boxed{\log(B/A)=2\rho^2+o(\rho^2),\qquad
 \frac{2\log(B/A)}{(1-A)^2}\longrightarrow1.} \tag{6}
$$
Write $e_s$ for the normalized trace of even nonvacuum states and $o_s$ for that of all odd states. The [strict even-sector bound](Orientation.md) gives $e_s=o(\rho^2)$, and [first-mode simplicity](../layers/Phi.md) gives $o_s=\rho+o(\rho)$. The exact identity is
$$
 \frac BA=\frac{1+e_{2s}+o_{2s}}{(1+e_s)^2-o_s^2}.
$$
Its numerator is $1+\rho^2+o(\rho^2)$, its denominator $1-\rho^2+o(\rho^2)$, and $1-A=2o_s/(1+e_s+o_s)$. This proves (6). In particular the two leading changes of order $\rho$ cancel. The limit does not allow replacing the joint film asymptotic by a single excitation.

A disconnected section of $n$ independent identical chains has the same leading gap as one chain. In that case $\log(B/A)\sim 2n\rho^2$ and the second ratio in (6) tends to $1/n$, so the connectivity condition matters. [Two closed walks](Loops.md) compute the crossover between them under weak transverse coupling. [Direct mode sums](../layers/Twist/long.py) compare these cases at fixed $3\times3$ width. For finite-aspect effects in the opposite order of limits see [the measured doubling shifts](../layers/Twist/README.md).
