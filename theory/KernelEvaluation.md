# Obtaining the sampled kernels without a transfer-matrix oracle

For the positive approximation in [Quadrature.md](Quadrature.md) the finite-thickness kernels can be evaluated by conditional sampling even with oppositely signed endpoint spins. This note gives an implementation of that reduction and accounts for perturbations of the sampled Gram matrix. The target remains uniform relative accuracy for *all* endpoint pairs.

Use the same $b=k(q/s)^2$, $w=\log(1/\epsilon)$ and $4\le s\le q$. In the arithmetic model with access to the coupling, fields and heat-bath probabilities, the preprocessing and the work to evaluate any one requested entry can be taken polynomial in
$$
 q,\quad k,\quad e^{C b},\quad 1/\epsilon .
$$
The output is an implicit positive factorization of rank bounded by [Quadrature.md, (1)](Quadrature.md), with success probability at least $0.9$. This cost does not include writing the exponential table. The constants in the spatial estimates are needed as upper bounds to set the sample sizes. Nothing here determines $K_c$ or certifies a numerical value of the polynomial degree.

## 1. Sampling and individual kernel values

We derive the needed sampling bound directly from [Odds.md](Odds.md) by a two-block variance inequality. A related block recursion appears in [Goel, Section 2](https://hexagonmath.org/pdf/2612.04548v1#page=2). On the torus of side $q$ or any subgraph, allow arbitrary previous pins. Two exclusive regions separated by a fixed fraction of the enclosing box length have a joint-to-product ratio bounded below by a constant. In an unwrapped box this follows from the spatial estimate. On the full torus at macroscopic separation cover one region by a bounded number of small cubes, condition on previous pieces and apply the local unwrapping argument of [Spectrum.md, Section 1](Spectrum.md) in each cube.

For exclusive regions $U,V$ such a lower ratio $c>0$ bounds maximal correlation by $1-c$, since subtracting $c$ times the product leaves $(1-c)$ times a coupling of the same marginals. For centred $f$ the sum of the squared norms of its conditional expectations on $U$ and $V$ is at most $(2-c)\|f\|_2^2$. Indeed the squared norm of a sum of two centred functions on the respective sets is at most $2-c$ times the sum of their squared norms, and one takes the adjoint. Consequently
$$
 c\,\operatorname{Var} f\le E\operatorname{Var}(f\mid U)+E\operatorname{Var}(f\mid V).
$$
To open a circular direction take $U,V$ two opposite strips each of width about $q/4$, with the intervening two gaps each about $q/4$. Each remaining conditional domain is open in that direction. After at most three such steps bisect a longest side with a middle-third overlap, taking the two exclusive thirds as $U,V$. The subproblems shrink by a fixed factor along a longest side, with previous pins retained. The depth is $O(\log q)$, so one gets a polynomial bound on the inverse heat-bath gap by summing down to bounded boxes, where all single-site probabilities in these applications are bounded away from zero. Since the log inverse minimum mass is $O(q^3)$, ordinary random-scan heat bath supplies samples to total variation $\eta$ in polynomial time in $q,\log(1/\eta)$.

An entry of $T^d$ for $1\le d\le q$ has fixed endpoint factors times a partition function of the interior $d-1$ layers, a subgraph of the side-$q$ torus with fields from the two specified layers. Any extra wrap bond can be deleted. Write this partition function as the all-plus weight divided by the probability of that configuration. The latter is a product of at most $q^3$ successive single-site probabilities given previous plus pins. Each is bounded below by a positive constant by finite energy. Estimate each to absolute accuracy $c'\delta/(kq^3)$ by independent samples with smaller mixing error. The product over $k$ copies has relative error at most $\delta$ for small enough $c'$. Hoeffding's inequality and a union bound cost only a polynomial in $q,k,1/\delta,\log(1/\zeta)$ for failure probability $\zeta$. This handles either sign of every fixed endpoint spin.

## 2. Sampling one cubic torus instead of a thin one

Use the notation $l,u,v,G,B_z$ of [Quadrature.md](Quadrature.md). Sample $M$ configurations from the marginal of one layer of the fully periodic cube, independently across samples and copies. This has law $\nu(z)$ proportional to $\mathcal T^q(z,z)$. Give each observation weight proportional to
$$
 a_z=\mathcal T^{2l}(z,z)/\mathcal T^q(z,z).
$$
The weighted population law is exactly the $2l$-periodic marginal needed in the quadrature. The uniform diagonal estimates of [Spectrum.md, Section 2](Spectrum.md) imply $\max a_z/\min a_z\le e^{Cb}=:H_0$. The common eigenvalue factors cancel in this ratio.

Write $\mu$ for the required mean of $B_z$. The centred numerator $M^{-1}\sum_i a_{z_i}(B_{z_i}-\mu)$ has expected squared Frobenius norm at most $4(\max a_z)^2/M$. Dividing by the empirical average of the weights costs at most $1/\min a_z$. Thus the weighted average has error at most $20H_0/\sqrt M$ except with probability at most $0.01$. Take $M=\lceil e^{C_1 b}\epsilon^{-2}\rceil$ with a sufficiently large constant to make this at most $\tau=\epsilon e^{-C_2 b}/32$, using the smoothing constant $C_2$ from [Quadrature.md, Section 2](Quadrature.md). Sampling to total variation $0.01/M$ per product sample costs another $0.01$ in success probability.

## 3. Positive reduction with noisy data

Let $\widehat p_i$ be the empirical probabilities after normalizing the estimated $a_{z_i}$. If the relative weight errors are at most $\tau/8$, their total absolute effect on normalized weights is less than $\tau$, and $\widehat p_i\le2H_0/M$. Require the symmetric estimate of $G$ to have maximum entry error at most $\delta$. This needs only $O(\delta)$ relative error in its kernel entries, with a suitably small prefactor since $0\le G_{ih}\le1$. A symmetric diagonalization to operator residual $M\delta/2$ suffices, using input entry tolerance $\delta/2$. For example rotate away a largest off-diagonal entry each step. The sum of squared off-diagonal entries then drops by at least a fraction $2/[M(M-1)]$ until the target is reached. This uses polynomially many arithmetic operations including square roots. The resulting diagonalization represents a matrix within $M\delta$ in operator norm of $G$. Replace any negative eigenvalues by zero and call the result $\widetilde G$. Then $\|\widetilde G-G\|_{\rm op}\le2M\delta$.

Choose $\tau'=\tau/(16\sqrt{H_0})$ and $\delta\le(\tau')^2/(4M)$. By [Quadrature.md, Section 3](Quadrature.md) with larger constants the sum of eigenvalues of $G$ past the selected dimension $d$ is at most $M(\tau')^2$. This still gives the order (1) there since $\log(1/\tau')=O(b+w)$. The corresponding sum for $\widetilde G$ is at most $M(\tau')^2+2M^2\delta$. Take features realizing $\widetilde G$, and preserve their top $d$ coordinate means and the mean squared residual with respect to $\widehat p$. For the extra coordinate use $\widetilde G_{ii}$ minus the squared norm of the recorded coordinates. Both before and after the reduction the weighted squared residual is at most $3H_0(\tau')^2$.

For the new weights $c$ set $a=c-\widehat p$. The squared change in the true matrix average is bounded by
$$
 a^{\mathsf T}G a\le a^{\mathsf T}\widetilde G a+2M\delta\|a\|_2^2
 \le 12H_0(\tau')^2+8M\delta\le\tau^2.
$$
Thus the full Frobenius error is at most $3\tau$. No separation of neighbouring eigenvalues is needed. The required inverse input precisions are polynomial in the displayed parameters.

Finally use the smoothing and single-entry normalization of [Quadrature.md](Quadrature.md). Require relative accuracy $\epsilon/100$ or better for the remaining scalar factors and evaluations. The Frobenius error contributes at most $3\epsilon/32$ per entry before normalization. Positivity of (2) there bounds the multiplicative errors from the factors by those of their individual products and quotients. The total after normalization is below $\epsilon$. Set the union failure budget for all kernel evaluations to $0.05$. It suffices even for every possible query to assign error probabilities inversely proportional to the number of calls including all endpoint configurations, since the log of that number is $O(kq^2+\log M)$. One may reuse a random tape for evaluations at different arguments with the same marginal success guarantee, applying a union bound without independence. This gives simultaneous accuracy for the implicit factors at polynomial per-query cost. More precisely the two factors in each term use one query per side plus the stored normalization, so the same random tape for a fixed side and configuration defines a single table. Normalizing at the reference entry keeps these factors separable. This construction is a complexity bound. The experiments use direct finite transfers to study errors without adding sampling noise to individual kernel values.
