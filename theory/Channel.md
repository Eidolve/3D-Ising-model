# Compressing a critical Ising channel with positive weights

The [spectrum bounds](Spectrum.md) concern a relative Euclidean error. Rare configurations could in principle make that geometry unrepresentative of actual samples. Here we change both the error and the allowed representation. We measure the full probability law in total variation and ask how many states a hidden variable needs to reproduce the two observed layers. We allow arbitrary processing of independent copies jointly.

Use the hypotheses and notation of [Spectrum.md](Spectrum.md). Write $J_s(i,j)=\pi_i P^s_{ij}$ for the joint law of layers $s$ apart, $a=(q/s)^2$, $1\le s\le q$, and $J=J_s^{\otimes k}$ for $k$ independent copies. Group the left layers into one index and the right layers into the other. Let $r_\epsilon$ be the least ordinary matrix rank of a probability law within total variation $\epsilon$ of $J$. Let $r^+_\epsilon$ be the least number of product laws in such a mixture, or equivalently the least nonnegative rank. Then
$$
 \boxed{\quad e^{c k a}(1-\epsilon)^3
       \ \le\ r_\epsilon\ \le\ r^+_\epsilon\
       \le\ \left\lceil e^{C k a}/(4\epsilon^2)\right\rceil .\quad} \tag{1}
$$
The constants depend only on the bounded magnetic window and the input estimates. In particular joint coding cannot remove the order $(q/s)^2$ in the logarithmic cost per copy. Even a positive mixture suffices to attain that order. This is an approximate-rank statement in a specified norm. The exact algebraic rank of $T^s$ remains $2^{q^2}$ at every finite $s$ and $K>0$.

See [Relative.md](Relative.md) for positive approximation allowing no rare exceptions, and [Common.md](Common.md) for the change in the answer at long distance.

## 1. An exponentially small overlap with any independent pair

For probability laws $\nu,\omega$ use the affinity $B(\nu,\omega)=\sum_x\sqrt{\nu_x\omega_x}$. For **every** product $R=R_L\otimes R_R$ between the two sides,
$$
 B(J,R)\le e^{-c_0 k a}. \tag{2}
$$
The factors may have arbitrary correlations within a layer and across the $k$ copies.

In one copy take the separated pairs of squares of [Spectrum.md, Section 3](Spectrum.md). Reveal the **two** members of each pair together. The clipped covariance lower bound holds conditionally on all earlier outcomes on both sides because all their pins are outside the surrounding cube. For $s$ comparable to $q$ use the single pair constructed there by spectral interpolation. The conditional law of every next pair under $J$ has total variation at least $\delta>0$ from any product law on that pair. Indeed replacing a joint distribution by a product within total variation $d$ changes the covariance of two functions bounded by $B_0$ by at most $6B_0^2d$.

Reveal the copies successively. Under $R$, conditional on both histories, the new pair always has a product law. At every history of positive mass for both laws their conditional affinity is at most $\sqrt{1-\delta^2}$ by Cauchy–Schwarz. Sum over the last pair first, then repeat backwards through at least $c_1 k a$ pairs. Marginalizing unobserved spins can only increase affinity. This proves (2).

## 2. A lower bound for any low-rank probability table

Let $Q$ be a probability matrix of rank $r$ and $R$ the product of its own marginals. On their supports the matrix $Q_{ij}/\sqrt{R_{ij}}$ has operator norm one. This is the conditional expectation contraction in $L^2$, with equality for constants. Thus
$$
 \sum_{ij}Q_{ij}^2/R_{ij}\le r .
$$
With zero-over-zero contributions omitted, Hölder gives
$$
 1-\|J-Q\|_{\rm TV}
 \le\sum_{ij}J_{ij}^{1/3}Q_{ij}^{2/3}
 \le B(J,R)^{2/3}\left(\sum_{ij}Q_{ij}^2/R_{ij}\right)^{1/3}.
$$
This proves the lower bound in (1), with $c=2c_0$. In particular if $\log r$ is below a sufficiently small constant times $ka$, the best error tends exponentially to one as $ka$ grows. A Shannon-information comparison alone would require care because the alphabet size grows exponentially in $kq^2$.

**Signed factors and signed outputs.** The ordinary-rank bound above already allows signed factors. Even if the output matrix $Q$ itself can be signed, an entrywise $\ell^1$ error $\eta<1$ requires
$$
 r\ge (1-\eta)e^{c_0 k a}/\sqrt{1+\eta}.
$$
Choose $r$ normalized nonzero columns of $Q$ of maximum absolute determinant in a fixed coordinate system of their span, with each column normalized in $\ell^1$. Every normalized column expands in this basis with coefficients bounded by one in absolute value, by column replacement. Therefore $|Q|$ is entrywise dominated by a sum of $r$ nonnegative rank-one matrices, each of mass at most $\|Q\|_1\le1+\eta$. Now $\sum\min(J,|Q|)\ge1-\eta$ and $\min(J,|Q|)\le\sqrt{J|Q|}$ entrywise. Apply subadditivity of the square root and (2).

## 3. Constructive positive approximation

Take $u=\lfloor s/2\rfloor$, $v=s-u$. Draw a layer $Z$ from $\pi$. Form the product of $P^u(Z,\cdot)$ on the left and $P^v(Z,\cdot)$ on the right. Its expectation is exactly $J_s$ by reversibility and the Markov property. For $k$ copies draw a vector of independent middle layers. The density of the resulting product law relative to $\pi^{\otimes k}\otimes\pi^{\otimes k}$ is bounded by $e^{Cka}$ by [Spectrum.md, Section 2](Spectrum.md) for $s\ge2$. At $s=1$ use the exact decomposition by the left layer with at most $2^{kq^2}$ terms, increasing $C$ if needed.

For $s\ge2$ average $D$ independent such products. The expected squared $L^2$ error of their density is at most $e^{Cka}/D$ since the integral of each density is one. Cauchy–Schwarz bounds expected total variation by half its square root, proving the upper bound. The same sampling can be used for real nonnegative factors of $T^s$ by undoing the endpoint Perron weights. Drawing $Z$ and evaluating the conditional distributions still require access to the actual cylinder law.

For a sequence of $m+1$ equally spaced observations, fit a joint law $Q$ for one step with error $\delta$ and row-normalize it to a kernel $K$ (use an existing nonzero row on empty rows). Under the true stationary input the average transition error is at most $2\delta$ by the triangle inequality for the first marginal. Starting with $\pi$ and telescoping across the $m$ transitions gives total variation at most $2m\delta$. Row normalization preserves the mixture size. Thus the construction gives a nonnegative chain of factors with log internal dimension $O(a+\log(m/\epsilon))$ at fixed $k=1$. Conversely any such chain close in total variation projects to a two-layer table obeying the lower bound. No relative accuracy for exponentially rare events follows from this metric.

