# Positive compression with relative accuracy on every pair of layers

Use the critical field window, inputs and notation of [Spectrum.md](Spectrum.md). Fix $1\le s\le q$ and $k\ge1$ independent copies. The stationary two-layer law is $J_s(i,j)=\pi_i P^s_{ij}$. Let $r_\epsilon$ and $r^+_\epsilon$ be the minimum ordinary and nonnegative ranks of a probability table $Q$ satisfying
$$
 (1-\epsilon)J_s^{\otimes k}\le Q\le (1+\epsilon)J_s^{\otimes k}
 \quad\text{entry by entry},\qquad 0<\epsilon\le1/2.
$$
Put $a=(q/s)^2$ and $w=\log(1/\epsilon)$. Then
$$
 \boxed{\quad
 \log(1+r_\epsilon)\asymp\log(1+r^+_\epsilon)
 \asymp\min\left\{kq^2,\ ka+
      \left(\frac{\sqrt{k}\,q}{s}w\right)^{2/3}\right\}.\quad} \tag{1}
$$
Even if one requires a positive mixture accurate on every pair of configurations, the log rank has the same order as for the relative Frobenius approximation of $(T^s)^{\otimes k}$. The [total variation problem](Channel.md) permits dropping rare entries. Its lower bound alone would not determine the accuracy dependence here.

A [sampling construction](Quadrature.md) replaces exact eigenfunctions by scalar finite-thickness kernels. [Kernel evaluation](KernelEvaluation.md) accounts for estimating those entries. At larger thickness [a cosine rotation](Positive.md) sometimes makes the best spectral truncation positive at its original rank. For fixed total variation error at large separation, [Common.md](Common.md) shows that imposing nonnegative factors can instead be expensive.

## 1. Counting tensor-product modes

Write $\Pi=\pi^{\otimes k}$. Index the orthonormal eigenfunctions $\phi_i$ in $L^2(\Pi)$ of the product transition kernel by multi-indices, with energies $F_i$ equal to sums of the $k$ corresponding single-copy energies. If $N_k(B)$ counts the modes of energy at most $B$, then
$$
 \log N_k(B)\asymp\min\{k q^2,(\sqrt{k}\,q B)^{2/3}\},
 \qquad B\ge C_0 k/q. \tag{2}
$$
Indeed $N_k(B)\ge N(B/k)^k$ gives the lower bound from [Spectrum.md, (2)](Spectrum.md). Use $\log N_k(B)\le tB+k\log S_t$ for the upper bound, with $t$ of order $(kq^2/B)^{1/3}$ rounded to an integer in $[1,q]$, and the full dimension bound at large $B$.

Entrywise relative error is unchanged by positive diagonal factors on either side. Since $J_s=\operatorname{diag}(v)(T/\lambda_1)^s\operatorname{diag}(v)$, with $v$ the unit Perron vector, the relative Frobenius error of the rescaled approximation is at most $\epsilon$. The target's squared Frobenius norm after the Perron normalization is $S_{2s}^k$ and each squared singular value is at most one. Therefore
$$
 r_\epsilon\ge (1-\epsilon^2)S_{2s}^k.
$$
This gives the $ka$ lower bound for the log complexity by [Spectrum.md, (1)](Spectrum.md). When $w$ exceeds a sufficiently large multiple of $ka$, each squared singular value at $F_i\le w/(2s)$ is at least $e^{-w}>\epsilon^2 S_{2s}^k$. By optimality of singular-value truncation all these modes must fit within the rank budget. Now (2) gives the remaining lower bound. When $w=O(ka)$ that term is already $O(ka)$.

## 2. Positive quadrature on actual middle layers

For $s<4$ direct decomposition by one endpoint suffices since $ka\asymp kq^2$. Otherwise set $u=\lfloor s/2\rfloor$, $v'=s-u$. Denote the density of the $k$-copy transition law relative to $\Pi$ by
$$
 R_t(x,z)=\frac{(P^t)^{\otimes k}(x,z)}{\Pi(z)}
          =\sum_i e^{-tF_i}\phi_i(x)\phi_i(z).
$$
It is symmetric and $R_s(x,y)=\sum_z\Pi(z)R_u(x,z)R_{v'}(y,z)$. The log-ratio estimate in [Spectrum.md, Section 2](Spectrum.md) gives $e^{-Cka}\le R_t(x,z)\le e^{Cka}$ for $t=u,v',s,\lfloor u/2\rfloor,\lfloor v'/2\rfloor$, with an absolute change in $C$ from rounding.

Let $R_t^B$ denote truncation to $F_i\le B$. Cauchy–Schwarz on the tail, with $j=\lfloor t/2\rfloor$ for $t=u,v'$, gives uniformly in the endpoints
$$
 |R_t(x,z)-R_t^B(x,z)|
 \le e^{-(t-j)B}\sqrt{R_j(x,x)R_j(z,z)}
 \le \exp(Cka-sB/6).
$$
Choose $B=C'(ka+w)/s$ with $C'$ sufficiently large. For any $x,y,z$ replacing both factors of $R_u(x,z)R_{v'}(y,z)$ by their truncations now costs at most $\epsilon e^{-Cka}/2$ in absolute value.

By the finite-dimensional convex hull theorem of Carathéodory there is a probability measure $\nu$ on at most $1+N_k(B)(N_k(B)+1)/2$ middle configurations matching the expectations under $\Pi$ of all $\phi_i(z)\phi_j(z)$ with $F_i,F_j\le B$. The integral of the truncated product is therefore unchanged. Return to the **full positive** kernels and use
$$
 Q(x,y)=\sum_z\nu(z)(P^u)^{\otimes k}(z,x)(P^{v'})^{\otimes k}(z,y).
$$
This is a mixture of genuine product laws. The two errors in replacing the full products by truncated products, under $\Pi$ and under $\nu$, sum to at most $\epsilon e^{-Cka}$ in density. This is at most $\epsilon R_s(x,y)$ for every $x,y$. By (2) the number of nodes has logarithm bounded above as in (1), since $(\sqrt{k}q\, ka/s)^{2/3}=ka$. Positive diagonal rescaling gives the same order for relative approximation of the transfer matrix itself.

## 3. Long chains and periodic traces

Replacing $Q$ by $(Q+Q^{\mathsf T})/2$ at most doubles its nonnegative rank and gives identical marginals $\widehat\Pi$, each within factors $1\pm\epsilon$ of $\Pi$. Row normalization gives a reversible chain with invariant law $\widehat\Pi$. Each length-$m$ path probability, starting in stationarity, agrees with the true one within factors $\exp(\pm C(m+1)\epsilon)$ by multiplying the entrywise estimates. This also controls arbitrary events on the observed times.

Alternatively undo the positive endpoint factors in $Q$ to form a nonnegative rank-$D$ approximation to $(T^s)^{\otimes k}$. On taking a periodic trace of $m$ factors the relative bounds multiply without cancellation, giving factors $(1\pm\epsilon)^m$. Writing the approximation as $UV$ contracts that trace via the $D$-dimensional matrix $VU$. Finding the quadrature and evaluating its constituents still require spectral and conditional-distribution data of the cylinder. The rank bound alone does not give an algorithm for obtaining those data at comparable cost.
