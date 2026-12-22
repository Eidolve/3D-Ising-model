# What is lost when the overall spin sign is forgotten?

At zero field a layer and its global reversal have equal probability. Keep the full right layer. On the left consider recording just the unordered pair $\{x,-x\}$, or instead recording its translation orbit. The first operation loses exactly one bit. At width three the second loses over two bits. At long distances it is the first operation that removes the observable dependence in the copy regime of [Common.md](Common.md). A small number of shared random signs also suffices, with a necessary and sufficient condition given below.

Throughout write $P$ for the stationary one-step transfer, $\pi$ for its stationary distribution, $\lambda=\lambda_2(T)/\lambda_1(T)$, $\rho=\lambda^s$ and $H=dJ_s/d(\pi\otimes\pi)-1$. We consider $\rho\to0$ and $k\|H\|_2^2\to v\in(0,\infty)$. Statements covering varying widths use the uniform estimates of [Spectrum.md](Spectrum.md). At fixed width they need only $K>0$, zero field and the connected ferromagnetic section.

## 1. The even part is of second order

Let $\lambda_e$ be the largest nonconstant eigenvalue of $P$ on functions invariant under global reversal. Then
$$
 \lambda_e\le\lambda^2. \tag{1}
$$
Here is the random-current argument, generalizing the pair-pair calculation in [Ott and Velenik, pp. 19–20](https://www.unige.ch/~velenik/papers/OV19.pdf#page=19). On two different layers let $A,B$ be even sets, and $\sigma_A$ the product of their spins for the set $A$. In a finite cylinder with free ends let $m$ be the largest spin correlation across the two layers. Then
$$
 0\le\operatorname{Cov}(\sigma_A,\sigma_B)\le |A|^2|B|^2m^2.
$$
Indeed expand the exponential in nonnegative integer bond currents with edge weights $K_e^{n_e}/n_e!$. Spin summation selects the odd-degree source set, so the correlation on $A$ is the source-$A$ sum divided by the sourceless sum. For two currents fix their sum and regard the parallel edges as labelled. The binomial weights count colourings. Moving a set of sources between the colours is possible precisely when it meets each component evenly. Toggling colours on a fixed set of paths with that boundary is then a bijection.

Consequently the covariance is the weight for sources $(A\cup B,\varnothing)$ where some component meets $A$ oddly, divided by the square of the sourceless sum. This component meets $B$ oddly too. Sum over connected pairs $i\in A,j\in B$ and switch $\{i,j\}$. Dropping the connection restriction gives the upper bound
$\sum_{i,j}\langle\sigma_i\sigma_j\rangle\langle\sigma_{A\setminus i}\sigma_{B\setminus j}\rangle$.
For the remaining two odd sets a crossing component is mandatory in the corresponding current. Switch a second pair in the same manner and bound the last spin product expectation by one. This proves the bound, with empty sets immediate.

Take the infinite-length limit. By the operator norm on centred functions $m\le\lambda^s$. Even monomials span the even functions. Applying the estimate to a fixed unit centred even eigenfunction at both ends gives $\lambda_e^s\le C_q\lambda^{2s}$, where $C_q$ is independent of $s$. Taking the $s$th root and sending $s$ to infinity at each width removes this constant before allowing the width to vary.

Write $H=H_e+H_o$ for the orthogonal parts even and odd in the left argument. They have the same parities in the right argument. The spectral expansion gives
$$
 \sup_{x,y}|H_e(x,y)|\le C\rho^2,\qquad
 \sup_{x,y}|H_o(x,y)|\le C\rho .
$$
Indeed bound the diagonal by factoring out $\lambda_e^{s-q}$ from the even terms at $s\ge q$ and using the diagonal bound at $q$, then use positive semidefiniteness. The prefactor $\lambda^{-2q}$ is bounded by the gap estimate. The odd bound uses $\lambda$ in place of $\lambda_e$. At fixed width the same proof allows width-dependent constants. Consequently $k\|H_e\|_2^2\to0$ since $k\rho^2$ stays bounded.

In particular forgetting the sign on the left in each copy gives a joint law at TV distance $o(1)$ from independence. The squared chi distance is $(1+\|H_e\|_2^2)^k-1$. At fixed width, forgetting translations instead retains the full limiting rank-error curve. The unique increasing slow mode is translation invariant by [Phi.md](../layers/Phi.md). All components lost by translation averaging therefore have squared norm $o(1/k)$ by strict separation of the next eigenvalue. Filling a translation orbit uniformly on the left recovers the original law within $o(1)$ in TV by the bound below. Mapping to the orbit and filling it are local random operations that preserve rank upper bounds. For simultaneous width growth, [Simple.md](Simple.md) gives the additional spectral control and [LimitCost.md](LimitCost.md) derives the result under the stated bulk inputs.

## 2. Exactly when a shared sign pattern erases the correlation

Choose any random vector $D=(D_i)_{i=1}^k$ of signs independently of the spins. Multiply the left layer in copy $i$ by $D_i$ and do not reveal the vector. Denote the resulting law by $Q$, the independent law by $R=(\pi\otimes\pi)^{\otimes k}$. For an independent draw $D'$ from the same sign law set $U=k^{-1}\sum_i D_i D_i'$. Then
$$
 \boxed{\quad\|Q-R\|_{\rm TV}\to0
 \quad\Longleftrightarrow\quad
 \mathbb E U^2=k^{-2}\sum_{i,j}(\mathbb E D_iD_j)^2\to0.\quad} \tag{2}
$$
In fact put $a=\|H_e\|_2^2$, $b=\|H_o\|_2^2$. Multiplying two likelihoods and integrating exactly gives
$$
 1+\chi^2(Q\Vert R)=\mathbb E\prod_i(1+a+bD_iD_i')
                  =\mathbb E e^{vU}+o(1)
$$
since $ka\to0$, $kb\to v$. We have $\mathbb E U\ge0$ and $|U|\le1$. Taylor's inequality bounds $\mathbb E e^{vU}-1$ below by $v^2e^{-v}\mathbb E U^2/2$. The reverse implication follows by continuity. Chi-squared convergence is equivalent here to TV convergence. Indeed the fourth moment of the density is uniformly bounded by Jensen over sign patterns and the product bound $(1+C\rho^2)^k$, using centring and the sup estimate. Interpolating $L^1$ and $L^4$ gives the required $L^2$ convergence.

One shared fair sign for every copy has $U^2=1$, so it fails. For any $m$ possible patterns, $\mathbb E U^2\ge\sum_d\Pr(D=d)^2\ge1/m$. Conversely any diverging number of available fair bits suffices, however slowly it diverges. Use $b_0$ of them with $b_0\to\infty$ and $2^{b_0}\le k$. Divide the copies nearly equally among the $2^{b_0}-1$ nontrivial Walsh characters of these bits and assign the corresponding sign to each copy. Distinct characters are orthogonal. The resulting $\mathbb E U^2$ is at most $1/(2^{b_0}-1)+1/k$. This is a correlated randomization of one side, distinct from removing one shared bit.

## 3. Finite transfer comparison

For a group acting on the left, let $\bar H$ be its average and let $a=\|\bar H\|_2^2,b=\|H-\bar H\|_2^2$. The orbit law has TV distance at most $\tfrac12\sqrt{(1+a)^k-1}$ from independence. Its uniform refill is at TV distance at most
$$
 \tfrac12\sqrt{(1+a+b)^k-(1+a)^k}
$$
from the full target by orthogonal projection of the product likelihood. Subtract this from the full TV to get a lower bound on the retained TV. The code uses the squared lengths of projections of every transfer eigenvector, avoiding subtraction of nearly equal traces.

[erase.py](../layers/erase.py) uses the same fixed $K=0.221654626$, $q=3$ samples and [likelihood convolution](../layers/crossover.csv) in both comparisons. The loss in bits is the mean base-two log orbit size. The [numerical bounds](../layers/erase.csv) include the convolution grid and wrap error, with no interval bound for floating point operations.

| $s$ | $k$ | Full TV, estimate | Forget translations, lower bound | Forget sign, upper bound |
|---:|---:|---:|---:|---:|
| 3 | 15 | 0.393130 | 0.35325 | 0.014669 |
| 6 | 224 | 0.383383 | 0.38239 | 0.000422 |
| 12 | 50,284 | 0.382930 | 0.38285 | 0.000000357 |

The translation orbit loses 2.38108 bits per copy and sign removal loses one. These bounds concern dependence between the two complete observations. No single-spin reconstruction task is substituted.

## 4. A strict inequality at every fixed connected width

There is a useful strengthening of (1). Choose a spanning tree $H$ in one layer, with positive couplings $K_e$, and set
$$
 b_H=\prod_{e\in H}(1-\operatorname{sech}^2 K_e).
$$
For a connected section of at least two sites the even-sector eigenvalue satisfies
$$
 \boxed{\quad \lambda_e\le (1-b_H)\lambda^2<\lambda^2.\quad} \tag{3}
$$

Return to the first switch of Section 1 in a cylinder with free ends. A contributing aggregate of the two currents has **at least two distinct components** meeting the left set $A$ oddly, since $|A|$ is even. Each meets the right set $B$ oddly. Both must visit every intervening layer. Consequently at no intervening layer can the aggregate contain every edge of the chosen spanning tree. The switch changes only the allocation of the edges between the currents, so this restriction survives it. Keep the restriction when dropping the other connectivity conditions.

For each chosen $i,j$ the two resulting currents have sources $\{i,j\}$ and $(A\setminus\{i\})\cup (B\setminus\{j\})$. Given **all individual edge parities** of the currents, their multiplicities are independent Poisson variables conditioned to those parities. Each tree edge is occupied by at least one current with probability one if either parity is odd, and otherwise with probability $1-\operatorname{sech}^2 K_e$. The probability to miss the full tree on all $s-1$ intervening layers is at most $(1-b_H)^{s-1}$. This holds uniformly in the parities and in the cylinder length.

Pass to the stationary cylinder. The first switched factor is a pair correlation bounded by $\lambda^s$. The other is the correlation between two odd monomials of unit norm, hence bounded by $\lambda^s$ as well. Thus
$$
 0\le\operatorname{Cov}(\sigma_A,\sigma_B)
 \le |A||B|(1-b_H)^{s-1}\lambda^{2s}.
$$
Expand a centred even eigenfunction into spin monomials and take the $s$th root as before. The constant in (3) can be very small as the width increases, so (3) does not establish strict separation in rescaled energy in the continuum. [Seam.md](Seam.md) uses strictness at fixed width to compute the first surviving term of the logarithmic cover ratio.
