# A pressure obstruction for one-dimensional variational states at every positive coupling

[Representation theorem, matching upper bounds and order of limits](Layer.md)

## Statement

Let $S$ be the square torus of side $L\ge3$, $N=L^2$. For the simple cubic ferromagnet with $0<K<\infty$ and finite field $h$, define
$$
 d(s)=\exp\left(\frac K2\sum_{\langle i,j\rangle\subset S}s_i s_j+
                  \frac h2\sum_{i\in S}s_i\right),\qquad
 T_{st}=d(s)e^{K s\cdot t}d(t),\qquad s,t\in\{\pm1\}^{S}.
$$
Each in-plane edge is counted once. The top eigenvalue of $T$ is $\lambda$. This transfer is positive definite by diagonal congruence with a tensor power of a positive definite two-state matrix. For a nonzero complex vector $x$ write
$$
 p_x=N^{-1}\log\frac{x^*Tx}{x^*x},\qquad
 p_{\rm cyl}=N^{-1}\log\lambda.
$$

**Theorem.** For any bipartition $A|B$ of the sites, let $m$ be the size of any matching of in-plane nearest-neighbour edges crossing the partition. If the matrix of amplitudes of $x$ across this partition has rank $M$, then
$$
 \boxed{\displaystyle
 N(p_{\rm cyl}-p_x)\ge a m-\log M,\qquad
 a=8(e^{2K}-1)^2\left(1+e^{2(6K+|h|)}\right)^{-8}.}
 \tag{1}
$$
In particular, for open or periodic matrix product states (MPS) of maximum bond dimension $D$, with one physical spin per site, arbitrary ordering and arbitrary site-dependent tensors, there are $c,C>0$ depending only on $K,h$ such that
$$
 p_{\rm cyl}-p_x\ge\frac{c}{1+\log D}
 \quad\text{whenever } L\ge C(1+\log D).
 \tag{2}
$$
The constants are conservative. These statements concern the symmetric single-layer Rayleigh quotient.

**Strategy.** We first bound the best product-state quotient across $A|B$. Randomly matching the two sets of coordinates separately between many copies of the transfer expresses its logarithm as an entropy maximum. At positive field the maximizing law can be selected as a local limit of ferromagnets. A matched edge then forces a definite amount of mutual information. The field can be sent to zero after proving the bound at each fixed $L$.

## 1. Product states and entropy

Write $s=(s_A,s_B)$ and similarly for $t$. Define
$$
 \lambda_\times=\max_{\|u\|_2=\|v\|_2=1}
 (u\otimes v)^*T(u\otimes v).
$$
Positive entries allow nonnegative real $u,v$ by taking componentwise absolute values. For a unit vector $x$ of rank $M$, expand it by singular value decomposition as a sum of $M$ unit product vectors with coefficients $\alpha_i\ge0$, $\sum_i\alpha_i^2=1$. Applying the triangle inequality after $T^{1/2}$ gives
$$
 x^*T x\le\lambda_\times\left(\sum_i\alpha_i\right)^2\le M\lambda_\times.
 \tag{3}
$$

Let $\nu$ be a probability law on ordered pairs $(s,t)$. Require separate stationarity $\nu_{s_A}=\nu_{t_A}$ and $\nu_{s_B}=\nu_{t_B}$, denoting these two marginal laws by $r_A,r_B$. Write $H$ for entropy in natural logarithms and set
$$
 F(\nu)=H(\nu)+\mathbb E_\nu\log T_{st}-H(r_A)-H(r_B).
$$
The Gibbs variational identity gives
$$
 \log\lambda_\times=\max_{\nu\ \mathrm{separately\ stationary}} F(\nu). \tag{4}
$$
Indeed, for fixed $u,v$ the normalized weights $T_{st}u(s_A)u(t_A)v(s_B)v(t_B)$ are symmetric under exchanging $s,t$, hence separately stationary. The variational maximum for the logarithm of their sum can therefore be restricted to these laws. For fixed such $\nu$, maximizing the term $2\sum_b r_A(b)\log u(b)$ under $\sum_b u(b)^2=1$ gives $-H(r_A)$ at $u=\sqrt{r_A}$, and likewise for $v$. Zero weights are understood by restriction to the support.

Every maximizer in (4) is symmetric under $s\leftrightarrow t$. Symmetrizing preserves the marginal terms and the mean of $\log T$, increasing entropy strictly unless the law was symmetric. Consequently it has equal full row marginals $r$. Using $\sqrt r$ as a unit vector in the unrestricted Rayleigh quotient and applying the same variational identity yields
$$
 \log\lambda-\log\lambda_\times
 \ge H(r_A)+H(r_B)-H(r)=I_r(s_A;s_B).
 \tag{5}
$$
The remaining issue is to obtain a maximizing law whose row marginal retains the local ferromagnetic interactions.

## 2. A permutation construction for the maximizing law

Fix $L$ throughout Sections 2 and 3. For each $n$ take $n$ copies of $T$ indexed by $i=1,\ldots,n$. Draw two independent uniform permutations $\pi_A,\pi_B$. In the product $\prod_i T_{s_i t_i}$ impose
$$
 (t_i)_A=(s_{\pi_A(i)})_A,\qquad
 (t_i)_B=(s_{\pi_B(i)})_B.
$$
Sum over all input spins to obtain $Z(\pi_A,\pi_B)$. This is a finite ferromagnet. Each spin occurs once as an input and once as an output, giving total field $h$. Each occurrence carries four in-plane half-bonds of strength $K/2$ and one vertical bond of strength $K$. Loops are constant factors, and parallel bonds combine. Thus the total incident coupling is at most $6K$. The input row of every factor retains a direct interaction of at least $K/2$ on each original nearest-neighbour edge.

Take the joint law of permutations and configurations proportional to their weight times $(n!)^{-2}$. Equivalently the permutations are tilted by $Z$, then the spins have their usual Gibbs law conditional on the permutations. Write $\widehat\nu_n$ for the empirical distribution of the $n$ pairs $(s_i,t_i)$. A possible type $\nu$ has integer counts $n\nu(s,t)$ and is separately stationary. Conversely every such type is possible. The contribution of that type to the mean of $Z$ under uniform permutations equals
$$
 \frac{n!}{\prod_{s,t}(n\nu(s,t))!}
 \prod_{C\in\{A,B\}}\frac{\prod_b(nr_C(b))!}{n!}
 \exp\big(n\mathbb E_\nu\log T_{st}\big). \tag{6}
$$
The first factor counts sequences of pairs. For coordinate group $C$, matching identically labelled outputs and inputs permits exactly $\prod_b(nr_C(b))!$ permutations. This proves (6), including normalization.

Since the alphabet is fixed, the logarithm of (6) is $nF(\nu)+O_L(\log(n+1))$, uniformly in the type. There are polynomially many types in $n$. The separately stationary laws form a rational polytope, so rational points are dense. A fixed rational type can be approximated for every sufficiently large $n$ by repeating multiples of its denominator and filling the remainder with identical input-output pairs. It follows that under the joint law the distance of $\widehat\nu_n$ from the maximizing set of (4) tends to zero in probability. Indeed any closed set disjoint from the maximizing set loses a strictly positive amount in $F$.

## 3. Ferromagnetic local limits at positive field

Assume $h>0$. We show that $\widehat\nu_n$ converges in probability to one deterministic law $\nu_*$ under the same tilted joint law. In particular $\nu_*$ is a maximizer.

**Locality at positive field.** In any finite ferromagnet with fields at least $h>0$ and any common plus pins, write $C_{ij}$ for the spin covariance. On the unpinned vertices,
$$
 \sum_j C_{ij}\le 1/h. \tag{7}
$$
Subtract $h$ from all unpinned fields, then add a uniform field from zero to $h$. The derivative of the mean at $i$ is the sum of covariances. It is nonincreasing by GHS [1]. The change of the mean is at most one, since its initial value was nonnegative. Plus pins can be deleted and replaced by nonnegative fields.

Pinning an additional spin $j$ to plus raises the mean at $i$ by $C_{ij}/(1+\langle\sigma_j\rangle)\le C_{ij}$. By GHS all further plus pins only decrease remaining covariances. Thus pinning a set costs at most the sum of its original covariances with $i$. If two rooted weighted graphs agree to graph distance $R$ about $i$, including fields and any common pins, choose a distance $1\le r\le R$ where the sum of the two bounds over the shell is at most $2/(hR)$ by (7). Pin the shell to plus. The two interior means now agree by separation. Their original difference is bounded by $2/(hR)$. For a root with no vertices on that shell the same argument uses an empty shell. Apply this successively to the probabilities of any fixed list of plus spins by the chain rule. Inclusion-exclusion then yields locality for every fixed spin pattern. This proof only uses positive conditioning.

**Neighbourhoods under the tilt.** Consider the graph on factors joining $i$ to $\pi_A(i)$ and $\pi_B(i)$, with directions and labels retained. Its underlying multigraph has degree four. In the absence of short cycles a neighbourhood is the same marked tree at each root, with one incoming and one outgoing edge of each label. Loops and parallel edges count as cycles of lengths one and two. For each fixed radius $R$ and $\epsilon>0$, the probability under uniform permutations that at least $\epsilon n$ factor vertices have non-tree neighbourhoods of radius $R$ is at most $\exp(-c_{R,\epsilon}n\log n)$ for large $n$.

Here are details. Every such vertex lies within $R$ of a cycle of length at most $2R+1$. Bounded degree and greedy selection give at least $c n$ vertex-disjoint cycles of these bounded lengths. Select $k=\lfloor c' n\rfloor$ with $c'$ small enough that the total length $m$ is at most $n/2$. For ordered lists of cycles with specified lengths and total $m$, the number of descriptions is at most $C_R^k n^m$, counting vertex choices, directions and edge labels. A feasible description prescribes $m_A$ distinct images of $\pi_A$ and $m_B$ of $\pi_B$, with $m_A+m_B=m$, since each actual directed edge is used at most once. Its probability is $1/[(n)_{m_A}(n)_{m_B}]\le(2/n)^m$ in falling-factorial notation. Sum over lengths, absorb $2^m$ into $C_R^k$, and divide by $k!$ for the possible orderings of each collection. This gives the claimed estimate. Finally $Z/\mathbb E Z\le e^{C_L n}$ since each transfer entry lies between fixed strictly positive numbers and every graph has the same number of configurations. Hence the fraction of bad roots also tends to zero in probability under the tilted law.

A root with an arbitrarily large tree neighbourhood has a limiting law on its input and output spins independent of the particular finite graph. To see this, compare two such roots by the locality argument above. Each physical spin belongs to the two factors joined by its permutation edge. A path of $k$ physical bonds starting in the root factor uses factors within distance at most $k+1$. Thus a tree neighbourhood of radius $R+2$ determines the weighted radius-$R$ spin neighbourhoods at all root variables. Their joint laws are Cauchy as $R$ increases. Denote the common limit by $\nu_*$. The conditional expectation of the empirical type given the permutations therefore converges in probability to $\nu_*$.

**Concentration over spins.** Given any permutations, let $U_i$ be the indicator that a specified subset of variables at factor $i$ is plus. For disjoint sets of variables at two factors, the same successive pinning argument shows
$$
 0\le\operatorname{Cov}(U_i,U_j)\le
 \sum_{a\in\operatorname{supp} U_i,\ b\in\operatorname{supp} U_j} C_{ab}.
$$
Indeed write the joint event as the first event times the conditional probability of the second, then telescope the second event's conditional product. Previously fixed plus spins only decrease the covariance bounds. The lower bound follows by positive association. Only $O(n)$ ordered pairs of factors share any physical variable, each contributing at most one. Every spin occurs at most twice in the list of supports. Thus by (7) the variance of $n^{-1}\sum_i U_i$ is $O_{L,h}(1/n)$ uniformly in the permutations. Inclusion-exclusion for the finitely many patterns gives the asserted convergence in probability of $\widehat\nu_n$. This completes the selection of a maximizing law.

## 4. Cost of crossing bonds

The input row law $r$ of $\nu_*$ is a limit of marginals of actual ferromagnets at tree-like roots. Put $b=(1+e^{2(6K+h)})^{-1}$. Given any assignment of any other spins, either value of one spin has conditional probability at least $b$ by the incident coupling bound and averaging. This property passes to the limit. Given any pins on other input sites, a nearest-neighbour pair in this row has conditional probabilities $p_{ab}$ satisfying
$$
 p_{++}p_{--}\ge e^{2K}p_{+-}p_{-+}.
$$
Indeed remove its direct input bond of strength $K/2$. The two spins are positively associated by FKG even under the pins, and restoring the bond multiplies the odds ratio by $e^{2K}$. This also passes to the limit, since the conditioning events have strictly positive probability.

Consequently the determinant of each conditional pair table is at least $(e^{2K}-1)b^4$, using $p_{+-},p_{-+}\ge b^2$. The total variation distance to the product of its two marginals equals twice the determinant. Pinsker's inequality in natural units gives conditional mutual information at least $a=8(e^{2K}-1)^2 b^8$. Order the sites of $A$ and use the chain rule for $I_r(s_A;s_B)$. At every matched site retain just its partner in $B$ by data processing, conditioning on the preceding sites of $A$. Each of these $m$ contributions is at least $a$. Together (3) and (5) give (1) for $h>0$. At fixed $L$ the transfer entries, its Perron value and its maximum product quotient are continuous in $h$. Take $h\downarrow0$ in (1). Spin reversal covers negative fields.

## 5. Arbitrary orderings of a chain

Group the ordered sites into $g=\lceil N/w^2\rceil$ consecutive groups of at most $w^2$ sites, for integer $1\le w\le L/2$. A set of $m\le w^2$ sites has at least $2\sqrt m$ edges to its complement. If it contains no complete row or column, count two edges per occupied row and column. The product of their counts is at least $m$. If there is a full row, every column is occupied and at most $L/4$ columns are full, giving at least $2(3L/4)\ge2\sqrt m$ vertical edges. The other case follows by rotation.

Since $\sqrt m\ge m/w$, adding these bounds and dividing by two gives at least $N/w$ edges between groups. A uniformly random bipartition of the groups cuts half of these in expectation. For a partition attaining that average or more, greedy selection gives a crossing matching of size at least $N/(14w)$, since each selected edge eliminates at most seven edges including itself. The number of chain links cut is at most $g\le 2N/w^2$, even allowing a closing link. Expanding the corresponding virtual indices bounds $M$ by $D^g$. Equation (1) now yields
$$
 p_{\rm cyl}-p_x\ge \frac{a}{14w}-\frac{2\log D}{w^2}.
$$
Choose $w=\lceil1+56(\log D)/a\rceil$ and take $L\ge2w$ to prove (2).

## References and scope

1. R. B. Griffiths, C. A. Hurst and S. Sherman, [Concavity of magnetization of an Ising ferromagnet in a positive external field](https://doi.org/10.1063/1.1665211), J. Math. Phys. 11 (1970), 790–795, for covariance monotonicity under nonnegative fields.
2. P. O. Vontobel, [Counting in graph covers: a combinatorial characterization of the Bethe entropy function](https://arxiv.org/abs/1012.0065), for the context of the counting identity (6).

The large permutation graph has an auxiliary size $n$ sent to infinity at fixed $L$. Neither the counting argument nor the locality argument interchanges this limit with $L\to\infty$. The lower bound concerns only the stated one-dimensional variational representation. It does not apply to all algorithms for a scalar partition function.
