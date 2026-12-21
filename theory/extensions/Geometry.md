# From a tensor of cluster signs to all-terminal connectivity

**Scope.** The identities below hold on every finite ferromagnetic Ising graph with zero field and free boundary, including cubic boxes. They require no scaling hypothesis. They distinguish the geometric information retained by an FK configuration from what can be inferred from a marginal distribution on a few spins.

## A geometric observable

Write $K_e\ge 0$ for the dimensionless couplings. Draw a Fortuin–Kasteleyn (FK) bond configuration $\omega$ with weight proportional to
$$
2^{k(\omega)}\prod_{e\in\omega}(e^{2K_e}-1),
$$
where $k$ counts all components, including isolated vertices. Given $\omega$, attach an independent fair sign to each component. Summing the joint weight over the bonds gives the Ising law, since each equal-spin edge contributes $1+(e^{2K_e}-1)=e^{2K_e}$ and each unequal-spin edge contributes one. This is the Edwards–Sokal coupling [1].

Fix a finite set of terminals with distinct planar positions. In three dimensions one can use a generic orthogonal projection. For each subset $T$, let $\Delta(T)$ be half the perimeter of its convex hull, equal to length for a segment and zero for zero or one point. The tensor of conditional probabilities on $T$ is
$$
Y_{\omega,T}=\bigotimes_{C:C\cap T\ne\varnothing}
  \frac12\left(e_+^{\otimes(C\cap T)}+e_-^{\otimes(C\cap T)}\right).
$$
Each factor shares one independent bit. Define
$$
W_\omega(T)=\sum_C\Delta(C\cap T),\qquad F(T)=\mathbb E_\omega W_\omega(T).
$$

For the line $\ell=\{x:x\cdot u_\theta=s\}$, $u_\theta=(\cos\theta,\sin\theta)$, use $d\mu(\ell)=\tfrac12\,d\theta\,ds$ with $0\le\theta<\pi$. A cut separates the indices into two groups. Write $r_\ell$ for the rank of the resulting matrix. Then
$$
W_\omega(T)=\int\log_2 r_\ell(Y_{\omega,T})\,d\mu(\ell).
$$
Indeed, each cluster meeting both sides contributes a rank-two matrix and each other factor has rank one. The measure of cuts through a set $B$ is $\Delta(B)$. At fixed direction the offset interval has length equal to its projected width. Each edge of the convex polygon contributes its absolute projected length to the total variation around the boundary, twice that width. Integration gives the formula, also valid for a segment. Lines meeting a terminal form a null set.

## Exact inversion

For $|S|\ge2$ let $P_S$ be the probability that all its terminals belong to a single FK component, using paths in the full graph. Then
$$
\boxed{\displaystyle
P_S=\frac{\sum_{T\subseteq S}(-1)^{|T|} F(T)}{\Delta(S)}.}
$$

**Proof.** For a fixed $\omega$ sum the contribution of each cluster $C$ over $T\subseteq S$. If $C$ misses a terminal, toggling that terminal cancels the terms in pairs. For a cluster covering $S$, fix a line splitting $S$ into two nonempty parts $A,B$. The sum of signs for those $T$ hitting both parts is
$$
\left(\sum_{\varnothing\ne U\subseteq A}(-1)^{|U|}\right)
\left(\sum_{\varnothing\ne V\subseteq B}(-1)^{|V|}\right)=1.
$$
A line missing the hull gives zero. Integration and expectation give the result. In fact the signed sum recovers the connection indicator configuration by configuration. Averaging both numerator and denominator over planar projections preserves the equality.

For three terminals with distances $d_{ij}$ and spin pairs $G_{ij}$ this gives
$$
P_{123}=\frac{\sum_{i<j} d_{ij}G_{ij}-F(\{1,2,3\})}{\Delta(\{1,2,3\})}.
$$
For a fixed origin and a finite region $B$, put $V=|\mathcal C(0)\cap(B\setminus\{0\})|$. The same inversion supplies every coefficient of
$$
\mathbb E(1+z)^V
=\sum_{T\subseteq B\setminus\{0\}} z^{|T|}P_{T\cup\{0\}},
\qquad P_{\{0\}}=1 .
$$
This is an exact finite identity. Computing all subset averages may cost exponentially many terms.

## Which further data enter the pressure?

For arbitrary dimensionless fields $h_i$, summing the signs at fixed bonds gives
$$
\frac{Z(h)}{Z(0)}=\mathbb E_\omega \prod_C\cosh\!\left(\sum_{i\in C}h_i\right).
$$
The pair values $D_{ij}=W_\omega(\{i,j\})/d_{ij}$ are connection indicators, so their **joint law** determines the random partition. Products over different clusters make this distinction important. For four distinct sites the zero-field connected spin function satisfies
$$
U_4=\sum_{ij\mid kl}\operatorname{Cov}(D_{ij},D_{kl})-2P_{1234}.
$$
Indeed, a conditional four-spin product averages to one precisely when each component has an even number of marks. The three pairings count a two-pair partition once and a single four-mark component three times. Subtracting twice the latter event and then the disconnected spin products gives the identity. The inversion computes the last term from $F$. The first term calls for simultaneous pair data.

## Why the order of averaging matters

Observe only three outer spins. On a three-leaf star take $\tanh J=\sqrt{2/3}$ on each edge. On a triangle take $u=\tanh K=1/2$. The pair correlations are $2/3$ in both cases, by the tree path formula and $(u+u^2)/(1+u^3)$ respectively. Spin reversal and the binary Fourier expansion determine the entire terminal law as
$$
\Pr(\sigma=s)=\tfrac18\left(1+\tfrac23\sum_{i<j}s_i s_j\right).
$$
The star bonds are independent with opening probability $\tanh J$, so $P_{123}=(2/3)^{3/2}$. For the triangle set $v=e^{2K}-1=2$. The FK weights for zero through three open edges, divided by two, are $4,6v,3v^2,v^3$. Thus $P_{123}=(3v^2+v^3)/(4+6v+3v^2+v^3)=5/9$. Identical three-spin marginals give different $F$. The example concerns finite graphs with hidden couplings. It makes no assertion of ambiguity for a specified full cubic Hamiltonian.

One can also extract $P_S$ by a single Fourier average. For $S=\{x_1,\ldots,x_k\}$ assign each cluster an independent uniform $M$th root of unity with $M\ge k$, writing $\xi_x$ for the label at $x$. Then
$$
\mathbb E\left[\left(\prod_{i<k}\xi_{x_i}\right)\xi_{x_k}^{-(k-1)}\right]=P_S.
$$
Any cluster meeting $S$ and missing $x_k$ receives an exponent between one and $k-1$ and averages to zero. The connected case contributes one. Taking $M=2^{\lceil\log_2 k\rceil}$ uses that many colours built from $\lceil\log_2 k\rceil$ independent sign assignments **on the same bonds**. The bond law retains cluster weight two. Given explicit clusters, counting connections directly avoids the extra variance.

## Which part uses tensor geometry?

The cut identity, inversion and examples above are elementary. They identify $W$ with a quantity to which a stronger tensor result applies. Fix $Y=Y_{\omega,S}$ and a nonzero output $X$ with Frobenius cosine $\gamma=|\langle X,Y\rangle|/(\|X\|_F\|Y\|_F)>0$.

For one network with wire dimensions $d_e$ and Euclidean lengths $l_e$, each cut bounds the output rank by the product of crossing dimensions. The nonzero singular values of the cut of $Y$ are equal. Projecting onto the column space of the cut of $X$ therefore gives $\gamma^2\le r_\ell(X)/r_\ell(Y)$. Integration over cuts meeting the hull yields
$$
\sum_e l_e\log_2 d_e\ \ge\ W_\omega(S)-\Delta(S)\log_2(\gamma^{-2}).
$$

For a **sum of networks**, the largest rank contribution may come from different branches at different cuts. Applying the planar functional and shared-label results of [2,3] instead gives, for a sum of restrictions of wire products on the same terminals with branch costs $c_j=\sum_{e\in j}l_e\log_2 d_e$,
$$
\Delta(S)\log_2\sum_j 2^{c_j/\Delta(S)}
\ \ge\ W_\omega(S)-\Delta(S)\log_2(\gamma^{-2}).
$$
Indeed each compatible logarithmic spectral functional prices a shared bit on $B$ at $\Delta(B)$ and is monotone under local linear maps. The sum is a restriction of a direct sum, giving the upper bound on the left for every such functional. The shared-label correlation theorem gives the lower bound on their supremum. Factors supported on one terminal can be projected onto their unit vectors locally, which only increases the cosine. This last multi-branch application is conditional on the cited preprint results. It concerns a fixed bond realization. Neither inequality supplies the probabilities of those realizations at criticality.

## The parity index in the random-current calculation

Huang's [second manuscript version, page 14](https://hexagonmath.org/pdf/2612.02399v2) explicitly applies the affine-code perspective from Appendix A of OpenAI's arithmetic tensor geometry. The corresponding implementation is [parity.py](../../geometry/parity.py). At fixed labelled edge multiset, split the copies into left and right lists with binary incidence matrices $D_1,D_2$. For a colouring $x,y$ the condition for the first colour to have boundary $A$ is $D_1x+D_2y=A$ over the two-element field. The other boundary is determined by the total. The matrix indexed by these left and right colourings separates into disjoint all-one rectangles according to the common index $D_1x=A+D_2y$. Whenever the problem is feasible, the number of rectangles and the matrix rank equal
$$
 2^{\operatorname{rank}D_1+\operatorname{rank}D_2-\operatorname{rank}[D_1\ D_2]}.
$$
Each has $2^{\dim\ker D_1}$ rows and $2^{\dim\ker D_2}$ columns. For two connected subgraphs meeting on a full $L\times L$ plane and nowhere else, the images intersect in the even subsets of the plane. This gives exactly $L^2-1$ shared bits, however many repeated copies are used to make those connections. The included example has three layers with doubled vertical edges, a feasible pair of prescribed sources and no winding.

This calculation counts colourings at **fixed** total current. It excludes no isolated connectivity pattern beyond the specified parities. The weights of different currents and their connection events still have to be averaged. Its rank is distinct from the physical slab spectrum calculated in slab.py.

## Sources

1. R. G. Edwards and A. D. Sokal, [Generalization of the Fortuin–Kasteleyn–Swendsen–Wang representation and Monte Carlo algorithm](https://doi.org/10.1103/PhysRevD.38.2009), *Physical Review D* **38**, 2009 (1988). See also H. Duminil-Copin, [lectures on the random-cluster model](https://unige.ch/~duminil/publi/lectures%20on%20random%20cluster%20model.pdf), §1.5, Propositions 1.9–1.10 and the free-boundary paragraph.
2. OpenAI, [Euclidean geometry in the asymptotic spectrum of tensors](https://github.com/openai/math/tree/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026), November 2026 preprint, shared-index mean-width formula.
3. OpenAI, [Arithmetic tensor geometry](https://github.com/openai/math/tree/main/preprints/Arithmetic-tensor-geometry-December-11-2026), December 2026 preprint, Theorems 1.1 and 8.3, “Correlation with shared labels.”

