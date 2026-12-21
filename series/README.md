# The local density transform and the cuboid cutoff

The program computes **infinite-volume** high-field coefficients of the nearest-neighbour Ising ferromagnet on the simple cubic lattice. No value of a critical parameter is used. Setting $v=e^{4K}$ and $u=e^{-2h-12K}$, the pressure in dimensionless units has expansion

$$
p(K,h)=3K+h-\sum_{m\ge1}\frac{u^m}{m}\sum_j c_{mj}v^j.
$$

Each CSV row is $m,j,c_{mj}$ in that order. Missing entries vanish. Equivalently the $m$th cosine moment of the Lee–Yang measure on the fugacity circle is $v^{-3m}\sum_j c_{mj}v^j$. These are identities of coefficients. The expansion is used inside the open fugacity disk.

## Run

In this directory, with Python 3.10+ and a GNU C++17 compiler, run

    python generate.py 23 4

The first number is the maximum order, the second the worker count. The order 23 calculation yields 477 nonzero integer coefficients. The largest two transfer arrays together occupy 192 MiB per worker. One run took 97 seconds on four workers. Independent runs to orders 21 and 19 gave the same first 391 and 315 entries. The independent rooted deletion recursion agrees on all 187 entries through order 15. For shorter runs choose any target from 2 through 23.

## Why a smaller cuboid suffices

With $S$ the set of reversed spins and $e(S)$ the number of nearest-neighbour edges within $S$, a finite graph $B$ has reduced partition polynomial

$$
P_B(\boldsymbol u)=\sum_{S\subseteq B} v^{e(S)}\prod_{i\in S}u_i.
$$

Here an open cuboid is surrounded by plus spins in the original Ising system. The interaction with that exterior is included in the factor $e^{-12K}$ of the activity.

A direct logarithm of $P_B$ retains every connected support. Instead fix the one-site mean occupation at **each site** to $\rho_i$. Write $s_i=\rho_i/(1-\rho_i)$ and $u_i=s_i f_i$. The units $f_i=1+O(\|\boldsymbol\rho\|)$ solve

$$
 f_i=(1-\rho_i)\frac{P_B}{\partial_{u_i}P_B}.
$$

This is the marginal equation $u_i\partial_{u_i}\log P_B=\rho_i$. Substitution is contracting in formal degree since all arguments of $P_B$ acquire a factor $s_i$. At the solution the excess entropy is

$$
 E_B=\log P_B(\boldsymbol s\boldsymbol f)
   -\sum_i\rho_i\log f_i +\sum_i\log(1-\rho_i).
$$

Equivalently, $E_B$ maximizes the Shannon entropy in nats plus $(\log v)\mathbb E e(S)$ at prescribed marginals, minus the entropy of the independent Bernoulli law with the same marginals. The variational formula follows from nonnegativity of relative entropy against the Gibbs law with the fitted activities. The local inverse is analytic near zero by the implicit function theorem. Formal polynomial identities established at real $v>0$ then hold identically.

**Support cancellation.** Setting $\rho_i=0$ deletes site $i$. A term involving $m$ distinct sites has degree at least $m$ and is determined by their induced graph. For a disconnected graph the entropy is additive. For two induced subgraphs meeting only at a cut vertex, with no edges between their disjoint parts, the local marginals fix the entire Bernoulli law at the cut. The two constrained optimizers glue by conditional independence given that bit. This attains the upper bound from conditional entropy subadditivity. Subtracting the independent entropy removes the extra copy of the cut-bit entropy. Consequently $E_B$ is additive at a cut vertex as well. A term on its full support must therefore live on a single edge or a simple two-vertex-connected set of **distinct lattice sites**. This last distinction matters when labelled particles occupy repeated lattice sites in an ordinary virial expansion.

**Span.** A two-vertex-connected set of $m$ sites in a minimal $a\times b\times c$ box satisfies $2(a+b+c-3)\le m$. Start with a simple cycle, which traverses each coordinate span at least twice. As long as some sites remain, a remaining component has two distinct neighbours in the constructed subgraph, for otherwise the only neighbour would be a cut vertex. Join two such neighbours by a simple path through that component. If the path increases the sum of the three coordinate spans by $d$, it uses at least $2d+\|x-y\|_1\ge 2d+1$ steps, by counting excursions outside the old coordinate intervals and the displacement of the endpoints. It adds at least $2d$ new vertices. This proves the claim by induction. The single edge obeys the same bound.

**Cuboid inversion.** Set all the $\rho_i$ equal to $\rho$ after imposing the local constraints. For target degree $k$, it suffices to include boxes with $a+b+c\le s=\lfloor k/2\rfloor+3$. A fixed oriented support of spans $a,b,c$ occurs $(A-a+1)_+(B-b+1)_+(C-c+1)_+$ times in a box of dimensions $A,B,C$. Applying one second backward difference per dimension recovers its contribution at its minimal box. Summing the differences over all positive triples of total at most $s$ gives

$$
 E(\rho)=\sum_{i=0}^5(-1)^i{5\choose i}
 \sum_{a+b+c=s-i} E_{a,b,c}(\rho)\pmod{\rho^{k+1}} .
$$

The six weights follow from $(1-x)^6/(1-x)=(1-x)^5$. The inner sum counts ordered triples, using permutation multiplicities for the sorted boxes in the code.

At order 17 a direct activity cutoff needs $s=19$, with maximum sorted cross section $6\times6$. The density transform reduces it to $s=11$ and $3\times4$. At order 19 the corresponding areas are $7\times7$ and $4\times4$. At order 23, the corresponding maximum cross-sections are $8\times8$ for the ordinary rectangular cutoff and $4\times5$ after the density transform. These are state counts for this particular family of cuboid transfers. The gain need not be the same for other methods.

## Transfer and inversion

The inhomogeneous transform in each open box does not introduce a thermodynamic boundary approximation. Equivalently form the series on a large periodic cube of side greater than $2k$. Every connected support of at most $k$ sites lifts uniquely once an anchor is fixed, because a cycle of length at most $k$ cannot wind. Per-site coefficients thus equal the translation classes recovered by cuboid inversion. On the torus, equal marginals give equal activities by uniqueness of the formal inverse and translations. The derivative of the excess entropy per site is $E'=-\log f$ by stationarity. Hence $\rho=u(1-\rho)\exp(E'(\rho))$. Lagrange inversion gives

$$
 -\sum_j c_{mj}v^j=[u^m]\rho(u)
 =\frac1m[t^{m-1}](1-t)^m\exp(m E'(t)).
$$

### Recovering local activities from much smaller boxes

Write $r=\lfloor k/2\rfloor$. The fitted units through degree $r$ suffice. The excess entropy is stationary under changes of the fitted factors $f_i$ satisfying the marginal equations at their exact value. Its Hessian in these factors is $O(\rho)$ when all marginals equal $\rho$. Hence a change $O(\rho^{r+1})$ in the factors costs only $O(\rho^{2r+3})$ in the entropy. All higher coefficients of the fitted units may therefore be set to zero.

To compute these units, use the derivative **before** imposing equality of the marginals:
$$
-\log f_i=\partial_{\rho_i}E_B.
$$
A monomial of degree at most $r$ in this derivative arises from a monomial of degree at most $r+1$ in $E_B$, with $i$ among the sites of its support. Even when the derivative removes the last occurrence of $\rho_i$, retain $i$ as a marked site. The same span argument confines the entire marked support to boxes with
$$
a+b+c\le\lfloor(r+1)/2\rfloor+3.
$$
At order 23 this second cutoff is 9, so the largest cross-section requiring a full nonlinear fit is only $3\times3$. All large boxes require just one partition calculation each.

For each small cuboid fit the site factors and take their logarithms. From each rooted array subtract all translates of smaller rooted arrays already corrected, with all distinct axis orientations. Every marked support is then counted exactly in its minimal box. Conversely, sum these corrected arrays over all their placements into a large box to recover the log factors there. Axis permutations with equal lengths give identical arrays by symmetry. Exponentiate each recovered log factor through order $r$.

During the small-box fit, a local site transfer acts on the two entries $x_0,x_1$ differing in the previous layer's bit. If $d$ occupied neighbours lie earlier in the current layer, the outputs are $y_0=x_0+x_1$ and $y_1=u_i v^d(x_0+v x_1)$. One reverse sweep differentiates these maps to obtain every $\partial_{u_i} P_B$. Pass $j$ determines the next coefficient through degree $j$ by the formal marginal iteration above.

### Evaluating the large boxes by reflection

On layer $i$, a set $S$ of occupied sites contributes $L_i(S)=v^{e(S)}\prod_{s\in S}u_s$. Store $L_i(S)/\rho^{|S|}$ only to degree $k-|S|$. The vertical transfer is $V(S,T)=v^{|S\cap T|}$, a tensor product of two-by-two matrices. A half-box amplitude $x(S)$ includes the final layer weight. Reflection makes the two halves identical.

* For odd depth $2m+1$, transfer $m$ complete layers, then sum $L_{m+1}(T)(Vx)(T)^2$ over the middle layer. A single-layer box uses the direct sum of its layer weights.
* For even depth $2m$, compute $Y(U)=\sum_{S\supseteq U}x(S)$ by subset summation. Since $v^{|S\cap T|}=\sum_{U\subseteq S\cap T}(v-1)^{|U|}$, the full contraction is $\sum_U(v-1)^{|U|}Y(U)^2$. Each term starts in degree at least $2|U|$.

This requires just two arrays of $2^{ab}$ series for a large sorted box. The fitted log factors have been truncated but retain exact reflection symmetry.

## Exact integer recovery

The finite logarithmic derivative $uP'_B/P_B$ has integer coefficients in $u,v$ since the denominator has constant term 1. Applying the ordinary connected-support cuboid identity proves bulk integrality. For a set of $m$ sites, counting occupied lines in each coordinate projection and using the discrete Loomis–Whitney inequality gives $e(S)\le 3m-3m^{2/3}$. This degree bound survives products at fixed total order, since $\sum_i m_i^{2/3}\ge(\sum_i m_i)^{2/3}$. This explains the number of interpolation points in the program.

For a sharper coefficient bound use the independent site deletion formula. The occupation odds $R$ at a root with $b$ previously shifted neighbours obey
$$
R=u v^b\prod_j\frac{1+vR_j}{1+R_j}.
$$
Delete the root and multiply its surviving neighbours' activities by $v$ one after another. For each step, $R_j$ is the corresponding neighbour's odds before that multiplication. The occupation $U=R/(1+R)$ has an absolute coefficient majorant obtained by bounding every $v^b$ by 1 in coefficient norm and each $v-1$ by 2. At $u=1/32$, a non-root site has at most five children, since at least its parent was deleted. If their majorants are at most $1/10$, the odds majorant is at most $t=1.2^5/32$, and $U$ is bounded by $t/(1-t)<1/10$. The bound holds inductively from leaves. At the root use six children and $1.2^6/32$, still giving $U<1/4$. Thus $\sum_j|c_{mj}| < 32^m/4$.

Interpolation is done separately at primes larger than all orders and degrees. Their product exceeds $32^k/2$, sufficient to reconstruct each signed integer uniquely. Four primes suffice through order 23. The 29-bit moduli keep sums of up to 24 unreduced products below $2^{64}$.

## Independent check at zero field

Run **python zero_field.py** to regroup the coefficients by $n=3m-j$, with $y=e^{-4K}$. The three series in [Guttmann and Enting, equations (9)–(11) and Table 2](https://arxiv.org/pdf/hep-lat/9212032#page=21) follow from

$$
\Lambda_0=\exp\!\left(-\sum_{m,j} c_{mj} y^{3m-j}/m\right),\qquad
M=1+2\sum_{m,j} c_{mj} y^{3m-j},\qquad
\chi=-\sum_{m,j} m c_{mj} y^{3m-j}.
$$

These formal low-temperature identities use plus boundary conditions. Their $\chi$ is one quarter of $\partial_h^2p$ here. Each series agrees with Table 2 through $y^{25}$ inclusive. At that order the coefficients are $6691611633$, $-144655483440$, and $736260986208$.

Completeness follows from a projection bound. Every product in the logarithm at total order $m$ can be represented by $m$ distinct sites by translating the sets in different factors far apart. Then $n=3m-j$ is half their edge boundary, at least the sum of the three coordinate projection sizes. Keeping any $s\le m$ sites cannot increase that sum. Let $a$ be one projection size of these $s$ sites. Slicing perpendicular to the projection direction gives at most $a$ sites per slice. A slice of $q$ sites contributes at least $\lceil 2\sqrt q\rceil$ to the other two projections. With $F_a(0)=0$ set
$$
F_a(t)=\min_{1\le q\le\min(a,t)}\{F_a(t-q)+\lceil 2\sqrt q\rceil\}.
$$
Then $n\ge\min_{1\le a\le s}(a+F_a(s))$. For $s=24,25$ this gives 26 and 27 respectively. Thus no missing order can contribute through $y^{25}$, and at $y^{26}$ only the single unknown $c_{24,46}$ can enter.

One additional comparison uses that last fact. At order $y^{26}$ the unknown terms in $(\Lambda_0,M,\chi)$ are proportional to $(1,-48,576)$. Hence the two combinations $M+48\Lambda_0$ and $\chi-576\Lambda_0$ are known there even though the three series separately are incomplete. They equal $-553989882648$ and $9922378979532$, matching Table 2. Both combinations use $c_{23,43}=-3864$ from the final computed order.

## From integer coefficients to the transition

Run `python phase.py` to reproduce [phase.csv](phase.csv). Each $n$ uses exactly the rows through $j=n-1$. The [derivation](../theory/Phase.md) relates the resulting polynomial to susceptibility and spontaneous magnetization. The bracket columns refer to one root of a finite polynomial in $X=e^{-4K}$. They do not bracket the physical critical coupling.

## Related methods

* [Guttmann and Enting, *Series studies of the Potts model. I. The simple cubic Ising model*](https://arxiv.org/pdf/hep-lat/9212032), equations (2)–(6), give the cuboid weights and the site transfer.
* [Jansen, Kuna and Tsagkarogiannis, *Virial inversion and density functionals*](https://arxiv.org/pdf/1906.02322), Section 3, treat density functionals and irreducible particle graphs. The binary gluing argument above operates directly on occupied site supports.
* [Butera and Pernici, *Ising low-temperature polynomials and hard-sphere gases on cubic lattices of general dimension*](https://arxiv.org/pdf/1510.06172), introduction and Appendix A1, report 15 known simple-cubic polynomials in 2015 and discuss dimensional dependence via irreducible graphs. With $v=0$ the reduced model is the nearest-neighbour exclusion gas. Their pressure coefficients at orders 14 and 15, multiplied by $-14$ and $-15$, give $35627835032706$ and $-445909846722299$, respectively. Both match the tables here. This computation makes no claim about the highest existing order.


## Independent rooted recursion

The second algorithm uses occupation odds after one vertex deletion, as described in [Pressure.md](../theory/Pressure.md). It works on local neighbourhoods and uses no box interpolation. Rebuild the first 15 orders for comparison as follows.

```sh
g++ -std=c++17 -O3 series.cpp -o series
./series 15 > order15.csv
head -n 188 order23.csv | cmp - order15.csv
```

Both methods give the same 187 nonzero coefficients. The full order-23 table is the input to the pressure calculation.
