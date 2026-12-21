# The local density transform and the cuboid cutoff

The program computes **infinite-volume** high-field coefficients of the nearest-neighbour Ising ferromagnet on the simple cubic lattice. No value of a critical parameter is used. Setting $v=e^{4K}$ and $u=e^{-2h-12K}$, the pressure in dimensionless units has expansion

$$
p(K,h)=3K+h-\sum_{m\ge1}\frac{u^m}{m}\sum_j c_{mj}v^j.
$$

Each CSV row is $m,j,c_{mj}$ in that order. Missing entries vanish. Equivalently the $m$th cosine moment of the Lee–Yang measure on the fugacity circle is $v^{-3m}\sum_j c_{mj}v^j$. These are identities of coefficients. The expansion is used inside the open fugacity disk.

## Run

In this directory, with Python 3.10+ and a GNU C++17 compiler, run

    python generate.py 25 4

The first number is the maximum order (2 to 25), the second the worker count. To compute the square lattice use the extra argument **square**. The cubic table through order 25 has 573 nonzero integers. Its first 477 entries reproduce the order-23 table. The independent rooted recursion gives the same 187 entries through order 15.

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
At orders 23 through 25 this second cutoff is 9, so the largest cross-section requiring a full nonlinear fit is only $3\times3$. All large boxes require just one partition calculation each.

For each small cuboid fit the site factors and take their logarithms. From each rooted array subtract all translates of smaller rooted arrays already corrected, with all distinct axis orientations. Every marked support is then counted exactly in its minimal box. Conversely, sum these corrected arrays over all their placements into a large box to recover the log factors there. Axis permutations with equal lengths give identical arrays by symmetry. Exponentiate each recovered log factor through order $r$.

During the small-box fit, a local site transfer acts on the two entries $x_0,x_1$ differing in the previous layer's bit. If $d$ occupied neighbours lie earlier in the current layer, the outputs are $y_0=x_0+x_1$ and $y_1=u_i v^d(x_0+v x_1)$. One reverse sweep differentiates these maps to obtain every $\partial_{u_i} P_B$. Pass $j$ determines the next coefficient through degree $j$ by the formal marginal iteration above.

### Evaluating the large boxes by reflection

On layer $i$, a set $S$ of occupied sites contributes $L_i(S)=v^{e(S)}\prod_{s\in S}u_s$. Store $L_i(S)/\rho^{|S|}$ only to degree $k-|S|$. The vertical transfer is $V(S,T)=v^{|S\cap T|}$, a tensor product of two-by-two matrices. A half-box amplitude $x(S)$ includes the final layer weight. Reflection makes the two halves identical.

* For odd depth $2m+1$, transfer $m$ complete layers, then sum $L_{m+1}(T)(Vx)(T)^2$ over the middle layer. A single-layer box uses the direct sum of its layer weights.
* For even depth $2m$, compute $Y(U)=\sum_{S\supseteq U}x(S)$ by subset summation. Since $v^{|S\cap T|}=\sum_{U\subseteq S\cap T}(v-1)^{|U|}$, the full contraction is $\sum_U(v-1)^{|U|}Y(U)^2$. Each term starts in degree at least $2|U|$.

These axis-aligned transfers use two arrays of $2^{ab}$ series. At order 25 the largest box is $5^3$ and a pair of these arrays would need 6.5 GiB per worker.

### Diagonal transfer through an inversion plane

For the largest odd-sum boxes ($5^3$, $4\times5\times6$, $3\times6\times6$), order the sites by increasing $x+y+z$ and break ties by decreasing $x$, then decreasing $y$. Coordinates start at zero. Every edge changes the coordinate sum by one. Process sites up to and including the central plane $x+y+z=(a+b+c-3)/2$, keeping just the spins with unprocessed neighbours.

For each new site, sum out any previous spins whose last unprocessed neighbour is this site. For a fixed assignment to the remaining spins let $b$ be the number of occupied neighbours among them. With $F(Y)$ the old amplitude for the occupied subset $Y$ of the spins being removed, the two outgoing amplitudes are
$$
 F_0=\sum_Y F(Y),\qquad F_1=u_i\sum_Y v^{b+|Y|}F(Y).
$$
Delay the activity $u_i=\rho f_i/(1-\rho)$ of every central site until the two halves are combined. Let $A(S)$ be the amplitude with central occupation $S$. The inversion $I(x,y,z)=(a-1-x,b-1-y,c-1-z)$ exchanges the halves, preserves the fitted activities and reverses the order on the central plane. There are no edges within this plane. The full contraction is
$$
 P_B=\sum_S A(S)A(IS)\prod_{i\in S}u_i.
$$
The reversal acts on locations, preserving spin values. Using $A(S)^2$ in place of this product would generally pair different boundary conditions. At any intermediate step, each occupied noncentral spin still retained costs one power of $\rho$ already, while each occupied central spin costs one power still to come. These two counts bound the stored degrees from below and above. The $5^3$ transfer has 19 spins on the center plane and at most 21 retained spins even between planes. One dense array at that peak uses $2^{21}\times 26\times 4$ bytes, or 208 MiB.

## Reducing the number of interaction samples

Write $C_m(v)=\sum_j c_{mj}v^j$. The finite logarithmic derivative $uP'_B/P_B$ has integer coefficients in $u,v$ since the denominator has constant term 1. Applying the ordinary connected-support cuboid identity proves bulk integrality.

**Degree from boundary.** Every product in the logarithm at total order $m$ can be represented by $m$ distinct sites by translating the sets in different factors far apart. Then $n=3m-j$ is half their edge boundary, the sum of the numbers of occupied runs on lines in the three coordinate directions. This dominates the sum of the three coordinate projection sizes. If $a$ is one projection size, perpendicular slices have at most $a$ sites. A slice of $q$ sites contributes at least $b(q)=\lceil2\sqrt q\rceil$ to the other two projections by the arithmetic-geometric mean inequality. With $F_a(0)=0$ set
$$
 F_a(t)=\min_{1\le q\le\min(a,t)}\{F_a(t-q)+b(q)\},\qquad
 B(t)=\min_{1\le a\le t}(a+F_a(t)).
$$
Then $\deg C_m\le D_m=3m-B(m)$. In two dimensions use $D_m=2m-b(m)$. In three dimensions $D_{24}=46$ and $D_{25}=48$.

**A zero at the independent-site point.** In dimension $d$, put $t=\tanh K$, $y=\operatorname{sech}^2 h$ and $A_m=[y^m](\partial_h p/\tanh h)$. Expanding an edge as $\cosh K(1+t\sigma_i\sigma_j)$ shows that the order-$r$ coefficient in the reduced partition function has degree at most $r$ in $y$. Each edge set has at most $2r$ odd-degree sites, in even number, each contributing $\tanh h$. The degree property survives taking the logarithm and applying $(\tanh h)^{-1}\partial_h=-2y\partial_y$. The independent part of the pressure contributes 1 to the ratio. Thus $A_m=O(t^m)$.

Writing $z=e^{-2h}$ gives $y=4z/(1+z)^2$ and $\partial_h p=1+2\sum_{j\ge1}z^j v^{-dj}C_j(v)$. In coefficient extraction, $dy/y=\tanh h\,dz/z$ cancels the denominator. Therefore
$$
 4^m A_m=\binom{2m}{m}+2\sum_{j=1}^m\binom{2m}{m-j}v^{-dj}C_j(v).
$$
Since $v-1=4t+O(t^2)$, the first $m$ Taylor coefficients at $v=1$ are determined by previous rows alone:
$$
 C_m(v)\equiv-\tfrac12\binom{2m}{m}v^{dm}
 -\sum_{j=1}^{m-1}\binom{2m}{m-j}v^{d(m-j)} C_j(v)
 \pmod{(v-1)^m}.
$$
Subtract the known terms and divide by $(v-1)^m$ before interpolating. Through order 24 this requires at most 23 other values. At order 25 the leading coefficient $c_{25,48}=-1300$ follows from counting compact sets below. Subtracting $-1300(v-1)^{48}$ leaves the same sample count. The full table uses the 23 interaction values $0,2,3,\ldots,23$ at each prime. No published high-temperature or low-temperature coefficients are inputs.

## Exact integer recovery

For a sharper coefficient bound use the independent site deletion formula. The occupation odds $R$ at a root with $b$ previously shifted neighbours obey
$$
R=u v^b\prod_j\frac{1+vR_j}{1+R_j}.
$$
Delete the root and multiply its surviving neighbours' activities by $v$ one after another. For each step, $R_j$ is the corresponding neighbour's odds before that multiplication. The occupation $U=R/(1+R)$ has an absolute coefficient majorant obtained by bounding every $v^b$ by 1 in coefficient norm and each $v-1$ by 2. Indeed $(1+vR_j)/(1+R_j)=1+(v-1)U_j$. A non-root site has at most $2d-1$ children since its parent has already been deleted. With nonnegative formal coefficients define
$$
 H_q(X)=\frac{u(1+2X)^q}{1-u(1+2X)^q},\qquad
 L=H_{2d-1}(L),\quad L_*=H_{2d}(L).
$$
Induction on deletion trees gives $\sum_j |c_{mj}|\le[u^m]L_*$. In dimension three the bound at order 25 is $445174630501691097359032678877041$. Four primes just below $2^{29}$ have product exceeding twice the maximum through order 25. Reconstruct the signed integers in the ordinary $v$ basis after interpolation and conversion modulo each prime. Up to 26 unreduced products fit in a 64-bit unsigned accumulator.

## Independent check at zero field

Run **python zero_field.py** to regroup the coefficients by $n=3m-j$, with $y=e^{-4K}$. The three series in [Guttmann and Enting, equations (9)–(11) and Table 2](https://arxiv.org/pdf/hep-lat/9212032#page=21) follow from

$$
\Lambda_0=\exp\!\left(-\sum_{m,j} c_{mj} y^{3m-j}/m\right),\qquad
M=1+2\sum_{m,j} c_{mj} y^{3m-j},\qquad
\chi=-\sum_{m,j} m c_{mj} y^{3m-j}.
$$

These formal low-temperature identities use plus boundary conditions. Their $\chi$ is one quarter of $\partial_h^2p$ here. The series can be completed through $y^{30}$. Since $B(30)=31$, selecting 30 sites excludes every term with $m\ge30$ at these orders. For $26\le m\le29$ the only splits satisfying $B(k)+B(m-k)\le30$ with $1\le k\le m/2$ have $k=1$ and $m=26,27,28$. All three split costs are exactly 30. Therefore through $n=29$ the missing terms come from single connected sets only, each contributing $-m$ per translation class to $c_{m,3m-n}$.

**Why the last coefficient of row 25 is known.** For a fixed projection size $a$, enumerate positive slice sizes $q_i\le a$ with $\sum q_i=25$ and $a+\sum_i b(q_i)\le27$. The only possible $a$ is 9, and there are three slices. Applying this along each axis puts a connected set inside a $3^3$ cube. It has to retain 48 of the 54 bonds. Removing two corners gives 28 choices, and removing a corner with an adjacent edge midpoint gives 24 more. No other pair removes just six bonds. This yields $-25(28+24)=-1300$.

**Counting connected sets.** In **zero_field.py**, choose an axis with smallest projection size $a\le10$. Enumerate sorted positive slice sizes $q_i\le a$ with sum $m$ and slack $s=30-a-\sum_i b(q_i)\ge0$. If the largest size $q$ occurs $f$ times, at least one of those slices has planar half-boundary at most $b(q)+\lfloor s/f\rfloor$. That bound also limits the sum of its numbers of occupied rows and columns. The full projection $P$ is connected, so we can grow the slice to $P$ one adjacent cell at a time. Each of the $a-q$ added cells increases the sum by at most one. Hence the bounding rectangle dimensions obey
$$
 w+h\le b(q)+\lfloor s/f\rfloor+a-q.
$$
Enumerate projection masks $P$ in these rectangles, all distinct orders of the slice sizes and submasks of the given sizes with union $P$. The half-boundary is the sum of the actual planar half-boundaries plus the count of occupied runs normal to the slices. Reject disconnected stacks and those with a smaller projection in another direction. To restore orientations count both rectangle orders for unequal sides and weight by $3/k$ if $k$ directions tie for smallest projection.

**Two components at order 30.** Decompose each finite spin set uniquely into connected components. Two such components can coexist if disjoint and nonadjacent. In $\log P_B$, a pair of distinct compatible components cancels between $P_B-1$ and $-(P_B-1)^2/2$. Each incompatible pair remains with coefficient $-1$. By the split bound above, only a singleton and a connected set of 25, 26 or 27 sites of half-boundary 27 enter. No further split is possible. The same slice bound as for 25 sites puts all three shapes in $3^3$. The 26-site sets omit one corner and the 27-site set is the full cube. Count incompatible singleton locations by taking occupied sites plus distinct external neighbours. For the full cube this gives $27+54=81$. Each removed corner becomes an external neighbour while losing three exterior neighbours, and an omitted edge midpoint loses two. Thus the numbers of incompatible pairs up to translations at total sizes 26, 27 and 28 are $28\cdot75+24\cdot76$, $8\cdot78$ and $81$, respectively. Add $m$ times these counts to the connected-set contribution.

| $m$ | $n=27$ | $n=28$ | $n=29$ | $n=30$ |
| --- | ---: | ---: | ---: | ---: |
| 26 | −208 | −312 | −106860 | −1731938 |
| 27 | −27 | 0 | −11016 | −225504 |
| 28 | 0 | 0 | −1512 | −23100 |
| 29 | 0 | 0 | 0 | −2088 |

Each entry denotes $c_{m,3m-n}$. These are partial high-field rows, complete for the low-temperature coefficients through order 30. The three series through order 26 agree with Guttmann and Enting. At order 27 the magnetization and susceptibility agree with [Bhanot et al., Table VI](https://arxiv.org/pdf/hep-lat/9303002#page=20), whose index counts individual broken bonds. The magnetization also agrees through order 30 with [Vohwinkel, Table 2](https://arxiv.org/pdf/hep-lat/9211052#page=6), which extends to 32.

## From integer coefficients to the transition

[Thermal conversion](Thermal.md) changes the expansion variable to $\tanh K$. [Zero-field completion](Completion.md) recovers the field dependence through thermal order 27. The [two additional magnetic orders](../theory/Crossing.md) also allow a comparison of predictions made at order 23.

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
head -n 188 order25.csv | cmp - order15.csv
```

Both methods give the same 187 nonzero coefficients.
