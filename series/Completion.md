# Completing two high-temperature orders from the zero-field end

Use $v=\tanh K$, $u=\tanh h$, and $y=1-u^2$. The field-polynomial expansion reads

$$
 p=\log(2\cosh h)+3\log\cosh K+\sum_{r\ge1}v^r B_r(y),
 \qquad \deg B_r\le r .
$$

Indeed, each high-temperature edge set with $r$ edges has at most $2r$ odd-degree vertices. Each odd vertex contributes $u$. The number of odd vertices is even, and this degree bound survives products in the formal logarithm. At $u=1$ the sum over sets reduces to $(1+v)^{|E|}$, giving $B_r(0)=3(-1)^{r-1}/r$.

Write $a_{k,r}=[v^ry^k](m/\tanh h)$ as in [thermal.py](thermal.py). Since $\partial_h y=-2uy$,

$$
 B_r(y)=\frac{3(-1)^{r-1}}r-\frac12\sum_{k=1}^r\frac{a_{k,r}}{k}y^k.
$$

The first $N$ high-field polynomials give the entire strip $k\le N$ for any requested $r$. In fact $y=4z/(1+z)^2$ has a nonzero linear coefficient in $z=e^{-2h}$. The change of variable is triangular and invertible. Consequently these data give the first $N+1$ Taylor coefficients of every $B_r$ at $y=0$, including the constant fixed above.

## How much zero-field information is enough?

For $r>N$, two candidate polynomials agreeing on the strip differ by a multiple of $y^{N+1}$. Requiring agreement on pressure and all even field derivatives up to order $2s-2$ at $h=0$ adds a factor $(1-y)^s$ since $1-y=\tanh^2 h=h^2+O(h^4)$. Thus the residual ambiguity is exactly

$$
 \Delta B_r(y)=y^{N+1}(1-y)^s Q(y),\qquad \deg Q\le r-N-1-s .
$$

This is an algebraic statement about information in the specified data. We do not claim that every such polynomial is realized by a different physical model. The completion is unique for $r\le N+s$. No assumption on critical exponents or continuation across the critical point enters.

For $N=23$ and $s=2$, put $f_r=B_r(1)$ and $\chi_r=[v^r]\partial_h^2p(K,0)$. Use the published zero-field values

| $r$ | $f_r$ | $\chi_r$ |
|---:|---:|---:|
| 24 | 266958797382 | 18554916271112254 |
| 25 | 0 | 85923704942057238 |

The free energy is from [Arisue and Fujiwara, Table I](https://arxiv.org/pdf/hep-lat/0209002#page=3). Odd terms vanish on the bipartite lattice by sublattice spin reversal. The susceptibility is from [Campostrini, Pelissetto, Rossi and Vicari, p. 7](https://arxiv.org/pdf/cond-mat/0201180#page=7). The independent-spin contribution to susceptibility is one at $r=0$.

For $r>0$ the known end data respectively fix $\sum_{k=1}^r a_{k,r}/k$ and $\sum_{k=1}^r a_{k,r}$. Subtract the terms $k\le23$ to obtain residuals $c$ and $d$. At $r=24$ the two inputs independently give $24c=d$. At $r=25$ solve $a_{24,25}=24(25c-d)$ and $a_{25,25}=d-a_{24,25}$. The [exact calculation](complete.py) gives

| $k$ | $r$ | $a_{k,r}$ |
|---:|---:|---:|
| 24 | 24 | 94226357166519971329833973404 |
| 24 | 25 | −18046371823320292038682201047744 |
| 25 | 25 | 1733924313924232409539562917896 |

With only 23 magnetic orders this recovers the field dependence through $v^{25}$. It uses $\chi_{25}$, while $\chi_{24}$ can be reserved for comparison. The [separate calculation of 25 magnetic orders](README.md) later reproduced this triangle exactly without using either external susceptibility.

The fourth derivative $\chi_4=\partial_h^4 p(K,0)$ provides a separate check. For the entire available range $0\le r\le23$, rewriting the result in $K$ instead of $v$ reproduces all 24 coefficients of [Butera and Comi, Section X, spin 1/2](https://arxiv.org/pdf/hep-lat/0204007#page=31). This comparison can be made in rational arithmetic using $v'=1-v^2$, $v(0)=0$. The two following terms in the **$v$ expansion** are
$$
 [v^{24}]\chi_4=-142568763293164634444,\qquad
 [v^{25}]\chi_4=-742802541542287694832 .
$$
These follow by multiplying the column for $-\chi_4/2$ in [thermal.csv](thermal.csv) by $-2$. The extension does not use any fourth-derivative values as inputs.

With the original 23 orders, even if both zero-field inputs are supplied at order 26, one number remains undetermined. The term $\lambda y^{24}(1-y)^2$ changes the fourth field derivative by $24\lambda$ and the coefficient of $u^{52}$ by $\lambda$. Either additional coefficient fixes the entire column. Increasing the order of the ordinary susceptibility alone does not resolve this ambiguity.

## The full thermal expansion through order 27

Use the [25-order magnetic table](order25.csv), now $N=25$. At order 26 the pressure alone determines $a_{26,26}$. With $f_{26}=4437596650548$ from [Arisue and Fujiwara, Table I](https://arxiv.org/pdf/hep-lat/0209002#page=3), the inferred $[v^{26}]\chi$ is **397637244058624494**. This agrees exactly with the separate [OEIS A002913 table](https://oeis.org/A002913/b002913.txt), which attributes the higher terms to Fujiwara and Arisue's slides. At order 27 take $f_{27}=0$ by bipartiteness and **use** $\chi_{27}=1839992653230056950$ from that table. The last two entries in the following table therefore depend on that transcription.

| $k$ | $r$ | $a_{k,r}$ |
|---:|---:|---:|
| 26 | 26 | 31961020788616126132824678445368 |
| 26 | 27 | −6643697401379390269471921514716608 |
| 27 | 27 | 590050684962828392081070227740896 |

The full [integer table](thermal.csv) specifies $m/\tanh h$ through $v^{27}$ at arbitrary field. Recover $B_r$ by $B_r(y)=3(-1)^{r-1}/r-\sum_{k=1}^r a_{k,r}y^k/(2k)$ for $r>0$. In particular
$$
 [v^{26}]\chi_4=-3852077758645353228732,\qquad
 [v^{27}]\chi_4=-19889927636234900242832 .
$$
Neither fourth derivative was supplied. At order 28 a single coefficient multiplying $y^{26}(1-y)^2$ remains free even given $f_{28}$ and $\chi_{28}$. This describes a limitation of those data, not a singularity of the model.

## Matching coefficients as an independent comparison

In the graph expansion, the coefficient at $v^r u^{2r}$ before taking the logarithm retains precisely the $r$-edge matchings. Extracting this leading part commutes with the logarithm because the number of odd vertices is subadditively bounded by twice the edge count, with equality in a product only when every factor attains equality. This is the classical connection between Ising magnetization and hard dimers discussed by [Butera and Pernici, Section II](https://arxiv.org/pdf/1206.0872#page=4).

Let $w$ be the dimer activity and $D(w)$ the per-site log partition function of matchings. The dimer density series $wD'(w)=\sum d_nw^n$ has

$$
 d_n=n [u^{2n}] B_n(1-u^2)=(-1)^{n+1}a_{n,n}/2 .
$$

All 24 density coefficients in the simple cubic column of [Table I](https://arxiv.org/pdf/1206.0872#page=4) agree with [dimers.csv](dimers.csv). The next output is

$$
 d_{25}=866962156962116204769781458948 .
$$

For a further consequence write $x=2wD'(w)=6w\phi(w)$ for the fraction of sites covered by dimers. Following [Butera, Federbush and Pernici, Eq. (38)](https://arxiv.org/pdf/1305.7028#page=13), expand the entropy per site

$$
 D(w)-\frac{x}{2}\log w
 =\frac{x}{2}\log(6/x)-(1-x)\log(1-x)-\frac x2+
 \sum_{n\ge2}\frac{C_n x^n}{2\cdot6^{n-1}n(n-1)} .
$$

Its derivative is $-\tfrac12\log w$. Subtracting the derivative of the first three terms leaves $\tfrac12\log\phi(w(x))-\log(1-x)$. Lagrange inversion of $w=x/(6\phi(w))$ therefore gives

$$
 C_n=2\cdot6^{n-1}-[w^{n-1}]\phi(w)^{-(n-1)} .
$$

The last three coefficients are $C_{25}=239546119516812481$, $C_{26}=1411996140762761321$ and $C_{27}=8328698522862556801$. This is a finite-order observation. We make no priority claim or inference about all orders. Run `python complete.py` with both the [23-order input](order23.csv) and [25-order input](order25.csv) alongside [thermal.py](thermal.py) in the same directory.
