# From the same high-field data to the thermal singularity

The [polynomial crossing](../theory/Phase.md) at $n=24$ gives $0.15719137$. Does the input lack information about the transition? Changing variables first recovers **every** high-temperature susceptibility coefficient through order 23. The corresponding thermal estimates are close to $0.22165$, and they also display a systematic bias. The algebraic conversion is exact. The extrapolations have no rigorous finite-order error bound.

## 1. A triangular change of variables

Set $v=\tanh K$, $u=\tanh h$, $y=1-u^2$ and $X=e^{-4K}$. Let $\nu_K$ denote the [bulk Lee–Yang angle distribution](../theory/Pressure.md), with cosine moments $c_j(K)=\sum_l C_{jl}X^{3j-l}$ from the [integer table](order23.csv). Its field formula gives, at $h>0$,

$$
 \frac{m(K,h)}{\tanh h}=\int\frac{d\nu_K(\theta)}{1-y\cos^2(\theta/2)}
 =\sum_{k\ge0} A_k(v)y^k,\qquad
 A_k=4^{-k}\left[\binom{2k}k+2\sum_{j=1}^k \binom{2k}{k-j}c_j\right].
$$

The expansion follows by a geometric sum at $y<1$ and the Fourier expansion of $\cos^{2k}(\theta/2)$. Each $A_k$ is a nonnegative function for real ferromagnetic couplings. Its individual Taylor coefficients can have either sign.

**Triangularity.** With $a_{k,r}=[v^r]A_k$, one has $a_{k,r}=0$ for $r<k$, and all $a_{k,r}$ are integers. On a periodic lattice the usual bond expansion gives

$$
 \frac{\langle\sigma_o\rangle}{u}
 =\frac{\sum_{E'}v^{|E'|}u^{|\partial E'\triangle\{o\}|-1}}
        {\sum_{E'}v^{|E'|}u^{|\partial E'|}}.
$$

The sums run over edge subsets and $\partial E'$ consists of odd-degree sites. In both numerator and denominator each power of $u$ is even, nonnegative and at most $2|E'|$. Hence the coefficient of $v^r$ is an integer polynomial in $y$ of degree at most $r$. Formal division preserves these properties since the denominator starts at 1. For each fixed order the bulk coefficients stabilize. Indeed separate the edge variables before division. Any edge support disconnected from the marked site cancels out of the ratio, so the surviving supports lie within distance $r$ of $o$. They lift to the lattice on large tori. Taking $[y^k]$ before $[v^r]$ on each torus gives the angle formula above, where any fixed number of moments also stabilizes. No continuation of a truncated field series to $h=0$ is needed.

The pressure follows by integrating in $y$,

$$
 p(K,h)=3K+\log(2\cosh h)-\frac12\sum_{k\ge1}\frac{A_k(v)}{k}y^k.
$$

In particular, with $\chi=\partial_h^2p(K,0)$ and $\chi_4=\partial_h^4p(K,0)$, the high-temperature coefficients are

$$
 [v^r]\chi=\sum_{k=0}^r a_{k,r},\qquad
 [v^r](-\chi_4/2)=\sum_{k=0}^r (1+3k)a_{k,r}.
$$

These are identities in the high-temperature expansion at $K=0$. The algorithm does not assume that evaluating a finite polynomial at $K_c$ computes the diverging susceptibility there. The response at order $r$ uses no moment beyond $c_r$. For example, writing $f=X^p$ yields $(1-v^2)f'=-4pf$, so an integer recurrence gives every needed coefficient before the finite cosine transform.

The reconstructed $\chi$ agrees term by term through $v^{23}$ with [Butera and Comi, p. 2](https://arxiv.org/pdf/hep-lat/0006009#page=2). The last coefficient is $4006394107568934$. For historical work on conversion between magnetic series see [Butera and Pernici, Section II](https://arxiv.org/pdf/1012.5004#page=3). The direct 25-order magnetic computation reproduces all entries through $v^{25}$ of the [earlier reconstruction](Completion.md) that supplemented 23 orders with zero-field data. In the default calculation only columns 26 and 27 require external coefficients.

## 2. Why the order of arithmetic matters

The column condition number $\sum_k|a_{k,r}|/|\sum_k a_{k,r}|$ is $1.65\times10^{15}$ at $r=23$ and $4.91\times10^{16}$ at $r=25$. To isolate the effect of rounding, convert **only** the completed integer terms to binary64 and add them with Python's math.fsum. This changes the order-23 coefficient by $+3.00\%$ and reverses the sign at order 25. The latter changes from $85923704942057238$ to approximately $-5.32\times10^{16}$. The [exact table](thermal.csv) includes both the integer sum and this experiment. Only the integer sum enters the estimates.

## 3. Numerical continuation and its failure modes

Use [thermal.py](thermal.py) to regenerate [all fits](thermal_fits.csv) with the following choices.

* For $F=\chi$ or $F=-\chi_4/2$, approximate $F'(v)/F(v)$ at order $q-1$ by $[i/(q-1-i)]$ Padé fractions, $i=\lfloor(q-1)/2\rfloor+j$, $-2\le j\le2$. For each record the first real pole in $(0,1)$ and its negative residue. The putative coupling is the inverse hyperbolic tangent of this pole. Report the median across available poles and the count. At a genuine leading law $F\sim C(v_c-v)^{-g}$ with a differentiable subleading expansion the predicted pole has negative residue $g$.
* Also record the first pole with negative residue at least 1 for $\chi$ or 2 for $-\chi_4/2$. This supplementary choice follows the observation of spurious poles. It uses the inequalities below and does not use a numerical $K_c$.
* For comparison, apply the Zinn-Justin modified ratio of [Butera and Comi, equations (7)–(9)](https://arxiv.org/pdf/hep-lat/0006009#page=3) in both $v$ and $K$. Repeatedly applying $(1-v^2)d/dv$ gives the exact $K$ derivatives at zero. In $K$ also extrapolate the two terms $q$ and $q-2$ linearly in $q^{-1-\theta}$ for the coupling and $q^{-\theta}$ for the exponent, using their external correction exponent $\theta=0.504$. This last calculation requires an additional scaling assumption. It implements the first extrapolation only.

### What the residue restriction uses

Write $G_{ab}=\langle\sigma_a\sigma_b\rangle$ and $U_4$ for the fourth cumulant at zero field. The [Lebowitz inequality](https://webspace.science.uu.nl/~ferna107/papers/root.pdf#page=252) gives $U_4\le0$. Differentiating $G_{ox}$ in the coupling of edge $ij$ gives $U_4(o,x,i,j)+G_{oi}G_{xj}+G_{oj}G_{xi}$. Sum over edges and $x$ to get $d\chi/dK\le6\chi^2$ in the high-temperature phase. Equivalently, integrate this bound in finite free boxes for the central susceptibility, using the bulk $\chi$ to bound all the positive pair sums, then take the box limit. For $K<K_c$ the bulk susceptibility is finite, and it tends to infinity as $K\uparrow K_c$ by [sharpness and divergence](https://arxiv.org/pdf/1502.03050#page=11), [critical continuity](https://arxiv.org/abs/1311.1937) and monotone convergence from free boxes. Integration gives $\chi\ge1/[6(K_c-K)]$. In the sum for $-\chi_4$ retain just $-U_4(o,o,i,j)=2G_{oi}G_{oj}$. Thus $-\chi_4/2\ge\chi^2$. Equivalently the second inequality follows from $-\chi_4/2=3\int t^{-2}d\mu_K-2\chi$ by Jensen and $\chi\ge1$, with $t=\sin^2(\theta/2)$.

Consequently a leading power at the actual transition must have exponent at least 1 or 2, respectively. A finite rational fit may divide one singularity between several poles or produce other poles with large residues. The restriction is a numerical model choice, not a guarantee of identifying the physical pole.

### Results

Use $0.221654626$ as a fixed [Monte Carlo reference](https://arxiv.org/pdf/1806.03558#page=10). The first three numerical columns below use no input critical exponents. The fourth uses $\theta$.

| $q$ | $\chi$, first pole | $\chi$, by residue | $\chi$, modified ratio in $K$ | $\chi$, extrapolated pair | $-\chi_4/2$, by residue |
|---:|---:|---:|---:|---:|---:|
| 17 | 0.180362124 | 0.221704956 | 0.221667824 | 0.221574512 | 0.221681526 |
| 19 | 0.221643040 | 0.221651153 | 0.221669567 | 0.221679137 | 0.221672504 |
| 21 | 0.221636624 | 0.221664265 | 0.221669067 | 0.221665993 | 0.221669513 |
| 23 | 0.221668096 | 0.221668096 | 0.221667703 | 0.221658401 | 0.221667353 |
| 24 | 0.221667504 | 0.221667504 | 0.221667295 | 0.221657200 | 0.221670026 |
| 25 | 0.177089149 | 0.221668027 | 0.221666428 | 0.221656884 | 0.221676051 |
| 26 | 0.221665708 | 0.221665708 | 0.221666020 | 0.221656054 | 0.221666517 |
| 27 | 0.221662534 | 0.221663603 | 0.221665304 | 0.221656139 | 0.221659284 |

At order 23 the median first poles of the two responses differ by only $7.43\times10^{-7}$, but both exceed the reference by more than $1.27\times10^{-5}$. They share the same coefficients and both are sensitive to corrections to scaling. Their agreement understates the error. At order 25 three of the five ordinary susceptibility fits encounter poles with tiny residues first. The residue restriction removes that catastrophic drift. Across orders 8 to 25 the largest absolute discrepancy of the susceptibility median falls from $0.04457$ to $0.0002642$. The modified ratio in $K$ is competitive without selecting poles. The extrapolated pair can improve the tail of the sequence, but degrades accuracy at low orders and performs much worse on the fourth response.

The estimates do not improve established high-temperature studies. [Butera and Comi](https://arxiv.org/pdf/hep-lat/0006009#page=4) reported $0.221654(1)$ from a more extensive extrapolation. The point of this comparison is to locate the information lost by compressing a field polynomial into a single crossing. The same coefficients give a much better finite estimate when read as a thermal expansion. Proving the continuation error, or finding an exact thermal singularity, remains open.

## Reproduction

Run `python thermal.py` from this directory. The default regenerates both CSVs including the [two completed columns](Completion.md). Run `python thermal.py --field-only` for the direct 25-order transform, or `python thermal.py order23.csv --field-only` for the original comparison. Each invocation replaces those two CSVs. The sample poles use 90-digit Padé coefficients, binary64 candidate locations and high-precision Newton refinement. Displayed decimals describe the numerical fits rather than confidence limits.
