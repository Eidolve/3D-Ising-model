# A source bound from correlations on the punctured lattice

Use Hübner's [odd polynomial](https://hexagonmath.org/pdf/2612.04854v1) $F$ at
$$
 a=\tfrac12\log(P/U),\quad P=1703471429734,\quad U=2^{40},\quad M=12383483290.
$$
Write $C$ for the seven sites of $\ell^1$ radius at most one, $S$ for the 18 sites at radius two, and $S_C=\sum_{i\in C}\sigma_i$. Use the zero-field free state at $a$ and $g=\langle\sigma_0\sigma_e\rangle$ for a nearest neighbour $e$.

**Finite calculation.** For the specified polynomial we obtain
$$
 -\langle F S_C\rangle/M\le282100+1785838g. \tag{1}
$$
This calculation uses the odd polynomial as data. It can be carried out in integers independently of the comparison graphs of the odd proof.

**Conditional implication.** To pass to susceptibility we assume the odd result through [Hübner, Section 3.1, equation (3)](https://hexagonmath.org/pdf/2612.04854v1), including its arithmetic assumptions and $m(a)=0$. With $m_h$ the magnetization at field $h$, that result gives
$$
 M m_h\le h\langle-F S_C\rangle_h+O(h^2)\qquad(h\downarrow0).
$$
The zero-field state is then unique, so the local expectation tends to its free zero-field value. On each finite free box the central magnetization is bounded above by $m_h$ by Griffiths. Divide by $h$, take the derivative at zero in that box, then exhaust the lattice. Thus
$$
 \chi(a)\le -\langle F S_C\rangle/M\le282100+1785838g. \tag{2}
$$
This replaces the even calculation in equation (4) of the paper, whose intercept was $309560.670002439$. The independent hypothesis on the odd part remains necessary here.

## Why tracking pairs helps

Delete $C$ and its 36 incident edges. Let $x_A=\langle\sigma_A\rangle^\circ$ on the resulting graph, with $\sigma_A=\prod_{i\in A}\sigma_i$. Work first on centered free boxes of radius at least four and pass to the limit. Always $0\le x_A\le1$. There is more information in the punctured graph than separate signs of the moments.

For $i,j\in S$ at distance two with $i_k j_k\ge0$ in every coordinate, let $v$ be the componentwise choice of greater absolute value from $i$ and $j$. There is one unchanged coordinate. Take a unit step $u$ along it away from zero, choosing either sign if zero. The cycle
$$
 i,v,j,j+u,v+u,i+u,i
$$
survives deletion. On this six-cycle the correlation is $(t^2+t^4)/(1+t^6)$ for $t=\tanh a=(P-U)/(P+U)$, by the two complementary paths in the high-temperature expansion. This exceeds $\rho=97/2000$. By monotonicity and the second Griffiths inequality,
$$
 x_A\ge x_{\{i,j\}}\,x_{A\triangle\{i,j\}}\ge\rho\,x_{A\triangle\{i,j\}}. \tag{3}
$$
A negative coefficient multiplying $x_A$ can therefore cancel a positive coefficient on its neighbour. This comparison holds even if $A$ intersects the pair.

## Integer verification

Order the 25 sites by $\ell^1$ radius, then lexicographically. Index bits from zero. The odd input in the [supplementary program](https://github.com/huebner21/cubic-ising-bounds/blob/main/lower/run.py) gives $F$ by starting with $-M\sigma_0$, adding $w(\sigma_j-\sigma_i)$ for each odd congruence $(i,j,w)$ and subtracting the expanded displaced reflections. Here the subscripts in the congruence are masks. The fixed-plane shell terms do not enter $F$.

Set $H=282099$ and $b=1785838$. Form
$$
 V=-F S_C-M(H+b\sigma_0\sigma_e)+
 \sum_{I,J}w_{IJ}(\sigma_I-\sigma_J).
$$
The [91 signed weights](shell_weights.csv) multiply congruent products. These differences have mean zero in the infinite free state by translation and cubic symmetries. Let $\bar V$ average over the 48 signed axis permutations. Write $D$ for the sum of spin products on the 36 deleted edges. Expand
$$
 \frac1{128 M}\sum_{\sigma_C} e^{aD}\bar V
 =\sum_{A\subseteq S}c'_A\sigma_A.
$$
Collect coefficients by cubic orbits to obtain $c_A$ on 3236 even masks. Restoring the core gives
$$
 \sum_A c_A x_A=Z\langle V\rangle/M,
 \qquad Z=\left\langle\tfrac1{128}\sum_{\sigma_C} e^{aD}\right\rangle^\circ\ge1.
$$
Indeed these restoring identities hold on every centered box before passing to the limit. Jensen's inequality applies because $D$ has mean zero under the uniform core sum at each fixed shell.

The Walsh transform computes $c_A$ with denominator $48\cdot128\cdot 2^{18} M(PU)^{18}$. For $j=(36+D)/2$ the exponential contributes numerator $P^j U^{36-j}$. Spin reversal halves the shell assignments before averaging. All large products and sums use Python integers.

Each row $(A,B,q)$ of the [flow table](shell_flow.csv) uses the least shell mask in each orbit, indexed from zero within $S$. The script checks that $B$ is the orbit of $A\triangle\{i,j\}$ for a pair in (3). Set $\lambda_{AB}=q/10^6\ge0$. Adding the nonnegative multiples of (3) gives
$$
 Z\langle V\rangle/M\le \sum_A R_A x_A\le \sum_A\max(R_A,0),
 \qquad R_A=c_A+\sum_B(\lambda_{AB}-\rho\lambda_{BA}).
$$
The final sum is less than $318/10^6$ using 2794 comparisons. Since $Z\ge1$ this proves (1), with room to spare. A linear program suggested weights and flows by minimizing the positive residual. Its numerical answer plays no role in verification.

With NumPy 2 or later, run

```sh
python shell_bound.py /path/to/cubic-ising-bounds/lower/run.py
```

The script reads the embedded data without executing the upstream file. It checks the new source calculation only. Separately we ran the complete upstream `python -I lower/run.py` using CPython 3.12.16 and NumPy 2.3.5, with one OpenBLAS thread. It reported zero deficit on the odd side, 556 source rows and the original endpoint $0.2189014059427234$. Reproducing the computation leaves its binary64 and mathematical assumptions in place. Run `python square_bound.py` for the two response comparisons below.

## Critical coupling

In [the plaquette argument](ResponseBound.md#4-retaining-the-entire-plaquette) change $W$ to $282100+1785838g$ and the target constant to $428000$. At $g=2/5$, $W(1-g)-428000(1+g)$ is negative and is decreasing thereafter. The same exact Bernstein calculation on the remaining box terminates with 313 leaves. Thus $W\beta\le428000$ for the periodic systems considered there. Integration and (2) give, under the stated odd input,
$$
 K_c\ge a+\frac1{6\cdot428000}>0.2189014294079652.
$$
Only the small extension beyond $a$ changes. The range of the odd calculation still controls the leading uncertainty.
