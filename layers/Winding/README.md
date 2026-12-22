# Periodic excess pressure from two replicas

Can the leading gap alone predict the shape dependence of a critical periodic box? A simultaneous winding event in two overlap regions gives a direct answer. Lateral doubling then allows very small partition ratios to be reconstructed from much larger probabilities.

All computations here use zero field and the fixed decimal $K=0.221654626$. Powers of the transfer are used only as an independent comparison. The Monte Carlo calculations have no spectral or bulk pressure input. Widths of two count the two periodic bonds separately.

## 1. Two ratios and a spectral remainder

For the $x\times y\times L$ periodic box, let $Z_L$ be its partition function and $Z_L^-$ the result of reversing the signs of bonds on the closing seam in direction $L$. Define
$$
 A(x,y;L)=Z_L^-/Z_L,\qquad
 B(x,y;L)=Z_{2L}/Z_L^2,\qquad
 D=(1+A^2)/2-B.
$$
In the simultaneous eigenbasis of the symmetric transfer and spin reversal let $w_i=\lambda_i^L/\sum_j\lambda_j^L$ and $\epsilon_i=\pm1$ denote the parity. Then
$$
 A=\sum_i\epsilon_iw_i,\qquad B=\sum_i w_i^2,\qquad
 D=\sum_{i\ne j\,:\,\epsilon_i=\epsilon_j} w_i w_j.
$$
Thus $D$ is the probability that two independent draws from the spectrum have equal parity and distinct labels. A two-mode approximation with one state per parity predicts $D=0$ at any coupling, even if its gap is fitted to the exact $A$. It always overpredicts $B$ in this comparison. Since the transfer is positive definite, $D$ is positive whenever either parity has multiple states. The question is its size.

Consider two independent spin configurations $\sigma,\tau$ and their overlap $\eta_i=\sigma_i\tau_i$. The joint energy exponent on an edge is $K\sigma_i\sigma_j(1+\eta_i\eta_j)$. Conditional on $\eta$ we have separate zero-field Ising laws on the agreement and disagreement regions at $2K$. These are the two types of blue clusters in [Chayes, Machta and Redner](https://arxiv.org/pdf/cond-mat/9806312#page=7). The $2K$ random-cluster bonds can be obtained by taking the union of the two ordinary Swendsen–Wang bonds on edges where $\eta_i=\eta_j$. Given the spins the two coins are independent, so a satisfied edge opens with probability $1-e^{-4K}$. Edges between opposite overlaps are omitted.

Let $W_+,W_-$ denote the events that the corresponding region contains an open cycle with odd winding in direction $L$. Specifically, the number of seam crossings on the cycle is odd. Swapping replicas on the seam gives a single length-$2L$ periodic system. The swapped seam exponent $K\sigma_i\sigma_j(\eta_i+\eta_j)$ reverses just the disagreement couplings. For any signed seam, the random-cluster expansion gives the usual positive weights on the open graph times the indicator of no frustrated cycle. Indeed every allowed connected component has exactly two consistent spin assignments. This proves
$$
 B=\Pr(W_-^c)=\Pr(W_+^c),\qquad A^2=\Pr(W_-^c\cap W_+^c),
 \qquad \boxed{D=\tfrac12\Pr(W_-\cap W_+)} .
$$
The second identity twists both ordinary copies. The equality of the two single-sector probabilities follows by flipping one copy globally. The same construction yields $A$ by using a single ordinary copy. At nonzero *equal* fields on both replicas the disagreement region still has zero field, so $B=\Pr(W_-^c)$ persists. The other equalities above use zero field.

[Results](ratios.csv) report $D$ from the simultaneous-winding count. This avoids subtraction of two large quantities. For an $8\times8$ section the observed $D$ changes from $0.22071(44)$ at $L=4$ through $0.015225(79)$ at $L=8$ to $0.000175(11)$ at $L=16$. In cubes $D$ decreases from $0.022810(86)$ at side three to $0.015225(79)$ at side eight. It is $0.01662(36)$ at side 32. These numbers do not establish a monotone drift or determine the infinite-volume coefficient.

## 2. Eliminate the bulk pressure

Write $F(x,y,s)=\log Z(x,y,s)$ and $g(x,y;s)=-\log B(x,y;s)=2F(x,y,s)-F(x,y,2s)$. In a cube write $F_q=F(q,q,q)$, $p_q=F_q/q^3$. Successive doublings in three directions give
$$
 X_q=\frac{8F_q-F_{2q}}7
 =\frac{4g(q,q;q)+2g(q,2q;q)+g(2q,2q;q)}7.
$$
Consequently $p_q-p_{2q}=7X_q/(8q^3)$ exactly. If $F_q-p_\infty q^3$ has a limit, $X_q$ has that same limit. The reverse implication holds by telescoping,
$$
 F_q-p_\infty q^3=\frac78\sum_{j\ge0}8^{-j}X_{2^j q}.
$$
These are identities for a fixed coupling. [Cubes](cubes.csv) give $X_3=0.68042(47)$, $X_8=0.62077(62)$, $X_{12}=0.62007(90)$ and $X_{16}=0.6173(15)$. The data show a much slower change beyond the smallest cubes. An error bar on an individual $X_q$ does not bound all subsequent sizes.

## 3. Recover thin-film probabilities without observing the rare event

For $q\times q\times s$ let
$$
 G(q,s)=g(q,q;s),\qquad
 C(q,s)=2g(q,s;q)+g(2q,s;q)=4F(q,q,s)-F(2q,2q,s).
$$
Compute $G(2q,s)$ by doubling *laterally*,
$$
 \boxed{G(2q,s)=4G(q,s)-2C(q,s)+C(q,2s)}.
$$
This is an exact change of geometry. A large area penalty in the short direction is obtained from the smaller-area ratio and the price of doubling each long side. It also exposes why a film of modest aspect can suggest a different amplitude. The lateral corrections at thicknesses $s$ and $2s$ enter with opposite signs.

Set $\Theta(q,s)=4G(q,s)(s/q)^2/7$. If $f_s=\lim_{q\to\infty}F(q,q,s)/q^2$ has $f_s=p_\infty s+\theta s^{-2}+o(s^{-2})$, the iterated limit of $\Theta$ is $\theta$. In fact $\lim_{q\to\infty}\Theta(q,s)=4s^2(2f_s-f_{2s})/7$. Under the spatial inputs in [Spectrum.md](../../theory/Spectrum.md) and at $K_c$, $0\le C(q,s)\le C_0 q/s$ for $q\ge s\ge3$. For either lateral transfer the endpoint area is at most $2qs$. Split the endpoint into $O(q/s)$ patches of diameter at most $s/20$ (singletons at bounded $s$), unwrap locally and apply the conditional odds estimate to each patch against the entire opposite endpoint with previous pins retained. Telescoping yields a log cross-ratio bound $O(q/s)$ for the transfer power. Averaging rows of the Perron transform bounds its log normalized trace by the same order. Its doubled log trace is nonnegative, giving the upper bound on each $g$. The doubling identity then bounds the uncomputed lateral tail of $\Theta$ by $O(s/q)$ under these assumptions. The unknown constant prevents direct numerical use of that bound.

| Thickness | Aspect $q/s=2$, direct | 3, direct | 4, direct | 4, rebuilt | 8, rebuilt |
|---:|---:|---:|---:|---:|---:|
| 4 | 0.17446(26) | 0.16601(30) | 0.16881(63) | 0.16843(36) | 0.17313(36) |
| 6 | 0.16194(28) | 0.15154(38) | 0.15379(53) | 0.15325(39) | 0.15771(42) |
| 8 | 0.15863(28) | 0.14803(38) | 0.15034(76) | 0.14894(49) | 0.15333(51) |
| 12 | 0.15739(41) | 0.14647(45) | 0.14603(72) | 0.14804(74) | 0.15197(76) |

[Direct](films.csv) and [rebuilt](lateral_films.csv) estimates at aspect four differ by at most 2.07 combined standard errors. At $s=8,q=64$ the direct numerator had zero successes in 4,800 paired observations. Lateral doubling gives $B=(3.48\pm0.20)10^{-8}$. At $s=8,q=128$ another doubling gives $\Theta=0.15381(51)$ and $B=(1.19\pm0.28)10^{-30}$. That last probability is reconstructed, with approximate log-scale standard error $0.229$. No waiting-time estimate is inferred from a count of zero. The quoted uncertainties in $\Theta$ are sampling errors and do not include the finite aspect or finite thickness shift. See also [signed boundary conditions](../Twist/README.md).

## 4. Reproduction and uncertainties

Run from this directory with NumPy and an OpenMP C++17 compiler.

```sh
g++ -O3 -std=c++17 -march=native -fopenmp moments.cpp -o moments
g++ -O3 -std=c++17 -march=native -fopenmp winding.cpp -o winding
OMP_NUM_THREADS=2 ./moments > moments.csv
OMP_NUM_THREADS=4 python run_winding.py
python winding_summary.py
```

The direct [transfer calculation](moments.cpp) propagates one unit vector per symmetry orbit with the full transfer using binary one-site factors. For each power it sums diagonal or spin-reversed diagonal entries, with orbit multiplicities, by pairing two half powers. [Moments](moments.csv) involve no eigenspace cut. The seven overlapping rectangular geometries all agree with Monte Carlo within 2.42 standard errors for $A,B,D$ individually. The $5^3$ comparison uses [the earlier projected trace plus Gaussian tail](../Power5.md) and is itself statistical. The transfer arithmetic is double precision.

The four raw tables [boxes](winding.csv), [thin films](thin.csv), [lateral closures](lateral.csv), [larger boxes](extended.csv) store counts per independent pair of chains and axis. Each box uses 24 seeds, half with aligned starts and half with independent fair spins. The first 160 to 512 sweeps per chain are discarded as specified by the [driver](run_winding.py). For each seed average symmetry-related axes before analyzing independent chains. `A2` and `B2` sum indicators over the two ordinary copies and over the two overlap regions respectively. Divide each by twice the number of sweeps. `both` counts simultaneous winding, `neither` simultaneous absence, `Aprod` simultaneous absence in the original pair of ordinary graphs. `A2_control` in ratios.csv estimates the difference between the last two probabilities, which agree in equilibrium. Its largest absolute deviation over 103 geometries and directions is 3.33 standard errors at the side-16 cube. The largest ordered-versus-random initial-condition difference for $B$ is 2.93 standard errors. Neither comparison bounds relaxation bias.

Standard errors use a leave-one-chain-out jackknife, removing the same index in each geometry so shared observations are carried through nonlinear transformations. Independent seeds are used across geometries. Ratios and logs are evaluated on pooled counts, so there can be a finite-sample bias. Zero counts and zero empirical scatter are retained in the raw and ratio tables. They give no upper bound on the event probability. Undefined log comparisons are left blank. SW uses independent 32-bit bond draws with probability rounded to the nearest multiple of $2^{-32}$, under a pseudorandom model.

The 51 boxes used 9,302,400 retained replica-pair sweeps. Including burn-in this processes 51,891,987,456 single-replica sites. In the original execution the four blocks respectively took about 219, 173, 78 and 83 seconds with 4, 3, 2 and 6 threads and some overlap. Memory is linear in the box volume per active chain. The largest box in the simulation is $16\times64\times128$. The targeted $8\times128\times128$ probability uses those smaller boxes.
