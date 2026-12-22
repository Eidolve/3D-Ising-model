# Antiperiodic seams by lateral doubling

Let $F_P(q,w;s)$ and $F_A(q,w;s)$ be the log partition sums in a transverse rectangle $q\times w$ with periodic or antiperiodic (AP) closure along the short direction $s$. The transverse closures are periodic. At zero field and $K=0.221654626$ we estimate
$$
 A(q,q;s)=\exp(F_A-F_P),\qquad
 \Delta(q,s)=-\left(\frac{s}{q}\right)^2\log A(q,q;s).
$$
This is the compactification free-energy difference per rescaled area. [Monte Carlo reconstruction of symmetry-twisted partition function ratios](https://borowiecki.dev/pdf/2607.00106) uses an interpolation and flat histograms. Here we retain fixed signed couplings in each ensemble and build a large-area ratio from the cost of joining boxes on a long side. The finite values below do not extrapolate the bulk critical coupling or the continuum limit.

## 1. The obstruction to reusing the periodic estimator

For the lateral join define $B_A(q,w;s)=\exp[F_A(2q,w;s)-2F_A(q,w;s)]$. Compare two copies of $q\times w\times s$ with the same AP seam. In the base graph the two copies are independent. In the joined graph a seam in direction $q$ swaps replicas, giving the single doubled box. Write $\eta=\sigma\tau$ after folding the joined graph onto the two sheets.

Conditional on $\eta$, spins live on the two equal-overlap subgraphs with signed coupling of magnitude $2K$ as in [the periodic calculation](../Winding/README.md). The AP seam is present in both subgraphs. The replica exchange contributes an additional negative sign along the joining seam only in $\eta=-1$. In the signed cluster expansion on this subgraph, call $u,v$ the parities of a cycle's seam crossings in directions $s,q$, respectively. The base graph needs $u=0$ for every cycle, whereas the joined graph needs $u=v$. Thus some cycles forbidden in the base graph become allowed after joining. Using the base expectation alone would miss their weight.

On the common support all cycles of that subgraph have $v=0$ in addition to the original consistency requirements. Denote this event by $E$. For every overlap and occupied graph satisfying both constraints, the weights on the two sides are identical. In particular the two signs per connected component give the same count, and the $\eta=+1$ sector has identical constraints. Summing these common weights in each ensemble proves
$$
 \boxed{B_A(q,w;s)=\frac{\Pr_{\rm base}(E)}{\Pr_{\rm join}(E)}}.
$$
A completely empty occupied graph witnesses positive common mass. With periodic instead of AP closure in direction $s$, the joined probability is one, recovering the simpler formula.

[antiperiodic.cpp](antiperiodic.cpp) uses Swendsen–Wang dynamics on each physical graph. Satisfied signed bonds open independently with probability $1-e^{-2K}$. Flipping the signs of each connected component by a fair common multiplier preserves its relative spin signs. At the joining seam, two matched bonds are compared across exchanged endpoints in the joined chain. Taking their union on the $\eta=-1$ subgraph opens satisfied bonds there with probability $1-e^{-4K}$. A separate disjoint-set forest records winding parity in that folded graph, without changing the dynamics.

For the AP cube of side four the observed base probability alone is $0.74360(99)$. The joined probability is $0.97622(30)$, and their ratio is $0.76172(113)$. A [direct transfer calculation](moments_ap.csv) with one signed transverse seam gives $0.763009$. The same test at side three gives $0.72538(110)$ against $0.724397$. For periodic side four the joined probability is exactly one by the graph constraint. Its simulated ratio is $0.63469(146)$ against $0.633855$. The transfer calculation propagates all orbit representatives under translations on the untwisted transverse axis, reflections preserving the twisted seam, and global spin reversal. The extra column A in moments_ap.csv denotes a second twist in the transfer direction. Only the logZ column enters these lateral comparisons.

## 2. Rebuilding the short-axis ratio

For $X=A,P$, write $C_X(q,s)=4F_X(q,q;s)-F_X(2q,2q;s)$. Then
$$
 C_X(q,s)=-2\log B_X(q,q;s)-\log B_X(q,2q;s).
$$
Subtract the periodic equation from the AP one to obtain the exact recurrence
$$
 \boxed{\Delta(2q,s)=\Delta(q,s)+
 \frac{s^2}{4q^2}\big[C_A(q,s)-C_P(q,s)\big].}
$$
We start at $q=2s$, using the single-copy absence of odd winding in the ordinary periodic system. The lateral steps use [the periodic simulation](../Winding/README.md) as well as [signed common-support ratios](lateral.csv). At $q/s=4$ the independent direct short-axis observations are held out of the reconstruction.

| $s$ | Aspect 2, direct | 3, direct | 4, direct | 4, rebuilt | 8, rebuilt |
|---:|---:|---:|---:|---:|---:|
| 4 | 0.43164(92) | 0.38961(79) | 0.37822(179) | 0.38127(82) | 0.37806(82) |
| 6 | 0.40525(76) | 0.36110(140) | 0.35245(211) | 0.35163(75) | 0.34815(77) |
| 8 | 0.39674(105) | 0.35016(126) | 0.34100(214) | 0.34182(97) | 0.33821(95) |
| 12 | 0.39158(218) | 0.34694(185) | 0.33841(204) | 0.33629(208) | 0.33240(210) |
| 16 | 0.39240(193) | — | 0.33291(862) | 0.33609(174) | 0.33244(173) |

At aspect four the five [direct](direct.csv) and [reconstructed](reconstructed.csv) estimates differ by at most 1.66 combined standard errors. The second doubling reduces $\Delta$ by about 0.003 to 0.004. At $q=128,s=16$ the reconstructed ratio is $(5.75\pm0.63)\times10^{-10}$. The corresponding values of $\Delta$ at $s=12,16$ agree within sampling resolution. These data leave finite thickness and finite aspect effects unresolved.

## 3. Computation

Once the [periodic data](../Winding/README.md) are available, run from this directory.

```sh
g++ -O3 -std=c++17 -march=native -fopenmp ../Winding/moments.cpp -o moments
OMP_NUM_THREADS=2 ./moments ap > moments_ap.csv
g++ -O3 -std=c++17 -march=native -fopenmp antiperiodic.cpp -o antiperiodic
OMP_NUM_THREADS=6 python run_twist.py
python twist_summary.py
```

[Raw counts](twist.csv) use independent seeds in the base and joined graphs. Each has 24 chains with 192 discarded sweeps followed by 100 to 10,000 measured sweeps. Half start aligned and half start with independent fair spins. The signed and comparison calculations cost 2,155,200 retained paired sweeps and 22,808,836,608 single-spin site visits including burn-in. The initial 19 pairs of geometries took about 72 seconds on seven threads, the next four about 62 seconds on six threads and the final two about 36 seconds on eight threads. Site memory is linear in volume.

Errors are leave-one-chain-out jackknife standard errors with pooled point estimates, as in the periodic experiment. Zero empirical scatter in a probability is possible when no violations were seen. In particular two of the side-16 thickness joined ensembles had no rejections in 2,400 measured sweeps each. Sampling errors do not bound initialization effects. A ratio estimate can exceed one or a lateral correction can be negative under sampling fluctuations, although exact transfer positivity in a lateral direction gives $B_A\le1$. The raw ratios are retained without clipping.

## 4. How far from equality is the double-cover bound?

For these same boxes, [the current comparison](../../theory/Seam.md) says that $A/B$ is the probability of no frustrated cycle in the projection of a sourceless current on a double cover. The measured quantity
$$
 G_{\rm cover}(q,s)=(s/q)^2\log(B/A)
$$
is nonnegative. The paired estimates below use the lateral reconstructions on both sides. They preserve the covariance of the periodic observations used in both recursions. Run `python twist_summary.py --paired` with the additional counts in [the finite rank experiment](../RankNote.md) to produce [cover.csv](cover.csv).

| Thickness | $G_{\rm cover}$ at $q/s=4$ | $G_{\rm cover}$ at $q/s=8$ | $A/B$ at $q/s=8$ |
|---:|---:|---:|---:|
| 4 | 0.08652(105) | 0.07508(103) | 0.00819(54) |
| 6 | 0.08344(104) | 0.07215(108) | 0.00988(69) |
| 8 | 0.08117(138) | 0.06989(142) | 0.01142(103) |
| 12 | 0.07721(219) | 0.06646(220) | 0.01422(200) |
| 16 | 0.07927(246) | 0.06760(262) | 0.01322(221) |

At thickness 16 the rescaled gap shifts by about 0.012 when the aspect doubles. This exceeds the uncertainty from statistical fluctuations at either aspect. A thickness extrapolation at fixed aspect would retain a geometric correction. Even a clear separation from zero in the table leaves open whether the joint-limit inequality $\delta_{\rm tw}\ge7\theta/4$ is strict. The straight axial circuits of the finite-graph proof give an exponentially small lower bound as thickness increases.

## 5. Which thickness produces the observed drift?

Write $G_{\rm cover}=(s/q)^2\log(B/A)$ as above. Subtracting the two recursions gives the exact shift
$$
 G_{\rm cover}(2q,s)-G_{\rm cover}(q,s)=
 \frac{s^2}{4q^2}\left[C_A(q,s)+C_P(q,s)-C_P(q,2s)\right].
$$
Here the periodic cost at twice the thickness enters with a negative sign. At $s=8$ two additional signed geometries allow the same comparison at aspect 16.

| Aspect change | $C_A(q,8)$ | $C_P(q,8)$ | $C_P(q,16)$ | Change of $\Delta$ | Change of $G_{\rm cover}$ |
|---:|---:|---:|---:|---:|---:|
| 2 to 4 | 0.06321 | 0.94188 | 1.61261 | −0.054917(332) | −0.037970(521) |
| 4 to 8 | 0.00031 | 0.23152 | 0.95374 | −0.003613(50) | −0.011280(178) |
| 8 to 16 | −0.00014 | 0.01044 | 0.23756 | −0.0000413(41) | −0.0008877(274) |

[The shift errors](cover_shift.csv) are much smaller than the individual uncertainties because the shared starting estimate cancels identically. The signed cost in the last row comes from just one joined-ensemble rejection across the two new geometries, so its negative point estimate and empirical error do not resolve its true value near zero. The periodic term at thickness 16 is much larger than both costs at thickness 8. At aspect 16 the measured $G_{\rm cover}$ is $0.06900(142)$, the reconstructed $A$ is $(2.53\pm0.62)\times10^{-38}$, and $B$ is $(1.19\pm0.28)\times10^{-30}$. These ratios were inferred using the lateral recursions. The counts contain no direct measurements of events at such low frequencies.

The [direct short-direction data](cover_direct.csv) show a reversal on the other side of the cube. At $s=8$, aspects $1/2,1,2$ give $G_{\rm cover}=0.04228(209),0.14558(132),0.11914(104)$. In the fixed-section long-cylinder limit, [strict separation of even modes](../../theory/Orientation.md) shows that the leading changes of $A$ and $B$ cancel. [Two closed walks](../../theory/Loops.md) give the crossover when the transverse coupling decreases as the cylinder length increases.
