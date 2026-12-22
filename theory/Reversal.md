# Where the four-box magnetic error reverses sign

Use the **fixed** decimal coupling $K=0.221654626$. The [four-box derivative](Surface.md) $F(h)$ with free faces, using sides 4 and 5, has a locally unique crossing with the true bulk magnetization $m(h)$ inside
$$
                 0.0286<h_*<0.0291 .
$$
The conclusion combines an analytic slope comparison and finite-sample Monte Carlo bounds. Joint coverage for the seven fields is at least 99.3% under independent uniform random draws and the numerical assumptions below. The implementation uses pseudorandom draws. This does not locate a thermodynamic singularity. The crossing is a feature of this particular approximation.

| $h$ | [Bulk interval](../pressure/field_bounds.csv) | Free mixed | Plus mixed |
|---:|---:|---:|---:|
| 0.01 | [0.482397, 0.516214] | 0.259329 | 0.593298 |
| 0.025 | [0.587260, 0.607370] | 0.564703 | 0.637104 |
| 0.0286 | [0.617150, 0.618721] | 0.616506 | 0.646285 |
| 0.0291 | [0.616021, 0.621292] | 0.623022 | 0.647525 |
| 0.03 | [0.615818, 0.625941] | 0.634341 | 0.649734 |
| 0.05 | [0.665471, 0.685264] | 0.772614 | 0.692692 |
| 0.10 | [0.759513, 0.764489] | 0.791474 | 0.765595 |

The [additional box evaluations](../pressure/field_probe.csv) fill the interval between [the earlier fields](../pressure/field_boxes.csv). At $h=0.01$ the mixed estimates are both closer to bulk than their corresponding direct estimates, but both still have sizeable errors. At $h=0.05$ and $0.1$, **both** mixed estimates overshoot. The upper and lower pressure comparisons for specific boundary conditions do not pass through differentiation.

## Infinite-volume bounds in expectation

On an even cube alternate the two parity classes, redrawing every spin in the current class with conditional plus probability
$$
  p_j=[1+\exp(-2(h+Kj))]^{-1},
$$
where $j$ is the signed sum of the six neighbours. Missing neighbours count as zero for free faces or one for fixed plus faces. Start the free cube all minus and the plus cube all plus. Couple both runs by sharing the same uniform at each site and sweep. Within a chain pair take the average over a central cube, then over a prescribed list of sweeps. Denote the two averages from pair $i$ by $Y_i^-,Y_i^+$.

The expectation inequality holds at **every** sweep. A free cube at equilibrium has site means bounded above by the infinite lattice by Griffiths monotonicity in bonds. The plus cube dominates the state obtained by conditioning on any exterior spins. Both colour updates preserve the corresponding equilibrium law since sites of one colour are conditionally independent. Since $p_j$ is increasing in $j$, the free chain stays below a coupled equilibrium free chain, and the plus chain stays above a coupled equilibrium plus chain. This proves
$$
             \mathbb E Y_i^-\le m(h)\le \mathbb E Y_i^+ .
$$
There is no assumption of equilibrium at the first retained sweep or independence within a trajectory. The [implementation](../pressure/coupled.cpp) uses a 32-bit integer cutoff, rounding $2^{32}p_j$ to nearest and then subtracting one for free and adding one for plus. This preserves the expectation bounds if the arithmetic error in $p_j$ is less than $2^{-33}$.

## Finite-sample inference

With $N$ independent pairs and $m=m(h)$, each of
$$
  \prod_i\frac{1+Y_i^-}{1+m},\qquad
  \prod_i\frac{1-Y_i^+}{1-m}
$$
is nonnegative with expectation at most one. Markov's inequality at 2000 gives
$$
 \left(\frac{\prod_i(1+Y_i^-)}{2000}\right)^{1/N}-1
 \le m \le
 1-\left(\frac{\prod_i(1-Y_i^+)}{2000}\right)^{1/N}
$$
with failure probability at most $2/2000$ at each field. A union bound covers seven fields. The two closer fields were chosen after the coarse calculation and evaluated with new streams, so one can apply the same argument conditionally on the coarse results. Repeating a calculation with the same seeds contributes no new observations. The [summary program](../pressure/field_samples.py) rounds each root down to six places by integer arithmetic. The short experiment used 22,016 pairs and $157,470,949,376$ site updates **per side**.

A separate [size comparison](../pressure/field_sizes.csv) used 24 independent pairs per size and field. At $h=0.01$, going from side 32 to 64 reduced the sample difference of the two means from $0.004077$ to $0.000019$. The side-64 free and plus results were $0.508706$ and $0.508726$, both with standard errors near $0.000218$ from variation between pairs. These two estimates are highly correlated. At $h=0.2$, the side-64 means were $0.844325$ with standard errors about $0.000016$, inside the independent [moment interval](../pressure/pressure.csv) $[0.844288883842,0.844389447338]$. The size comparison used $365,690,880,000$ updates per side. The short and long simulations took about 91 and 218 CPU seconds respectively with AVX-512, up to two workers. The eight additional fields for both boundaries cost about 33 s for the four-box shapes with sides 4 and 5.

## Why the crossing is locally unique

Let $I=[0.0286,0.0291]$. By GHS concavity and the table,
$$
 m'(h)\le\frac{m(h)-m(0.01)}{h-0.01}
 \le\frac{0.625941-0.482397}{0.0286-0.01}<7.72\qquad(h\in I).
$$
For a free box of $n$ spins let $M_n$ denote the expected **total** spin $S$. The shapes here have volumes $125,100,80,64$. The corresponding linear combination for $F$ has coefficients $1,-3,3,-1$. By inclusion, positive means, and the largest-box average $0.19707989$ at $0.0291$, each $M_n(h)<25$ on $I$. Thus $v=\operatorname{Var} S=M_n'(h)\le25/0.0286<875$. Since $|S-M_n|\le1.4n$,
$$
 |M_n'''|=|\mathbb E(S-M_n)^4-3v^2|\le
 \max(1.96 n^2v,3v^2)\le1.96\cdot875 n^2.
$$
Hence $|F'''|\le B=1.96\cdot875(25+16)^3$. At the left endpoint, midpoint and right endpoint the free four-box values are $0.616506441291268$, $0.619784727050366$, $0.623022153291945$. The two secants $u,v$ on adjacent intervals of width $d=0.00025$ are $13.11314$ and $12.94970$. The three derivative estimates $(3u-v)/2,(u+v)/2,(3v-u)/2$ each have error at most $Bd^2/3$ by quadratic interpolation. Linear interpolation of the derivative between adjacent nodes adds at most $Bd^2/8$. Allowing absolute error $10^{-5}$ for each transfer result adds at most $4\cdot10^{-5}/d$. Therefore
$$
 F'\ge12.86798-11Bd^2/24-0.16>9.32.
$$
Together with the opposite endpoint signs, this proves exactly one zero of $F-m$ on $I$ on the stated confidence event. No claim about other crossings is needed.

The transfer calculation assumes the individual reported means and mixed means are accurate to $10^{-5}$. It uses positive sums for the weights, signed sums for their derivatives, binary64 layer propagation, and extended-precision final accumulation. The sample bounds are statistical, separate from this numerical assumption.

## Reproduction

Run in `pressure/` on an AVX-512F CPU with Python 3 and a C++17 compiler. The random number generator uses 16 lanes of xoshiro128++ seeded by SplitMix64. Only the wall-time columns depend on timing.

```sh
g++ -std=c++17 -O3 -march=native coupled.cpp -o coupled
python field_samples.py short > bets.csv
python field_samples.py short --summarize bets.csv > field_bounds.csv
python field_samples.py long > coupled.csv
python field_samples.py long --summarize coupled.csv > field_sizes.csv
g++ -std=c++17 -O3 -march=native field_boxes.cpp -o field_boxes
./field_boxes .025 .03 .0325 .035 .04 .0286 .02885 .0291 > field_probe.csv
```
