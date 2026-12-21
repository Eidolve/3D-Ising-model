# A transverse sweep for zero-field pressure

At $K=0.221654626$ and $h=0$, the computed bounds on the infinite cubic pressure are

$$
 0.777464073686\le p(K,0)\le0.780633222820 .
$$

This is a fixed decimal coupling. The interval has width $0.003169149134$, about 43.1% smaller than the 18-site and rectangular insertion interval in [Pressure.md](Pressure.md). Both inequalities are geometric, independent of the moment table and of any assumption on critical exponents.

Run `python transverse.py` from the pressure directory. The C++17 calculation uses one thread and at most three arrays of $2^{24}$ doubles for the larger transfer. [transverse.csv](../pressure/transverse.csv) records the result. The script supports $0.10\le K\le0.50$.

## Lower bound

Take the infinite chain pressure and the first bond gain from Section 4 of [Pressure.md](Pressure.md). For the last gain, insert bonds in increasing order of layer, then row $y$, then column $x$. Measure depth $z$ downwards from the new layer. Before inserting the edge from $(3,0,0)$ to $(3,0,1)$, all lateral edges are present, all lower layers are joined, and the bonds from depth 0 to 1 are present exactly for $y<0$ or $y=0,x<3$.

Retain the subgraph with columns $0\le x<6$, $-8\le y\le8$, and $0\le z<4$. For each fixed $y$, extend the $6\times4$ slice by three independent rectangles of depth six beyond its left, right, and bottom sides. Include all available bonds within each rectangle and to its own side, omitting all other external bonds. These extensions have no common vertices. The retained subgraph has $17(24+6(4+4+6))=1836$ spins. It occurs around a fraction tending to one of the insertions in growing free boxes. By Griffiths' inequalities omitting bonds lowers the pre-insertion pair expectation and hence the log partition gain.

Let $w=e^{-2K}$ and assign weight $w$ per disagreement. For each rectangle, summing six rows from its free edge to the side gives a positive function of at most six side spins. Repeated rescaling changes only a common factor. Thus all exterior rectangles can be integrated without increasing the 24-bit width of the main transfer. Propagate eight slices from either end along $y$ into the central slice. Multiply both incoming amplitudes by the single central weight, counting that weight once. If $A(s)$ denotes the product for the central spins $s$, the last guaranteed gain is

$$
 K+\log \frac{\sum_s A(s) w^{\mathbf1\{s_{3,0}\ne s_{3,1}\}}}{\sum_s A(s)} .
$$

Propagating along the insertion ordering within one layer allows the patch to grow in that direction with fixed memory. The integrated rectangles preserve extra return paths through the surroundings. This calculation yields a one-sided inequality even at finite depth.

## Upper bound

Take the two-dimensional cross-section with periods $(4,3)$ and $(-3,4)$. The index $x+7y\bmod 25$ identifies its 25 vertices. The periods lie in the kernel, and their determinant is 25, so they span the kernel. The positive lattice directions become jumps by 1 and 7. The shortest transverse winding path has seven steps. Indeed a nonzero period has Euclidean norm $5\sqrt{a^2+b^2}$ for integers $a,b$, exceeding seven unless it is one of the four shortest vectors, of Manhattan length seven.

The usual torus of transverse side $25m$ and any longitudinal length at least three covers this quotient with the same longitudinal length. The ferromagnetic edge weight is log-supermodular. [Ruozzi, Theorem 4.1](https://proceedings.neurips.cc/paper_files/paper/2012/file/03afdbd66e7929b125f8597834fa83a4-Paper.pdf) gives $Z_{\rm cover}\le Z_{\rm quotient}^{\mathrm{degree}}$. Divide the logarithm by the cover volume and send both lengths to infinity. The right side becomes the pressure of the 25-site cylinder. With $M$ its transfer using disagreement weights, any positive trial vector $x$ gives

$$
 p(K,0)\le 3K+\frac1{25}\log\max_i\frac{(Mx)_i}{x_i}.
$$

A power iteration provides $x$. Its history, stopping point and convergence speed are immaterial to the inequality. Both main calculations store half the entries by global spin-flip symmetry. The final spin update couples each stored entry to the reversed index.

## Floating-point evaluation

The bounds assume ordinary IEEE binary64 round-to-nearest arithmetic for the finite transfers, and interval evaluation of elementary functions as in Pressure.md. The input $w$ is checked to relative tolerance $10^{-15}$. All products and sums are positive. In exact arithmetic a butterfly multiplies by the tensor product of two-state bond weights. The stored half represents both spin-flipped entries identically.

One can regard each numerical rescaling divisor in an exterior rectangle as a fixed positive constant in the exact calculation, since it cancels in the gain. Each expanded product in the two 17-slice sums contains fewer than 5,000 physical bond factors, including the three exterior rectangles per slice. Precomputing powers, multiplying weights, propagating, rescaling and summing along a path through the arithmetic expression require fewer than 30,000 relative error factors of size $10^{-15}$ each. This follows already by allowing 1,000 per slice for three six-row rectangles of widths at most six, 200 more per slice for the main weights and propagation, and 100 for reduction. Addition transfers the larger of the two relative errors, followed by rounding. Division of the two sums therefore costs less than $10^{-9}$ in relative error.

The normal range holds with ample slack. Every normalized side amplitude is at least $w^n$ up to rounding for a side of length $n$, by comparison with the sum of inputs to its last transfer. The all-aligned main state thus loses at most 14 powers of $w$ per slice. The last propagation from that state into any prescribed slice loses at most 24 powers. With at most 38 internal bonds per slice, a term of the final numerator is bounded below by $w^{2(8\cdot14+24)+52+1}$ up to rounding. The corresponding sum is bounded above by $2^{24\cdot17}$ up to rounding. The upper calculation only needs one final matrix application on the recorded positive vector, whose entries must lie between $10^{-100}$ and $10^{100}$. All corrections are applied in the conservative direction before taking interval logarithms. This is a numerical realization of the inequalities, without a machine-checked arithmetic proof.
