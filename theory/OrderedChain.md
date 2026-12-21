# An aligned hierarchy in the ordered phase

For $K>K_c$ and $h\ge0$ an explicit hierarchy of plus pins gives the same $O(1/\log D)$ single-layer MPS pressure error as in the critical regime. Spin reversal permits negative fields. We use the symmetric transfer and the plus lateral boundary convention of [the aligned-plane calculation](Ordered.md).

## 1. Arbitrary aligned pins

On an infinite cylinder of transverse side $w$ with lateral neighbours fixed plus, let $T$ be the transfer, $\lambda$ its largest eigenvalue and $v$ the positive Euclidean unit Perron vector. Use $t=0$ for the physical layer and $t>0$ for depth. Let $P$ be a finite set of sites at strictly positive depths and $P^*$ its reflection through layer 0. Write $E_P$ for the event that all spins in $P$ are plus. In the stationary cylinder law form the vector
$$
 y(s)=v(s)\Pr(E_P\mid \sigma_{t=0}=s).
$$
If the whole bottom layer at depth $H$ is pinned and all other pins lie above it, this is, up to a scalar, the physical-layer amplitude obtained by summing the intervening spins with precisely these pins. Indeed, each stationary transition $T_{st}v(t)/(\lambda v(s))$ cancels the preceding Perron factor, and the final factor is a constant on the all-plus bottom.

The two halves are independent reflected copies given the physical layer, whose marginal is $v(s)^2$. Thus
$$
 \frac{\|y\|_2^2}{(v^\mathsf{T}y)^2}
 =\frac{\Pr(E_P\cap E_{P^*})}{\Pr(E_P)^2}.
$$
The log of this ratio is at least the loss $\log(\lambda\|y\|_2^2/(y^\mathsf{T}Ty))$ by positivity of the spectrum. The mixed telescoping argument for plus pins in [Ordered.md](Ordered.md) applies to these two finite sets without any change of assumptions. In particular
$$
 \log\frac{\lambda\|y\|_2^2}{y^\mathsf{T}Ty}
 \le \sum_{i\in P}\sum_{j\in P^*}\operatorname{Cov}_{K,h}^{+}(\sigma_i,\sigma_j)
 \le C\sum_{i\in P} e^{-c t_i}. \tag{1}
$$
The last bound sums exponential decay over the entire lower half-space for each $i$, decreasing the rate to absorb polynomial factors. Exponential decay at $K>K_c,h=0$ is the ordered pure-phase result of Duminil-Copin, Goswami and Raoufi [1]. For $h>0$, GHS in finite boxes with plus boundary followed by the volume limit bounds the covariance by its value at $h=0$ in the plus phase.

## 2. The geometry of the pins

Take $w=2^J$ and choose a fixed positive integer $b$ large enough that $2e^{-cb}<1$. Pin the whole plane at depth $H=bJ$. For $1\le j<J$ and each depth $bj\le t<b(j+1)$ divide the square into $2^j\times2^j$ dyadic tiles of side $w/2^j$. Pin one endpoint of each in-plane edge joining distinct tiles. No other pins are needed. There are at most $2w2^j$ selected sites per such layer. Hence (1) is bounded by
$$
 C\left(w^2 e^{-cbJ}+2bw\sum_{j=1}^{J-1}2^j e^{-cbj}\right)\le C'w. \tag{2}
$$

Order the physical sites recursively by quadrants down to single sites. For any prefix, mark every site at every depth according to whether its transverse coordinate is in that prefix. Vertical bonds join equal marks. At each depth in band $j$, every free in-plane bond stays within a tile. Each tile is a contiguous interval of the physical order, so at most one tile contains both marks. It has fewer than $4w/2^j$ mixed edges by counting the two middle lines of that tile and descending into its unique mixed quadrant whenever one exists. Use $j=0$ for $0\le t<b$. The bottom plane is fixed.

Thus the whole slab has at most $4bw\sum_{j=0}^{J-1}2^{-j}\le8bw$ mixed free edges. Pinning one endpoint of each of these for the purpose of expanding the amplitude gives at most $2^{8bw}$ terms, each a product across the prefix since every remaining component has a single mark. Consequently every prefix flattening of the same $y$ has rank at most $2^{8bw}$. Successive exact singular value decompositions yield an open MPS of at most this dimension.

## 3. Bulk error

Tile a periodic layer of side $L$ by interiors of side $w$ separated by one pinned plus row and column in each period $w+1$, also pinning leftover strips. The restricted transfer is a scalar times the tensor product of these block transfers, with precisely the plus lateral fields used above. The loss of pressure from the restriction is $O(1/w+w/L)$ by fixing the designated spins in finite cylinders and counting preimages. The remaining loss from (2) divided by the block area is $O(1/w)$. The tensor product of the block states and the fixed spins is a single MPS of the same maximum bond dimension by concatenation.

Choose the largest dyadic $w$ with $8bw\log 2\le\log D$ and then take $L\to\infty$. This proves the claimed error. The construction specifies the pins without any optimization. It does not assert that the tensors of an exact MPS representation are inexpensive to calculate.

## Reference

1. H. Duminil-Copin, S. Goswami and A. Raoufi, [Exponential decay of truncated correlations for the Ising model in any dimension for all but the critical temperature](https://arxiv.org/abs/1808.00439).
