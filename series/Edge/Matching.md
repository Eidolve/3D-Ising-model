# A volume-uniform high-temperature limit at the Lee–Yang edge

Let $v=\tanh K$ and let $\alpha$ be the first positive field angle in the infinite cubic lattice. The [hard-dimer series](../Completion.md) and [walk recursion](README.md) bound the same constant:
$$
 \boxed{\quad \alpha(K)=\pi/2-\rho\sqrt K+O(K^{3/2}),\qquad
 4.366929443726\le \rho\le4.387809575289 .\quad}
$$
Here $\rho$ is the adjacency norm of the tree of self-avoiding walks from the origin in $\mathbb Z^3$. Walks linked by one-step extension are adjacent. The norm differs from the exponential growth rate of their count.

[Kurtze and Fisher, (3.9)–(3.14)](https://ergodic.ugr.es/statphys/bibliografia/kurtze.pdf#page=4) predicted this expansion from dimers, with $z_0=\rho^{-2}$. Fixed-order convergence alone allows exceptional roots of very small weight. We control the largest root independently of volume. For the path-tree interpretation see [Abért, Csikvári and Hubai](https://arxiv.org/abs/1405.6740).

## 1. Two root problems

On a finite simple graph $G$ put $x=\cot y/\sqrt v$ at field $iy$. Write
$$
 P_G(x,v)=\sum_{F\subset E(G)}
 (-1)^{|\partial F|/2}v^{|F|-|\partial F|/2}x^{|G|-|\partial F|}.
$$
Here $|G|$ counts sites and $\partial F$ denotes odd vertices. This is the high-temperature expansion divided by $2^{|G|}(\cosh K)^{|E|}(\sqrt v\sin y)^{|G|}$. At $v=0$ only matchings remain, giving the matching polynomial $M_G$. Write $\lambda_G(v)=\cot\alpha_G/\sqrt v$ and $\rho_G$ for the respective largest roots. For maximum degree at most $D$ and sufficiently small $v>0$ we obtain
$$
 \rho_G-C_D v\le\lambda_G(v)\le \frac{\tan(\rho_G\sqrt v)}{\sqrt v}.
 \tag{1}
$$

For a vertex $i$ the matching ratio $R_H^M(i)=M_H/M_{H-i}$ satisfies
$$
 R_H^M(i)=x-\sum_{j\sim_H i}1/R_{H-i}^M(j).
$$
This is the Schur complement for the adjacency resolvent of the tree of simple paths from $i$ in $H$. For connected $H$ its largest eigenvalue equals $\rho_H$. Indeed every component of $H-i$ occurs as the remaining graph at a child. By induction its matching root is the norm of that subtree, strictly below the full norm by Perron positivity. Thus $M_{H-i}$ has no zero at or above the full norm, and the root resolvent has a pole there by the positive eigenvector. Use the result componentwise for disconnected graphs. In particular $\rho_G\le D$.

Take $z>\rho_G$ with $z\sqrt v<\pi/2$. For each history evaluate the matching ratio $d$ at $z$ for the current vertex in the graph left after its predecessors are deleted. All ratios are positive, at most $z$, and $d=z-\sum 1/d_{\rm child}$. Use half-angle bounds $u=\pi/2-d\sqrt v$ on the conditional Ising odds as in [the walk argument](README.md). For each child
$$
 \arctan(v\tan u)=\arctan(v\cot(d\sqrt v))\le\sqrt v/d.
$$
Hence the recursion holds for input $\phi=\pi/2-z\sqrt v$, even at the root. This excludes zeros below $\phi$. Let $z\downarrow\rho_G$ to obtain the upper bound on $\lambda_G(v)$.
## 2. Controlling collisions independently of volume

Fix $\lambda_G(v)<x<X=2D+2$. All subgraph polynomials are positive at $x$ by [first-zero monotonicity](https://arxiv.org/abs/2207.12247) with the [corrected proof](https://arxiv.org/abs/2611.09151). If $G$ has an edge then $x>1$ by comparison to one bond. Graphs without edges are immediate. For $H\subseteq G$ put $R_H(i)=P_H/P_{H-i}$ and $S_H(i)=\sum_{j\sim_H i}1/R_{H-i}(j)$. We claim
$$
 R_H(i)=x-S_H(i)+O_D(v) \tag{2}
$$
uniformly even arbitrarily close to $\lambda_G(v)$. An auxiliary assertion is that $R_H(i)\ge c=1/(4X)$ whenever $i$ has a neighbour in $G$ outside $H$.

Induct on the number of vertices. Split the edge set by the connected component $T$ containing $i$. An isolated vertex gives $x$ and a single edge contributes to $-S_H(i)$. A component with $m\ge2$ edges contributes
$$
 (-1)^{|\partial T|/2}v^{m-|\partial T|/2}
 x^{|V(T)|-|\partial T|}
 \frac{P_{H-V(T)}}{P_{H-i}}.
$$
The ratio is at most $c^{-m}$. Remove the other vertices in connected order from $i$, so each has a deleted neighbour and the auxiliary assertion applies on smaller graphs. At most $D^{2m}$ such components occur by tracing a doubled Euler tour. The exponent of $v$ is at least $\lceil(m-1)/2\rceil$ since $|V(T)|\le m+1$. The resulting geometric sums are $O_D(v)$, and terms with $m\ge4$ cost $O_D(v^2)$. The same estimates hold with restrictions on the components.

For the auxiliary assertion let $E_i,O_i$ be the contributions to $P_H$ from even and odd degree at $i$. Then $E_i/P_{H-i}=x+O_D(v)$ by the same absolute estimate. Attach one missing neighbour as a leaf, retaining no other edges at it. Splitting by the leaf edge gives
$$
 0<P_{H+\mathrm{leaf}}=xP_H-E_i/x+vx O_i
 =x(1+v)P_H-(1/x+vx)E_i.
$$
This implies the auxiliary assertion for small enough $v$, with the claimed constant. Isolated vertices start the induction.

For $y=x+C_Dv$, the matching recursion and (2) imply $R_H^M(i;y)\ge R_H(i)>0$ by induction. For $x\ge X$ the matching roots are already smaller. Thus letting $x\downarrow\lambda_G(v)$ proves the lower bound in (1).

## 3. Sign of the first correction

In (2) the order-$v$ components are precisely two-edge paths with weight $-v x$ and three-edge stars with weight $+v$. For a path $P$ containing $i$, with centre $j$, the sum of deletion factors for extensions to a star, divided by the path deletion factor $P_{H-V(P)}/P_{H-i}$, is $S_{H-\{\text{two ends}\}}(j)\le x+O_D(v)$. Each star containing $i$ is counted by at least two of its two-edge paths containing $i$. The combined defect is therefore at most
$$
 -v(x/2-O_D(v))\sum_{P\ni i}\frac{P_{H-V(P)}}{P_{H-i}}+O_D(v^2).
$$
If the component of $i$ has at least three vertices, such a path exists and its deletion factor is at least $(X+C_Dv)^{-2}$ by (2). Thus $R_H(i)\le x-S_H(i)-d v$ for a fixed $d>0$ in this case.

Suppose $G$ contains a four-leaf star. For the star alone the rescaled polynomial tends to $x^3(x^2-4)$, so by monotonicity $x\ge 1.9$ for small $v$. Choose a small $a>0$ depending only on $D,d$, and set $y=x-av/4$. We claim $R_H^M(i;y)\ge R_H(i)/(1+av)$ on all subgraphs. On one- and two-vertex components use $y$ and $y-1/y$ directly, since $x\ge1.9$. For larger components the matching recursion gives the lower bound $x-av/4-(1+av)S_H(i)$. Multiplying by $1+av$ and subtracting $R_H(i)$ leaves at least
$$
 v\left[d+a x-(1+av)a/4-(2a+a^2v)S_H(i)\right]>0
$$
for small $a$, since $S_H(i)\le x$. This proves the claim by induction. Positivity for all these $y$ implies $\rho_G\le\lambda_G(v)-av/4$. Thus the rescaled cotangent increases by order $v$ on large cubic boxes. This does not fix the sign of the next term in the angle itself.
## 4. Infinite lattice and computation

On increasing cubic boxes the walk trees from a fixed origin exhaust the infinite path tree. Their norms $\rho_n$ increase to $\rho$ by finite-support approximation. [Jiang and Newman](https://arxiv.org/abs/2210.03602) give convergence of the first free-box angle. Passing (1) to the limit and using $v=\tanh K$ proves the expansion.

In fact $\rho_n\ge\rho\cos(\pi/(n+1))$ for $n\ge2$. On a larger finite walk tree multiply its unit Perron vector by each translate of the product of three normalized Dirichlet sine profiles on an $n$-box, evaluated at the path endpoint. The sum of the squared norms is one. The sum of adjacency quadratic forms equals the large tree norm times $\cos(\pi/(n+1))$, by the one-step overlap of the sine profile. Each supported component embeds into an $n$-box walk tree by starting at the shortest path in the component and deleting its prefix. Thus its Rayleigh quotient is at most $\rho_n$. Sum and take the larger box to infinity. This gives $\alpha_n=\pi/2-\rho\sqrt K+O(K^{3/2}+\sqrt K/n^2)$.

For the lower numerical bound use the moments of the squared matching root under the empirical matching-root distribution. The logarithmic derivative of $M_G(x)=x^{|G|}\sum_m \#\{\text{matchings of size }m\}(-x^{-2})^m$ gives limiting moments $m_0=1$, $m_j=2|d_j|$ from the density column of [dimers.csv](../dimers.csv). These are supported on $[0,\rho^2]$. Hence $t^2 H_0-H_1$ must be positive definite at $t>\rho$ for $H_l=(m_{i+j+l})_{0\le i,j<n}$ with $H_0$ positive definite. Strict positivity on the upper side of the bisection also implies this last condition. [matching.py](matching.py) uses integer elimination on a $10^{-12}$ grid. Orders 23, 25, 27 give respectively $4.360842645670$, $4.364229843781$, $4.366929443726$ as lower bounds. The last uses the two zero-field completions documented in [Completion](../Completion.md).

For the upper bound use a positive weight on the walk tree. A child in history state $i$ gets its parent's weight times $z_i>0$. The adjacency operator applied to this weight, divided by the weight, is bounded by
$$
 \max_i\left(\frac1{z_i}+\sum_{i\to j}z_j\right)
$$
with no inverse term at the empty root. Each genuine self-avoiding extension occurs among the allowed transitions of the [cycle automaton](README.md). Apply the positive-vector inequality on every finite truncation. [edge.cpp](edge.cpp) proposes $z_i$ by normalized recursion fixing the one-step ratio, then rounds to multiples of $10^{-12}$ and rounds each reciprocal upward. At cutoff 14 and one-step ratio $0.5188$ the upper bound is $4.387809575289$.

Run from this directory after `sh run.sh`:

    python matching.py
    ./edge 14 path .5188

The last integer in each output row is scaled by $10^{12}$. The bound uses neither convergence of the floating-point iteration nor an estimate of $K_c$.
