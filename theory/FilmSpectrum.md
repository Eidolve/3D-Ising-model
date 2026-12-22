# One periodic film coefficient fixes the spectral count and the compression rate

Take $K=K_c$ and $h=0$. Use log partition sums with positive sign throughout. The periodic Casimir **free energy** amplitude in the convention $F_{\rm ex}/(k_BT\,\mathrm{area})=\Delta_{\rm P}/s^2$ has the opposite sign to $\theta$ below. The limits use the conditional full-space inputs of [Torus.md](Torus.md) and [Modes.md](Modes.md). The elementary bounds on the transverse error use only [Spectrum.md](Spectrum.md). The stronger simplicity result in [Simple.md](Simple.md) is unnecessary here.

Let $p_s^{\rm P}$ and $p_s^{\rm A}$ be the infinite-transverse-area pressures per site at thickness $s$ for periodic and spin-antiperiodic closure in the short direction. One negative sheet of bonds implements the latter. Then
$$
 \boxed{\begin{split}
 s^3(p_s^{\rm P}-p)&\longrightarrow\theta\in(0,\infty),\\
 s^3(p_s^{\rm P}-p_s^{\rm A})&\longrightarrow \delta_{\rm tw}\in(0,\infty).
 \end{split}} \tag{1}
$$
In particular the signed residual has coefficient $\theta-\delta_{\rm tw}$. These limits do not evaluate either constant. Their numerical study and that of finite-aspect ratios are discussed in [Winding](../layers/Winding/README.md) and [Twist](../layers/Twist/README.md).

For a periodic $q\times q$ section put $E_i=\log(\lambda_1/\lambda_i)$, $S_s=\sum_i e^{-sE_i}$. As $s\to\infty$ and $q/s\to\infty$ **jointly**, without a specified growth rate,
$$
 \boxed{\begin{aligned}
 \log S_s&\sim\theta(q/s)^2,\\
 -\log\frac{Z(q,q,2s)}{Z(q,q,s)^2}&\sim \frac74\theta(q/s)^2,\\
 \log D_\epsilon(T^s)&\sim\frac34\theta(q/s)^2 .
 \end{aligned}} \tag{2}
$$
Here $D_\epsilon$ denotes least ordinary rank for relative Frobenius error $\epsilon$, for each fixed $0<\epsilon<1$. In microscopic units, throughout $qE\to\infty$, $E/q^2\to0$,
$$
 \boxed{\displaystyle
 \log\#\{i:E_i\le E\}\ \sim\ 3(\theta/4)^{1/3}(qE)^{2/3}.} \tag{3}
$$
The coefficient is the two-spatial-dimensional case of the [higher-dimensional Cardy formula of Shaghoulian, Eq. (1)](https://arxiv.org/pdf/1508.02728#page=2). That work derives a continuum density from cycle exchange, extensivity and saddle inversion. The issues here are the simultaneous lattice limits, the finite lateral error, a count with multiplicities rather than a smooth density, and the rank of the actual microscopic transfer.

## 1. Bounded shape, with and without a sign seam

For $q/s\to r$ finite positive, the limit of $\log Z_{\rm P}(q,q,s)-q^2s p$ follows from [Shape.md](Shape.md). To obtain the twisted ratio, let $J$ reverse a complete layer, with eigenvalues $\pm1$. At zero field it commutes with the positive transfer. Thus
$$
 A(q,s)=Z_{\rm A}/Z_{\rm P}=\operatorname{tr}(JT^s)/\operatorname{tr}T^s.
$$
The limiting trace in each parity exists. Indeed choose joint eigenbases on every lattice. By [Modes.md, Section 5](Modes.md) all finite limiting energy spaces on the section germ are recovered with their full dimensions. Reversing spins acts on that field by negation. A lattice test approximating a parity-$p$ mode can be symmetrized as $(f(X)+p f(-X))/2$ without increasing mean-square error, so its limiting mode retains that parity. The positive and negative multiplicities in a merged cluster are the dimensions of the corresponding parity spaces there. Trace tails are uniformly small at fixed positive aspect.

The ratio is bounded below, since each entry of $T^s(x,y)/[\lambda_1^s v_x v_y]$ for unit Perron vector $v$ is between $e^{-C_r}$ and $e^{C_r}$ by [Spectrum.md, Section 2](Spectrum.md), also with $y=-x$. Therefore the log ratio has a finite limit. For $q\ge s$ the same proof gives $-\log A\le C(q/s)^2$.

## 2. Taking the area limit with a uniform error

For either choice $\alpha=\mathrm P,\mathrm A$ the finite pressure satisfies
$$
 0\le \frac{\log Z_\alpha(q,q,s)}{q^2s}-p_s^\alpha
 \le\frac{C}{s^2q}\qquad(q\ge s\ge3). \tag{4}
$$
To prove this, double a **long** side. The section now has dimensions $s\times q$ or $s\times 2q$. Even with an antiperiodic bond plane in the section, the transfer in the long direction is positive definite. The interlayer bonds in this direction are ferromagnetic and the transverse interaction only supplies a congruence by a positive diagonal matrix. The endpoint log cross ratios for propagation by $q$ are at most $C q/s$. Indeed cover the endpoint by $O(q/s)$ patches of diameter at most $s/20$ and reveal them sequentially. Each patch with its margin lies in an unwrapped chart. All signs in that chart can be removed by a local spin flip, since no cycle there winds in the short direction. Earlier pins, the fields from exterior assignments and the values being compared are transformed at the same time. The uniform conditional odds therefore apply. A constant handles bounded $s$. No global ferromagnetic comparison in the twisted box is used.

As for the periodic transfer this bounds the logarithm of the normalized trace by $Cq/s$. The one-direction doubling difference of pressures is nonnegative and bounded by $C/(s^2q)$. Double both long sides repeatedly and sum the geometric bound. The limiting transverse pressure at fixed thickness exists by the usual surface-to-volume comparison, proving (4).

Now $s^3(p_s^\alpha-p)$ differs by at most $C/r$ from
$$
 r^{-2}[\log Z_\alpha(q,q,s)-q^2s p],\qquad r=q/s .
$$
At fixed limiting $r$ the bracket has a limit. Taking arbitrarily large fixed $r$ shows that the limsup and liminf in thickness coincide. This proves existence in (1) and controls the lateral error jointly. Finiteness follows by taking $r=1$. There is no implicit exchange of the two infinite limits here.

For positivity of $\theta$, note that the normalized trace satisfies
$$
 \log S_s=\log Z_{\rm P}(q,q,s)-q^2s p-s(\log\lambda_1-q^2p).
$$
The last parenthesis is between zero and $C/q$ by monotonicity under axial doubling and the cubic pressure bound. Dividing by $r^2$ and using (4) shows that $\log S_s/r^2\to\theta$ jointly. The lower bound in Spectrum.md gives $\theta>0$. Applying this also at $2s$ proves the second statement in (2).

## 3. Why the twist has strictly positive area cost

At zero field $A$ is the probability in the ferromagnetic FK law with cluster weight two that no occupied cycle winds oddly in the short direction. This follows by writing each signed bond weight as $e^{-K}[1+(e^{2K}-1)\mathbf1_{\sigma_i\sigma_j=\operatorname{sign}K_{ij}}]$. Each consistent occupied graph permits two signs per component and any inconsistent cycle gives zero weight.

Cut the transverse square into disjoint squares of side $s$, deleting interactions between them and discarding leftover sites for this bound. The no-odd-cycle event is decreasing. Restoring couplings decreases its probability by monotonicity of the FK law, which also follows by comparing single-edge heat-bath updates with the two possible connectivity states. On the cut graph the square events are independent. It is enough that each $s\times s$ square with **free transverse edges** and periodic axial length $s$ has twist ratio at most $1-c$ uniformly in $s$.

For the infinite cylinder with that section, its stationary layer process has an odd observable of unit norm with lag-$\lfloor\eta s\rfloor$ correlation at least $c_1>0$ for some fixed small $\eta>0$. Use a centred square of side $\lfloor\eta s\rfloor$ on both layers, sum its spins, normalize by its area times $\sqrt{g(\lfloor\eta s\rfloor)}$, then clip symmetrically. The two squares and the larger comparison cube of [Spectrum.md, Section 3](Spectrum.md) fit strictly inside the free transverse edges when $\eta$ is sufficiently small. Its argument gives the covariance lower bound uniformly over the exterior and hence for this cylinder. The clipped function is odd and bounded. Jensen on its spectral measure then gives an odd normalized eigenvalue to power $s$ bounded below by a constant. The full normalized trace at length $s$ is bounded above by a constant using the patch argument in Section 2 with boxes clipped to the free edges. Thus a fixed fraction of its trace is odd, and the ratio is at most $1-c$. The finitely many small widths follow directly from a straight winding loop of positive probability.

It follows that $A(q,s)\le(1-c)^{\lfloor q/s\rfloor^2}$. This proves the second strict inequality in (1) and shows $-\log A\sim\delta_{\rm tw}(q/s)^2$ jointly. A sharper bound follows from the finite-graph [signed sheet comparison](Seam.md). It gives $A\le B$ and therefore $\delta_{\rm tw}\ge 7\theta/4$. Thus the signed residual pressure coefficient is at most $-3\theta/4$. This argument also supplies a shorter proof of twist positivity once the periodic coefficient is known.

## 4. Counting without assuming a density

Set $R=(q/s)^2$ and $x_i=s E_i/R$. For every fixed $u>0$,
$$
 R^{-1}\log\sum_i e^{-u R x_i}\ \longrightarrow\
 f(u)=\theta/u^2 . \tag{5}
$$
For noninteger $us$ squeeze between adjacent integers by monotonicity. Under probabilities proportional to $e^{-uRx_i}$, $x_i$ concentrates exponentially at $x(u)=2\theta/u^3$. Indeed the two Chernoff exponents use differences of (5) at $u\pm d$ and $u$. Since $f'(u)=-x(u)$, a sufficiently small fixed $d>0$ makes both exponents strictly negative outside any fixed neighbourhood.

For $x>0$ the logarithmic count up to $x$, divided by $R$, is at most $\inf_{u>0}(ux+f(u))+o(1)$ by using the minimizing $u$. For the reverse inequality choose $x'<x$, tilt so that $x(u)=x'$, and count a small interval around $x'$ lying below $x$. Its tilted mass tends to one, and each individual weight is at most $\exp[-R(u(x'-\eta)+f(u)+o(1))]$ there. Send $\eta\downarrow0$, then $x'\uparrow x$. Hence the limit is
$$
 H(x)=3(\theta/4)^{1/3}x^{2/3}.
$$
For (3) choose $s$ the nearest integer to $(q^2/E)^{1/3}$. The two assumptions on $E$ ensure $s\to\infty$, $q/s\to\infty$ and rescaled threshold tending to one. Squeeze at $1\pm\eta$.

## 5. Compression with a prescribed error

The squared singular values of $T^s$, divided by their sum, give (5) at $u=2$. On their typical set the per-$R$ negative log weight tends to $2x(2)+f(2)=3\theta/4$. Keeping $e^{(3\theta/4+\eta)R}$ leading modes therefore captures asymptotically all squared mass. Keeping only $e^{(3\theta/4-\eta)R}$ captures asymptotically none, as can be seen by bounding the largest individual weight on the typical set and adding the atypical probability. The optimal squared residual is exactly the discarded mass. This proves the sharp rank constant in (2).

For exponentially small errors the same argument gives a curve. If $-\log\epsilon/R\to w>0$, the limit of $R^{-1}\log D_\epsilon$ is $H(x_w)$ where $x_w>\theta/4$ uniquely solves
$$
 2x_w+\theta/4-H(x_w)=2w.
$$
Indeed the upper tail $x_i>x>\theta/4$ has exponential rate $2x+\theta/4-H(x)$ by Chernoff at the tilt with mean $x$, with lower bound by tilting to an interval just above $x$ and then shrinking it. The rate increases strictly from zero to infinity. Bracket the optimal truncation by the counts at $x_w\pm\eta$ and use continuity. This also explains why replacing a trace with the Euclidean truncation error would produce a different coefficient.

The [finite-width purity bounds and matching examples](../layers/RankNote.md) show why two exact traces at one width do not give the same inference as (5). Nothing in the optimal Frobenius count proves the same leading constant for entrywise approximation, positive mixtures or the work required to form transfer vectors.
