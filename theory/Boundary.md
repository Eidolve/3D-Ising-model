# From bulk conformal covariance to pinned spheres and planes

Work at the simple-cubic critical point in zero interior field. Use the hypotheses and notation of [Aligned.md](Aligned.md), including homogeneous magnetic ratio mixing. For this result also use the bulk Möbius covariance stated in [Huang, Theorem 1.1, (1.2)](https://hexagonmath.org/pdf/2612.02399v2#page=4). We derive the pinned profile from these inputs. Boundary conformal covariance is **not** included as an extra hypothesis.

Let $D$ be a half space, ball, or exterior of a ball. Keep the lattice sites $z$ with $z/r\in D$ and pin their nearest neighbours outside to plus. Each crossing bond has the usual critical coupling. Write $m^+_{rD}(z)$ for a spin mean. For unbounded domains take the thermodynamic limit by exhaustion. Define $A_+=\mu(1,\infty;0)$ as in [Aligned.md, (6)](Aligned.md). This constant lies strictly between zero and infinity by the plus-shell upper bound and the single-wall lower bound of [FreeGap.md, (12)](FreeGap.md). For any sequence $z_r/r\to x\in D$,
$$
 \boxed{\begin{aligned}
 b_r m^+_{rD}(z_r)&\longrightarrow A_+\,d(x,\partial D)^{-\Delta}
        &&\text{for a half space},\\
 b_r m^+_{rD}(z_r)&\longrightarrow A_+
   \left(\frac{2a}{\big|a^2-|x-c|_2^2\big|}\right)^\Delta
        &&\text{on either side of a spherical wall of radius }a
          \text{ and centre }c .
 \end{aligned}} \tag{1}
$$
Here distance is Euclidean. In particular for a ball of radius $r$ and an axial half space observed at depth $r$,
$$
 \frac{m^+_{\mathrm{ball},r}(0)}{m^+_{\mathrm{half},r}}\longrightarrow 2^\Delta .
$$
The normalization $b_r$ and any slowly varying factor cancel. The conformal shape of a one-point profile is familiar, e.g. [Cosme, Viana Parente Lopes and Penedones, Eq. (19)](https://arxiv.org/pdf/1503.02011#page=5) for a scalar in a ball. That work studies a free surface. The issue addressed here is how the specific **positive pinning** on a three-dimensional lattice can be obtained from the full-space field.

## A quantity determined entirely in the bulk

For a smooth nonnegative compactly supported $f$ disjoint from $x$, let $U_f(x)$ be the continuum mean at $x$ under the tilt $e^{\Phi(f)}$, defined via a smooth approximate identity as in [Aligned.md, (4)](Aligned.md). Equivalently it is the limit of $b_r\langle\sigma_{z_r}\rangle$ in the full lattice at site fields $f(z/r)/s_r$. A translation of the profile by $o(r)$ lattice steps changes the scaled mean by $o(1)$ by GHS, the pair-sum bound and uniform continuity of $f$. This proves independence of the observation sequence and local continuity away from the support. The definition extends to bounded positive step profiles on finite unions of boxes or regions cut by planes and spheres away from $x$. Errors supported on strips of shrinking volume have vanishing influence by the pair estimate.

Set
$$
 U_D(x)=\sup\{U_f(x): f\ge0,\ f\in C_c^\infty(\mathbb R^3\setminus\overline D)\}.
$$
Every tilt here is bounded above at the observation point by the hard lattice pins, since pinning the immediate exterior isolates $D$. The plus-shell estimate therefore bounds $U_D(x)$ on compact subsets of $D$. For the half space it equals the hard limit in [Aligned.md, (6)](Aligned.md): smooth tilts increase to any truncated constant exterior tilt from below off the boundary, and the error of a strip along a fixed part of the boundary tends to zero. The orientation of the wall does not affect $U_D$ by bulk rotational symmetry.

Suppose a Möbius map $T$ maps $D$ onto $D'$ on the compactified space, and $x$ is away from its pole. Put $\lambda_T=|\det DT|^{1/3}$. For a tilt supported away from the pole, the bulk covariance law transforms its test into
$$
 f^T=(f\,\lambda_T^{\Delta-3})\circ T^{-1},\qquad
 U_f(x)=\lambda_T(x)^\Delta U_{f^T}(Tx).
$$
For the second identity take a smooth observation of integral one concentrating at $x$. Its transformed integral tends to $\lambda_T(x)^\Delta$ by change of variables. The tilted point mean is continuous near $Tx$. A smooth cutoff deleting a shrinking ball about a pole away from $x$ changes $U_f(x)$ by a vanishing amount by GHS. The same holds for the inverse map. Thus the suprema transform exactly in both directions:
$$
 U_D(x)=\lambda_T(x)^\Delta U_{D'}(Tx). \tag{2}
$$
This uses positivity of the transformed tests. Taking a profile equal to infinity on a hypersurface is not required.

For the unit sphere take $T(x)=2(x+e_3)/|x+e_3|_2^2-e_3$. It maps the sphere to the plane at height zero, with $\lambda_T(x)=2/|x+e_3|_2^2$ and $|(Tx)_3|=|1-|x|_2^2|/|x+e_3|_2^2$. Consequently (2) gives precisely the right sides of (1) for $U_D$, by translations and dilations.

## Hard lattice boundaries attain the supremum

It remains to exclude a larger spin mean caused by microscopic pins. Move the wall by a fixed $\epsilon>0$ into $D$, respecting its shape, to obtain a smaller domain $D_\epsilon$ still containing $x$. Take a full-space tilt equal to $\lambda/s_r$ outside $rD_\epsilon$ and zero inside. Its scaled limit is at most $U_{D_\epsilon}(x)$ by the strip and truncation argument above. In unbounded exteriors truncate first at macroscopic radius $L$ about $x$, with scaled error at most $C L^{-\Delta}$ in the large-$r$ limit.

In the untruncated tilt pin the original exterior neighbours of $rD$. This raises the observed mean to at least the desired hard-wall mean, since the residual field inside is nonnegative. Its cost is bounded as in the proof of [Aligned.md, (6)](Aligned.md). More explicitly, ignore pins outside radius $Lr$ at cost $O(L^{-\Delta})$ in the scaled limit. The remaining one-site-thick surface fits in $O_{L,D}(1+r/\ell)^2$ cubes of radius at most $\ell$ where $s_\ell=s_r/\lambda$. For a sphere this follows by covering its tubular neighbourhood of width $O(\ell)$ by grid cells, using volume $O_D(r^2\ell)$ at large $\lambda$. For a plane the same count holds in the truncated ball. Assign pins to one patch each. Their centres are surrounded by homogeneous tilt in radius $c\epsilon r$. GHS bounds the cost by the sum of the single patch costs. Condition on each homogeneous cube boundary to apply the probability ratio bound. Condition also on a separate shell of macroscopic radius about the observation to keep the conditional mean $O(1/b_r)$. For fixed $L,\epsilon$ the total scaled cost has upper limit at most
$$
 C_{D,L,x}(1+\lambda^{1/y})^2 e^{-c\epsilon\lambda^{1/y}}+ C L^{-\Delta}.
$$
Let $\lambda\to\infty$ and then $L\to\infty$. This bounds the upper limit of the hard mean by $U_{D_\epsilon}(x)$, which tends to $U_D(x)$ by its explicit formula. The lower bound was proved before (2). This proves (1). Bounded lattice shifts of a digitized surface give the same limit by the identical argument.

## Interior joint moments

The same construction gives convergence for finite collections of tests $v_i\in C_c^\infty(D)$ strictly inside the domain. It applies also to slabs with two positive walls, using (6) of Aligned.md for their point means. A compact nonnegative exterior tilt produces a law stochastically dominated inside by the pinned lattice law, by conditioning on the immediate exterior spins. In a monotone coupling,
$$
 \mathbb E|X_r^{+}(v_i)-X_r^{f}(v_i)|
 \le s_r^{-1}\sum_z |v_i(z/r)|
       [m^+_{rD}(z)-m_{r,f}(z)] .
$$
By (1), the soft point limit and boundedness on compact subsets, the right side tends to
$\int |v_i|(U_D-U_f)$.
Choose exterior smooth tilts increasing pointwise to infinity throughout the open exterior, with compact support at each step and eventually dominating every smooth compact nonnegative exterior test. This integral then tends to zero. The same conclusion holds for increasing tilts with a point removed at a Möbius pole by the cutoff argument. Thus the pinned joint laws converge to the unique limit of the continuum tilted laws. For example, use the displayed coupling bound on bounded Lipschitz functions, then tightness from bounded exponential moments.

To justify moment convergence, for any finite signed linear combination of the tests, the moment generating function is bounded above by that for its absolute weights by expanding and using nonnegativity of spin products. Along the nonnegative ray GHS bounds the log moment generating function by the linear term plus half the zero-field variance of the same smear in the bulk at unit tilt. Both are uniformly bounded on compact subsets of the domain by the mean and pair estimates. This gives uniform integrability of all orders. Under a Möbius transformation carrying one of these domains to another, the limiting joint laws transform with $v_i^T=(v_i\,\lambda_T^{\Delta-3})\circ T^{-1}$ for tests off the pole, by applying the bulk transformation to the exhausting exterior tilts. This concerns interior spin observables and does not establish a boundary operator spectrum.

