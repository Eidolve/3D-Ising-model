# Constructing positive layer quadrature from periodic samples

The positive approximation in [Relative.md](Relative.md) has an implementation that does not ask for a Perron vector or a basis of the transfer eigenspaces. It uses independent configurations of one finite periodic model and scalar entries of a finite-thickness transfer. The number of sampled configurations can exceed the final rank at high accuracy. The result counts these inputs explicitly.

Keep the hypotheses and notation of [Relative.md](Relative.md), put $\mathcal T=T^{\otimes k}$, $b=k(q/s)^2$, $w=\log(1/\epsilon)$ and take $4\le s\le q$. Let
$$
 l=\lfloor s/4\rfloor,\qquad u=\lfloor s/2\rfloor,\quad v=s-u,\quad j=u-l,\quad j'=v-l.
$$
All three of $l,j,j'$ are at least $s/8$. With probability at least $0.9$ the following construction yields a positive sum approximating $\mathcal T^s$ entrywise to relative error $\epsilon$, with at most
$$
 \exp\left(C\min\left\{kq^2,\ b+
     \left(\frac{\sqrt{k}q}{s} w\right)^{2/3}\right\}\right)
 \tag{1}
$$
terms. This matches the order of the lower bound on log rank. For $s<4$ the decomposition by an endpoint already has this order.

## 1. Finite data and output

* Sample $M=\lceil e^{C_1 b}\epsilon^{-2}\rceil$ independent configurations $z_i$ from the marginal of one layer of the $2l$-periodic system, with the $k$ copies independent. Its probability is proportional to $\mathcal T^{2l}(z_i,z_i)$. At period two both interlayer bonds are counted.
* Form the $M$-by-$M$ matrix
  $$
  G_{ih}=\frac{\mathcal T^{2l}(z_i,z_h)^2}
          {\mathcal T^{2l}(z_i,z_i)\mathcal T^{2l}(z_h,z_h)}.
  $$
  Use its top $d$ eigenvectors, where $d$ is the minimum of $M$ and the ceiling of (1) with sufficiently large constant. Associate to row $i$ its $d$ coordinates given by these eigenvectors weighted by the square roots of the corresponding eigenvalues. Append the scalar $1$ minus the squared Euclidean norm of these coordinates.
* Replace the uniform weights $1/M$ by nonnegative weights $c_i$ summing to one with the same mean of these $d+1$ coordinates. At most $d+2$ weights are necessary. While more remain, move along an affine dependence of the active rows until a coefficient first vanishes, preserving their weighted mean. If $d=M$ use the original sample weights.
* Return, up to one common normalization, the kernel
  $$
  K(x,y)=\sum_i c_i\,
   \frac{\mathcal T^u(x,z_i)\mathcal T^v(z_i,y)}
        {\mathcal T^{2l}(z_i,z_i)}. \tag{2}
  $$
  Fix the common factor by matching $\mathcal T^s(x_*,x_*)$ at the all-plus configuration $x_*$.

Thus the selection needs $O(M^2)$ scalar kernel evaluations and linear algebra on the sample. A requested entry of (2) uses two more evaluations per retained node, with the diagonal denominators already available. Each $k$-copy entry is a product of $k$ one-copy entries. These costs count kernel calls. Evaluating a kernel with specified layers of both signs can itself be expensive.

## 2. Why a sample average can give relative errors on rare entries

For the proof only, write $\mathcal A=\mathcal T/\lambda_1^k$, $Z=\operatorname{tr}\mathcal A^{2l}$ and let $\Pi$ denote the stationary law of the product system. Define unit vectors and unit Frobenius norm matrices by
$$
 f_z=\mathcal A^l(\cdot,z)/\sqrt{\mathcal A^{2l}(z,z)},\qquad B_z=f_z f_z^{\mathsf T}.
$$
Then $G$ is the Gram matrix of the $B_{z_i}$ in Frobenius norm. The sample law gives $E B_z=\mathcal A^{2l}/Z$. The expected squared Frobenius error of $\overline B=M^{-1}\sum_i B_{z_i}$ is at most $1/M$. With probability at least $0.9$ its error is at most $\sqrt{10/M}$.

For any matrix error $E$, Cauchy–Schwarz gives
$$
 \frac{|(Z\mathcal A^j E\mathcal A^{j'})(x,y)|}{\mathcal A^s(x,y)}
 \le \frac{Z\sqrt{\mathcal A^{2j}(x,x)\mathcal A^{2j'}(y,y)}}{\mathcal A^s(x,y)}
       \|E\|_F\le e^{C_2 b}\|E\|_F.
$$
Indeed $Z\le e^{C b}$ by [Spectrum.md, (1)](Spectrum.md), while the diagonals are at most $e^{C b}\Pi(x),e^{C b}\Pi(y)$ respectively and the denominator is at least $e^{-C b}\sqrt{\Pi(x)\Pi(y)}$ by the uniform density bound there. For the true mean this operation yields $\mathcal A^s$ exactly. For a positive weighted average it gives (2) up to a common scalar. Take $\tau=\epsilon e^{-C_2 b}/16$ and choose $C_1$ so $\sqrt{10/M}\le\tau$.

## 3. Reducing the number of nodes without knowing the eigenfunctions

In the proof project each $f_z$ onto energies $F_i\le B=C_3(b+w)/s$ of the product transfer. The squared norm discarded is bounded by
$$
 e^{-lB}\frac{\mathcal A^l(z,z)}{\mathcal A^{2l}(z,z)}
 \le e^{-lB+C b}
$$
using the diagonal density bounds, or just the vacuum term for the denominator. Hence $B_z$ is within Frobenius distance $\tau$ of a common subspace of dimension at most $N_k(B)^2$ by taking $C_3$ large. By [Relative.md, (2)](Relative.md) this dimension is bounded by (1), adjusting $C$.

It follows that projecting the sample onto its own $d$ principal directions leaves mean squared residual at most $\tau^2$. Those projections in orthonormal coordinates are exactly the eigenvector coordinates used in Section 1. The extra scalar is the individual squared residual. Its inclusion ensures that the new weights also have mean squared residual at most $\tau^2$, even if they concentrate on atypical samples. The projected means agree. Therefore
$$
 \left\|\sum_i c_i B_{z_i}-\overline B\right\|_F\le 2\tau .
$$
The total Frobenius error is bounded by $3\tau$ on the event of Section 2. After smoothing the relative error at every entry is at most $3\epsilon/16$ before matching at $x_*$. The final matching changes the ratio to one between $(1-3\epsilon/16)/(1+3\epsilon/16)$ and its reciprocal. The desired tolerance follows.

This avoids a union bound over the $2^{2kq^2}$ possible endpoint pairs. In particular at $s=q$, fixed $k$ and fixed accuracy, both sample size and retained size are bounded independently of the area. Reading each configuration and obtaining the finite-thickness kernels still depend on the lattice size.
