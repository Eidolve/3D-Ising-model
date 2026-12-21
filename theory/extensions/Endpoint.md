# What the endpoint of a magnetic line measures

*Research note · 21 December 2026*

A magnetic field acts on a segment of the nearest-neighbour ferromagnetic Ising model in three dimensions at zero background field and critical coupling. The response at each site has poles at Lee–Yang zeros. At a fixed limiting zero of multiplicity $m$, the two endpoint sites each carry asymptotically $my/n$ of the residue, while the mean over the segment is $m/n$. The factor $y=(1-\eta)/2$ also governs the shift of that zero when one site is removed. We prove both statements under the scaling hypotheses below. They concern the field exponent $y$, distinct from the logarithmic endpoint free-energy coefficient $\gamma$.

## 1. Model, inputs and result

Use the infinite-volume free state. Abbreviate $\sigma_{i e_1}$ by $\sigma_i$ and write

$$
 S_n=\sum_{i=1}^n\sigma_i,\qquad Z_n(z)=\langle e^{zS_n}\rangle,\qquad
 f_{n,i}(z)=\frac{\langle\sigma_i e^{zS_n}\rangle}{Z_n(z)} .
$$

Write $G(x)=\langle\sigma_0\sigma_x\rangle$ in full lattice coordinates and $g(n)=G(ne_1)$. At a distinct positive imaginary zero $i\rho$ of $Z_n$, set $r_{n,i}(\rho)=\operatorname{Res}_{z=i\rho} f_{n,i}(z)$, with zero for a removable singularity. Let $m_n(\rho)$ be its multiplicity. Use the following two scaling hypotheses.

- **S1.** $g(n)=n^{-p}L(n)$, with $1<p<3/2$ and $L$ slowly varying. Write $a_n=n\sqrt{g(n)}$, $y=1-p/2$ and $\eta=p-1$.
- **S2.** At every order $k$, the spin correlations at $\lfloor n x_j\rfloor e_1$, divided by $g(n)^{k/2}$, converge locally uniformly at distinct real $x_j$ to continuous functions.

The proof uses multivariate Lee–Yang, GHS, and the sign and coupling monotonicity of even connected functions with the corrected proof of Camia, Jiang and Newman. For the assertion that infinitely many limiting zeros occur we assume $\liminf_n[-\kappa_4(S_n)]/a_n^4>0$. Neither a limiting amplitude for $L$ nor a mixing hypothesis is imposed. These arguments do not establish S1 or S2.

The variance-subtracted functions

$$
 W_n(w)=e^{-w^2\operatorname{Var}(S_n)/(2a_n^2)}Z_n(w/a_n)
$$

have an entire limit $W$ with positive imaginary zeros, as recalled below. Fix one such zero $i\zeta$ of multiplicity $m$. Choose an open interval $I$ containing $\zeta$, with positive lower endpoint, whose closure contains no other positive zero ordinate of $W$. Take $I$ bounded. For large $n$ it selects exactly $m$ zeros, counted with multiplicity. Define

$$
 B_{n,i}(I)=\sum_{\rho:\,a_n\rho\in I} r_{n,i}(\rho),
 \qquad
 P_n(I)=\prod_{\rho:\,a_n\rho\in I}\rho^{m_n(\rho)} ,
$$

where the sums and products run over distinct ordinates.

**Theorem.** There is a continuous nonnegative function $b_\zeta$ on $[0,1]$ such that

$$
 \max_{1\le i\le n}\left|nB_{n,i}(I)-b_\zeta(i/n)\right|\longrightarrow0,
 \quad \int_0^1 b_\zeta(x)\,dx=m,\qquad
 b_\zeta(0)=b_\zeta(1)=my .
$$

Furthermore,

$$
 \boxed{\displaystyle n\log\frac{P_{n-1}(I)}{P_n(I)}\longrightarrow my.}
$$

Here $P_{n-1}$ uses $a_{n-1}$ in the selection. For a simple limiting zero, the last formula gives $n\log(\rho_{n-1,j}/\rho_{n,j})\to y$ at its fixed rank $j$. A leading asymptotic $\rho_{n,j}\sim\zeta/a_n$ alone would not imply a first-difference limit at adjacent integers. For multiple limiting zeros the theorem controls the cluster of roots as a whole.

In particular the profile cannot be spatially uniform, since $1/4<y<1/2$. Its integral forces the density somewhere in the interior to exceed the spatial mean. The statement applies at each fixed limiting zero and makes no uniform claim at growing rank.

## 2. Exact finite-segment identities

Watanabe's Lemma 12.9 in [A Covering Conjecture for the First Lee–Yang Zero of the Ferromagnetic Ising Model](https://arxiv.org/pdf/2612.02542) gives a rooted zero measure for a finite graph with a common field. We need a field supported on only part of an infinite graph. Here is the extension.

For $\Re z>0$ put $A_\pm(z)=\langle\mathbf 1_{\{\sigma_i=\pm1\}} e^{z S_n}\rangle$. The polynomial $A_+(z)+uA_-(z)$ has no zero for $|u|<1$. For $u\ne0$ this follows by changing the field at $i$ to $z-\tfrac12\log u$ and removing a nonzero factor. Use strictly positive real fields outside the segment in a finite volume first. Send those fields to zero and then exhaust the lattice. Local uniform convergence and Hurwitz's theorem apply since the segment has finite support, and the value at each positive real $z$ is nonzero for $|u|<1$. For $u=0$ use a limit and positivity on the real axis. The same multivariate theorem with $u=1$ gives $Z_n(z)\ne0$ there. Thus $|A_-|\le |A_+|$ and $\Re f_{n,i}\ge0$ in the right half-plane. Spin reversal makes $f_{n,i}$ odd.

At a boundary pole write $f_{n,i}(i\rho+z)\sim c z^{-d}$. Nonnegative real part for all $|\arg z|<\pi/2$ forces $d=1$ and $c>0$. Each function is rational in $e^{2z}$ with limits $+1,-1$ as $\Re z\to+\infty,-\infty$, respectively. Subtract the pole terms on a period. The difference is rational without poles and finite at both ends, hence constant. Evaluating at the two ends shows that the constant is zero and that the residues sum to one. Summing over sites and using $\sum_i f_{n,i}=Z_n'/Z_n$ gives

$$
 f_{n,i}(z)=\sum_{0<\theta<\pi} r_{n,i}(\theta)\coth(z-i\theta),\qquad
 \sum_\theta r_{n,i}(\theta)=1,\qquad
 \sum_{i=1}^n r_{n,i}(\theta)=m_n(\theta).
$$

These sums use distinct zero ordinates in the indicated period. After replacing each column of multiplicity $m_n(\theta)$ by that many copies of its entries divided by $m_n(\theta)$, the matrix is doubly stochastic. The same formulas hold for a segment in a finite ferromagnet at zero background field.

Oddness and periodicity pair opposite poles. Expanding the partial fractions of $\coth$ in pairs yields

$$
 f_{n,i}(z)=2z\sum_{\rho>0}\frac{r_{n,i}(\rho)}{z^2+\rho^2}.
$$

The sum now includes every positive periodic copy, with its corresponding residue. To see the constant cancel, subtract the value at zero in each $\coth$ term before expanding. The resulting differences converge absolutely away from the poles. Coefficient comparison gives, for each integer $k\ge1$,

$$
 \kappa_{2k}(\sigma_i,S_n,\ldots,S_n)
 =2(-1)^{k-1}(2k-1)!\sum_{\rho>0} r_{n,i}(\rho)\rho^{-2k}. \tag{1}
$$

## 3. Anchoring one insertion

Let $U_{2k}$ be the connected functions of S2 at distinct positions. For $k\ge2$ define

$$
 C_k(x)=\int_{[0,1]^{2k-1}}U_{2k}(x,x_2,\ldots,x_{2k})\,dx_2\cdots dx_{2k},
 \qquad I_k=\int_0^1 C_k(x)\,dx.
$$

For every sequence $i_n/n\to x\in[0,1]$ we claim

$$
 \frac{n}{a_n^{2k}}\kappa_{2k}(\sigma_{i_n},S_n,\ldots,S_n)
 \longrightarrow C_k(x),\qquad
 \frac{\kappa_{2k}(S_n)}{a_n^{2k}}\longrightarrow I_k. \tag{2}
$$

Here is why anchoring a site, including the endpoint, preserves integrability. Write $u$ for the lattice connected functions with labelled arguments. For two labels $i,j$ and a remaining even set $D$ of at least two labels,

$$
 |u(i,j,D)|
 \le \sum_{\substack{A\subset D\\ |A|\ {\rm odd}}}
 |u(i,A)|\,|u(j,D\setminus A)|.
$$

In a finite graph differentiate $u(D)$ in the coupling between $i,j$, adding a bond of coupling zero if needed. The derivative equals $u(i,j,D)$ plus the products shown without absolute values. By the sign and monotonicity theorem the derivative and the products have the same weak sign, opposite to the first term. A self-interaction is constant, so if the selected sites coincide the derivative is zero and the argument still works. Then take the free limit.

At each split select a closest pair among the remaining labels in that node. Continue until only pairs remain. Every term is bounded by a matching product of $g$ on its edges. Each matched pair has a third label within its separation of at least one endpoint. Indeed the first split along the pair's common path selecting one endpoint must select a different label as its partner, and the selected gap was minimal. Such a split exists because each child contains a selected label.

Order the $2k$ positions and denote their successive lattice gaps by $d_j$. Write
$2^{-\ell_j-1}<(1+d_j)/n\le 2^{-\ell_j}$.
At fixed anchor and label order, these gaps uniquely determine all the positions. The number of tuples in the indicated sectors, divided by $n^{2k-1}$, is at most $C_k' 2^{-\sum_j\ell_j}$, also for zero gaps. Fix $p<p'<3/2$. Regular variation gives $g(d)/g(n)\le C((1+d)/n)^{-p'}$. For each level $h\ge1$, join consecutive labels across gaps with $\ell_j\ge h$. Let $J_h$ count joined gaps and $E_h$ count matched pairs inside the resulting components. A two-label component contains no matched pair by the third-label property. For each size $s\ge3$, $\lfloor s/2\rfloor\le 2(s-1)/3$, so $E_h\le2J_h/3$. Bounding an edge by the largest gap on its span, the normalized contribution of a sector is at most

$$
 C_k''2^{-\sum_h(J_h-p'E_h)}
 \le C_k''2^{-(1-2p'/3)\sum_j\ell_j}.
$$

This summable bound is independent of the anchor. It removes the neighbourhood of every collision with uniformly vanishing error. Away from those collisions S2 gives Riemann convergence. The same bound holds for the continuous integrals by the limit away from collisions. This proves continuity of $C_k$, uniformity of the first limit in (2) in the sequential sense, and the second limit by averaging.

The scaling in S1–S2 gives homogeneity of $U_{2k}$ of degree $-kp$. Consequently

$$
 \int_{[0,b]^{2k}}U_{2k}=b^{2ky}I_k .
$$

A direct way to evaluate the boundary term is to partition the domain by which coordinate is maximal. Fubini and scaling give $2k\int_0^b s^{2ky-1} C_k(1)\,ds$ for the same integral. Reflection symmetry gives the other end. Thus

$$
 \boxed{C_k(0)=C_k(1)= y I_k.} \tag{3}
$$

This step requires absolute integrability with a fixed endpoint, established above. It avoids differentiating any lattice asymptotic.

## 4. Limiting zeros and their local weights

For clarity we give the properties of the limiting spectrum used here. The paired Hadamard product for the even exponential-type function $Z_n$, with all zeros imaginary and $Z_n(0)=1$, gives

$$
 W_n(w)=\prod_{\rho>0}
 \left[(1+w^2/(a_n\rho)^2)e^{-w^2/(a_n\rho)^2}\right]^{m_n(\rho)} .
$$

By (1)–(2), $\sum_\rho m_n(\rho)(a_n\rho)^{-4}=O(1)$. This gives a common zero-free disk around zero and local boundedness of $W_n$ by $|(1+u)e^{-u}|\le e^{|u|^2/2}$. All subsequential limits agree near zero by their cumulants in (2), hence on the whole plane. On the real axis the limits are strictly positive by $\log(1+u)\ge u-u^2/2$ for $u\ge0$. The normalized functions therefore converge locally uniformly to $W$, and Hurwitz's theorem gives convergence of the roots with multiplicity on compact sets bounded away from limiting zeros on their boundaries.

The argument for an isolated zero can proceed directly to the next paragraph on the local measures. To see that infinitely many such zeros occur, one may use the fourth-cumulant input stated in Section 1. Under that hypothesis $H(t)=-\log W(t)$ has a positive fourth Taylor coefficient.

For two adjacent equal segments at field $h>0$, the difference of the joint log moment generating function and the sum of the two individual logarithms lies between zero and $h^2$ times their zero-field covariance. This follows by integrating the mixed covariance over the two fields and using ferromagnetic positivity and GHS. The adjacent covariance is $O(a_n^2)$ by counting at most $d$ pairs at each separation $d\le 2n$. Taking $h=t/a_n$ and sending $n$ to infinity gives
$2H(t)\le H(2^y t)\le2H(t)+C t^2$.
Because $2y<1$, iteration gives $H(t)=O(t^{1/y})$ for large $t$ and gives a matching lower bound by iterating from a small positive interval where the fourth coefficient controls $H$. If the limiting zero set were finite, the paired product would yield a finite product times $\exp(-c w^4)$ with $c\ge0$. Indeed the logarithm of every factor with $a_n\rho>B>2|w|$ is $-w^4/(2(a_n\rho)^4)+O(|w|^6/(a_n\rho)^6)$, with the summed error $O(|w|^6/B^2)$. For $c>0$ the real growth of $H$ would be quartic, and for $c=0$ it would be at most quadratic. Both alternatives contradict $2<1/y<4$.

For the site-resolved limit use the positive measures
$$
 \mu_{n,i}=n\sum_{\rho>0} r_{n,i}(\rho)(a_n\rho)^{-6}\delta_{(a_n\rho)^{-2}},
 \qquad
 \nu_n=\sum_{\rho>0}m_n(\rho)(a_n\rho)^{-6}\delta_{(a_n\rho)^{-2}} .
$$

Both kinds of measure have support on a fixed compact interval by the common zero-free disk. Their moments of order $\ell\ge0$ are given by (1)–(2) with $k=3+\ell$, divided by $2(-1)^{k-1}(2k-1)!$. The total masses are uniformly bounded. Polynomial approximation gives weak convergence $\mu_{n,i_n}\to\mu_x$ whenever $i_n/n\to x$ and $\nu_n\to\nu$. The limiting $\mu_x$ is weakly continuous in $x$ by continuity of all $C_k$ and the same uniform approximation. By (3),

$$
 \mu_0=\mu_1=y\nu .
$$

Near $\zeta^{-2}$ the limiting $\nu$ is a single atom of mass $m\zeta^{-6}$ by convergence of the zeros. Take a continuous cutoff in the reciprocal-square variable which is one on a neighbourhood of $\zeta^{-2}$ and vanishes off a slightly larger neighbourhood, both inside the image of $I$. Multiply it by the inverse cube of that variable, extended by zero near zero. On integration this recovers $nB_{n,i}(I)$ exactly for every sufficiently large $n$. Thus the limits define the claimed continuous $b_\zeta$ with endpoint values $my$. Convergence is uniform over sites by compactness and the sequential statement. The exact column sum and Riemann convergence give $\int_0^1 b_\zeta=m$.

## 5. Removing a single site

The exact identity
$$
 \frac{Z_{n-1}(z)}{Z_n(z)}=\cosh z\,\big[1-\tanh z\, f_{n,n}(z)\big]
$$
follows by inserting $e^{-z\sigma_n}$. Take a small positively oriented circle $\Gamma$ about $i\zeta$, enclosing no other limiting zeros or zero itself, with all other limiting zeros outside a neighbourhood of the closed disk. Put $z=w/a_n$ on $\Gamma$. The zeros of $Z_{n-1}(w/a_n)$ inside correspond to $P_{n-1}(I)$ because $a_{n-1}/a_n\to1$.

Uniformly on this contour, expanding the paired partial fractions to first order gives
$$
 f_{n,n}(w/a_n)=\frac{w}{a_n}\sum_{j=1}^n g(n-j)+O(a_n/n)=O(1/a_n).
$$

Indeed $|1+w^2/(a_n\rho)^2|$ is bounded away from zero there by convergence of the scaled roots and compactness, so the remainder is at most $C a_n^{-3}\sum_{\rho>0} r_{n,n}(\rho)\rho^{-4}=O(a_n/n)$ by (1)–(2). The linear coefficient is bounded since $p>1$, and $a_n^2/n=n g(n)\to0$.

Use a branch of $\log w$ on the disk. The ratio in the site-removal identity is uniformly close to one on $\Gamma$. The argument principle, followed by integration by parts on the contour, gives

$$
 \log\frac{P_{n-1}(I)}{P_n(I)}
 =-\frac{1}{2\pi i}\oint_\Gamma
    \log\!\left(\frac{Z_{n-1}(w/a_n)}{Z_n(w/a_n)}\right)\frac{dw}{w}.
$$

The $\log\cosh$ term integrates to zero. Expanding the remaining logarithm on the contour has uniform error $O(a_n^{-4})$. Evaluation of the linear term by its residues gives
$$
 \log\frac{P_{n-1}(I)}{P_n(I)}
 =\sum_{a_n\rho\in I} r_{n,n}(\rho)\frac{\tan\rho}{\rho}
    +O(a_n^{-4}).
$$

Now $n/a_n^4\to0$ by $p<3/2$, and $\tan\rho/\rho\to1$ uniformly for the selected roots. The endpoint result proves the adjacent-length limit.

## 6. How to measure the residue

For a simple zero $i\rho$ of $Z_n$ the endpoint residue has the formulas

$$
 r_{n,1}(\rho)=
 \frac{\langle\sigma_1\sin(\rho S_n)\rangle}
 {\langle S_n\sin(\rho S_n)\rangle}
 =\frac{\langle\cos(\rho S_{n-1})\rangle}
 {\sin\rho\,\langle S_n\sin(\rho S_n)\rangle}
 \quad(\sin\rho\ne0).
$$

The first equality is the numerator divided by $Z'_n(i\rho)$, and the second follows by removing site 1 and using translation invariance. The first expression needs only a joint histogram of the endpoint spin and total segment spin. The second uses separate length-$n$ and length-$(n-1)$ histograms. Both work at zero real field. If the field at site $i$ is multiplied by $w_i$ then at unit weights the implicit derivative of a simple root is $-\partial_{\log w_i}\log\rho=r_{n,i}(\rho)$. A multiple zero requires a contour sum of residues instead of a ratio of two possibly vanishing quantities.

For a fixed simple limiting root the two sequences
$$
 1-2n\,r_{n,1}(\rho_{n,j}),\qquad
 1-2n\log(\rho_{n-1,j}/\rho_{n,j})
$$
therefore both approach $\eta$ under the stated hypotheses. The two sequences use different measurements but can have strongly correlated errors. The proof gives no rate in $n$ and no bound on finite-torus or empirical errors. A finite graph with identical local couplings does satisfy the exact formulas in Sections 2 and 6. Taking a large-volume limit for the endpoint statistic requires additional estimates if the segment and ambient dimensions grow together.

## 7. A fourth-order observable that needs no isolated root

The next identities give a separate route through real zero-field data. No scaling limit of higher correlations is required. Put
$$
 K_n=-\kappa_4(S_n),\qquad D_n=-\kappa_4(\sigma_n,S_n,S_n,S_n),\qquad
 c_n=\langle \sigma_n S_n\rangle.
$$

By (1) the ratio $D_n/K_n$ is the mean endpoint weight of the roots, using inverse fourth powers as weights and dividing each residue by multiplicity when a repeated root is listed separately. In terms of distinct ordinates,
$$
 \frac{D_n}{K_n}=
 \frac{\sum_{\rho>0}r_{n,n}(\rho)\rho^{-4}}
 {\sum_{\rho>0}m_n(\rho)\rho^{-4}}.
$$

There is an exact relation involving only two consecutive lengths and an endpoint susceptibility,
$$
 \boxed{4D_n=K_n-K_{n-1}+12c_n^2-8c_n+2.} \tag{4}
$$

Indeed $S_{n-1}=S_n-\sigma_n$. In the multilinear expansion of $-\kappa_4(S_{n-1})$, the negative cumulants with two, three and four copies of $\sigma_n$ are $2c_n^2, 2c_n, 2$, respectively, by $\sigma_n^2=1$ and spin symmetry. The binomial coefficients give (4). One can also measure $D_n=3c_n\langle S_n^2\rangle-\langle\sigma_n S_n^3\rangle$ directly.

**Proposition.** Suppose the line susceptibility is finite. If $K_n/n\to\infty$, then
$$
 \sum_{n=1}^N \frac{D_n}{K_n}=\tfrac14\log K_N+o(\log N).
$$
If $K_n=n^{4y+o(1)}$ with $y>1/4$, the error is bounded and the logarithmic mean on division by $\log N$ tends to $y$. In the same regime the pointwise limit $nD_n/K_n\to y$ holds if and only if $K_n$ is regularly varying with index $4y$. Under S1–S2 with the fourth-cumulant lower bound this regular variation follows from (2).

**Proof.** Lebowitz's inequality makes all negative fourth connected spin contributions nonnegative. Grouping their ordered labels by diameter $d$ and translating the minimum to zero yields $K_n=\sum_{d<n}(n-d)h_d$ with $h_d\ge0$, $h_0=2$. Thus $K_n\ge2n$ and its increments are nondecreasing. By (1),
$$
 D_n\le 6c_n\rho_{n,1}^{-2}\le 6c_n\sqrt{K_n/12},
 \qquad K_n\le 3\operatorname{Var}(S_n)^2=O(n^2).
$$
The sequence $c_n$ is bounded by the line susceptibility. Hence $u_n=(K_n-K_{n-1})/K_n\le4D_n/K_n=O(n^{-1/2})$. For $n\ge2$ these quantities lie in $[0,1)$ and $\sum_{n=2}^N u_n\le\log(K_N/K_1)=O(\log N)$. On each dyadic interval $2^j\le n<2^{j+1}$ the sum of $u_n^2$ is consequently $O((1+j)2^{-j/2})$. Summing the Taylor errors in $-\log(1-u_n)$ gives $\sum_{n=2}^N u_n=\log K_N+O(1)$. The contribution of the extra terms of (4) is $O(\sum_{n\le N}1/K_n)$, which is $o(\log N)$ under the first growth condition and bounded under the stronger one.

For the pointwise assertion, regular variation and the monotone increments of $K_n$ give $n u_n\to4y$. To see this, bound $K_n-K_{n-1}$ between the two secant slopes on the adjacent intervals with endpoints $\lfloor(1-\epsilon)n\rfloor,n,\lceil(1+\epsilon)n\rceil$, divide by $K_n/n$ and let $\epsilon$ decrease to zero after $n\to\infty$. Equation (4) then gives $nD_n/K_n\to y$. Conversely that limit implies $n u_n\to4y$ because $n/K_n\to0$. For each $b>1$, summing $-\log(1-u_j)=(4y+o(1))/j$ from $n+1$ through $\lfloor bn\rfloor$ yields $K_{\lfloor bn\rfloor}/K_n\to b^{4y}$, with the same argument in reverse for $0<b<1$. This proves the equivalence.

Thus two physically different readouts of $y$ are available. The first follows a single spectral group and uses its local residue. The second averages over the whole zero set through a fourth connected moment and has a logarithmic-mean form under weaker assumptions. In a short segment the correction in (4) can be large. Its relative contribution to $nD_n/K_n$ is controlled only by $O(n/K_n)$ when the line susceptibility is finite.

## Sources and scope

- Y. Watanabe, [A Covering Conjecture for the First Lee–Yang Zero of the Ferromagnetic Ising Model](https://arxiv.org/abs/2612.02542), Lemma 12.9. The model studied there has a common field. Its rooted measure is the finite-graph precedent for Section 2.
- F. Camia, J. Jiang and C. M. Newman, [Monotonicity of Ursell functions in the Ising model](https://arxiv.org/abs/2207.12247) and [Erratum](https://arxiv.org/abs/2611.09151). The sign and coupling monotonicity of the even connected functions enter Section 3.
- P. Ghosal and G. Remy, [Quantum unique ergodicity and the critical crossover for 1-d Gaussian band matrices](https://arxiv.org/abs/2611.15085). Their use of derivatives of an entire function to encode spatial information motivated looking at local responses. The present proof uses ferromagnetic inequalities in place of the random-matrix assumptions.
