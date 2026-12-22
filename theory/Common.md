# A separation between ordinary and nonnegative rank at long distances

Consider the critical cylinder and field window of [Spectrum.md](Spectrum.md), now at **large** separations $s/q$. Write $\pi$ for the stationary layer law, $P$ for its reversible transition matrix, $J_s(x,y)=\pi(x)P^s(x,y)$, and
$$
 \rho=\exp(-s E_2),\qquad E_2=\log(\lambda_1/\lambda_2)\asymp q^{-1}.
$$
For $k$ independent copies, group all left layers together and all right layers together. As in [Channel.md](Channel.md), $r_\epsilon$ and $r_\epsilon^+$ denote the least ordinary rank and nonnegative rank of a **probability table** within total variation $\epsilon$ of $J_s^{\otimes k}$. The output must be nonnegative in both problems. Only the ordinary factorization may have cancellations.

Uniformly for $s\ge C_0 q$ with $C_0$ sufficiently large and $0<\epsilon<1$, let $d=-\log(1-\epsilon)$. Then
$$
 \boxed{\begin{aligned}
 c k\rho-C(\sqrt{kd}+d)
  &\le\log r_\epsilon^+\le C k\rho+C\log(2/\epsilon),\\
 c k\rho^2-3d
  &\le\log r_\epsilon\le C\big[k\rho^2+\log(2/\epsilon)\big]\log(1/\rho).
 \end{aligned}} \tag{1}
$$
Constants may depend on the input estimates and the fixed field window. At fixed error when $k\rho^2\to\infty$, the positive mixture costs order $k\rho$ in log rank. By Section 5 the ordinary log rank is of order $k\rho^2\log(1/\rho)$, smaller by a factor of order $1/(\rho\log(1/\rho))$ as $\rho\to0$. The transition out of the product regime occurs at copy scale $\rho^{-2}=e^{2sE_2}$. Indeed if $k\rho^2\to0$, (2) and tensorization bound the total variation distance to independent stationary vectors by
$$
 \tfrac12\sqrt{(1+C\rho^2)^k-1}\to0 .
$$
Thus rank one suffices for either problem at any fixed error. Conversely the second lower bound in (1) forces the error of every product approximation to tend to one when $k\rho^2\to\infty$. Section 6 gives the exact transition curve for any fixed rank.

[The limiting error at a specified positive rank](Budget.md) determines the intermediate case $\log r^+ / \sqrt k\to c$, including a field-dependent coefficient at fixed width.

The Shannon mutual information of one pair is of order $\rho^2$, while the infimum of $I(X,Y;Z)$ over finite hidden variables making $X,Y$ conditionally independent (Wyner common information) is of order $\rho$. We prove the fixed-error separation directly, without relying on an asymptotic source coding theorem.

The dimension-specific work enters through the uniform spectral bounds in Section 1. At a fixed transverse size the long-distance arguments apply to any finite reversible chain with positive transfer spectrum and a unique stationary state, with constants depending on the chain. In particular a single two-state chain already exhibits the two rank costs. Uniformity as the layer size diverges is the issue for the 3D model.

## 1. One bounded slow mode and a uniform kernel estimate

The only physical inputs needed here are $E_2\asymp 1/q$ and the bound $\sup_x R_q(x,x)\le C$ for $R_j(x,y)=P^j(x,y)/\pi(y)$, established in [Spectrum.md, (1) and Section 2](Spectrum.md). In the real orthonormal eigenbasis in $L^2(\pi)$,
$$
 H_j(x,y)=R_j(x,y)-1=\sum_{i\ge2} e^{-jE_i}\phi_i(x)\phi_i(y).
$$
For $j\ge q$ this is positive semidefinite and
$$
 |H_j(x,y)|\le\sup_z H_j(z,z)
 \le e^{-(j-q)E_2}\sup_z H_q(z,z)\le C e^{-j E_2}.
 \tag{2}
$$
The term $i=2$ at $j=q$ gives $\|\phi_2\|_\infty\le B$ uniformly, for some $B\ge1$. Thus there is a bounded centred observable with variance one and correlation $\mathbb E_{J_s}\phi_2(X)\phi_2(Y)=\rho$.

For example, independently on each side output a random sign of conditional mean $\phi_2(x)/B$. The resulting two signs have uniform marginals and correlation $\gamma=\rho/B^2$, hence joint mass $(1+\gamma ij)/4$ for $i,j=\pm1$. This channel makes the slow mode visible in a fixed alphabet. The one-copy mutual information is at least $c\rho^2$ by Pinsker and data processing, and at most $C\rho^2$ by (2) and the chi-squared bound.

## 2. A converse for positive mixtures at fixed error

Write $\mathcal P=J_s^{\otimes k}$. Let $Q$ be an admissible approximation of nonnegative rank $r$, so under $Q$ the two full vectors are independent given a variable $Z$ with at most $r$ values. Let $c_*=\sum\min(\mathcal P,Q)\ge 1-\epsilon$ and form the probability law $L=\min(\mathcal P,Q)/c_*$. Then
$$
 D(L\Vert\mathcal P)\le d,\qquad D(L\Vert Q)\le d.
$$
Extend $L$ to $Z$ with the posterior from $Q$. The second divergence is unchanged by this extension. Conditional independence under $Q$ and the entropy chain rule then imply $I_L(X^k;Y^k\mid Z)\le d$. In the rest of this section expectations and informations refer to $L$.

Put $V_i=(X_i,Y_i)$, $U_i=(Z,V_1,\ldots,V_{i-1})$. Two chain-rule estimates give
$$
 \sum_i I(X_i;Y_i\mid U_i)\le d,\qquad
 \sum_i\mathbb E D(L_{V_i\mid U_i}\Vert J_s)
 = I(V^k;Z)+D(L\Vert\mathcal P)\le\log r+d. \tag{3}
$$
For the first, in the entropies of the two separate vectors given $Z$, conditioning on the other vector's history only decreases entropy. The joint vector entropy already uses both histories.

Write $f=\phi_2$. Replacing the $i$-th pair law by its marginal under $L$ changes the sum of the $k$ product expectations by at most $B^2\sqrt{2kd}$, by Pinsker, $\sum_i D(L_{V_i}\Vert J_s)\le d$ and Cauchy–Schwarz. Replacing each conditional product expectation given $U_i$ by the product of the two conditional means costs at most another $B^2\sqrt{2kd}$ by (3). Each conditional mean has square at most $2B^2 D(L_{V_i\mid U_i}\Vert J_s)$ by centring and Pinsker. Thus
$$
 k\rho\le 2B^2\sqrt{2kd}+2B^2(\log r+d).
$$
This proves the first lower bound in (1). In particular, if $\log r$ is less than a sufficiently small constant times $k\rho$, the total variation error is at least $1-\exp(-c k\rho^2)$.

For exact conditional independence with the original single-pair law, the same calculation yields $I(X,Y;Z)\ge \rho/(2B^2)$ for any finite such $Z$. Conversely take the actual middle layer at time $u=\lfloor s/2\rfloor$, with $v=s-u$. The information cost is $I_u+I_v-I_s\le C\rho$ by (2), as asserted.

## 3. The matching positive upper bound

Use the same middle layer to generate product laws conditionally on its value $z$. By reversibility the density is $R_u(z,x)R_v(z,y)$ relative to $\pi\otimes\pi$. Its squared $L^2$ norm is
$$
 R_{2u}(z,z)R_{2v}(z,z)\le e^{C\rho}
$$
by (2). For $k$ copies draw $D$ independent vectors of middle layers from $\pi^{\otimes k}$. The equal-weight empirical mixture has mean density equal to the target and expected squared $L^2$ error at most $e^{C k\rho}/D$. Thus some mixture has total variation at most $e^{C k\rho/2}/(2\sqrt D)$. This gives the claimed upper bound.

## 4. An ordinary factorization with nonnegative output

Take the **entrywise** square root $K=\sqrt{R_s}$ as a kernel on $L^2(\pi)$. Write $\sigma_i$ for its singular values in decreasing order. We have
$$
 \sum_i\sigma_i^2=1,\qquad
 \sum_{i\ge2}\sigma_i\le C\rho . \tag{4}
$$
Indeed $\|H_s\|_\infty\le C\rho\le1/2$ by choice of $C_0$. Expand the square root of $1+H_s$ in an entrywise binomial series. Each Hadamard power $H_s^{\circ n}$ is positive semidefinite, hence its trace norm is its trace $\sum_x\pi(x) H_s(x,x)^n\le(C\rho)^n$. This bounds the trace norm of $K-1$ by $C'\rho$, where $1$ denotes the constant rank-one kernel. The singular-value tail beyond the first is at most this rank-one approximation error in trace norm.

Set $\alpha=1/\log(1/\rho)\le1/2$. By (4),
$$
 \sum_i(\sigma_i^2)^{1-\alpha}
 \le 1+(C\rho)^{2-2\alpha}\le e^{C'\rho^2}.
$$
For $K^{\otimes k}$ keep only singular values whose squares are at least $e^{-w}$. At most $e^w$ remain. The sum of discarded squares is at most
$\exp(C' k\rho^2-\alpha w)$ by tensorization. Choose
$w=(C'k\rho^2+2\log(2/\epsilon))/\alpha$
and normalize the truncated kernel $G$ to unit $L^2$ norm. Its distance from $K^{\otimes k}$ is at most $\epsilon$, by the triangle inequality and the discarded norm. Use $G^{\circ2}$ as density relative to the product of the two stationary marginals. It is nonnegative and has integral one. The total variation error is at most $\epsilon$ by factoring the difference of squares and Cauchy–Schwarz. Its ordinary rank is at most $e^{2w}$ by multiplying the two factorizations entrywise. This proves the upper bound in (1).

For the lower bound apply the sign channel of Section 1 independently to both sides and all copies. This cannot raise total variation or ordinary rank. On one sign pair, the largest affinity with a product law is the top singular value of its entrywise square-root probability matrix,
$$
 \frac{\sqrt{1+\gamma}+\sqrt{1-\gamma}}2\le e^{-\gamma^2/8}.
$$
For $k$ copies the top singular value is its $k$-th power, even allowing dependencies within each side. The Hölder bound in [Channel.md, Section 2](Channel.md) now gives $r_\epsilon\ge (1-\epsilon)^3\exp(k\gamma^2/4)$, proving (1).

The construction establishes ranks using the actual transition data. It does not bound the computational cost of obtaining the eigenfunctions or generating a middle layer.

## 5. Recovering the logarithm in the ordinary-rank lower bound

At fixed error the logarithmic factor in Section 4 is necessary. More precisely, for an absolute constant depending only on the same physical bounds,
$$
 \boxed{\displaystyle
 k\rho^2\ge C(1+d)\quad\Longrightarrow\quad
 \log r_\epsilon\ge c k\rho^2\log(1/\rho).} \tag{5}
$$
The key point is to measure an entire even Fourier level simultaneously. A small error in total variation can spoil each tiny high-order coefficient individually. The sum used here is large and positive on the typical set, and cannot be very negative anywhere.

Use the binary channel of Section 1. Write $P_*$ for the $k$-pair binary target on sign vectors $x,y$ and $Q_*$ for the image of any admissible approximation of rank $r$. The two target marginals are uniform. Put $L=8e^d$ and zero out the rows and columns of $Q_*$ whose respective original marginals exceed $L2^{-k}$. Write $Q_0$ for the resulting subprobability table. It still has rank at most $r$, and $2^k Q_0$ has operator norm at most $L$ by its row and column sums.

Put $T=\sum_{i=1}^k x_i y_i$ and $D_*=\{T\ge k\gamma/2\}$. The independent signs $x_i y_i$ under $P_*$ have mean $\gamma$, so $P_*(D_*^c)\le e^{-k\gamma^2/8}$. The target mass of the omitted rows and columns together is at most $2/L$ by counting them. Thus
$$
 Q_0(D_*)\ \ge\ 1-\epsilon-2/L-e^{-k\gamma^2/8}
 \ \ge\ e^{-d}/2
$$
when $k\gamma^2$ exceeds a large enough constant times $1+d$.

For a positive even integer $m\le k$ set
$$
 K_m(T)=\sum_{|S|=m}\prod_{i\in S} x_i y_i .
$$
The matrix with entries $2^{-k}K_m(T)$ is the orthogonal projection onto the degree-$m$ Walsh characters. Consequently
$$
 \left|\sum_{x,y}Q_0(x,y)K_m(T)\right|\le rL, \tag{6}
$$
by pairing this projection with $2^k Q_0$, whose trace norm is at most $rL$.

These Krawtchouk polynomials have the recurrence
$T K_j=(j+1)K_{j+1}+(k-j+1)K_{j-1}$, obtained by inserting or removing one coordinate, with $K_0=1$ and $K_1=T$. Hence $m! K_m$ is the monic characteristic polynomial of the tridiagonal matrix of size $m$ with diagonal zero and successive off-diagonal entries $\sqrt{j(k-j+1)}$, $1\le j<m$. All its roots are in $[-2\sqrt{km},2\sqrt{km}]$ by the row sum bound.

Choose $m$ even in $[k\gamma^2/2048,k\gamma^2/1024]$, which is possible under the size hypothesis of (5) with $C$ large. On $D_*$ every factor of the monic polynomial is at least $k\gamma/4$. Outside the interval of roots the polynomial is nonnegative since $m$ is even. Inside that interval every factor has magnitude at most $4\sqrt{km}\le k\gamma/8$. Therefore (6) gives
$$
 rL\ \ge\ \frac{(k\gamma/4)^m}{m!}
       \left(\frac{e^{-d}}2-2^{-m}\right)
 \ \ge\ \left(\frac{256}{\gamma}\right)^m \frac{e^{-d}}4 .
$$
The last inequality uses $m!\le m^m$ and a sufficiently large $C$. Taking logs and using $\gamma=\rho/B^2$ proves (5). Thus the distinction between nonnegative output and nonnegative factors changes the order of the optimal log rank in this regime.

## 6. Exact transition for every fixed rank

There is a specific transition curve. Write $\Phi_{\rm N}$ for the standard normal distribution function and
$$
 v_k=k(S_{2s}-1)=k\,\mathbb E_{\pi\otimes\pi} H_s^2 .
$$
Here $S_{2s}=\operatorname{tr}(T/\lambda_1)^{2s}$. The spectral expansion and (2) give $k\rho^2\le v_k\le Ck\rho^2$. If $\rho\to0$ and $v_k\to v\in(0,\infty)$, then for **any fixed positive integer $r$**, the best total variation error of rank at most $r$, ordinary or nonnegative, tends to
$$
 \boxed{\displaystyle 2\Phi_{\rm N}(\sqrt v/2)-1 .} \tag{7}
$$
In particular the fully independent table attains the limiting optimum despite allowing arbitrary dependence among copies on either side. The variable $v_k$ keeps all low modes with comparable weight. No isolation of the first excitation from the next one is assumed.

Put $\Pi=\pi^{\otimes k}$, $\mathcal R=\Pi\otimes\Pi$, and $\Lambda=\log(d\mathcal P/d\mathcal R)=\sum_i\log(1+H_s(x_i,y_i))$. Under $\mathcal R$ this converges in distribution to $N(-v/2,v)$. Indeed the linear sum obeys the triangular-array central limit theorem since its increments are uniformly $O(\rho)$ and its variance tends to $v$. The sum of squares converges to $v$ in mean square by (2), and the cubic remainders sum to $O(k\rho^3)=o(1)$. For the likelihood event $A=\{\Lambda>0\}$,
$$
 \mathcal P(A)-\mathcal R(A)=\|\mathcal P-\mathcal R\|_{\rm TV}
   =\mathbb E_{\mathcal R}(1-e^\Lambda)_+
   \longrightarrow 2\Phi_{\rm N}(\sqrt v/2)-1
$$
by bounded continuity and integration of the normal density. This proves achievability.

For the converse, the kernel $V=1_A-\mathcal R(A)$ on $L^2(\Pi)$ has operator norm tending to zero. Draw $X,X',Y,Y'$ independently from $\Pi$. Then
$$
 \|V\|_{\rm op}^4\le\operatorname{tr}\big[(VV^*)^2\big]
   =\mathbb E[V(X,Y)V(X',Y)V(X',Y')V(X,Y')]\longrightarrow0 .
$$
To see the convergence, apply the same likelihood argument jointly to these four pairs. For two different pairs sharing one input, the linear increments have covariance zero because $H_s$ has conditional mean zero on either side. Disjoint pairs are independent. Thus the four linear sums converge jointly to independent normals by the multivariate triangular-array central limit theorem, and the quadratic terms add only deterministic shifts in the limit. None of the limiting variables has an atom at the threshold. The centred indicators therefore have limiting product expectation zero.

Finally let $Q$ be any probability table of rank at most $r$. Remove rows and columns with marginal density above $L>1$ relative to $\Pi$, leaving a subtable $Q_0$. The deleted set has $\mathcal P$-probability at most $2/L$ because both target marginals are $\Pi$. The density of $Q_0$ relative to $\mathcal R$, as an operator on $L^2(\Pi)$, has norm at most $L$ by the row and column mass bounds, hence trace norm at most $rL$. Consequently
$$
 Q_0(A)\le \mathcal R(A)+rL\|V\|_{\rm op}.
$$
Test total variation on the intersection of $A$ with the retained rows and columns. This gives a lower bound $\mathcal P(A)-\mathcal R(A)-2/L-rL\|V\|_{\rm op}$. First take the scaling limit, then $L\to\infty$. This proves (7).

## 7. Positive mixtures at the transition

In (7) the limit for nonnegative rank remains valid for **growing** budgets with $\log r^+=o(1/\rho)$. Consequently, whenever $v_k\to v\in(0,\infty)$ and $\rho\to0$,
$$
 0<\epsilon<2\Phi_{\rm N}(\sqrt v/2)-1
 \quad\Longrightarrow\quad
 \log r_\epsilon^+\asymp_{v,\epsilon}1/\rho. \tag{8}
$$
The upper bound is (1). To prove the assertion about growing budgets, let $Q$ be a positive mixture with at most $r^+$ terms. Form $Q_0$ as in Section 6 at any fixed $L>1$. On a subsequence on which the retained mass $b$ tends to zero we already have $Q_0(A)=o(1)$. Otherwise we may pass to a subsequence with $b$ bounded below and use the normalized law $\widehat Q=Q_0/b$. Restriction to a rectangle preserves the product form of each term, so the two vectors are independent given a label $Z$ with at most $r^+$ values. The two marginal densities relative to $\Pi$ are at most $L/b$.

Use expectation under $\widehat Q$ in the following argument. Given $U_i=(Z,X_{<i},Y_{<i})$ let $\nu_i,\eta_i$ denote the conditional single-coordinate laws. Their joint law is $\nu_i\otimes\eta_i$. By conditional independence and the chain rule,
$$
 \sum_i\mathbb E[D(\nu_i\Vert\pi)+D(\eta_i\Vert\pi)]
 \le 2\log r^++2\log(L/b)=:D_*=o(1/\rho).
$$
Write $H_i=H_s(X_i,Y_i)$ and $a_i,b_i$ for the total variation distances of $\nu_i,\eta_i$ to $\pi$. Since $H_s$ has mean zero in either input at every fixed value of the other, its conditional expectation is its integral against $(\nu_i-\pi)\otimes(\eta_i-\pi)$. By (2) and Pinsker,
$$
 \sum_i\mathbb E|\mathbb E[H_i\mid U_i]|
 \le C\rho\sum_i\mathbb E[a_i b_i]\le C\rho D_*=o(1).
$$
For the second moment one difference of measures suffices. Consequently
$$
 \sum_i\mathbb E|\mathbb E[H_i^2\mid U_i]-v_k/k|
 \le C\rho^2\sum_i\mathbb E[a_i+b_i]
 \le C'\rho^2\sqrt{kD_*}=o(1).
$$

For fixed real $z$, expand $(1+H_i)^{iz}$ through degree two. The estimates imply that the conditional characteristic factors given $U_i$ differ from
$1+iz(iz-1)v_k/(2k)$
by errors whose expected absolute values sum to $o(1)$, since $k\rho^3\to0$. Replacing these factors one at a time from the last coordinate backwards costs $o(1)$ in the characteristic function of $\Lambda$, as all earlier factors have modulus one and the powers of the deterministic replacement are bounded. Therefore $\Lambda$ under $\widehat Q$ converges to the same $N(-v/2,v)$ as under $\mathcal R$. In particular $Q_0(A)\le\mathcal R(A)+o(1)$. Testing on the retained part of $A$ and then increasing $L$ gives (7) at these growing budgets. A subsequence with $\rho\log r_\epsilon^+\to0$ would now contradict the strict inequality on $\epsilon$ in (8).

## 8. Ordinary rank at the transition

Under the same conditions on $v_k,\rho,\epsilon$ as (8),
$$
 \boxed{\qquad c_{v,\epsilon}/\rho\le r_\epsilon\le
       (1/\rho)^{C_{v,\epsilon}} .\qquad} \tag{9}
$$
Thus the logarithmic cost is of order $\log(1/\rho)$ with unrestricted real factors and of order $1/\rho$ with positive factors. Equivalently at this transition the ranks are polynomial in $k$ versus $\exp(\Theta(\sqrt k))$. Above the error in (7), rank one suffices eventually. Equality at the limiting tolerance is left unspecified.

The upper bound is Section 4. For the lower bound we strengthen (7) to **every** ordinary-rank budget $r=o(1/\rho)$. To do this it helps to use complex characteristic functions in place of the indicator in the four-cycle argument.

Fix $z\in\mathbb R$. Let $B_z$ be the operator on $L^2(\pi)$ with kernel $(1+H_s(x,y))^{iz}$, defined pointwise, and let $P_0$ be the orthogonal projection onto constants. The Hilbert–Schmidt norm of $B_z$ is one. Taylor expansion gives, in operator norm,
$$
 B_z=P_0+iz H_s+O_z(\rho^2),\qquad
 H_sP_0=P_0H_s=0,\qquad \|H_s\|_{\rm op}=\rho .
$$
Hence the second singular value is $O_z(\rho)$, while $B_z^*B_z$ and $B_z B_z^*$ are each within $O_z(\rho^2)$ of $P_0$. The leading singular value tends to one. Applying $I-P_0$ to the two eigenvector equations shows that both leading unit singular vectors have orthogonal component $O_z(\rho^2)$.

For the $k$-fold tensor power the second singular value is still $O_z(\rho)$, since the largest is at most one before tensoring. The two leading vectors now have orthogonal component at most $O_z(\sqrt{k}\rho^2)=O_z(\rho)$ relative to the constant vectors. Indeed $1-(1-u)^k\le ku$ applies to the squared overlaps. Compressing the leading term on both sides to constants therefore costs $O_z(\rho)$, as does the remaining singular tail. The compression of the full operator is its mean. As a result,
$$
 \left\|B_z^{\otimes k}-
  \mathbb E_{\mathcal R}e^{iz\Lambda} P_0^{\otimes k}\right\|_{\rm op}
 \le C_z\rho .
$$
Pair with the density of the retained subtable in Section 6. Its trace norm is at most $rL$, so the difference between its unnormalized characteristic function and its mass times the independent one tends to zero at fixed $L$. For any subsequence on which the mass stays positive in the limit, the normalized likelihood has the independent normal limit by the continuity theorem. Vanishing retained mass is harmless. The threshold event and the final limit in $L$ now give (7) whenever $r\rho\to0$. If (9) failed below the limiting error there would be such a subsequence.

The two thickness statements [Positive.md](Positive.md) and (8)–(9) are compatible. Positive exact spectral truncation there is guaranteed when separation is sufficiently large compared with $q(1+\log k)$, and refers to Euclidean error of the transfer. Here the number of copies increases just fast enough to retain a nonzero statistical signal, and approximation is in total variation of the physical probability law.

For the fixed-source background on common information and total variation synthesis see [Yu and Tan, *Wyner's Common Information under Rényi Divergence Measures*](https://arxiv.org/abs/1709.02168). The scaling above allows the layer alphabet and the source law to change with $k$. The proofs control that dependence explicitly through the gap and the diagonal bound. [Finite-cylinder convolution data](../layers/crossover.csv) measure the error of the independent table. They do not measure the optimum over all rank-constrained alternatives.

