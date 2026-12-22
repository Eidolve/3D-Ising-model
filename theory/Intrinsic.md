# Recovering response laws without a supplied critical coupling

The variables are the [positive means](Phase.md) $R_n=P_n(e^{-4K})/n^2$ and the [weighted ratios](Weighted.md) $\widehat q_n$. All statements below use the nearest-neighbour simple cubic ferromagnet. No continuum limit, hyperscaling identity or crossover function is assumed. The equivalences do not assert that the limits exist.

## 1. Thermal law from two subcritical roots

Choose any two roots $A_n,B_n$ in the coupling variable satisfying
$$
 R_n(A_n)=n^{-1/2},\qquad R_n(B_n)=n^{-2/3}.
$$
Put $X_c=e^{-4K_c}$ and $d_n=e^{-4B_n}-e^{-4A_n}$. The two exponentials are algebraic, obtained by solving $P_n^2=n^3$ and $P_n^3=n^4$ in $(0,1)$. We have $d_n>0$ eventually. For $w>0$, write $\gamma=1/(3w)$. Then
$$
 \boxed{d_n=n^{-w+o(1)}
 \quad\Longleftrightarrow\quad
 \chi(K_c-t)=t^{-\gamma+o(1)}.} \tag{1}
$$
The equivalence also holds with **regular variation** of $d_n$ at infinity of index $-w$ and of $\chi(K_c-t)$ at zero of index $-\gamma$, respectively. In particular, for $C>0$,
$$
 d_n\sim 4X_c C^{1/\gamma} n^{-w}
 \quad\Longleftrightarrow\quad \chi(K_c-t)\sim C t^{-\gamma}. \tag{2}
$$

**Proof.** By [Susceptibility.md](Susceptibility.md), both roots converge from below to $K_c$, with $\chi(A_n)\sim n^{1/2}$ and $\chi(B_n)\sim n^{1/3}$. Thus $B_n<A_n$ eventually by monotonicity. Put $u_n=K_c-B_n$ and $v_n=K_c-A_n$. Then $d_n\sim 4X_c(u_n-v_n)$. The susceptibility exponent implies $u_n=n^{-w+o(1)}$, $v_n=n^{-3w/2+o(1)}$ and hence the forward calculation.

For the converse, fix $1<c_0<c<3/2$ and $m=\lfloor n^c\rfloor$. The susceptibility estimates give $B_m<A_n$, hence
$$
 u_n-v_n < u_n < (u_n-v_n)+u_m .
$$
With $n_0=n$, $n_{k+1}=\lfloor n_k^c\rfloor$, we have $n_k\ge n^{c_0^k}$ for all sufficiently large $n$. Iteration and $u_{n_k}\to0$ yield
$$
 n^{-w-\epsilon}\le u_n \le \sum_{k\ge0} n^{-(w-\epsilon)c_0^k}
 \le 2n^{-w+\epsilon}
$$
for every fixed small $\epsilon>0$ and all large $n$. Squeeze $\chi(K_c-t)$ between the values at $B_{\lfloor t^{-(1-\epsilon)/w}\rfloor}$ and $B_{\lfloor t^{-(1+\epsilon)/w}\rfloor}$, then let $\epsilon\downarrow0$. This proves (1), without any ordering of roots at successive indices. In either direction $u_n\sim d_n/(4X_c)$ and $w\le1/3$ by the susceptibility lower bound.

For precision on regular variation, use the step function $d_{\lfloor x\rfloor}$ at real $x$. A decreasing positive function $f(t)=\chi(K_c-t)$ regularly varying with index $-\gamma<0$ has an inverse distance $g(y)$ regularly varying with index $-1/\gamma$ at infinity. Indeed $f(ag(y))/y\to a^{-\gamma}$ for fixed $a>0$, and bracketing a desired ratio by two such powers proves the inverse limit. Here $\chi$ is continuous and strictly increasing below $K_c$ by subcritical analyticity and correlation monotonicity. Since $f(u_n)\sim n^{1/3}$, bracketing also gives $u_n\sim g(n^{1/3})$. Conversely if $d$ is regularly varying, (1) makes $u_n\sim d_n/(4X_c)$. For fixed $\epsilon\in(0,1)$, $g(y)$ lies between $u_{\lfloor (1+\epsilon)y^3\rfloor}$ and $u_{\lfloor (1-\epsilon)y^3\rfloor}$ for large $y$. Thus $g(y)\sim d_{\lfloor y^3\rfloor}/(4X_c)$. Invert again to obtain the regular variation of $f$, or insert a constant amplitude to get (2).

## 2. Transferring magnetic data to moving couplings

Let $a_j=m(K_c,1/j)$, so $a_j\to0$ and $j a_j\to\infty$. For **any** sequence $T_j$ with
$$
 j a_j|T_j-K_c|\longrightarrow 0, \tag{3}
$$
we have
$$
 \boxed{\frac{R_j(T_j)}{R_j(K_c)}\longrightarrow 1,\qquad
 \widehat q_j(T_j)-\widehat q_j(K_c)\longrightarrow 0.} \tag{4}
$$
In particular $|T_j-K_c|=O(1/j)$ suffices, without a magnetic exponent. No prior convergence of either ratio statistic is needed.

**Proof.** Work first on a periodic torus at positive uniform $h$. GKS and GHS give
$$
 0\le\partial_K m
 =\sum_{\{x,y\}}\mathrm{Cov}(\sigma_0,\sigma_x\sigma_y)
 \le 6m\partial_h m \le 6m^2/h .
$$
For the middle bound, expand each covariance as the third joint cumulant plus $m$ times the two endpoint covariances. The cumulant is nonpositive and each site has six incident edges. The last bound is concavity in $h$. Integrate the derivative of $1/m$ and take the thermodynamic limit to obtain
$$
 |1/m(T_j,h)-1/m(K_c,h)|\le 6 |T_j-K_c|/h .
$$
At $h=s/(2j)$ the critical value divided by $a_j$ is at most $\max(1,s/2)$ by monotonicity and concavity. Thus (3) gives $m(T_j,s/(2j))/m(K_c,s/(2j))\to1$ for each fixed $s>0$.

In the rest of this proof use $b_i,B_i,F_i$ in the sense of [Weighted.md](Weighted.md), distinct from the coupling roots of Section 1. For $k=T_j,K_c$, the positive measures
$$
 \xi_{j,k}=\frac1{j^2 a_j}\sum_{i\ge1} b_i(k)\delta_{i/j}
$$
have Laplace transforms
$$
 \frac{e^{-s/j}}{j^2(1-e^{-s/j})^2}\frac{m(k,s/(2j))}{a_j}.
$$
For fixed $s>0$ both transforms are bounded and their difference is $o(1)$. The same holds for integration against any continuous compactly supported function $\varphi$. To see this, multiply the measures by $e^{-x}$, substitute $z=e^{-x}$, and approximate $z^{-1}\varphi(-\log z)$, extended by zero at zero, uniformly by polynomials. For the discontinuous indicator of $[0,1]$ one more bound is needed. The transform at $s=1$ gives $B_{2j}(k)=O(j^2a_j)$. Since $i b_i\le4B_i$, every atom in $[1/2,2]$ has mass $O(1/j)$. A strip of width $\epsilon$ around 1 costs at most $O(\epsilon+1/j)$, uniformly. Continuous approximation therefore works for this indicator as well.

Integrating $\mathbf1_{[0,1]}$ and $(1-x)_+$ shows that the differences of $B_j/(j^2a_j)$ and $F_j/(j^3a_j)$ between the two couplings are $o(1)$. Both normalized quantities stay bounded away from zero, since $R_j(K_c)\asymp a_j$, $j^2R_j=2B_j-b_j$ and $F_j\asymp jB_j$. Now $b_j\le4B_j/j$ and $j a_j\to\infty$ justify $\widehat q_j=3-jB_j/F_j+o(1)$ at both couplings by equation (4) of Weighted.md. This proves (4).

## 3. Complete separation of the two limits

Whenever the logarithmic limit in (1) exists with $w>0$, form
$$
 N_j=\min\{n\ge2j:0<d_n\le1/j\},\qquad T_j=A_{N_j}.
$$
These choices need no value of $w,K_c$ or of any magnetic exponent. Since $w\le1/3$, the power bounds in (1) give $N_j=j^{1/w+o(1)}$. Hence $K_c-T_j=j^{-3/2+o(1)}$ and (3) holds. This use of widely separated orders can be expensive. Alternatively any independently constructed sequence satisfying (3) bypasses the thermal limit entirely.

For $0<p<1$ and $M>0$, the following three statements hold under (3).
$$
 \begin{aligned}
 R_j(T_j)=j^{-p+o(1)}
 &\ \Longleftrightarrow\ m(K_c,h)=h^{p+o(1)},\\
 \widehat q_j(T_j)\to p
 &\ \Longleftrightarrow\ m(K_c,\lambda h)/m(K_c,h)\to\lambda^p
       \quad(\lambda>0),\\
 j^pR_j(T_j)\to 2^{1-p}M/\Gamma(3-p)
 &\ \Longleftrightarrow\ m(K_c,h)\sim M h^p .
 \end{aligned}
$$
The first two follow from (4), Phase.md and Weighted.md. For the third use $B_j\sim j^2R_j/2$ at $K_c$ and the positive-coefficient Laplace–Stieltjes theorem in Weighted.md. The transform of the $b_i$ is asymptotic to $2^{-p}M s^{p-2}$ exactly when $B_j\sim2^{-p}M j^{2-p}/\Gamma(3-p)$. This distinguishes the existence of an exponent, the full field ratio law, and the stronger constant-amplitude asymptotic.
