# A weighted moment ratio equivalent to magnetic scaling

Fix a coupling $K>0$. Use the cosine moments $c_j$ of the thermodynamic Lee–Yang law, $S_j=1+2\sum_{k=1}^j c_k$, and $m(h)=\partial_h p(K,h)$ for $h>0$. The individual quotients in [Crossing.md](Crossing.md) can be sensitive to irregularities of the zero measure far from the physical endpoint. Weight their numerators and denominators separately:
$$
 \widehat q_n=
 \frac{-2\sum_{j=1}^{n-1}(n-j)^2 j c_j}
 {\sum_{j=1}^{n-1}(n-j)^2 (S_{j-1}+c_j)} .
 \tag{1}
$$
If all the individual quotients equal the same number, (1) returns that number whenever its denominator is nonzero. The formula needs no division at any individual order.

**Equivalence.** The denominator is eventually positive. For every $0<a<1$,
$$
 \boxed{\quad
 \widehat q_n\longrightarrow a
 \quad\Longleftrightarrow\quad
 \lim_{h\downarrow0}\frac{m(\lambda h)}{m(h)}=\lambda^a
 \ \text{for all }\lambda>0 .
 \quad}
 \tag{2}
$$
Either property implies $K=K_c$. No density or Fourier-tail smoothness is assumed. The right side is regular variation, stronger than existence of a logarithmic exponent. For the weaker notion, at $K=K_c$ one has
$$
 \frac1{\log N}\sum_{n=n_0}^N \frac{\widehat q_n}{n}
 =\frac{-\log m(1/N)}{\log N}+o(1)
 \tag{3}
$$
for any sufficiently large fixed $n_0$. The same identity holds for $K>K_c$, where both sides tend to zero. These are fixed-coupling statements. They do not by themselves prove convergence of roots formed by varying $K$ between orders.

## Two summations

For angle law $\nu_K$ set
$$
 b_j=\int\left|\sum_{k=0}^{j-1}e^{ik\theta}\right|^2d\nu_K,\qquad
 B_n=\sum_{j=1}^n b_j,\qquad F_n=\sum_{j=1}^{n-1}B_j
$$
with $b_0=0,\ b_1=1$. Then $b_{j+1}-b_j=S_j$ and $b_{j+1}-2b_j+b_{j-1}=2c_j$. Moving these differences onto the polynomial weights gives the numerator and denominator of (1) exactly:
$$
 N_n=6F_n-2nB_n+(n+1)b_n,\qquad
 D_n=2F_n+(b_n-n^2)/2 .
 \tag{4}
$$
For example the coefficient of $b_j$ in $N_n$ is $4n-6j$ for $1\le j<n$ and $-(n-1)$ for $j=n$. In $D_n$ the interior coefficients $2(n-j)$ require a subtraction of $n^2/2$ at $j=1$, with $b_n$ carrying weight $1/2$.

Splitting each geometric sum into two pieces gives $b_{i+j}\le2b_i+2b_j$. Averaging over splits of $n$ gives $n b_n\le4B_n$. Splitting into nearly equal lengths and summing gives $B_{2k}\le8B_k$. Hence $F_n\asymp n B_n$ by retaining the terms from $\lceil n/2\rceil$ to $n-1$. The positive mean of [Phase.md](Phase.md) satisfies $n^2R_n=2B_n-b_n$.

When $K<K_c$, $nR_n\to\chi$, so $B_n\sim \chi n/2$ and $F_n\sim\chi n^2/4$. Equation (4) gives $D_n\sim(\chi-1)n^2/2$ and $\widehat q_n\to \chi/(\chi-1)>1$, since $\chi>1$ at positive coupling. Here $m(h)\sim\chi h$, so neither side of (2) holds for $0<a<1$. At $K=0$ this denominator asymptotic degenerates and we exclude that case.

For $K\ge K_c$, $nR_n\to\infty$ gives $F_n/n^2\to\infty$, so $D_n\sim 2F_n$ and
$$
 \widehat q_n=3-\frac{n B_n}{F_n}+o(1).
 \tag{5}
$$
Since $F_{n+1}-F_n=B_n=O(F_n/n)$, summing the logarithms of the ratios $F_{n+1}/F_n$ yields (3) by $F_n\asymp n^3 R_n\asymp n^3m(1/n)$ from [Phase.md](Phase.md). The $o(1)$ in (5) contributes $o(\log N)$ before normalization.

## Recovering the full scale ratio

By the geometric-sum identity of [Phase.md](Phase.md), for $s>0$,
$$
 \sum_{k\ge1} b_k e^{-sk}
 =\frac{e^{-s}}{(1-e^{-s})^2}\,m(s/2).
$$
Since the coefficients are nonnegative, [Karamata's Laplace–Stieltjes theorem, Theorem 2.8](https://users.cms.caltech.edu/~adamw/papers/book-2020-03.pdf#page=52) makes regular variation of $m$ at zero with index $a$ equivalent to regular variation of $B_n$ at infinity with index $2-a$. In that case $F_n\sim nB_n/(3-a)$ by summing the ratios $B_{\lfloor tn\rfloor}/B_n$ over $0<t<1$ and using monotonicity. Equation (5) gives the forward calculation of the statistic.

Conversely if $\widehat q_n\to a$, then $B_n/F_n=(3-a+o(1))/n$. Summing $\log(F_{k+1}/F_k)$ between $n$ and $\lfloor\lambda n\rfloor$ shows $F_{\lfloor\lambda n\rfloor}/F_n\to \lambda^{3-a}$, and $B_n\sim(3-a)F_n/n$ has index $2-a$. The transform identity gives the other direction. For $K>K_c$, $m(h)\to m_+>0$, which has index zero. This proves (2).

At $K\ge K_c$ the same proof works for $a=0$ or $a=1$. Index zero alone does not distinguish a positive intercept from slow decay. For $K<K_c$ the statistic has the different limit above, so (2) for all $K>0$ is stated only on the open interval.
