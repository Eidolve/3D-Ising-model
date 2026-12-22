# When all optimal singular truncations admit strictly positive factors

Let $T$ be the symmetric periodic Ising transfer from [Spectrum.md](Spectrum.md), $A=T/\lambda_1$, $E_i=-\log(\lambda_i/\lambda_1)$, $v$ its positive unit Perron vector, $\pi_x=v_x^2$ and $\phi_i(x)=U_{xi}/v_x$ for an orthogonal eigenbasis $U$ with first column $v$. Let $S_j=\operatorname{tr} A^j$, $R_j(x,y)=A^j_{xy}/(v_xv_y)$. All ranks and powers here are integers.

At sufficiently large separation the cost of imposing positivity on a Euclidean low-rank approximation vanishes **exactly**. Under the inputs of [Spectrum.md](Spectrum.md), for each $k\ge1$, every rank $r$, and
$$
 s\ge C q\,[1+\log k],
$$
the optimal rank-$r$ spectral truncation of $(T^s)^{\otimes k}$ can be written as $B B^\top$ with $B$ strictly positive and exactly $r$ columns, up to full dimension. The constant is uniform in the critical field window. The tensor product eigenbasis is used to break any ties. Thus the best errors under ordinary rank, nonnegative rank, and a sum of positive symmetric rank-one matrices agree at every rank in this regime, for both Frobenius and operator norms. This says nothing about entrywise relative optimality. For the latter metric see [Relative.md](Relative.md).

## A finite sufficient inequality

For one copy, put $b=\lfloor s/2\rfloor$. If
$$
 \boxed{\quad 2\max_x[R_b(x,x)-1]\,[S_{s-b}-1]<1,\quad} \tag{1}
$$
every truncation has the claimed factors. In the product case replace each $R_b(x,x)$ by the corresponding product of $k$ diagonals and $S_{s-b}$ by its $k$th power. The statement and proof of (1) hold at every coupling $K>0$ and every real field.

Indeed form $Y_{xi}=U_{xi}e^{-sE_i/2}$ for $1\le i\le r$. Right-multiply by the real orthogonal matrix
$$
 H_{1j}=1/\sqrt r,\qquad
 H_{ij}=\sqrt{2/r}\cos\left(\frac{\pi(i-1)(j-1/2)}{r}\right)\quad(i>1).
$$
This is an inverse orthonormal discrete cosine transform. The leading contribution to every entry is $v_x/\sqrt r$. The other entries combined, in units of this contribution, have absolute value at most
$$
 \sqrt2\sum_{i>1}e^{-sE_i/2}|\phi_i(x)|
 \le\sqrt{2(R_b(x,x)-1)(S_{s-b}-1)}
$$
by Cauchy–Schwarz. Thus $B=YH>0$ and $BB^\top=YY^\top$ exactly. For the unnormalized target multiply $B$ by $\lambda_1^{s/2}$ per copy. The direct sum bound before Cauchy–Schwarz is also sufficient and can be tighter. The joint law obtained by multiplying by the two endpoint Perron weights has the exact stationary marginals because the Perron component is retained.

By [Spectrum.md, Section 2](Spectrum.md), $R_q$ is uniformly bounded and $E_2\ge c/q$. Thus for $j\ge q$,
$$
 0\le R_j(x,x)-1\le e^{-(j-q)E_2}(R_q(x,x)-1),
 \qquad S_j-1\le e^{-(j-q)E_2}(S_q-1).
$$
Each excess is at most $C e^{-cj/q}$. For $s\ge C' q(1+\log k)$, raising the two factors before subtraction to power $k$ keeps both excesses smaller than $1/2$. This proves the result. The scale is sufficient. The calculation does not determine the first thickness at which a particular truncation has positive factors.

## Finite example

[The calculation](../layers/quadrature.py) uses all eigenvectors of the $3\times3$ periodic sheet at $K=0.221654626$, $h=0$. At $s=4$ the direct bound $\sqrt2\max_x\sum_{i>1}e^{-sE_i/2}|\phi_i(x)|$ is approximately $0.969$ in the computed basis. For all larger $s$ the bound decreases. At $s=3$ the bound exceeds one. The rank-five cosine rotation still gives strictly positive factors there, while the rank-eleven rotation in that basis has negative entries. A failed rotation does not exclude other positive factorizations. Ties and sign choices can change the numerical rotation.

The [rank and error data](../layers/rotation.csv) also illustrate a limitation of Euclidean fidelity. At $s=3$ and rank five the relative Frobenius error is below $1\%$ but the largest relative entry error exceeds $7\%$. Exact positivity does not by itself make the two error metrics interchangeable.

