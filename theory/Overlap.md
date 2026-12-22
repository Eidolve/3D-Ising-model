# A real-space length equivalent to strict dilation

At $K_c$ and $h>0$ take two independent replicas. The centred overlap
$$
 O_x=(\sigma^{(1)}_x-m)(\sigma^{(2)}_x-m),\qquad m=m_c(h)
$$
has mean zero and covariance $C_h(x)^2$, where $C_h(x)=\langle\sigma_0;\sigma_x\rangle_h$. Define its susceptibility and second-moment correlation length by
$$
 V(h)=\sum_x C_h(x)^2,\qquad
 \xi_O^2(h)=\frac{\sum_x |x|_2^2 C_h(x)^2}{6 V(h)},\qquad R=(hm)^{-1/3}.
$$
Write $G=C_0$, $g(r)=G(\lfloor r\rfloor e_1)$, $X(r)=\sum_{\Lambda_r}G$ and $B(r)=\sum_{\Lambda_r}G^2$ on the cube $\Lambda_r=\{\|x\|_\infty\le r\}$. Under the same finite-graph input as [Dilation.md](Dilation.md), as $h\downarrow0$ we have
$$
 \boxed{ V(h)\asymp B(R),\qquad \xi_O(h)\lesssim R. } \tag{1}
$$
Moreover the following are equivalent, with constants independent of sufficiently small $h$ or sufficiently large radii.

* $B(r)\lesssim r^3g(r)^2$, equivalently strict dilation as in Dilation.md.
* $\xi_O(h)\gtrsim R$.
* For some fixed $a,b>0$, $\sum_{\|x\|_\infty\ge aR}C_h(x)^2\ge bV(h)$.

Thus the field response selects a length through the product $hm$. The missing lower bound on the overlap length asks whether squared correlations retain a positive fraction of their mass at that distance. This concerns the centred overlap of two replicas. It does not assert an upper bound on the exponential spin correlation length.

## Comparing the two susceptibilities

Use the input $B(R)\gtrsim R^3m^4$ from Dilation.md. The other estimates we need are
$$
 0\le C_h\le G\le C_h+m^2,\quad
 \chi=\sum_x C_h(x)\le m/h=R^3m^2,\quad
 X(s)\gtrsim(s/r)^2 X(r)\qquad(1\le s\le r).
$$
These follow from GHS, Griffiths inequalities and the [sliding-scale infrared bound, Theorem 3.9](https://arxiv.org/pdf/2309.05797#page=19). Cauchy–Schwarz and the last inequality give, for fixed small $\epsilon>0$ and large $R$,
$$
 X(R)\lesssim \epsilon^{-2}X(\epsilon R)
 \lesssim \epsilon^{-1/2}R^{3/2}\sqrt{V(h)}
              +\epsilon R^3m^2.
$$
On the full cube $B(R)\le \sqrt{B(R)V(h)}+m^2 X(R)$. Using $R^3m^4\lesssim B(R)$, choose $\epsilon$ small enough to absorb the last term. This gives $B(R)\lesssim V(h)$. For the other direction the interior is bounded by $B(R)$, and the exterior by $g(R)\chi\lesssim R^3m^4$, since MMS and $X(R)\le\chi+|\Lambda_R|m^2$ give $g(R)\lesssim m^2$.

## Controlling the tail of the second moment

For $r=\|x\|_\infty\ge1$ we have $C_h(x)\lesssim\chi/r^3$. Indeed [MMS, Corollary 3.3](https://arxiv.org/pdf/2309.05797#page=15) also applies with a uniform field after subtracting $m^2$. To see this in the nearest-neighbour case, reflect a finite symmetric region across a coordinate plane through sites or edge midpoints, or a diagonal plane $x_i-x_j=k$ at integer $k$. Condition on the spin sums on reflected pairs and the spins fixed by reflection. Unsaturated pairs carry differences $(\sigma_x-\sigma_{\theta x})/2=\pm1$. These differences have zero-field ferromagnetic couplings, since the field is fixed by the sums and a bond between the two open sides can only join a reflected pair. Nonnegative correlations of differences give $C_h(x-y)\ge C_h(x-\theta y)$ for $x,y$ on one side after exhaustion. Coordinate reflections reduce a displacement to its largest coordinate. Diagonal reflections take $(u,v)$ with $u,v\ge0$ to $(u+v,0)$ by $x_i-x_j=u$. Hence $C_h(y)\ge C_h(x)$ whenever $3\|y\|_\infty\le r$, giving the estimate by summation.

Consequently for any $L\ge1$,
$$
 \sum_{\|x\|_\infty\ge LR} |x|_2^2 C_h(x)^2
 \lesssim \frac{\chi^2}{LR}\lesssim L^{-1}R^2 V(h). \tag{2}
$$
This proves the upper length bound. If the matching lower bound holds, choose $L$ large and $a$ small. By (2) the far tail and the inner cube of radius $aR$ together account for at most half the second moment. The remaining annulus therefore carries at least a fixed positive fraction of $V(h)$. Conversely any such lower mass bound gives $\xi_O\gtrsim R$.

## Equivalence to the zero-field bubble estimate

Suppose the exterior fraction bound holds with $0<a<1$. Then
$$
 B(R)\lesssim V(h)\lesssim g(aR)\chi
 \le g(aR)R^3m^2
 \lesssim g(aR)R^{3/2}\sqrt{B(R)}.
$$
Thus $B(aR)\le B(R)\lesssim(aR)^3g(aR)^2$. The continuous function $R(h)$ attains every sufficiently large value.

Conversely if $B(r)\lesssim r^3g(r)^2$, the annulus $r/8<\|x\|_\infty\le r/3$ has $G(x)\ge g(r)$ by MMS. Hence $B(r/8)\le(1-c)B(r)$ with fixed $c>0$ at large $r$. Iterate a fixed number of times to obtain $B(aR)\le V(h)/2$ using (1). Since $C_h^2\le G^2$, this proves the exterior fraction bound.

## Reading the magnetic law from the overlap susceptibility alone

The three equivalent conditions above are also equivalent to a fixed-factor drop
$$
 \exists L>1:\quad V(Lh)\le V(h)/2 \quad\text{for all sufficiently small } h.
$$
In fact $L^{-2/3}\le R(Lh)/R(h)\le L^{-1/3}$ by monotonicity and concavity of $m$. Given the bubble bound, iterate its annulus estimate and use (1) to get the drop for a sufficiently large fixed $L$. Conversely, iterate the drop a fixed number of times and use (1) to obtain $B(R')\le B(R)/2$ with $R'=R(L^k h)\asymp R$. Then $B(R')\le B(R)-B(R')\lesssim R^3 g(R')^2$, proving the bubble bound at every sufficiently large radius $R'$.

Even without this fixed-factor condition, for each $0<p\le 1/3$,
$$
 \boxed{ m(h)=h^{p+o(1)}\quad\Longleftrightarrow\quad
 V(h)=h^{3p-1+o(1)}. }
$$
For $p<1/3$ either law implies $\xi_O(h)=h^{-(1+p)/3+o(1)}$. To see the forward direction write $a=6p/(1+p)\le 3/2$. Then $R=h^{-(1+p)/3+o(1)}$, $g(R)\lesssim m^2=R^{-a+o(1)}$. Summation gives $B(R)\le R^{3-2a+o(1)}$, matching $B(R)\gtrsim R^3m^4$. Apply (1). When $p<1/3$, for every fixed $0<\epsilon<1$ the inner bubble $B(R^{1-\epsilon})$ is negligible compared with $V(h)$, so $\xi_O(h)\gtrsim R^{1-\epsilon}$. This and (1) give the length exponent.

Conversely assume the power for $V(h)$ with $p<1/3$. We already have $m^3/h\lesssim V(h)$. Fix $0<\lambda<1$ and put $R'=R(h^\lambda)$. By (1), $B(R')=o(B(R))$ since $3p-1<0$. Hence
$$
 V(h)\lesssim B(R)-B(R')\lesssim
 R^3 g(R')^2\lesssim \frac{m(h^\lambda)^4}{hm(h)}
 \le h^{-1-4(1-\lambda)} m(h)^3 .
$$
The last step is concavity. Let $\lambda\uparrow1$ after taking logarithmic limits to recover the magnetic power.

At $p=1/3$ the reverse implication follows from $m^3/h\lesssim V(h)=h^{o(1)}$ and $m(h)\gtrsim h^{1/3}$. To see the latter bound, take $K<K_c$ with zero-field susceptibility $h^{-2/3}$. By [Susceptibility.md, Section 2](Susceptibility.md), the Stieltjes integral at $x=\sinh^2 h$ is bounded below by
$h^{-2/3}/[1+x(h^{-2}+2)/3]$. Multiply by $\sinh h\cosh h$ and increase $K$ to criticality. At this endpoint we do not infer the overlap length exponent.
