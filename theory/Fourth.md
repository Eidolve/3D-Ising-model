# A uniform fourth-moment deficit for the slow spin mode

Consider the zero-field cylinder in [Spectrum.md](Spectrum.md), at its critical coupling. Let $P$ be the stationary transition operator, $r=e^{-E_2}$, and $\phi$ its increasing first excited eigenfunction, centred and normalized to variance one. Write $m_j=\mathbb E_\pi\phi^j$. Take a constant $B\ge1$ with $\|\phi\|_\infty\le B$ at every width, available under the input bounds there by the diagonal estimate at time $q$ and $qE_2\le C$. We show
$$
 \boxed{\quad \limsup_{q\to\infty}m_4\le3-\delta(B),\qquad\delta(B)>0.\quad} \tag{1}
$$
The argument uses the even-sector bound [Orientation.md, (1)](Orientation.md) and $r\to1$. It needs no convergence of the spin field, no separation of successive odd modes and no pin replacement theorem.

## A discrete identity

Put $X=\phi(L_0)$ and $Y=\phi(L_1)$ for two successive layers in stationarity. Let $\epsilon=1-r$, $Z=\phi^2-1$, and
$$
 d=\epsilon^{-1}\langle Z,(r^2 I-P)Z\rangle,\qquad
 W=3(1+r)-(3r-1)m_4 .
$$
The function $Z$ is centred and even by [spin reversal](../layers/Phi.md), so $d\ge0$. Direct expansion using $\mathbb E[X^3Y]=r m_4$ and $\mathbb E[X^2Y^2]=1+r^2(m_4-1)-\epsilon d$ gives
$$
 \mathbb E[(Y-X)^4]+6\epsilon d=2\epsilon W. \tag{2}
$$
In particular $W\ge 2\epsilon$ by Jensen, since $\mathbb E[(Y-X)^2]=2\epsilon$. At every finite width with $r>1/3$ this yields $m_4\le(1+5r)/(3r-1)$. To see why the limiting upper bound of three cannot be attained, note that both the fourth power of the step and the even-sector energy excess in (2) must then be $o(\epsilon)$.

## Forced Gaussian moments near equality

For even $j\ge2$ put $h(x)=x^j$ and $L=j B^{j-1}$. Its centred version is in the same even subspace as $Z$. Its quadratic form for $r^2 I-P$ is at most
$\frac12\mathbb E[(h(Y)-h(X))^2]\le L^2\epsilon$.
The conditional second moment given $L_0$ satisfies
$$
 \mathbb E[(Y-X)^2\mid L_0]=1-r^2+\epsilon^2X^2-[(r^2I-P)Z](L_0).
$$
By Cauchy–Schwarz for the nonnegative form on the centred even subspace,
$$
 \left|\frac{\mathbb E[h(X)(Y-X)^2]}{2\epsilon}-m_j\right|
 \le \tfrac{\epsilon}{2}|m_{j+2}-m_j|+\tfrac L2\sqrt{W/3}. \tag{3}
$$
Apply Taylor's formula through order two to $f(x)=x^{j+2}/(j+2)$. The expectation of $f(Y)-f(X)$ is zero and the first derivative term has expectation $-\epsilon m_{j+2}$. The third-order remainder is bounded in absolute mean by $(j+1)L\mathbb E|Y-X|^3/6$. By (2) the last moment is at most $2\epsilon\sqrt W$. Thus
$$
 |m_{j+2}-(j+1)m_j|
 \le (j+1)\left[\tfrac{\epsilon}{2}|m_{j+2}-m_j|+L\sqrt W\right].
$$
If $m_4\to3$ on a subsequence, this recurrence forces every limiting even moment to be the corresponding Gaussian moment, contradicting bounded support.

For an explicit deficit choose any integer $n\ge2$ with $B^{2n-2}\le(2n-1)!!/2$ and set
$$
 A_n=\sum_{i=2}^n\frac{(2i-2) B^{2i-3}}{(2i-3)!!}.
$$
Such an $n$ exists by growth of the odd double factorial. Divide the last inequality for $j=2i-2$ by $(2i-1)!!$ and sum. Since $m_2=1$ and $m_{2n}\le B^{2n-2}$, we obtain $1/2\le A_n\sqrt W+O_{B,n}(\epsilon)$. As $r\to1$ this proves (1) with $\delta(B)=1/(8 A_n^2)$.

## Consequence and limitation

The strict fourth-moment deficit implies a strict unit Gaussian moment generating function bound in a fixed punctured neighbourhood of zero, uniformly at sufficiently large width, by symmetry and bounded sixth and higher moments. If one also knows $\limsup\|\phi\|_\infty\le\sqrt5$, then the full bound holds at all sufficiently large widths. Indeed for each $j\ge2$ use $m_{2j}\le m_4\|\phi\|_\infty^{2j-4}$. For large widths $m_4<3$, $m_6<15$, and $\|\phi\|_\infty^2<7$, which gives $m_{2j}\le(2j-1)!!$ by induction. In that case [Budget.md, Section 5](Budget.md) yields the zero-field coefficient one. The bound $\sqrt5$ has not been proved for arbitrary widths. The fourth moment alone does not control exponential tilts of intermediate strength.
