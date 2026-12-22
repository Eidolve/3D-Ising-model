"""Critical-coupling intervals from rational samples of the field resolvent.

Run python series/envelope.py. The K endpoints are printed as decimals.
The exact bracket is given by (X_left,X_right,loss_squared) in interval().
"""
from fractions import Fraction as Q
from decimal import Decimal as D, localcontext
from math import comb
from phase import terms

# C^5 < 48,000,000 in Envelope.md, q < tanh(2)^2.
FIFTH = 48_000_000
q = Q(929,1000)


def gauss(n, X, data=terms):
    """m_G at X=exp(-4K) and tanh(h)=1/n by completing squares."""
    if n<2 or max(j for j,_,_ in data)<2*n-1:
        raise ValueError('need moments through 2*n-1 and n>=2')
    c = [Q(1)]+[Q(0)]*(2*n-1)
    for j,l,v in data:
        if j < 2*n:
            c[j] += v*X**(3*j-l)
    M = [(comb(2*k,k)+2*sum((-1)**j*comb(2*k,k-j)*c[j]
                             for j in range(1,k+1)))*Q(1,4**k)
         for k in range(2*n)]
    # The last column contains M_i. The lower-right corner starts at zero.
    row = [M[i]+(n*n-1)*M[i+1] for i in range(2*n-1)]
    a = [row[i:i+n]+[M[i]] for i in range(n)]+[M[:n]+[Q(0)]]
    for k in range(n):
        if a[k][k]==0:  # the measure has fewer than n support points
            break
        for i in range(k+1,n+1):
            b=a[i][k]/a[k][k]
            for j in range(k+1,n+1):
                a[i][j] -= b*a[k][j]
    return -n*a[n][n]


def interval(n, data=terms):
    """Return rational X endpoints and a rounded squared loss,
    clipped at one.
    K is decreasing in X. See the exact formula in Envelope.md.
    """
    if n<2:
        raise ValueError('need n>=2')
    left,right=Q(1,16),Q(1)
    target=Q(FIFTH,n-1)
    if target >= q**5:
        return left,right,Q(1)
    # Round (target/q^5)^(2/5) up to within 1/n^2 by integer bisection.
    low,high=0,n*n
    while high-low>1:
        mid=(low+high)//2
        if Q(mid,n*n)**5*q**10 < target**2:
            low=mid
        else:
            high=mid
    for _ in range(n.bit_length()):
        x=(left+right)/2
        if gauss(n,x,data)**5 > target:
            left=x
        else:
            right=x
    return left,right,Q(high,n*n)


def dec(x):
    return D(x.numerator)/D(x.denominator)


def show(n):
    # A lower bound alone needs no one-bubble input. q_n is exact.
    with localcontext() as ctx:
        ctx.prec=30
        qn=Q((n+1)**(2*n)-(n-1)**(2*n),(n+1)**(2*n)+(n-1)**(2*n))**2
        print('n, X, K, m_G, m_G/q_n, lower_on_Kc')
        for i in (48,46,44,42,41,40,38):
            X=Q(i,100)
            K=-dec(X).ln()/4
            m=gauss(n,X)
            b=K*dec(max(Q(0),1-(m/qn)**2)).sqrt()
            print(n, X, *(f'{z:.10f}' for z in (K,dec(m),dec(m/qn),b)), sep=', ')
        print('nominal T =',dec(Q(FIFTH,n-1))**D('0.2'))
        print('first n with T < q:', 2+int(FIFTH/q**5))
        print('prefix-only bracket (no planar/path intersection):', interval(n))


if __name__=='__main__':
    show((1+max(j for j,_,_ in terms))//2)

