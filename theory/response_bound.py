"""Rational implication of the field-response input, without any shell data."""
from fractions import Fraction as Q

H = Q("309560.670002439")
B = 1785838
C = 447000

def plaquette():
    """Integer layer transfer for the augmented 4 x 4 x 9 free box."""
    p,q=110,71
    assert p*2**40 < q*1703471429734
    r=(p+q)**3+(p-q)**3
    s=(p+q)**3-(p-q)**3
    size=1<<16
    edges=[p**(24-i)*q**i for i in range(25)]
    detours=[r**(4-i)*s**i for i in range(5)]
    layer=[]
    for mask in range(size):
        dx=mask^(mask>>1)
        dy=mask^(mask>>4)
        a=(dx & 0x7777).bit_count()+(dy & 0x0fff).bit_count()
        b=(dx & 0x2002).bit_count()+(dy & 0x0090).bit_count()
        layer.append(edges[a]*detours[b])
    x=layer.copy()
    for depth in range(4):
        for j in range(16):
            step=1<<j
            for start in range(0,size,2*step):
                for i in range(start,start+step):
                    a,b=x[i],x[i+step]
                    x[i],x[i+step]=p*a+q*b,q*a+p*b
        if depth<3:
            x=[a*b for a,b in zip(x,layer)]
    z=[0,0]
    for i,t in enumerate(x):
        z[((i>>5)^(i>>10))&1]+=t*t*layer[i]
    return Q(z[0]-z[1],z[0]+z[1])

def gap(g):
    # (1+g) times the excess for the two-site bound
    return (H+B*g)*(1-g) - C*(1+g)

def verify(l=Q(0), r=Q(1), u=Q(4,25), v=Q(1)):
    """On g in [l,r], d in [u,v], bound (H+B g) beta by C."""
    v=min(v,r-(1-r)**2/5)
    if u>v or v*(1+v)<2*l*l:
        return 1
    g=min(r,max(l,(B-H-C)/(2*B)))
    excess=gap(g)
    if excess<=0:
        return 1
    if u>r*r and l>v:
        pref=(H+B*l)*(1-r)
        gain=(l*l-v*v)*(u-r*r)/(r*(1-u)**2*(1+v))
        if pref*gain>=excess:
            return 1
    if r-l>=v-u:
        mid=(l+r)/2
        return verify(l,mid,u,v)+verify(mid,r,u,v)
    mid=(u+v)/2
    return verify(l,r,u,mid)+verify(l,r,mid,v)

if __name__=='__main__':
    d=plaquette()
    assert d>Q(4,25)
    print('Lower estimate of diagonal (decimal floor):', '0.%012d'%(d*10**12//1))
    print('Rational rectangles:', verify())
    P,U=1703471429734,2**40
    t=Q(P-U,P+U)
    base=sum(t**j/j for j in range(1,32,2))
    lower=base+Q(1,6*C)
    print('Rational lower bound given the stated input:',lower)
    print('Decimal floor:', '0.%016d'%(lower*10**16//1))
