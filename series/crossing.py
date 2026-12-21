"""Lee-Yang trigonometric moments. The four-order fits are conditional estimates."""
import csv
from math import comb
from pathlib import Path

from mpmath import mp

mp.dps = 60
HERE = Path(__file__).resolve().parent


def coefficients(file,dimension):
    with file.open() as f:
        rows = [tuple(map(int,row)) for row in list(csv.reader(f))[1:] if row]
    c = [[0]*(dimension*j+1) for j in range(max(j for j,k,a in rows)+1)]
    for j,k,a in rows:
        c[j][dimension*j-k] += a
    return c


def times(u,v):
    product = [0]*(len(u)+len(v)-1)
    for i,a in enumerate(u):
        if a:
            for j,b in enumerate(v):
                product[i+j] += a*b
    return product


def count(p):
    # Descartes on 0<X<1 using X=y/(1+y), subdividing as needed
    d = len(p)-1
    coeff = [sum(p[i]*comb(d-i,k-i) for i in range(k+1)) for k in range(d+1)]
    signs = [v>0 for v in coeff if v]
    v = sum(a!=b for a,b in zip(signs,signs[1:]))
    if v<=1:
        return v
    left = [a<<(d-i) for i,a in enumerate(p)]
    right = [sum(left[i]*comb(i,k) for i in range(k,d+1)) for k in range(d+1)]
    return count(left)+int(not right[0])+count(right)


def two_orders(c,n):
    # q_n=q_{n-1}, with the denominators cleared
    def den(m):
        d = c[m].copy()
        d[0] += 1
        for j in range(1,m):
            for i,a in enumerate(c[j]):
                d[i] += 2*a
        return d

    u = times(c[n],den(n-1))
    v = times(c[n-1],den(n))
    p = [n*a-(n-1)*b for a,b in zip(u,v)]
    while p[0]==0:
        p = p[1:]
    while sum(p)==0:
        for i in range(1,len(p)):
            p[i]+=p[i-1]
        p.pop()
    if count(p)!=1:
        raise ValueError("Multiple or absent roots")
    x = mp.findroot(lambda y:mp.polyval(p[::-1],y), (0,1),
                    solver='bisect',maxsteps=200, tol=mp.mpf('1e-45'))
    return -mp.log(x)/4


def moments(c,k,n):
    x = mp.exp(-4*k)
    return [mp.polyval(row[::-1],x) for row in c[:n+1]]


def slopes(c,k,n):
    s = mp.mpf(1)
    q = []
    for j,t in enumerate(moments(c,k,n)):
        q.append(-2*j*t/(s+t))
        s += 2*t
    return q


def corrected(c,k0,n,d):
    j = list(range(n-3*d,n+1,d))
    def eq(k,w):
        q = slopes(c,k,n)
        weights = [mp.power(i,-w) for i in j]
        # The divided differences have a common slope.
        diffs = [(q[j[i]]-q[j[i+1]])/(weights[i]-weights[i+1]) for i in range(3)]
        return diffs[0]-diffs[1],diffs[1]-diffs[2]

    k,w = mp.findroot(eq,(k0,1),maxsteps=60,tol=mp.mpf('1e-40'))
    q = slopes(c,k,n)
    b = (q[n]-q[n-d])/(mp.power(n,-w)-mp.power(n-d,-w))
    a = q[n]-b*mp.power(n,-w)
    return k,w,a,b


def prediction(c,n,k,w,a,b):
    u = moments(c,k,n)
    s = 1+2*sum(u)
    q = a+b*mp.power(n+1,-w)
    predicted = -q*s/(2*(n+1)+q)
    # Two independent comparisons at the very same k
    constant = slopes(c,k,n)[-1]
    flat = -constant*s/(2*(n+1)+constant)
    t = mp.log(n+1)
    past = list(range(n-3,n+1))
    basis = [mp.fprod((t-mp.log(i))/(mp.log(j)-mp.log(i)) for i in past if i!=j)
             for j in past]
    cubic = -mp.exp(sum(mp.log(-u[j])*v for j,v in zip(past,basis)))
    qpast = slopes(c,k,n)
    qnext = sum(qpast[j]*v for j,v in zip(past,basis))
    qcubic = -qnext*s/(2*(n+1)+qnext)
    if n+1==len(c):
        return predicted,flat,cubic,qcubic
    actual = moments(c,k,n+1)[-1]
    return predicted,flat,cubic,qcubic,actual,*(abs(x/actual-1) for x in (predicted,flat,cubic,qcubic))


def main():
    with (HERE/'crossing.csv').open('w',newline='') as out:
        writer = csv.writer(out,lineterminator='\n')
        writer.writerow(['dimension','n','stride','pair_K','pair_q','fit_K','correction','magnetic_power','amplitude',
                         'predicted_next','flat_q_next','log_cubic_next','q_cubic_next','actual_next',
                         'rel_prediction','rel_flat','rel_log_cubic','rel_q_cubic'])
        for dim,file in [(3,'order23.csv'),(2,'square25.csv')]:
            c = coefficients(HERE/file,dim)
            for n in range(12,len(c)):
                k0 = two_orders(c,n)
                q0 = slopes(c,k0,n)[-1]
                # Estimate the four-order branch on cubic data. The last
                # square-lattice control uses the same initial condition.
                steps = ([2,3,4] if n>=18 else [2]) if dim==3 else ([2] if n==23 else [0])
                for d in steps:
                    values = [k0,q0]
                    if d:
                        k,w,a,b = corrected(c,k0,n,d)
                        if w>0 and 0<a<1:
                            values += [k,w,a,b,*prediction(c,n,k,w,a,b)]
                    writer.writerow([dim,n,d]+[mp.nstr(x,19) for x in values]+['']*(15-len(values)))
                    print(dim,n,d,*[mp.nstr(x,8) for x in values],flush=True)


if __name__=='__main__':
    main()
