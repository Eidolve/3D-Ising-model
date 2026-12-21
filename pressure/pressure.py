"""Bounds on infinite-volume pressure and magnetization from Lee-Yang moments.
All user parameters are decimal strings. Root guesses and trial fields use
floating point. The evaluations reported in the CSV use interval arithmetic.
"""
import argparse, csv, math

from mpmath import mp, iv

mp.dps = 190
iv.dps = 300
I=iv.mpf
def moments(file,K,order):
    # cos(j theta) moments from a table of exact integer polynomials
    C=[I(1)]+[I(0) for _ in range(order)]
    used=set()
    with open(file) as f:
        for row in csv.DictReader(f):
            k,r,c=(int(row[a]) for a in ('order','power','coefficient'))
            if k<=order:
                C[k]+=c*iv.exp(-4*K*(3*k-r))
                used.add(k)
    if used!=set(range(1,order+1)):
        raise ValueError('Requested order is absent from input table')
    # t^k=sin^(2k)(theta/2)
    return [(math.comb(2*k,k)+2*sum((-1)**j*math.comb(2*k,k-j)*C[j] for j in range(1,k+1)))/I(4**k)
            for k in range(order+1)]

def inner(A,B,M):
    return sum(a*b*M[i+j] for i,a in enumerate(A) for j,b in enumerate(B))

def shift_sub(A,alpha,B,beta):
    return [(A[i-1] if i>0 else 0) - (alpha*A[i] if i<len(A) else 0)
            - (beta*B[i] if i<len(B) else 0) for i in range(len(A)+1)]

def sign(P,x):
    p=I(0)
    for v in reversed(P):
        p=p*x+v
    if p>0: return 1
    if p<0: return -1
    raise ArithmeticError('Polynomial sign unresolved')

def roots(M,n):
    if not n:return []
    # monic orthogonal recurrence and Jacobi matrix
    a,b=[I(1)],[]; norm0=I(1)
    J=mp.matrix(n)
    for i in range(n):
        norm=inner(a,a,M)
        if not norm>0: raise ArithmeticError('Moment norm unresolved')
        alpha=inner(a,a,M[1:])/norm
        beta=norm/norm0 if i else I(0)
        J[i,i]=mp.mpf(alpha.mid)
        if i:
            J[i,i-1]=J[i-1,i]=mp.sqrt(mp.mpf(beta.mid))
        a,b,norm0=shift_sub(a,alpha,b,beta),a,norm
    # Each disjoint sign-changing interval holds a distinct root of degree n.
    boxes=[]
    for x in mp.eigsy(J,eigvals_only=True):
        delta=mp.mpf('1e-40')
        lo,hi=mp.nstr(x-delta,85),mp.nstr(x+delta,85)
        root=I([lo,hi])
        if not (root>0 and root<1 and (not boxes or root>boxes[-1])
                and sign(a,I(lo))*sign(a,I(hi))==-1):
            raise ArithmeticError('Root interval too wide or precision insufficient')
        boxes.append(root)
    return boxes

def rule(M,n,lobatto=False):
    if lobatto:
        A=[a-b for a,b in zip(M[1:],M[2:])]
        t=[I(0),*roots(A,n-1),I(1)]
    else:
        t=roots(M,n)
    w=[]
    for i,x in enumerate(t):
        coeff=[I(1)]; denom=I(1)
        for j,y in enumerate(t):
            if j!=i:
                coeff=shift_sub(coeff,y,[],I(0)); denom*=x-y
        weight=sum(a*b for a,b in zip(coeff,M))/denom
        if not weight>0: raise ArithmeticError('Weight unresolved')
        w.append(weight)
    return list(zip(t,w))

def integrate(Q,K,h):
    e=iv.exp(h)
    s=(e-1/e)/2
    c=(e+1/e)/2
    x=s*s
    p=3*K+iv.ln(2)+sum(w*iv.ln(t+x) for t,w in Q)/2
    m=s*c*sum(w/(t+x) for t,w in Q)
    return p,m

def differential(K,b):
    return (1-b*b)*(iv.sqrt(1+(iv.exp(4*K)-1)*(1-b*b))**3)

def trial(K,Q,h):
    # A numerical optimizer proposes the evaluation point, never a bound.
    from scipy.optimize import minimize_scalar
    k=float(K.mid); h=float(h.mid)
    q=[(float(t.mid),float(w.mid)) for t,w in Q]
    def minus(u):
        x=math.sinh(u)**2
        b=min(1.,math.sqrt(x*(1+x))*sum(w/(t+x) for t,w in q))
        p=3*k+math.log(2)+sum(w*math.log(t+x) for t,w in q)/2
        f=(1-b*b)*(1+math.expm1(4*k)*(1-b*b))**1.5
        return -(p-(u-h)*b+.5*(u-h)**2*f)
    res=minimize_scalar(minus,method='bounded',bounds=(max(1e-7,h),h+.9),
                        options={'xatol':1e-11})
    return I(format(res.x,'.14g'))

def backward(K,Q,h,u):
    p,b=integrate(Q,K,u)
    if not b<1: b=I(1)
    diff=differential(K,b)
    return p-(u-h)*b+(u-h)**2*diff/2,b-(u-h)*diff

def floorval(x,d=12):
    u=int(mp.floor(mp.mpf(x.a)*10**d))-1
    while not I(u)/10**d<=x:
        u-=1
    return u

def output_num(x):
    return ('-' if x<0 else '')+str(abs(x)//10**12)+'.'+str(abs(x)%10**12).zfill(12)

def bounds(K,G,B,n,h):
    pg,mg=integrate(G,K,h)
    lower=[pg-1/(n*(iv.exp(4*n*h)+1))]
    upper=[I(1)]
    if h>0:
        pb,mb=integrate(B,K,h)
        lower.append(pb)
        upper.append(mb)
    u=trial(K,B,h)
    if u>h:
        pl,mu=backward(K,B,h,u)
        lower.append(pl);upper.append(mu)
    # All spins aligned and the empty even subgraph at zero field.
    lower+=[3*K+h,iv.ln(2)+3*iv.ln((iv.exp(K)+iv.exp(-K))/2)]
    return [max(floorval(a) for a in lower),-floorval(-pg),
            max(0,floorval(mg)),min([10**12]+[-floorval(-a) for a in upper])]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--table',default='../series/order25.csv')
    parser.add_argument('--K',nargs='+',default=['0.12','0.2','0.221654626','0.24','0.32','0.5'])
    parser.add_argument('--field',nargs='+',default=['0','0.01','0.05','0.1','0.2','0.5','1'])
    parser.add_argument('--nodes',type=int,nargs='+',default=[2,4,6,8,10,12,13])
    parser.add_argument('--out',default='bounds.csv')
    args=parser.parse_args()
    with open(args.out,'w',newline='') as file:
        writer=csv.writer(file)
        writer.writerow(['K','h','nodes','p_lower','p_upper','m_lower','m_upper'])
        for k in args.K:
            K=I(k)
            if not K>0:raise ValueError('Use K>0. K=0 factorizes exactly.')
            M=moments(args.table,K,2*max(args.nodes)-1)
            for n in args.nodes:
                G=rule(M,n);B=rule(M,n,True)
                for hh in args.field:
                    h=I(hh)
                    if not h>=0:raise ValueError('Use h>=0 by symmetry')
                    row=[k,hh,n]+list(map(output_num,bounds(K,G,B,n,h)))
                    writer.writerow(row)
                    if n==max(args.nodes):print(*row)
if __name__=='__main__':main()
