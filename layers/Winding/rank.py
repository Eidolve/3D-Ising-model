"""Paired Renyi measurements on the same families of finite periodic boxes."""
import sys
import numpy as np
from winding_summary import D, R, chains, rows, leave_one_out, value, write

def extra():
    from run_winding import simulate
    grid=[(32,32,64,500),(32,64,64,400),(32,64,128,280)]
    simulate('rank_counts.csv',grid,192,87201752)

def film_log_ratio():
    b={key:leave_one_out(data)[:,1] for key,data in chains().items()}
    # The extra geometries supply the lateral contributions at thickness 32.
    add={}
    for row in rows(D/'rank_counts.csv'):
        a,c,d,axis,i,seed,burn,n,a2,b2,*_=map(int,row.values())
        sides=[a,c,d]
        z=sides.pop(axis)
        key=(*sorted(sides),z)
        add.setdefault(key,[[] for _ in range(R)])[i].append(b2/(2*n))
    for key,data in add.items():
        b[key]=leave_one_out(np.array(data).mean(1)[:,None])[:,0]
    def g(x,y,z):return -np.log(b[min(x,y),max(x,y),z])
    def C(q,s):return 2*g(q,s,q)+g(2*q,s,q)
    def G(q,s):
        if q<=2*s:return g(q,q,s)
        m=q//2
        return 4*G(m,s)-2*C(m,s)+C(m,2*s)
    return G

def estimates():
    G=film_log_ratio()
    output=[]
    eps=.1
    fields='B_s B_2s log_B_s log_B_2s log_lower log_upper log_refined log_width log_refined_width'
    for s,end in [(4,32),(6,48),(8,128),(12,48),(16,64)]:
        q=s
        while q<=end:
            u,v=G(q,s),G(q,2*s)
            W,H=np.exp(u/2),np.exp(v/2)
            lower=v+2*np.log1p(-eps**2)
            upper=u-np.log(4*eps**2)
            refined=np.log(3*W*H+(W-H)**2/(4*eps**2))
            values=[np.exp(-u),np.exp(-v),-u,-v,lower,upper,refined,upper-lower,refined-lower]
            output.append([q,s,q//s,eps,*[z for vals in values for z in value(vals)]])
            q*=2
    write('rank.csv','q s aspect epsilon '+' '.join(f'{f} SE_{f}' for f in fields.split()),output)

if __name__=='__main__':
    if '--simulate' in sys.argv: extra()
    estimates()
