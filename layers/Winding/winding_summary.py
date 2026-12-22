"""Summarize independent simulation chains and rotated transfer traces."""
import csv
from pathlib import Path
import numpy as np

D=Path(__file__).resolve().parent
R=24
def rows(p):
    with p.open() as f:
        return list(csv.DictReader(f))

def chains():
    d={}
    for name in ('winding.csv','thin.csv','lateral.csv','extended.csv'):
        for row in rows(D/name):
            x,y,z,axis,run,seed,burn,sweeps,A2,B2,both,neither,prod=map(int,row.values())
            sides=[x,y,z]
            t=sides.pop(axis)
            key=(*sorted(sides),t)
            v=d.setdefault(key,{})
            v.setdefault(run,[]).append(np.array([A2/2,B2/2,both/2,neither-prod])/sweeps)
    # Average symmetry-related directions within each chain. Independent
    # chains (not individual axes or sweeps) are the statistical units.
    return {k:np.stack([np.mean(d[k][r],0) for r in range(R)]) for k in d}

def leave_one_out(x):
    t=x.sum(axis=0)
    return np.vstack([t/R,(t-x)/(R-1)])

def value(v):
    m=v[1:].mean()
    return [v[0],np.sqrt((R-1)/R*np.sum((v[1:]-m)**2))]

def write(name,header,out):
    with (D/name).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        for row in out:
            w.writerow([f'{x:.10g}' if isinstance(x,float) else x for x in row])

def reference():
    z={(int(u['x']),int(u['y']),int(u['L'])):(float(u['logZ']),float(u['A']))
       for u in rows(D/'moments.csv')}
    out={}
    for (x,y,L),(f,a) in z.items():
        if (x,y,2*L) not in z:continue
        b=np.exp(z[x,y,2*L][0]-2*f)
        out[x,y,L]=(a,b,(1+a*a)/2-b)
    # For q=5 add the previous projected estimates + stochastic tail traces.
    top=np.zeros((2,2))
    rem=np.zeros((2,128,2))
    base=D.parent
    for i,name in enumerate(('tail.csv','tail2.csv')):
        for r in rows(base/name):
            if int(r['parity'])!=1-2*i:continue
            a=np.array([float(r['m5']),float(r['m10'])])
            j=int(r['sample'])
            if j<0:top[i]+=a
            else:rem[i,j]=a
    even,odd=top+rem.mean(axis=1)
    a=(even[0]-odd[0])/(even[0]+odd[0])
    b=(even[1]+odd[1])/(even[0]+odd[0])**2
    out[5,5,5]=(a,b,(1+a*a)/2-b)
    return out

def summarize():
    data=chains()
    samples={k: leave_one_out(d) for k,d in data.items()}
    ref=reference()
    table=[]
    for (x,y,L),v in sorted(samples.items()):
        A,B,delta,control=v.T
        raw=data[x,y,L]
        init=raw[::2,1]-raw[1::2,1]
        table.append([x,y,L,*value(A),*value(B),*value(delta),*value(control),init.mean(),
                      init.std(ddof=1)/np.sqrt(len(init)),*ref.get((x,y,L),('','',''))])
    write('ratios.csv','x y L A SE_A B SE_B D SE_D A2_control SE_control B_ordered_minus_random SE_start A_transfer B_transfer D_transfer',table)
    def g(x,y,L):
        return -np.log(samples[min(x,y),max(x,y),L][:,1])
    def lateral(q,s):
        return 2*g(q,s,q)+g(2*q,s,q)
    out=[]
    for q in (3,4,5,6,8,12,16):
        if (2*q,2*q,q) not in samples: continue
        d=[g(q,q,q),g(q,2*q,q),g(2*q,2*q,q)]
        a=(4*d[0]+2*d[1]+d[2])/7
        out.append([q,*value(a),*value(7*a/(8*q**3)),*[t[0] for t in d]])
    write('cubes.csv','q pressure_cancelled SE p_q_minus_p_2q SE_p log_inverse_B111 log_inverse_B121 log_inverse_B221',out)
    out=[]
    for q,y,s in sorted(samples):
        if q!=y or q%s or q//s not in (2,3,4): continue
        out.append([q,s,q//s,*value((4/7)*(s/q)**2*g(q,q,s))])
    write('films.csv','q s aspect theta_direct SE',out)
    out=[]
    for s in (4,6,8,12):
        q=2*s
        d=g(q,q,s)
        for j in range(3):
            try:
                d=4*d-2*lateral(q,s)+lateral(q,2*s)
            except KeyError:
                break
            q*=2
            th=(4/7)*(s/q)**2*d
            b=np.exp(-d)
            if (q,q,s) in samples and np.min(samples[q,q,s][:,1]) > 0:
                diff=value(th-(4/7)*(s/q)**2*g(q,q,s))
            else:diff=['','']
            out.append([q,s,q//s,*value(th),*value(b),*diff])
    write('lateral_films.csv','q s aspect theta_rebuilt SE B_rebuilt SE_B rebuilt_minus_direct SE_difference',out)

if __name__=='__main__':
    summarize()
