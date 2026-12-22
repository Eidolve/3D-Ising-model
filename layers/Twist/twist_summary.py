"""Twist ratio and its lateral continuation. Run from a sibling of Winding."""
import csv
from pathlib import Path
import sys
import numpy as np
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'Winding'))
from winding_summary import chains,rows,leave_one_out,value,R

def write(name,header,out):
    with (D/name).open('w') as f:
        t=csv.writer(f,lineterminator='\n')
        t.writerow(header.split())
        for r in out:
            t.writerow([f'{x:.10g}' if isinstance(x,float) else x for x in r])

def main(paired=False):
    samples={k:leave_one_out(x) for k,x in chains().items()}
    out=[]
    for q,y,s in sorted(samples):
        if q!=y or q%s or q//s not in (1,2,3,4):continue
        a=samples[q,q,s][:,0]
        if min(a)>0:out.append([q,s,q//s,*value(a),*value(-np.log(a)*(s/q)**2)])
    write('direct.csv','q s aspect A SE_A Delta SE',out)
    direct=[]
    for q,w,s in sorted(samples,key=lambda key:(key[2],key[0])):
        if q!=w: continue
        a,b=samples[q,q,s][:,:2].T
        if min(a)>0 and min(b)>0:
            direct.append([s,q,q/s,*value(np.log(b/a)*(s/q)**2)])
    write('cover_direct.csv','s q aspect gap SE_gap',direct)
    tab={}
    for r in rows(D/'twist.csv'):
        s,q,w,ap,mode,j,seed,burn,n,m=map(int,r.values())
        tab.setdefault((s,q,w,ap,mode),{})[j]=m/n
    obs={k:leave_one_out(np.array([[v[i]] for i in range(R)]))[:,0] for k,v in tab.items()}
    ref={}
    for t,path in [(0,D.parent/'Winding'/'moments.csv'),(1,D/'moments_ap.csv')]:
        vals={(int(u['x']),int(u['L'])):float(u['logZ']) for u in rows(path) if u['x']==u['y']}
        for n in (3,4):
            ref[n,n,n,t]=np.exp(vals[n,2*n]-2*vals[n,n])
    ratio={}
    out=[]
    for s,q,w,ap,mode in sorted(obs):
        if mode!=1:continue
        den=obs[s,q,w,ap,1]
        num=obs[s,q,w,ap,0]
        B=num/den
        ratio[s,q,w,ap]=B
        start=np.array([tab[s,q,w,ap,i][j] for i in (0,1) for j in range(R)]).reshape(2,R)
        ds=start[:,::2]-start[:,1::2]
        out.append([s,q,w,ap,*value(num),*value(den),*value(B),ds[0].mean(),ds[1].mean(),ref.get((s,q,w,ap),'')])
    write('lateral.csv','s q w twisted p_base SE_base p_join SE_join ratio SE ordered_minus_random_base ordered_minus_random_join transfer_ratio',out)
    out=[]
    gaps=[]
    moves=[]
    if paired:
        from rank import film_log_ratio
        G=film_log_ratio()
    for s in [4,6,8,12,16]:
        q=2*s
        a=-np.log(samples[q,q,s][:,0])
        for _ in range(3):
            try:
                p=-2*np.log(samples[s,q,q][:,1])-np.log(samples[s,2*q,q][:,1])
                ap=-2*np.log(ratio[s,q,q,1])-np.log(ratio[s,q,2*q,1])
            except KeyError:break
            a=4*a+ap-p
            q*=2
            delta=a*(s/q)**2
            if paired:
                g=G(q,s)
                gap=(a-g)*(s/q)**2
                prev_G=G(q//2,s)
                cp2=g-4*prev_G+2*p
                scale=(s/q)**2
                moves.append([s,q//2,q,*value(ap),*value(p),*value(cp2),*value(scale*(ap-p)),
                              *value(scale*(ap+p-cp2))])
                gaps.append([s,q,q//s,*value(delta),*value(g*(s/q)**2),*value(gap),
                             *value(np.exp(g-a))])
            diff=['','']
            if (q,q,s) in samples and np.min(samples[q,q,s][:,0])>0:
                diff=value(delta+np.log(samples[q,q,s][:,0])*(s/q)**2)
            out.append([s,q,q//s,*value(p),*value(ap),*value(delta),*value(np.exp(-a)),*diff])
    write('reconstructed.csv','s q aspect C_P SE_P C_AP SE_AP Delta SE A SE_A difference SE_difference',out)

    if paired:
        write('cover_shift.csv','s q doubled_q C_A SE_A C_P SE_P C_P2 SE_P2 shift_delta SE_delta shift_gap SE_gap',moves)
        write('cover.csv','s q aspect minus_logA_scaled SE_A minus_logB_scaled SE_B gap SE_gap A_div_B SE_ratio',gaps)

if __name__=='__main__':
    main('--paired' in sys.argv)
