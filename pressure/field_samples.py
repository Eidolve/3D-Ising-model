"""Independent monotone chains for the bulk magnetization, using ./coupled."""
import argparse
import csv
import math
import statistics as st
import subprocess
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

D = Path(__file__).resolve().parent
# (h, side, margin, equilibration sweeps, measurement sweeps, chain count)
SHORT = [
    (.01,32,8,320,96,512),
    (.025,32,8,180,96,768),
    (.03,32,8,180,96,1536),
    (.05,32,8,96,64,768),
    (.1,32,8,64,64,3072),
    (.0286,32,8,160,64,12288),
    (.0291,32,8,160,64,3072),
]
LONG = [
    (.2,32,6,100,24000),
    (.01,64,16,500,5000),
    (.05,32,8,200,15000),
    (.1,32,6,200,24000),
    (.025,32,8,300,16000),
    (.01,32,8,400,24000),
    (.05,64,12,200,4000),
    (.1,64,12,200,4000),
    (.2,64,12,200,4000),
    (.025,64,14,400,5000),
    (.03,64,14,400,5000),
    (.0325,64,14,400,5000),
    (.035,64,14,400,5000),
    (.04,64,14,400,5000),
]
HEADER = 'h,L,margin,burn,sweeps,stride,seed,spin_free,spin_plus'


def simulate(item):
    short, j, r = item
    if short:
        args = SHORT[j][:-1]
        seed = (955461045682113527*(624873+j*1000+r)) % (1<<64)
        count = 128
    else:
        args = LONG[j]
        seed = (43219017632337103*(1+j*100+r)) % (1<<64)
        count = 1
    cmd = [D/'coupled',*args,2,seed,count]
    start = time.monotonic()
    text = subprocess.check_output(list(map(str,cmd)),text=True).strip()
    return text if short else text+f',{time.monotonic()-start:.5f}'


def lower_root(nums,den):
    """Floor 10^6 times (product(nums/den)/2000)^(1/N) using only integers."""
    a,b,n = 0,2*10**6+1,len(nums)
    target = 10**(6*n)*math.prod(nums)
    while b-a>1:
        x = (a+b)//2
        if 2000*(x*den)**n<=target:
            a=x
        else:
            b=x
    return a


def summarize(file,short):
    groups = defaultdict(list)
    for row in csv.DictReader(file):
        h=float(row['h'])
        L,b,burn,sweeps,stride = map(int,(row[k] for k in ('L','margin','burn','sweeps','stride')))
        groups[h,L,b,burn,sweeps,stride].append((int(row['spin_free']),int(row['spin_plus'])))
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(HEADER.split(',')[:6]+['chains','mean_free','se_free','mean_plus','se_plus']
                 +(['lower','upper'] if short else []))
    for key in sorted(groups):
        h,L,b,burn,sweeps,stride=key
        den=(L-2*b)**3*(sweeps//stride)
        vals=groups[key]
        n=len(vals)
        stats=[f'{x:.9f}' for spins in zip(*vals)
               for x in (st.mean(spins)/den,st.stdev(spins)/math.sqrt(n)/den)]
        limits=[]
        if short:
            lo=lower_root([den+v[0] for v in vals],den)-10**6
            hi=10**6-lower_root([den-v[1] for v in vals],den)
            limits=[f'{x/10**6:.6f}' for x in [lo,hi]]
        out.writerow([*key,n,*stats,*limits])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('experiment',choices=['short','long'])
    parser.add_argument('--summarize',type=argparse.FileType('r'))
    args=parser.parse_args()
    short=args.experiment=='short'
    if args.summarize:
        summarize(args.summarize,short)
    else:
        counts=[job[-1]//128 for job in SHORT] if short else [24]*len(LONG)
        print(HEADER+('' if short else ',seconds'))
        with ThreadPoolExecutor(max_workers=2) as pool:
            for row in pool.map(simulate,[(short,j,r) for j,n in enumerate(counts) for r in range(n)]):
                print(row,flush=True)
