from pathlib import Path
import os
import subprocess

D=Path(__file__).resolve().parent
os.environ.setdefault("OMP_NUM_THREADS","6")
cases=[(3,3,3,1,10000),(4,4,4,1,8000),(4,4,4,0,6000)]
for s,n,m in [(6,2200,600),(8,1500,400),(4,3000,900),(12,800,200),(16,400,100)]:
    cases.extend([(s,2*s,2*s,1,n),(s,2*s,4*s,1,n),(s,4*s,4*s,1,m),(s,4*s,8*s,1,m)])
cases.extend([(8,64,64,1,400),(8,64,128,1,300)])
if __name__=='__main__':
    with (D/'twist.csv').open('w') as f:
        for j,(s,q,w,twist,n) in enumerate(cases):
            for swap in (0,1):
                args=(s,q,w,twist,swap,192,n,24,17895104+200*j+100*swap)
                cmd=[D/'antiperiodic',*map(str,args)]
                lines=subprocess.check_output(cmd,text=True).splitlines()
                if j==0 and swap==0:print(lines[0],file=f)
                for line in sorted(lines[1:]):print(line,file=f)
                f.flush()
