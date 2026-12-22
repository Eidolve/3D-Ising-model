"""Independent replica-pair cluster simulations on periodic boxes. Run after compiling winding.cpp."""
from pathlib import Path
import os
import subprocess

D=Path(__file__).resolve().parent
os.environ.setdefault('OMP_NUM_THREADS','4')
boxes=[
    (3,3,3,24000),(4,4,4,24000),(5,5,5,24000),
    (2,4,4,16000),(3,5,5,16000),
    (3,3,6,16000),(3,6,6,16000),(4,4,8,16000),(4,8,8,16000),
    (5,5,10,12000),(5,10,10,12000),
    (6,6,6,16000),(6,6,12,12000),(6,12,12,12000),
    (8,8,8,16000),(8,8,16,12000),(8,16,16,12000),
    (10,10,10,10000),(12,12,12,10000),
    (12,12,24,6000),(12,24,24,6000),
    (16,16,16,6000),(16,16,32,3600),(16,32,32,3600),
    (20,20,20,4000),(24,24,24,3000),(32,32,32,1600)]

thin=[
    (4,12,12,10000),(4,16,16,10000),
    (6,18,18,6000),(6,24,24,6000),
    (8,24,24,5000),(8,32,32,5000),
    (12,36,36,3000),(12,48,48,3000)]

lateral=[
    (4,8,16,3600),(6,12,24,2100),(8,16,32,1800),
    (4,16,32,900),(12,24,48,1000),(6,24,48,600),
    (8,32,64,500),(16,32,64,500)]

extended=[
    (8,64,64,200),(8,64,128,200),(16,64,64,300),(16,64,128,300),
    (24,24,48,800),(24,48,48,500),(12,48,96,200),(24,48,96,300)]

def simulate(name,grid,burn,seed):
    with (D/name).open('w') as f:
        for j,(a,b,c,n) in enumerate(grid):
            cmd=[D/'winding',str(a),str(b),str(c),str(burn),str(n),'24',str(seed+j*1000)]
            lines=subprocess.check_output(cmd,text=True).splitlines()
            if j==0:print(lines[0],file=f)
            for row in sorted(lines[1:]):print(row,file=f)
            f.flush()

if __name__=='__main__':
    simulate('winding.csv',boxes,512,79902873)
    simulate('thin.csv',thin,512,88224734)
    simulate('lateral.csv',lateral,256,33717321)
    simulate('extended.csv',extended,160,1031487)
