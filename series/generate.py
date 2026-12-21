"""Generate exact cosine-moment polynomials for the cubic or square Ising ferromagnet."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import concurrent.futures

# All primes < 2^29 so even 26 unreduced products fit in 64 bits.
PRIMES = (536870909,536870879,536870869,536870849,536870839,536870837,536870819)

def interpolate(values, prime):
    """Normalize successive forward differences to get Newton coefficients."""
    coeff = [0]*len(values)
    factor = [1]
    for j in range(len(values)):
        for i,g in enumerate(factor):
            coeff[i] += values[0]*g
        factor = [(x-j*y)%prime for x,y in zip([0]+factor, factor+[0])]
        inv = pow(j+1,-1,prime)
        values = [(y-x)*inv%prime for x,y in zip(values,values[1:])]
    return [x%prime for x in coeff]

def generate(binary,n,jobs,square=False):
    # A set of l sites spans at most 3*l-ceil(3*l^(2/3)) edges.
    gap = next(x for x in range(3*n+1) if x**3 >= 27*n*n)
    degree = 3*n-gap
    if square:
        degree = 2*n-next(x for x in range(2*n+1) if x*x>=4*n)
    # Rooted deletion majorant gives a coefficient bound below 32**n / 4.
    total, primes = 1,[]
    for p in PRIMES:
        total *= p
        primes.append(p)
        if total * 2 > 32**n:
            break
    weights = [total//p*pow(total//p,-1,p) for p in primes]

    def worker(p):
        output = subprocess.check_output([binary,str(p),str(degree+1)],text=True)
        table = [[int(i) for i in row.split()] for row in output.splitlines()]
        print(f'Finished modulus {p}',file=sys.stderr,flush=True)
        return [interpolate(list(v),p) for v in zip(*table)]
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        tables = list(pool.map(worker,primes))
    for k,polys in enumerate(zip(*tables),1):
        for power, residues in enumerate(zip(*polys)):
            # The C++ coefficients are k times the reduced pressure coefficients.
            # The real part of the kth Lee--Yang moment has the opposite sign.
            x = -sum(w*r for w,r in zip(weights,residues))
            x = (x+total//2)%total-total//2
            if x:
                yield k,power,x

def main():
    n = int(sys.argv[1]) if len(sys.argv)>1 else 23
    jobs = int(sys.argv[2]) if len(sys.argv)>2 else 3
    square = len(sys.argv)>3 and sys.argv[3]=='square'
    limit = 25 if square else 23
    if not 2 <= n <= limit:
        raise SystemExit(f"Use orders 2 through {limit}.")
    src = Path(__file__).with_name('legendre.cpp')
    with tempfile.TemporaryDirectory() as folder:
        binary = str(Path(folder)/'coefficients')
        subprocess.run(['g++','-O3','-march=native','-std=c++17',f'-DORDER={n}',
                        *(['-DSQUARE'] if square else []),str(src),'-o',binary],check=True)
        rows = list(generate(binary,n,jobs,square))
    name = 'square' if square else 'order'
    with open(f'{name}{n}.csv','w',newline='') as output:
        writer = csv.writer(output,lineterminator='\n')
        writer.writerow(['order','power','coefficient'])
        writer.writerows(rows)
if __name__=='__main__':
    main()

