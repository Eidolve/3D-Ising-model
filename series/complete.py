"""Complete two high-temperature orders and extract hard dimers exactly."""
import csv
from fractions import Fraction as F
from pathlib import Path
from thermal import coefficients

# v=tanh K, homogeneous dimensionless field h. Zero-field pressure after
# removing log(2)+3 log(cosh K), Arisue–Fujiwara, hep-lat/0209002 Table I.
FREE={24:266958797382, 25:0, 26:4437596650548, 27:0}
# Campostrini et al., cond-mat/0201180, p. 7, standard Ising model.
# Extended table, https://oeis.org/A002913/b002913.txt .
CHI={24:18554916271112254, 25:85923704942057238,
     26:397637244058624494, 27:1839992653230056950}


def rhs(a,r):
    """Unresolved parts of sum(A_k/k), sum(A_k) in column r."""
    return (2*(F(3*((-1)**(r-1)),r)-FREE[r])-sum(F(row[r],k) for k,row in enumerate(a) if k),
            CHI[r]-sum(row[r] for row in a))


def completed(path):
    """Add two thermal orders using the pressure and one susceptibility term."""
    import csv
    with Path(path).open() as f:
        n=max(int(row[0]) for row in list(csv.reader(f))[1:])
    if n not in (23,25):
        raise ValueError("Use 23 or 25 high-field orders.")
    a=coefficients(path,n+2)
    r=n+1
    # First determine the first omitted diagonal using only the pressure.
    diag=r*(2*(F(3*((-1)**(r-1)),r)-FREE[r])-
            sum(F(row[r],k) for k,row in enumerate(a) if k))
    if diag.denominator!=1:
        raise ArithmeticError("Noninteger diagonal")
    inferred=sum(row[r] for row in a)+int(diag)
    if inferred!=CHI[r]:
        raise ArithmeticError(f"Independent susceptibility disagrees at {r}")
    c,d=rhs(a,r+1)
    x=r*((r+1)*c-d)
    if x.denominator!=1:
        raise ArithmeticError("Noninteger off-diagonal")
    a.append([0]*r+[int(diag),int(x)])
    a.append([0]*(r+1)+[d-int(x)])
    return a


def dimers(a):
    """Return density, activity-pressure and entropy coefficients."""
    q=6
    d=[F((-1)**(r+1)*a[r][r],2) for r in range(1,len(a))]
    phi=[2*v/q for v in d]
    for n,value in enumerate(d,1):
        if n==1:
            yield (n,value,value,'','')
            continue
        # D=phi**(-k).  phi D' = -k phi' D.
        k=n-1
        D=[F(1)]
        for i in range(1,k+1):
            D.append(-sum((i-j+k*j)*phi[j]*D[i-j] for j in range(1,i+1))/i)
        C=2*q**k-D[k]
        yield n,value,value/n,C,C/(2*q**k*n*k)


if __name__=='__main__':
    import sys
    folder=Path(__file__).resolve().parent
    a=completed(sys.argv[1] if len(sys.argv)>1 else folder/'order25.csv')
    j=len(a)-2
    print('Predicted chi',j,sum(row[j] for row in a))
    print('New triangle',a[j][j],a[j][j+1],a[j+1][j+1])
    if j==26:
        old=completed(folder/'order23.csv')
        if [row[:26] for row in a[:26]]!=old:
            raise ArithmeticError("Thermal reconstructions disagree")
    with (folder/'dimers.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['n','density','pressure','entropy_C','entropy_a'])
        w.writerows(dimers(a))
