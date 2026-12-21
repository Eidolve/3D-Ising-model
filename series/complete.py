"""Complete two high-temperature orders and extract hard dimers exactly."""
import csv
from fractions import Fraction as F
from pathlib import Path
from thermal import coefficients

# v=tanh K, homogeneous dimensionless field h. Zero-field pressure after
# removing log(2)+3 log(cosh K), Arisue–Fujiwara, hep-lat/0209002 Table I.
FREE={24:266958797382, 25:0}
# Campostrini et al., cond-mat/0201180, p. 7, standard Ising model.
CHI={24:18554916271112254, 25:85923704942057238}


def rhs(a,r):
    """Unresolved parts of sum(A_k/k), sum(A_k) in column r."""
    return (2*(F(3*((-1)**(r-1)),r)-FREE[r])-sum(F(row[r],k) for k,row in enumerate(a) if k),
            CHI[r]-sum(row[r] for row in a))


def completed(path):
    """Use 23 Lee–Yang moments and zero-field data to determine rows 24,25."""
    a=coefficients(path,25)
    if len(a)!=24:
        raise ValueError('Expected 23 high-field orders.')
    c24,d24=rhs(a,24)
    if c24*24!=d24:
        raise ArithmeticError('Independent 24th-order closure disagrees.')
    c,d=rhs(a,25)
    x=24*(25*c-d)
    if x.denominator!=1:
        raise ArithmeticError('24th row not integral.')
    x=x.numerator
    a.append([0]*24+[d24,x])
    a.append([0]*25+[d-x])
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
    a=completed(sys.argv[1] if len(sys.argv)>1 else folder/'order23.csv')
    print('A24,24  A24,25  A25,25')
    print(a[24][24],a[24][25],a[25][25])
    with (folder/'dimers.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['n','density','pressure','entropy_C','entropy_a'])
        w.writerows(dimers(a))
