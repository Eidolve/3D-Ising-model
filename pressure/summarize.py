"""Intersect the geometric and moment bounds at identical parameter values."""
from decimal import Decimal
import csv


def main():
    with open('transverse.csv') as f:
        transverse = {Decimal(r['K']): r for r in csv.DictReader(f)}
    with open('tilted.csv') as f, open('pressure.csv','w',newline='') as dest:
        out = csv.writer(dest)
        out.writerow(['K','h','order','p_lower','p_upper','width','m_lower','m_upper'])
        for row in csv.DictReader(f):
            k = Decimal(row['K'])
            lo,hi = map(Decimal, (row['p_lower'],row['p_upper']))
            if Decimal(row['h'])==0 and k in transverse:
                lo = max(lo,Decimal(transverse[k]['lower']))
                hi = min(hi,Decimal(transverse[k]['upper']))
            if lo>hi:
                raise ArithmeticError('Incompatible bounds')
            out.writerow([row['K'],row['h'],2*int(row['nodes'])-1,lo,hi,hi-lo,
                          row['m_lower'],row['m_upper']])


if __name__=='__main__':
    main()
