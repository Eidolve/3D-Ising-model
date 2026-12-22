"""Obtain tr(T_q^3) by cutting a periodic q x q x 3 torus in a second direction."""
import csv
from spectrum import HERE,square,spectrum
import numpy as np

with (HERE/'rotated.csv').open('w') as f:
    table=csv.writer(f,lineterminator='\n')
    table.writerow(['q','short_axis','rotated_dimension','tr_T3'])
    for q in [3,4,5]:
        d,sh=square(q,3)
        vals=spectrum(q,d,sh,lambda _:None,3)
        table.writerow([q,3,len(vals),np.sum(vals**q)])
        f.flush()
