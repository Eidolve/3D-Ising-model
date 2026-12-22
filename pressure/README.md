# Infinite-volume pressure bounds

Run in this directory. The last table [pressure.csv](pressure.csv) contains the intersections at identical $(K,h)$. The reported spontaneous magnetization at $h=0$ is a bound on the right derivative. All logarithms are natural. The input $K=0.221654626$ is an ordinary decimal close to a [Monte Carlo estimate](https://arxiv.org/abs/1806.03558). These computations neither assume nor determine the critical coupling.

```sh
python pressure.py
python strip.py
python tilted.py --workers 3
python transverse.py --K 0.12 0.2 0.221654626 0.24 0.32 0.5
python summarize.py
```

* pressure.py evaluates [Lee–Yang moment bounds](../theory/Pressure.md) at several orders. The integer input is [order25.csv](../series/order25.csv). Its output bounds.csv records the Gauss node count $n$, using orders through $2n-1$.
* strip.py adds two geometric bounds at the highest order, producing combined.csv. tilted.py adds a rotated 18-site upper bound, producing tilted.csv.
* transverse.py compiles a zero-field C++17 calculation. Its [transverse sweep and 25-site quotient](../theory/Transverse.md) produce transverse.csv. The second pair of bounds is sometimes weaker, so summarize.py keeps the tighter endpoint on each side.

Replacing the first 23 moments with the first 25, holding the geometric calculations fixed, tightened 31 of 42 pressure intervals and 36 of 42 magnetization intervals at the printed precision. None widened. At $K=0.221654626$ the pressure width at $h=0.2$ decreased from $4.724437$ to $1.957416$ in units of $10^{-6}$. At zero field the active pressure endpoints still come from the geometry. The [earlier table](https://github.com/Eidolve/3D-Ising-model/blob/d822332063ba97bd228ec2bccc747f2f1c039db5/pressure/pressure.csv) uses the same grid.

The intermediate CSV files are regenerated locally. The final endpoints are numerical evaluations of inequalities using interval arithmetic and binary64 assumptions detailed in the linked derivations. They are not confidence intervals. Moment calculations need a positive $K$. The geometric scripts use the documented moderate range of fields and couplings.

The independent [comparison of free and aligned faces](../theory/Boxes.md) in boxes.csv can be regenerated with

```sh
g++ -std=c++17 -O3 -march=native boxes.cpp -o boxes
./boxes > boxes.csv
```

The default sweep uses four couplings and both boundary conditions. A single decimal coupling can be passed as the first argument. Its small-box values are estimates and are omitted from the bounds in pressure.csv.

The [mixed-cap construction](../theory/SlabBounds.md) bounds both sides from cuboids using integer partition sums and rational bounds on logarithms. Run `python caps.py > caps.csv` for the [small-box results](caps.csv). Its optional arguments are the decimal coupling, maximum transverse side and maximum height. At the reported sizes the prior transverse calculation is tighter.

## Bulk magnetization from monotone couplings

[Reversal.md](../theory/Reversal.md) derives statistical intervals for seven fixed fields and gives the commands to reproduce [field_bounds.csv](field_bounds.csv), [field_sizes.csv](field_sizes.csv), and [field_probe.csv](field_probe.csv). The long runs are in [coupled.csv](coupled.csv). These intervals and the deterministic moment inequalities in pressure.csv have different interpretations.
