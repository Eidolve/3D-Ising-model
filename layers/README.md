# Layer and slab experiments

These finite-width calculations use double precision, with no interval claim. The input $K=0.221654626$ is held fixed at $h=0$. Run from this directory. The programs use the transfer implementation in the adjacent pressure directory.

```sh
export OPENBLAS_NUM_THREADS=1
python slab.py > slab.txt
python layer.py
python variational.py
python columns.py
python greedy.py
```

| Program | Matrix or vector being studied | Output |
|---|---|---|
| slab.py | Complete propagation spectrum at widths 3 and 4 via symmetry sectors | [slab.txt](slab.txt) |
| layer.py | Singular values of the unit Perron vector split inside the layer | [layer.csv](layer.csv) |
| variational.py | Pressure lost by truncating this known vector in three site orders | [variational.csv](variational.csv) |
| columns.py | Trial vectors $T^q e_s$ for every boundary orbit and $T^q d$ | [columns.csv](columns.csv) |
| greedy.py | Sequential boundary selection using finite transfers, followed by an equal-cap comparison | [greedy.csv](greedy.csv) |

The pressure loss is the logarithm of the Perron eigenvalue divided by the trial Rayleigh quotient, all divided by the number of spins in a layer. It refers to the infinite cylinder of the specified width. In greedy.csv the pinned trial at depth $q$ and the free trial at depth $q-1$ both have virtual dimension at most $2^q$. In columns.csv the two trials instead use equal depth. The bit strings in both files are fixed-width binary labels, with the low bit at the first lattice site. Keep leading zeroes when importing.

The choice in greedy.py uses only two candidate values per spin. Floating point rounding can select different tied branches. The calculation still acts on a complete layer, so memory grows exponentially with the transverse area. The theory describes the representability of the result in two dimensions. See [free slabs](../theory/Free.md) and [boundary selection](../theory/Spatial.md).
