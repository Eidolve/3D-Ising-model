"""The shared parity index in a two-colour random current on a finite graph.

Input edges are labelled copies. The matrix of allocations across the cut
is never materialized. Integers hold vertex sets as bit masks.
"""
from itertools import product

def rank(cols):
    basis={}
    for v in cols:
        while v:
            i=v.bit_length()-1
            if i not in basis:
                basis[i]=v
                break
            v^=basis[i]
    return len(basis)

def allocations(left,right,sources=()):
    """Return the number of nonempty all-one blocks, rows/block, columns/block."""
    x=[(1<<i)^(1<<j) for i,j in left]
    y=[(1<<i)^(1<<j) for i,j in right]
    boundary=0
    for i in sources:boundary ^= 1<<i
    a,b,c=rank(x),rank(y),rank(x+y)
    if rank(x+y+[boundary])>c:return 0,0,0
    return 1<<(a+b-c),1<<(len(x)-a),1<<(len(y)-b)

def two_slabs(L):
    # Three open planes at z=0,1,2. In-plane edges on the shared plane
    # belong to the left slab. Vertical edges have multiplicity two.
    layers=[[],[]]
    for z,i,j in product(range(3),range(L),range(L)):
        a=z*L*L+i*L+j
        side=int(z==2)
        if i+1<L: layers[side].append((a,a+L))
        if j+1<L: layers[side].append((a,a+1))
        if z<2:layers[z].extend([(a,a+L*L)]*2)
    return layers

if __name__=='__main__':
    for length in (2,3,4,8,16):
        x,y=two_slabs(length)
        blocks,r,c=allocations(x,y,[0,3*length**2-1])
        print("side",length,"shared bits",blocks.bit_length()-1,
              "log2 allocations",(blocks*r*c).bit_length()-1)
