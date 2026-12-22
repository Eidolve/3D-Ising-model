"""TV from independence of k actual cylinder pairs by convolution of log likelihoods."""
from pathlib import Path
import csv
import math
import numpy as np
from scipy.fft import rfft, irfft
from scipy.linalg import eigh
from spectrum import square, K, popcount

ROOT = Path(__file__).resolve().parent


def laws(q=3):
    d, _ = square(q)
    x = np.arange(len(d), dtype=np.uint32)
    T = d[:, None]*np.exp(K*(q*q-2.*popcount(x[:, None]^x)))*d
    w, U = eigh(T, driver='evd')
    v = abs(U[:, -1])
    pi = v**2
    pi /= pi.sum()
    den = np.sqrt(pi[:, None]*pi[None, :])
    ref = pi[:, None]*pi[None, :]
    A = T/w[-1]
    for s in (3, 4, 6, 8, 10, 12):
        R = np.linalg.matrix_power(A, s)/den
        R /= np.sum(ref*R)
        yield s, R.ravel(), ref.ravel()


def convolve(R, ref, size=2**22, period=64.):
    # Split each atom between adjacent grid points preserving its mean.
    h = period/size
    u = np.log(R)/h
    low = np.floor(u).astype(np.int64)
    f = u-low
    idx = low % size
    p = (np.bincount(idx, ref*(1-f), minlength=size)
         + np.bincount((idx+1) % size, ref*f, minlength=size))
    p /= p.sum()
    fourier = rfft(p)
    val = np.arange(-size//2, 0)*h
    loss = -np.expm1(val)
    # The two Chernoff terms control wrap-around of the rounded sum.
    mgf = [np.log(np.sum(ref*((1-f)*np.exp(t*h*low)+f*np.exp(t*h*(low+1)))))
           for t in (1.,-1.)]
    variance = np.sum(ref*(R-1)**2)
    for scale in (.25, 1., 4.):
        k = max(1, round(scale/variance))
        v = k*variance
        pv = irfft(fourier**k, n=size)
        tv = pv[size//2:] @ loss
        kh2 = k*h*h
        a = 3*math.sqrt(kh2)
        radius = math.ceil(a/h)
        cusp = pv[:radius+1].sum()+pv[-radius:].sum()
        tail = 2*(a+kh2/(4*a))*math.exp(-2*a*a/kh2)
        bound = kh2/8 + a*cusp + tail + sum(math.exp(k*m-period/2) for m in mgf)
        pred = math.erf(math.sqrt(v/8))
        yield k, v, tv, pred, tv-pred, bound


if __name__ == '__main__':
    with (ROOT/'crossover.csv').open('w') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(['q','K','s','k','v','tv_product','normal_limit','difference','grid_wrap_bound'])
        for s, R, ref in laws():
            for row in convolve(R, ref):
                out.writerow([3, K, s, *row])
                print(s, *row, flush=True)

