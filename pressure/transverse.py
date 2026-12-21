"""Two-sided zero-field bounds. Run from the pressure directory."""
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import csv
import subprocess

from pressure import I, floorval, output_num, iv
from strip import gain


def evaluate(exe, k):
    K = I(k)
    if not Decimal('0.10') <= Decimal(k) <= Decimal('0.50'):
        raise ValueError('Use 0.10 <= K <= 0.50')
    w = float(iv.exp(-2*K).mid)
    if not abs(I(w)-iv.exp(-2*K)) < I('1e-15')*w:
        raise ArithmeticError('Input precision')
    raw = subprocess.check_output([exe, repr(w)], text=True).split()
    insertion, upper = [I(float(x)) for x in raw]
    base = K + iv.ln(1 + iv.exp(-2*K)) + gain(14, 1, K, I(0), w, 1., 9)
    lower = base + K + iv.ln(insertion * (1-I('1e-9')))
    upper = 3*K + iv.ln(upper * (1+I('1e-9')))/25
    return [k, output_num(floorval(lower)), output_num(-floorval(-upper))]


def main():
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument('--K', nargs='+', default=['0.221654626'])
    cmd.add_argument('--output', default='transverse.csv')
    args = cmd.parse_args()
    with TemporaryDirectory() as folder, open(args.output, 'w', newline='') as f:
        exe = str(Path(folder)/'transverse')
        src = str(Path(__file__).with_suffix('.cpp'))
        subprocess.run(['g++', '-std=c++17', '-O3', '-march=native', src, '-o', exe],
                       check=True)
        out = csv.writer(f)
        out.writerow(['K','lower','upper'])
        for k in args.K:
            row = evaluate(exe, k)
            out.writerow(row)
            print(*row, flush=True)


if __name__ == '__main__':
    main()
