import os as _os
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))
"""Robustez de las afirmaciones Monte Carlo (Sec. 6.2) con semillas distintas de 0,1,2."""
import sys
sys.path.insert(0, _ROOT)
import numpy as np
from multiprocessing import Pool
from model import Model
from sens import prop7

def run(seed):
    rng = np.random.default_rng(seed)
    nst = ns = na = nj = 0; minR = np.inf
    for _ in range(1500):
        R0 = np.exp(rng.uniform(np.log(1.02), np.log(40)))
        al, be, rho = rng.uniform(0, 6), rng.uniform(0, 6), rng.uniform(0, 60)
        if Model(R0, al, be, rho, nGL=200).count_rhp(W=150, dw=0.02)[0] > 0:
            continue
        nst += 1
        d_s, d_j, d_a, _, _ = prop7(al, be, rho, R0)
        ns += d_s > 0; nj += d_j > 0
        if d_a > 0:
            na += 1; minR = min(minR, R0)
    return [seed, nst, int(ns), int(na), int(nj), round(float(minR), 3)]

if __name__ == '__main__':
    with Pool(2) as p:
        for r in p.map(run, range(3, 9)):
            print(r, flush=True)
