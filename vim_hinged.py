"""Hinged-hinged column, self-weight + Winkler foundation: shooting, VIM-1, VIM-2."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from mpmath import mp, mpf
mp.dps = 50
N = 90   # Taylor series order

def det_exact(lam, mu, kap):
    f = lambda x, y: [y[1], y[2], y[3], -(lam+mu*(1-x))*y[2]+mu*y[1]-kap*y[0]]
    s = [solve_ivp(f, (0, 1), y0, method="DOP853", rtol=1e-11, atol=1e-13).y[:, -1]
         for y0 in ([0, 1, 0, 0], [0, 0, 0, 1])]
    return s[0][0]*s[1][2] - s[1][0]*s[0][2]

def iterate(c, lam, mu, kap, A, B6):
    """Solve Y''''+lam Y'' = -M(c), with Y(0)=Y''(0)=0, Y'(0)=A, Y'''(0)=B6."""
    d = [mpf(0)]*(N+1); d[1] = A; d[3] = B6/6
    for k in range(N-3):
        y2 = (k+2)*(k+1)*c[k+2]
        y2m = (k+1)*k*c[k+1] if k else 0
        M = mu*(y2-y2m) - mu*(k+1)*c[k+1] + kap*c[k]
        d[k+4] = (-M - lam*(k+2)*(k+1)*d[k+2])/((k+4)*(k+3)*(k+2)*(k+1))
    return d

def det_vim(lam, mu, kap, n):
    lam, mu, kap = mpf(float(lam)), mpf(float(mu)), mpf(float(kap))
    cols = []
    for A, B in ((1, 0), (0, 1)):
        c = [mpf(0)]*(N+1); c[1] = mpf(A); c[3] = mpf(B)
        for _ in range(n):
            c = iterate(c, lam, mu, kap, mpf(A), mpf(6*B))
        cols.append((sum(c), sum(k*(k-1)*c[k] for k in range(2, N+1))))
    return float(cols[0][0]*cols[1][1] - cols[1][0]*cols[0][1])

def first_root(f, lo, hi, step):
    x, v = lo, f(lo)
    while x < hi:
        x2 = x+step; v2 = f(x2)
        if v*v2 < 0: return brentq(f, x, x2, xtol=1e-10)
        x, v = x2, v2
    return None

def solve(mu, kap, lo=0.05, hi=70, step=0.6):
    return (first_root(lambda l: det_exact(l, mu, kap), lo, hi, step),
            first_root(lambda l: det_vim(l, mu, kap, 1), lo, hi, step),
            first_root(lambda l: det_vim(l, mu, kap, 2), lo, hi, step))
