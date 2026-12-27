"""Reproduce Tables 1-4 and Figure 2 of Part II."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from vim_hinged import solve

def row(mu, kap):
    e, a, b = solve(mu, kap)
    out = [f"{e:.4f}"]
    for v in (a, b):
        out += ["-", "-"] if v is None else [f"{v:.4f}", f"{100*(v/e-1):+.2f}"]
    print(f"{mu:>3} {kap:>4}  " + "  ".join(out), flush=True)

tables = {1: [(m, 0) for m in (0, 1, 2, 5, 10)],
          2: [(0, k) for k in (10, 50, 100, 200, 300, 500)],
          3: [(1, 10), (1, 50), (2, 100), (5, 100), (5, 200), (10, 200)]}
for n, points in tables.items():
    print(f"\nTable {n}: mu kappa exact VIM1 err% VIM2 err%")
    for p in points:
        row(*p)

# Table 4: steel tube 168x8 mm, l = 6 m
D, t, L, E, rho = 0.168, 0.008, 6.0, 2.06e11, 7850
I = np.pi/64*(D**4 - (D-2*t)**4)
A = np.pi/4*(D**2 - (D-2*t)**2)
mu = rho*A*9.81*L**3/(E*I)
print("\nTable 4: ks[MN/m3] kappa Pcr[kN] stress[MPa]")
for ks in (0, 0.25, 0.5, 1, 2):
    kap = ks*1e6*D*L**4/(E*I)
    P = solve(mu, kap, hi=75, step=0.5)[0]*E*I/L**2
    print(f"{ks:>5} {kap:7.2f} {P/1e3:8.1f} {P/A/1e6:6.0f}", flush=True)

# Figure 2
K = np.linspace(0, 500, 41)
R = [solve(0, k) for k in K]
for i, (style, label) in enumerate((("k-", "эталон"), ("b--", "ВИӘ-1"), ("r:", "ВИӘ-2"))):
    plt.plot(K, [np.nan if r[i] is None else r[i] for r in R], style, label=label)
plt.axvline(4*np.pi**4, color="gray", lw=0.8)
plt.xlabel(r"$\kappa$"); plt.ylabel(r"$\lambda$"); plt.legend(); plt.grid(alpha=0.3)
plt.savefig("figure2.png", dpi=300, bbox_inches="tight")
