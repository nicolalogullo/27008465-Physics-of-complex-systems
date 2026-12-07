
#!/usr/bin/env python3
"""
Visualization & analysis for kicked_top.f90 output.

Usage:
    ./kicked_top input.nml                # writes lyap.dat, sphere.dat,
                                          #   fidelity.dat, umatrix.dat
    python plot_kicked_top.py sphere       # classical phase portrait on the sphere
    python plot_kicked_top.py lyap        # running Lyapunov exponent vs n
    python plot_kicked_top.py fidelity    # THE figure: Loschmidt echo
    python plot_kicked_top.py spacings    # quasienergy spacing stats (needs umatrix.dat)

File formats (headers start with '#'):
    lyap.dat      : n lambda
    sphere.dat    : x y z
    fidelity.dat  : n F
    umatrix.dat   : "# N = ..." then N rows of N "re im" pairs
"""

import sys
import numpy as np
import matplotlib.pyplot as plt

# keep in sync with the namelist defaults in kicked_top.f90
J, KAPPA, BETA = 200, 3.0, np.pi/2
FLOOR = 1.0/(2*J + 1)     # expected Loschmidt-echo floor


# ------------------------------------------------------------------ sphere
def plot_sphere():
    data = np.loadtxt("sphere.dat")
    x, y, z = data[:, 0], data[:, 1], data[:, 2]
    fig = plt.figure(figsize=(7, 6.5))
    ax = fig.add_subplot(projection="3d")
    p = ax.scatter(x, y, z, c=z, s=1.5, cmap="coolwarm")
    # reference sphere
    u, v = np.mgrid[0:2*np.pi:40j, 0:np.pi:20j]
    ax.plot_surface(np.cos(u)*np.sin(v), np.sin(u)*np.sin(v), np.cos(v),
                    color="0.9", alpha=0.3, linewidth=0)
    fig.colorbar(p, ax=ax, shrink=0.6, label="z")
    ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_zlabel("z")
    ax.set_title(f"Kicked top, kappa = {KAPPA}: stroboscopic portrait on the sphere")
    fig.tight_layout()
    plt.show()


# ------------------------------------------------------------------- lyap
def plot_lyap():
    data = np.loadtxt("lyap.dat")
    n, lam = data[:, 0], data[:, 1]
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.plot(n, lam, lw=1)
    lam_inf = lam[len(lam)//4*3:].mean()
    print(f"lambda(n->inf) ~ {lam_inf:.4f} (mean of the last quarter)")
    print("regular dynamics: lambda -> 0 ; chaotic: lambda > 0 saturates")
    ax.axhline(lam_inf, color="C1", ls="--", lw=1,
               label=f"$\\lambda \\approx {lam_inf:.3f}$")
    ax.axhline(0, color="k", lw=0.5)
    ax.set_xlabel("kick number $n$")
    ax.set_ylabel("running $\\lambda(n)$")
    ax.set_title(f"Lyapunov exponent, kappa = {KAPPA}")
    ax.legend()
    fig.tight_layout()
    plt.show()


# --------------------------------------------------------------- fidelity
def plot_fidelity():
    data = np.loadtxt("fidelity.dat")
    n, F = data[:, 0], data[:, 1]
    F = np.clip(F, 1e-12, None)            # log scale floor
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.semilogy(n, F, lw=1.2, label="Loschmidt echo $F(n)$")

    # robust observables (the shape classification is window-dependent:
    # students should fit windows themselves - that is the exercise)
    for lev in (0.5, 0.1):
        hit = np.where(F < lev)[0]
        if len(hit):
            print(f"first n with F < {lev}:  n = {n[hit[0]]}")
    hit = np.where(F < 10*FLOOR)[0]
    if len(hit):
        print(f"first n with F < 10*floor (10/(2j+1) = {10*FLOOR:.4f}):  "
              f"n = {n[hit[0]]}")
    late = F[n >= 0.8*n[-1]]
    print(f"late-time mean F = {late.mean():.5f}   "
          f"[floor 1/(2j+1) = {FLOOR:.5f}; meaningful only for STRONG "
          f"perturbations - weak ones show revivals above it]")

    ax.axhline(FLOOR, color="k", ls=":", lw=1,
               label=f"floor $1/(2j+1)$ = {FLOOR:.4f}")
    ax.set_xlabel("kick number $n$")
    ax.set_ylabel("$F(n)$")
    ax.set_title("Loschmidt echo: how fast does the system forget its past?")
    ax.legend()
    fig.tight_layout()
    plt.show()


# --------------------------------------------------------------- spacings
def plot_spacings():
    # read the Floquet matrix dumped by the Fortran (spectrum = .true.)
    raw = open("umatrix.dat").read().splitlines()
    N = int(raw[0].split("=")[1])
    vals = np.array([float(tok) for line in raw[1:N+1] for tok in line.split()])
    U = vals.reshape(N, N, 2)
    U = U[:, :, 0] + 1j*U[:, :, 1]
    ph = np.sort(np.angle(np.linalg.eigvals(U)))
    s = np.diff(ph)
    s = s[s > 0]
    s = s/s.mean()

    fig, ax = plt.subplots(figsize=(7, 4.5))
    bins = np.linspace(0, 4, 41)
    ax.hist(s, bins=bins, density=True, alpha=0.6, label="quasienergy spacings")
    ss = np.linspace(0, 4, 200)
    ax.plot(ss, np.exp(-ss), "k--", lw=1.5, label="Poisson (regular)")
    ax.plot(ss, np.pi/2*ss*np.exp(-np.pi*ss**2/4), "r-", lw=1.5,
            label="Wigner surmise (COE, chaotic)")
    ax.set_xlabel("spacing $s$ (unfolded)")
    ax.set_ylabel("probability density")
    ax.set_title(f"Level statistics, N = {N} (2j+1)")
    print(f"P(s < 0.3) = {(s < 0.3).mean():.3f}")
    print("  Poisson 0.26 ; Wigner 0.066  -> small value = level repulsion = chaos")
    print("  (if beta = pi/2 exactly, a discrete symmetry halves the repulsion:")
    print("   use a generic beta, e.g. 1.7, for the clean COE test)")
    ax.legend()
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "fidelity"
    if mode == "sphere":
        plot_sphere()
    elif mode == "lyap":
        plot_lyap()
    elif mode == "fidelity":
        plot_fidelity()
    elif mode == "spacings":
        plot_spacings()
    else:
        print(__doc__)
