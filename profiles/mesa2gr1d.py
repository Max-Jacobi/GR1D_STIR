#!/usr/bin/env python3
"""MESA profile (approx21) -> GR1D .short profile + <out>_compo (aprox13).

usage: python3 mesa2gr1d.py <mesa_profile> <out> [--net30|--net33] [--areal] [--rmax-factor N] [--match-pressure <helm_check exe>]

--areal: for MESA models in TOV balance (hook form 3 of progenitors/mesa_rerun, x_integer_ctrl(2) = 3) and GR = 1.
The hook takes MESA's cell volume dm/rho as proper volume, so MESA's r is a volume radius. GR1D's grid is the
areal radius (radial gauge, X = 1/sqrt(1 - 2m/r), baryon mass = rho X dV). The cells are placed at
d(r_a^3) = 3 sqrt(1 - 2 G m_g/(r_a c^2)) dV/(4 pi), which keeps the baryon mass of every shell and the TOV balance.
Without it the star has 5e-4 too many baryons and a TOV residual of -3e-4. Not for Newtonian models or GR = 0.

The star is cut where the mass outside drops below 1e-3 Msun and padded with a
cold, constant-density He4 ambient medium out to 1.1 N R_cut, so that a grid
with grid_rmax = N R_cut (ghost zones included) never extrapolates the profile.
Use WHW02profile = 0, the radii written are cell centres.
"""
import sys
import numpy as np

# MESA r10398/r11123 constants (Marchant+ 2019), verified against dm = rho dV
MSUN, RSUN = 1.9892e33, 6.9598e10
# GR1D and MESA both count rho = m_u n_b (CONVENTIONS.md section 1), density and mass map unchanged.
MCUT = 1e-3    # Msun allowed outside the cut
FAMB = 1e-3    # ambient density is at most this fraction of rho_cut ...
MAMB = 1e-3    # ... and its mass inside the padded radius at most this [Msun]
TAMB = 2e5    # K, cold ambient, the surface just expands into it. Above 1e-5 MeV = 1.16e5 K,
               # below which output_HDF5.F90:85 stops the run
NET = "he4 c12 o16 ne20 mg24 si28 s32 ar36 ca40 ti44 cr48 fe52 ni56".split()  # pynet aprox13 order
FOLD = dict(neut="he4", h1="he4", prot="he4", he3="he4", n14="o16",
            fe54="fe52", cr56="ni56", fe56="ni56")
if "--net30" in sys.argv:   # pynucnet_net30 order. Every approx21 species but he3 and cr56 is in the network
    sys.argv.remove("--net30")
    NET = ("n p he4 c12 n13 n14 o16 f18 ne20 ne21 na22 na23 mg24 al27 si28 p31 s32 ar36 ca40 ti44 cr48 mn51 "
           "fe52 fe54 fe56 co55 co56 co57 ni56 ni58").split()
    # ponytail: he3 and cr56 do not conserve Ye (and cr56 not the binding energy). Both are < 1e-24 Msun in the
    # PISN profiles. A model with an iron core needs a Ye-conserving split here.
    FOLD = dict(neut="n", h1="p", prot="p", he3="he4", cr56="fe56")
if "--net33" in sys.argv:   # pynucnet_net33 order: net30 plus d, t, he3 (both start at 0, he3 is kept)
    sys.argv.remove("--net33")
    NET = ("n p d t he3 he4 c12 n13 n14 o16 f18 ne20 ne21 na22 na23 mg24 al27 si28 p31 s32 ar36 ca40 ti44 cr48 "
           "mn51 fe52 fe54 fe56 co55 co56 co57 ni56 ni58").split()
    FOLD = dict(neut="n", h1="p", prot="p", cr56="fe56")   # ponytail: cr56 as for net30
ZA = dict(n=0, p=1, t=1/3, he3=2/3, fe54=26/54, fe56=26/56, co55=27/55, co56=27/56, co57=27/57, ni58=28/58, n13=7/13,
          f18=.5, ne21=10/21, na22=.5, na23=11/23, al27=13/27, p31=15/31, mn51=25/51)   # Z/A where not 1/2

AREAL = "--areal" in sys.argv
args = [a for a in sys.argv[1:] if not a.startswith("--")]
nfac = float(sys.argv[sys.argv.index("--rmax-factor") + 1]) if "--rmax-factor" in sys.argv else 20.0
if "--rmax-factor" in sys.argv:
    args.remove(sys.argv[sys.argv.index("--rmax-factor") + 1])
if "--match-pressure" in sys.argv:
    args.remove(sys.argv[sys.argv.index("--match-pressure") + 1])
src, out = args

hdr = np.genfromtxt(src, skip_header=1, max_rows=1, names=True, dtype=None, encoding=None)
mstar = float(hdr["star_mass"])
if "msun" in hdr.dtype.names:  # newer MESA writes its units, older profiles use the defaults above
    MSUN, RSUN = float(hdr["msun"]), float(hdr["rsun"])
d = np.genfromtxt(src, skip_header=5, names=True)[::-1]  # centre first

# MESA: mass, logR, velocity at the outer cell face, T, rho, X cell averages
m_out = d["mass"] * MSUN
r_out = 10 ** d["logR"] * RSUN
dm = d["dq"] * mstar * MSUN
if AREAL:
    GG, CC = 6.67408e-8, 2.99792458e10
    # ponytail: m_g without the mass excess (the hook has it), that changes r/r_a - 1 = 1.5e-4 by a relative 1e-3
    rhoe, a, b, s0, ra = 10 ** d["logRho"] * (1 + d["energy"] / CC**2), 0.0, 0.0, 1.0, np.zeros(len(d))
    for k in range(len(d)):     # same integration as gr_factor in run_star_extras.f90
        dv, s1 = dm[k] / 10 ** d["logRho"][k], s0
        for _ in range(2):
            mg = a + rhoe[k] * dv * 0.5 * (s0 + s1)
            dr3 = b + 3 * dv * (1 - 0.5 * (s0 + s1)) / (4 * np.pi)
            s1 = np.sqrt(1 - 2 * GG * mg / ((r_out[k]**3 - dr3) ** (1 / 3) * CC**2))
        a, b, s0, ra[k] = mg, dr3, s1, (r_out[k]**3 - dr3) ** (1 / 3)
    print(f"areal radius: r/r_a - 1 = {(r_out / ra - 1).max():.2e} at most, {r_out[-1] / ra[-1] - 1:.2e} at the surface")
    r_out = ra
r_in = np.r_[0.0, r_out[:-1]]
r = (0.5 * (r_out**3 + r_in**3)) ** (1 / 3)      # volume centre
v = 0.5 * (d["velocity"] + np.r_[0.0, d["velocity"][:-1]])
rho, T, ye = 10 ** d["logRho"], 10 ** d["logT"], d["ye"]

X = np.zeros((len(d), len(NET)))
for j, s in enumerate(NET):
    if s in d.dtype.names:   # network species MESA does not have start at 0
        X[:, j] = d[s]
FOLD = {s: t for s, t in FOLD.items() if s in d.dtype.names}   # smaller MESA nets before carbon burning
for s, t in FOLD.items():
    X[:, NET.index(t)] += d[s]
    print(f"folded {s:5s} -> {t:5s} {(d[s] * dm).sum() / MSUN:10.3e} Msun")
print(f"total folded mass      {sum((d[s] * dm).sum() for s in FOLD) / MSUN:10.3e} Msun")
print(f"max |sum X - 1| before renormalisation {abs(X.sum(1) - 1).max():.1e}")
X /= X.sum(1)[:, None]
print(f"max |Ye(network composition) - Ye(MESA)| = {abs(X @ [ZA.get(s, 0.5) for s in NET] - ye).max():.2e}  (MESA ye is written to the profile)")

# --match-pressure <exe>: MESA's EOS and GR1D's Helmholtz differ by up to 1.5e-3 in P at the same (rho, T).
# A star at <Gamma1> = 4/3 amplifies that, so optionally shift T until Helmholtz returns MESA's pressure.
# <exe> reads "rho T abar zbar" lines and prints P first on each line (winnet_tests/helm_check).
if "--match-pressure" in sys.argv:
    import subprocess
    A = np.array([dict(n=1, p=1, d=2, t=3).get(s) or float(s.lstrip("abcdefghijklmnopqrstuvwxyz")) for s in NET])
    abar = 1 / (X / A).sum(1)
    def helm(T):
        o = subprocess.run([sys.argv[sys.argv.index("--match-pressure") + 1]], capture_output=True, text=True, check=True,
                           input="".join(f"{a:.15e} {b:.15e} {c:.15e} {0.5*c:.15e}\n" for a, b, c in zip(rho, T, abar))).stdout
        return np.array([l.split()[0] for l in o.splitlines() if l[:5].strip()[:1].isdigit()], float)
    T0 = T.copy()
    for _ in range(6):   # Newton with a numerical dlnP/dlnT
        P = helm(T)
        T = T * (1 + (10 ** d["logP"] / P - 1) / ((helm(T * 1.001) / P - 1) / 1e-3))
    print(f"pressure match: max |P/P_MESA - 1| = {abs(helm(T) / 10 ** d['logP'] - 1).max():.1e},"
          f" T shifted by {(T / T0 - 1).min():+.2e} .. {(T / T0 - 1).max():+.2e}, centre {T[0] / T0[0] - 1:+.2e}")

# cut: keep all zones whose outer face has at most MCUT outside
n = np.searchsorted(m_out, m_out[-1] - MCUT * MSUN) + 1
rcut, mcut = r_out[n - 1], m_out[n - 1]
print(f"cut: zone {n}/{len(d)}  R_cut = {rcut:.4e} cm  rho_cut = {rho[n-1]:.3e} g/cc  T_cut = {T[n-1]:.3e} K")
print(f"     M_cut = {mcut / MSUN:.6f} Msun, removed {(m_out[-1] - mcut) / MSUN:.3e} of {m_out[-1] / MSUN:.6f} Msun")

# ambient: two points are enough, GR1D interpolates linearly in radius
rpad = 1.1 * nfac * rcut
rho_amb = min(FAMB * rho[n - 1], MAMB * MSUN / (4 * np.pi / 3 * rpad**3))
r_amb = np.array([2 * rcut - r[n - 1], rpad])    # first point mirrors the last cell centre
m_amb = mcut + 4 * np.pi / 3 * rho_amb * (r_amb**3 - rcut**3)
print(f"ambient: rho = {rho_amb:.3e} g/cc, T = {TAMB:.1e} K, He4, out to {rpad:.4e} cm")
print(f"         -> use grid_rmax = {nfac * rcut:.4e}, atmo_rho_abs_min <= {0.1 * rho_amb:.1e}")

he = np.eye(len(NET))[NET.index("he4")]
cols = np.c_[np.r_[m_out[:n] - 0.5 * dm[:n], m_amb], np.r_[r[:n], r_amb], np.r_[T[:n], TAMB, TAMB],
             np.r_[rho[:n], rho_amb, rho_amb], np.r_[v[:n], 0, 0], np.r_[ye[:n], 0.5, 0.5]]
X = np.vstack([X[:n], he, he])
nz = len(cols)
with open(out, "w") as f:
    f.write(f"{nz}\n")
    for i, c in enumerate(cols):
        f.write(f"{i+1} " + " ".join(f"{x:.10e}" for x in c) + " 0.0\n")
with open(out + "_compo", "w") as f:
    f.write(f"{nz} {len(NET)}\n")
    for i, x in enumerate(X):
        f.write(f"{i+1} " + " ".join(f"{y:.10e}" for y in x) + "\n")

# self-test: read back and integrate the way GR1D sees it (linear in r)
p = np.loadtxt(out, skiprows=1)
c = np.loadtxt(out + "_compo", skiprows=1)
rr, rh = np.r_[0.0, p[:, 2]], np.r_[p[0, 4], p[:, 4]]
x = np.linspace(0, 1, 9)[:, None]                 # subsample each interval
rs, rhs = rr[:-1] + x * np.diff(rr), rh[:-1] + x * np.diff(rh)
f = 4 * np.pi * rs**2 * rhs
if AREAL:   # baryon mass as GR1D counts it, rho X dV, X from the Newtonian mass (enough for a 2e-3 check)
    mn = np.r_[0.0, np.cumsum((0.5 * (f[1:] + f[:-1]) * np.diff(rs, axis=0)).sum(0))]
    f = f / np.sqrt(1 - 2 * GG * (mn[:-1] + x * np.diff(mn)) / (np.maximum(rs, 1.0) * CC**2))
mint = np.r_[0.0, np.cumsum((0.5 * (f[1:] + f[:-1]) * np.diff(rs, axis=0)).sum(0))]
m_star = np.interp(rcut, rr, mint)
err = m_star / mcut - 1
print(f"check: int 4 pi r^2 rho dr (r < R_cut) = {m_star / MSUN:.6f} Msun, MESA {mcut / MSUN:.6f}, rel. diff {err:+.2e}")
print(f"       ambient mass on the profile = {(mint[-1] - m_star) / MSUN:.3e} Msun"
      f" ({(np.interp(nfac * rcut, rr, mint) - m_star) / MSUN:.3e} inside grid_rmax)")
print(f"       centre: T = {p[0, 3]:.4e} K, rho = {p[0, 4]:.4e} g/cc, Ye = {p[0, 6]:.6f}")
assert abs(err) < 2e-3, "mass check failed"
assert np.all(np.diff(p[:, 2]) > 0) and abs(c[:, 1:].sum(1) - 1).max() < 1e-8 and c.shape == (nz, len(NET) + 1)
