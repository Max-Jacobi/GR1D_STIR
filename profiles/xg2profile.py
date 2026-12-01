#!/usr/bin/env python3
"""GR1D output -> .short profile + _compo, to continue a run on a different grid.

usage: python3 xg2profile.py <outdir> <time [s] | rhoc=<g/cc>> <out>

Takes the dump closest to the time (or the first one whose central density exceeds rhoc).
The profile is the grid itself (cell centres, ghost zones dropped), so use WHW02profile = 0
and a grid_rmax not larger than the old one.
"""
import os, sys
os.environ["HDF5_USE_FILE_LOCKING"] = "FALSE"
import h5py, numpy as np

d, sel, out = sys.argv[1:]
G, MEV_K = 4, 1.6021766208e-6 / 1.38064852e-16  # MeV/k_B of src/physconst.F90
x, b = h5py.File(d + "/xg.h5", "r"), h5py.File(d + "/burn.h5", "r")
t = x["time"][...]
rhoc = x["hydro/rho"][G, :]
i = int(np.argmax(rhoc > float(sel[5:]))) if sel.startswith("rhoc=") else int(abs(t - float(sel)).argmin())
h = lambda k: x["hydro/" + k][G:-G, i]
v = h("v") if "v" in x["hydro"] else h("v1")
A = b["burn_A"][...]
X = (b["fields/Yion"][G:-G, :, i] * A[None, :])[:, (A > 1) | (len(A) != 15)]   # aprox13 + inert n,p: the reader takes the 13 network species only
X /= X.sum(1)[:, None]
cols = np.c_[h("mass_bary"), x["radius"][G:-G], h("temperature") * MEV_K, h("rho"), v, h("ye")]
with open(out, "w") as f:
    f.write(f"{len(cols)}\n")
    for j, c in enumerate(cols):
        f.write(f"{j+1} " + " ".join(f"{y:.10e}" for y in c) + " 0.0\n")
with open(out + "_compo", "w") as f:
    f.write(f"{len(cols)} {X.shape[1]}\n")
    for j, y in enumerate(X):
        f.write(f"{j+1} " + " ".join(f"{z:.10e}" for z in y) + "\n")
print(f"dump {i}: t = {t[i]:.4f} s, rho_c = {rhoc[i]:.4e} g/cc, T_c = {cols[0, 2]:.4e} K, v_min = {v.min():.3e} cm/s, r_max = {cols[-1, 1]:.4e} cm")
