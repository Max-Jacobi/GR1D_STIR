#!/usr/bin/env python3
"""sneut5.F90 against the non_nuc_neu column of a MESA profile, zone by zone.
usage: check_sneut5_mesa.py <mesa_profile.data>   (zbar = ye*abar)"""
import subprocess, sys, tempfile, os
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
names = open(sys.argv[1]).readlines()[5].split()
d = np.loadtxt(sys.argv[1], skiprows=6)
col = lambda n: d[:, names.index(n)]
T, rho, abar, ye, ref = 10**col("logT"), 10**col("logRho"), col("abar"), col("ye"), col("non_nuc_neu")

with tempfile.TemporaryDirectory() as tmp:
    exe = os.path.join(tmp, "sneut5_check")
    subprocess.run(["gfortran", "-O2", "-J", tmp, os.path.join(here, "sneut5.F90"),
                    os.path.join(here, "sneut5_check.f90"), "-o", exe], check=True)
    inp = "".join("%.16e %.16e %.16e %.16e\n" % z for z in zip(T, rho, abar, ye*abar))
    snu = np.array(subprocess.run([exe], input=inp, capture_output=True, text=True, check=True).stdout.split(), float)

sig = ref > 1e-3*ref.max()
with np.errstate(invalid='ignore', divide='ignore'):
    dev = np.abs(snu/ref - 1)
i = np.flatnonzero(sig)[dev[sig].argmax()]
print("zones %d, significant (non_nuc_neu > 1e-3 max) %d, max non_nuc_neu %.4e erg/g/s" % (len(ref), sig.sum(), ref.max()))
print("max |sneut5/MESA - 1| over significant zones: %.3e  (logT %.3f, logRho %.3f, MESA %.4e, sneut5 %.4e)"
      % (dev[sig].max(), np.log10(T[i]), np.log10(rho[i]), ref[i], snu[i]))
print("median over significant zones: %.3e" % np.median(dev[sig]))
bad = (ref > 0) & (dev > 0.01)
if bad.any():
    print("zones off by more than 1%%: %d, logT %.2f to %.2f, largest MESA value there %.2e of the maximum"
          % (bad.sum(), np.log10(T[bad]).min(), np.log10(T[bad]).max(), ref[bad].max()/ref.max()))
assert dev[sig].max() < 0.05, "sneut5 deviates from MESA by more than 5%"
