# This follows in detail https://pynucastro.github.io/pynucastro/he-burning-example.html
import os
import pynucastro as pyna

nuclei = ["n", "p", "d", "t", "he3",
          "he4", "c12", "o16", "ne20", "mg24", "si28", "s32",
          "ar36", "ca40", "ti44", "cr48", "fe52", "ni56",
          "al27", "p31", "cl35", "k39", "sc43", "v47", "mn51", "co55",
          "n13", "n14", "f18", "ne21", "na22", "na23"]

reaclib_lib = pyna.ReacLibLibrary()
core_lib = reaclib_lib.linking_nuclei(nuclei)

other_rates = [("c12(c12,n)mg23", "mg24"),
               ("o16(o16,n)s31", "s32"),
               ("o16(c12,n)si27", "si28")]

for r, mp in other_rates:
    _r = reaclib_lib.get_rate_by_name(r)
    new_rate = pyna.ModifiedRate(_r, new_products=[mp])    
    core_lib += pyna.Library(rates=[new_rate])

iron_peak = ["n", "p", "he4",
             "mn51",
             "fe52", "fe53", "fe54", "fe55", "fe56",
             "co55", "co56", "co57",
             "ni56", "ni57", "ni58"]

iron_reaclib = reaclib_lib.linking_nuclei(iron_peak)

weak_lib = pyna.TabularLibrary()
iron_weak_lib = weak_lib.linking_nuclei(iron_peak)

# n <-> p on a fine grid (np_fine/, 0.1 dex in rho Ye and 0.05 dex in T). On the FFN grid of the pynucastro
# tables the bilinear interpolation of the log rate is 20 to 45% off between the grid points and gives the
# wrong sign of dYe/dt in hot dissociated matter. The fine tables are phase-space integrals with constant ft,
# which reproduce the pynucastro tables on their own grid points to 0.004 dex for T >= 5 GK.
np_fine = os.path.join(os.path.dirname(os.path.abspath(__file__)), "np_fine")
for r in iron_weak_lib.get_rates():
    if {str(n) for n in r.reactants + r.products} == {"n", "p"}:
        iron_weak_lib.remove_rate(r)
iron_weak_lib += pyna.Library(rates=[pyna.rates.TabularWeakRate(rfile=os.path.join(np_fine, f))
                                     for f in ("ye-n-p_betadecay.dat", "ye-p-n_electroncapture.dat")])

all_lib = core_lib + iron_reaclib + iron_weak_lib

rates_to_derive = all_lib.backward().get_rates()

# This is only supported for python
# # now for each of those derived rates, look to see if the pair exists
# for r in rates_to_derive:
#     fr = all_lib.get_rate_by_nuclei(r.products, r.reactants)
#     if fr:
#         all_lib.remove_rate(r)
#         d = pyna.DerivedRate(source_rate=fr, use_pf=True, use_unreliable_spins=True)
#         all_lib.add_rate(d)

all_lib.eliminate_duplicates()

net = pyna.PythonNetwork(libraries=[all_lib])
net.make_ap_pg_approx(intermediate_nuclei=["cl35", "k39", "sc43", "v47"])
net.remove_nuclei(["cl35", "k39", "sc43", "v47"])

net.make_nn_g_approx(intermediate_nuclei=["fe53", "fe55", "ni57"])
net.remove_nuclei(["fe53", "fe55", "ni57"])

print(net.summary())
print(net.get_nuclei())

# Export to Fortran for GR1D
# Extract the finalized, approximated rates from approx_net
final_rates = net.get_rates()

# # Initialize the FortranNetwork using those extracted rates
fortran_net = pyna.FortranNetwork(rates=final_rates)
fortran_net.write_network('pynucnet_net33/')

