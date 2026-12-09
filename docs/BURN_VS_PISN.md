# `burn` and `pisn`: differences in physics and algorithms

Purpose: explain each difference well enough to choose a version before merging `pisn` into `burn`.

| Name | Ref | Note |
|---|---|---|
| burn | `9ee6313` | HEAD of `burn`; references `B:file:line` |
| pisn | `da11a2f` | `origin/pisn`; references `P:file:line` |
| base | `7626d87` | common ancestor; 25 commits on burn and 30 on pisn since then |

"burn, uncommitted" means changes in the working tree that are not in `9ee6313`. Line numbers never
refer to them. Paths are relative to `src/`. Read a line with, e.g., `git show origin/pisn:src/eos.F90`.

**Status.** Sections 1-7 are the comparison written before the merge, from reading the code. The merge has
since been done on the local branch `burn-pisn` and tested with s13.6. **Section 8 gives the results**, and
where they correct sections 1-7 this is noted there.

**How far to trust sections 1-7.** They come from reading the code and the commit messages. An earlier
version said no simulation could be run because the EOS and NuLib tables were not on this machine. **That
was wrong**: SFHo and NuLib tables are in `~/RunBANG_from1D` (the links in `~/GR1D_burn` are dead), and
they were used for section 8. Each section ends with a confidence:

- *read*: the statement follows directly from the code.
- *derived*: read, plus a formula or number worked out for this report.
- *inferred*: a consequence that should be confirmed by a run.

---

## 1. Summary

| # | Topic | burn | pisn | Use |
|---|---|---|---|---|
| A1 | Constants | several sets | one module, but net30/net33 not updated | **pisn**, and fix net30/net33 |
| A2 | Energy zero | m_u, no electron rest mass | m_u, with electron rest mass | **pisn** |
| B1 | Coulomb correction | averaged over all species, with free neutrons | charged species only | **pisn** |
| B2 | Temperature inversion | bracketed, history-independent | may depend on the incoming T | **burn**, with pisn's tolerance idea |
| B3 | Density-switch blend | linear in every quantity | also smoothstep and free energy | **pisn** mode 2 in burn's solver |
| C1 | Network step | one backward-Euler step over dt | substeps, alp*dt, dt limiter | **pisn** |
| C2 | State after the burn | refreshed later | EOS redone at once | **pisn** |
| C3 | Thermal neutrinos | none | optional `sneut5` | **pisn** |
| C4 | Network and NSE spins | aprox13 | also net30/net33, odd-nucleus spins | **pisn** |
| D1 | NSE, "T" switch | also above `T_eos_high` | skipped there | **burn** |
| D2 | NSE, "rho" switch | none | optional, `nse_T_min` | **pisn** |
| D3 | M1 masking | all rates, on/off | `eas` only, times the table weight | **combine** |
| D4 | `ye` in network zones | overwritten from `Yion` | never overwritten | **combine** |
| D5 | Initial free n, p | emptied, `ye` reset | filled to match `ye` | **your decision** |
| E1 | con2prim | Kastaun, threaded | Romero, with two fixes | **burn** + pisn's fixes |
| E2 | Mass fractions, energy budget | table in every zone | table only where w > 0 | **pisn** |
| E3 | Restart | `dtp`, species check, append | `cs2`, diagnostics, skip | **combine carefully** |
| E4 | M1 speed, threading | yes | no | **burn** |

The choices that change results most are **A2** (electron captures), **D3-D5** (who owns `ye`), **C1** and
**C3** (burning and cooling). B2, E1 and E4 mainly affect robustness and speed.

### What changed relative to the table given in chat

- **A1**: "one module" is incomplete. net30 and net33 still carry the old constants.
- **B2**: pisn's cold branch has an advantage that the chat table missed (tolerance on the thermal energy).
- **B3**: mode 2 also adds an ion-entropy term. It also has no counterpart for the "T" switch.
- **C2**: "T and pressure not updated" was too strong. burn refreshes them, but later. See C2.
- **D3**: pisn also evaluates the nuclear table in network zones, which can stop the run. And its weight
  `w_table` is a **data race** in the threaded M1 loop: a bug on pisn today, not only after a merge.
- Merge trap 1 in chat was too weak: the trial merge contains **two** `blend_weight` subroutines.

No recommendation changed direction. A1 and B2 gained a condition.

---

## 2. Background: four variables and who owns them

Both branches use a composite EOS: nuc_eos (the table, assumes NSE) with weight w, and Helmholtz (uses the
network composition) with weight 1-w:

    X = w X_nuc(rho, T, ye) + (1-w) X_helm(rho, T, Yion)

- `eos_switch = "T"`: w rises linearly in T from `T_eos_low` to `T_eos_high` (5.8e9 K).
  The default `T_eos_low` is **5.0e9 K on burn and 3.5e9 K on pisn** (B:GR1D_module.F90:411,
  P:GR1D_module.F90:414). The same parameter file can therefore behave differently on the two branches.
- `eos_switch = "rho"`: w rises in log(rho) from `rho_eos_low` (1e8) to `rho_eos_high` (1e9 g/cc).

Four variables have to stay consistent:

- **eps** is conserved by the hydro. It contains the nuclear mass excess of the composition.
- **T** is not evolved. It is found by inverting e(rho, T, ...) = eps.
- **Yion** is advected, and changed by the network or NSE.
- **ye** is advected, and changed by the neutrinos.

The table reads `ye`. Helmholtz ignores it and uses sum(Z_i Y_i). **Nothing enforces ye = sum(Z_i Y_i)**.
Most differences in part D are different answers to which of the two to trust, and where.

---

## 3. Differences

### A. Conventions

#### A1. Physical constants

**burn.** Several sets coexist: GR1D_module, NSE, the Helmholtz EOS and the network headers each have
their own k_B, MeV and Avogadro number.

**pisn.** One module, `physconst.F90`. Everything else is derived from nine base values, including the code
units. **Exception:** the generated networks keep a C++ header. It was updated for aprox13 but not for net30
and net33, which still have n_A = 6.02214129e23 and k_B = 1.3806488e-16.

**Why it matters.** The shifts are small, but they make bitwise comparisons between branches impossible:

| Quantity | burn | pisn | relative change |
|---|---|---|---|
| G | 6.673e-8 | 6.67408e-8 | +1.6e-4 |
| Msun | 1.989e33 | 1.98848e33 | -2.6e-4 |
| G Msun | | | -1.0e-4 |
| K per MeV | 1.16044475e10 | 1.16045221e10 | +6.4e-6 |
| MeV in erg | 1.60217733e-6 | 1.6021766208e-6 | -4.4e-7 |

The old network constants enter the screening, and the neutrino loss of the weak rates (through n_A). The
pisn commit that updated the headers (9d40b1f) puts the screening shifts below 2e-7.

**Evidence.** B:GR1D_module.F90:449-471, B:burn/nse.F90:57-63, B:helmeos/helmholtzEOS.F90:7-18;
P:physconst.F90, P:burn/pynucnet_net33/fundamental_constants.H:14-53.

**Recommendation: pisn**, and apply its constants to net30 and net33. *Confidence: read, derived.*

#### A2. Energy zero: the electron rest mass

Both use rho = m_u n_b and measure eps from m_u. They differ in whether eps includes the electron rest mass:

    eps_pisn = eps_burn + ye (m_e/m_u) c^2

**burn.** Nuclear masses, no electrons. A Hempel/SFHo table from EOSmaker is used unchanged, and a table
with electrons has them subtracted on load. This was a deliberate choice (commit 4fd9e72), made to undo the
earlier Fe56 reference mass. pisn has since dropped Fe56 as well, so that reason no longer separates them.

**pisn.** Atomic masses. ye m_e is added to a table without electrons, and Z m_e to the mass excesses.

**Why it matters.** Two effects.

*Electron capture.* M1 subtracts the neutrino's energy from the matter (q(3)) and changes `ye` (q(4)). The
energy carried by the neutrino is the change of the full energy, with electrons: d(eps_pisn) = -E_nu. Then
in burn's variable

    d(eps_burn) = -E_nu - d(ye) (m_e/m_u) c^2

The second term is positive for a capture (d(ye) < 0), and burn's M1 update does not apply it. Each net
capture therefore leaves the matter **0.511 MeV too cold**. For d(ye) = -0.15 that totals 7.4e16 erg/g.

*Gravity.* The gravitational mass uses rho (1 + eps). Leaving out the electrons drops
ye m_e/m_u = **2.7e-4** of it at ye = 0.5.

For burning at fixed `ye` the two conventions are equivalent. The difference appears when `ye` changes. That
includes burn's overwrite (D4): at fixed eps, changing `ye` moves energy between the thermal part and
ye m_e in pisn's convention, but not in burn's.

**Evidence.** B:eos.F90:1137, B:start.F90:235-239, B:M1/M1_conservativeupdate.F90:54-77 (same in base),
B:mass_interior.F90:46-70; P:eos.F90:1443, P:start.F90:217-221.

**Recommendation: pisn.** It makes old restart files incompatible (see E3). pisn warns at startup if the
table's `energy_shift` is too small to represent eps < 0 (P:start.F90:224). Read that warning.
*Confidence: read for the code; derived for the sizes; the effect on a collapse is inferred.*

### B. Equation of state

#### B1. Coulomb correction

**burn.** The ion density and mean charge include every species, so free neutrons count as ions of charge 0.

**pisn.** Only charged species count, through the new field `ychg`, which is passed on every Helmholtz call.

**Why it matters.** Neutrons dilute the mean charge, and the coupling parameter goes as its square, so
burn underestimates the correction wherever free neutrons are present. Energy correction at T = 5e9 K from
the code's fit (estimates, nuclei taken as Ni56, erg/g):

| Composition | rho | burn | pisn |
|---|---|---|---|
| pure Ni56 | 1e8 | -2.4e16 | -2.4e16 |
| 10% n | 1e8 | -2.2e15 | -2.1e16 |
| 50% n | 1e8 | -4.6e13 | -9.2e15 |
| 50% n | 1e9 | -1.5e14 | -2.1e16 |

Without free neutrons the two agree. Compositions with many free neutrons occur in the blend window, so
this also changes the size of the mismatch with the table.

**Evidence.** B:helmeos/helmholtzEOS.F90:811-835; P:helmeos/helmholtzEOS.F90:918-936, P:eos.F90:815.

**Recommendation: pisn.** *Confidence: read; sizes derived.*

#### B2. Temperature inversion

The problem: with a small network and ye < 0.5, the Helmholtz energy at the cold end of the T window can lie
above the table's energy at the hot end. Then e(T) is not monotone and one eps can have several temperatures.

**burn** (`composite_temp`, `bracketed_temp`). A fixed order: table if eps >= e_nuc(T_hi), else the window if
eps >= e_helm(T_lo), else Helmholtz. Within the branch it does Newton with bisection on a bracket. **The branch
does not depend on the incoming T.** For the "rho" switch it reaches down to 1e4 K, with the table held at its
lowest temperature (commit 1e308e1 reports 0 round-trip failures in a sweep where a previous version had 282
of 1500).

**pisn** (`classify_regime`, `blend_invert`). If the window is inverted, the regime is taken from the
**incoming T**, and a warning is printed (at most 20 times). So the answer depends on history and on the
initial guess. For the "rho" switch the window search starts at the table's lowest T: a colder zone has no
root there and the run stops.

**A point in pisn's favour.** In the cold branch pisn removes the composition offset before inverting, and
converges on the step in T (1e-8). burn's tolerance is 1e-9 times the **total** |eps|, including the offset.
For He4 the offset is about 5.8e17 erg/g, so T is found only to about 6e8 erg/g in energy. That is harmless in
hot matter, but not if the thermal energy is much smaller.

**Failures.** Both stop on non-convergence. At a bracket edge, burn accepts the edge without checking the
residual; pisn pins T at the table floor and keeps eps, and stops at the upper edge. *burn, uncommitted*:
non-convergence returns an error to the caller instead of stopping.

**Evidence.** B:eos.F90:808-981 (tolerance at 945); P:eos.F90:942-1200,
P:helmeos/helmholtzEOS.F90:491, 1256-1304.

**Recommendation: burn**, with the tolerance taken relative to the thermal energy (eps minus offset), and a
residual check at the bracket edge. *Confidence: read; consequences inferred.*

#### B3. Density-switch blend

**burn.** w is linear in log(rho), and every quantity is blended: e, p, s, cs2 and the derivatives.

**pisn.** `eos_blend_mode`: 0 = the same; 1 = quintic smoothstep weight w = x^3 (10 - 15x + 6x^2);
2 = blend the free energy f = w f_n + (1-w) f_h, and derive the rest from it. Default 0.

**Why it matters.** Blending p and e separately violates thermodynamics: p must equal rho^2 df/drho, and w
depends on rho. The correct pressure has an extra term:

    P = w P_n + (1-w) P_h + rho (dw/dln rho) (f_n - f_h)

Without it, adiabatic compression through the window changes the entropy spuriously. I rederived P, dP/dT,
dP/drho and de/drho symbolically: **pisn's mode 2 formulas are all correct.** The smoothstep makes the extra
term vanish at both ends, so P is continuous. Mode 2 also adds the mixing and spin entropy that Helmholtz
lacks (`ds_ion`), needed for f_n - f_h to have a common zero.

**Limits of mode 2.** It exists only for the "rho" switch: the "T" window keeps the plain blend on both
branches. `ds_ion` is a module variable, which is unsafe under burn's threading (section 5). Because f uses
the table's composition on one side and the network's on the other, it is thermodynamically consistent only
at fixed `ye` and `Yion`, and the size of the term depends on how well the two energy zeros agree (A2).

**Evidence.** B:eos.F90:1027-1042, 1094-1123; P:eos.F90:1241-1335, 1397-1423, 817-819.

**Recommendation: pisn's mode 2, implemented inside burn's solver**, with `ds_ion` as an argument.
*Confidence: read; formulas derived; not run.*

### C. Burning

#### C1. Network step

**burn.** One backward-Euler step per hydro step, over the coordinate dt. A Newton failure stops the run. It
burns at any temperature, and in atmosphere zones too. Switches: `do_burn`, `do_network`, `network_after_bounce`.

**pisn.** `burn_substep`: a substep is halved if Newton fails or a mass fraction changes by more than 10%
(absolute 1e-5 for X < 1e-4). Steps use the proper time alp*dt, and skip atmosphere zones and T < 1e8 K.
`SetTimeStep` also limits dt, so that burning minus cooling changes the thermal energy by at most 5% per
step (`burn_dt_frac`). It records the energy generation.

**Why it matters.** Backward Euler is first order, and one large step can be stable but inaccurate. Substeps
bound the change in abundances per substep, although T and rho stay fixed across all of them. The dt limiter
is what bounds the error from holding T fixed. The factor alp is the lapse: without it, burning is too fast by
1/alp in strong gravity. It is close to 1 in a progenitor and matters near a compact core.

**Evidence.** B:Step.F90:479-500; P:burn/burn.F90 (`burn_substep`), P:Step.F90:522-541, P:driver.F90:78-93.

**Recommendation: pisn**, keeping burn's three switches and threading the loop. Keep
`burn_dt_frac` on. It uses the rates of the previous step, so it reacts one step late to a sudden ignition. *Confidence: read; accuracy gain inferred.*

#### C2. State after the burn

Burning at fixed eps lowers the mass-excess offset, so the thermal energy, T and p must rise.

**burn.** Copies `ye` and `Yion` into q, and does not call the EOS. T and p are refreshed later:

- With M1, by con2prim at the end of the M1 update. In between, `M1_updateeas` computes the opacities at
  the **pre-burn T**.
- Without M1, T is refreshed by `SetTimeStep` at the start of the next step. `SetTimeStep` does not update
  **p**, so in GR the next `prim2con` builds q from the pre-burn pressure. In q(3) the error is of order
  (W^2 - 1) dp, which is zero for matter at rest.

**pisn.** Calls `eos_full` in each network zone right after burning, so T, p, s and cs2 are current. With M1 it
then calls `prim2con`, so M1 starts from the burned state.

**Why it matters.** In burn the delay is at most one step. The bigger point is for the merge: burn's copy of
`ye` and `Yion` does **not** carry a change in eps, so with `sneut5` (C3) M1's con2prim would restore the
pre-cooling energy.

**Evidence.** B:Step.F90:505-511, B:driver.F90:38-50, B:prim2con.F90:32;
P:Step.F90:556-570, 585-587.

**Recommendation: pisn.** pisn's commit 7d21e9a says the M1 path is **untested with M1**.
*Confidence: read.*

#### C3. Thermal neutrino losses

**burn.** None in network zones, where M1 interactions are off as well (D3), so they cannot cool by neutrinos.

**pisn.** Optional `sneut5` (Itoh et al. 1996: pair, plasma, photo, bremsstrahlung, recombination) as a sink on
eps, only in pure-Helmholtz zones for the "rho" switch, capped at 10% of the thermal energy per step. Default
off; on in the PISN parameter files.

**Why it matters.** It is essential for pair instability, where the losses set the contraction. It matters less
in a core collapse, which is over quickly. Risk of double counting: the sink must act only where M1 does
not emit. For the "T" switch the network branch is only entered below `T_eos_low`, which is also where w = 0,
so the two do not overlap. Pair annihilation is the exception: pisn does not mask it (D3).

**Evidence.** P:Step.F90:543-554, P:burn/sneut5.F90.

**Recommendation: pisn.** *Confidence: read.*

#### C4. Networks and NSE spins

**burn.** The active network is aprox13 (local and untracked). NSE ground-state spins: 2 for free nucleons,
1 for everything else.

**pisn.** Tracks aprox13, net30 and net33. net33 adds d, t and He3 to net30, giving a path that dissociates
He4 once the iron group is gone. NSE has spin factors for the odd nuclei. I checked all of them against
g = 2J+1 and they are right.

**Why it matters.** For aprox13 every nucleus is even-even, so NSE is identical. For net30 and net33, burn's g
would be wrong by up to a factor 9 (Co56, J = 4). Neither branch has excited-state partition functions in
its NSE solver.

**net30 and net33 contain weak rates**: tabulated n-p, Co56-Fe56 and Ni56-Co56 in both, plus five ReacLib weak
rates in net33 (t beta decay, He3 capture, He3+p, and p+p twice). The tables are compiled in, so no data file is missing. They change sum(Z Y), and this is
**not handled in pisn**. See D4.

**Setup.** net33 already contains n and p, so `track_free_nucleons` must be 0 (the code stops otherwise), and
the composition file must list all 33 species.

**Evidence.** B:burn/nse.F90:92-96; P:burn/nse.F90:89-99,
P:burn/pynucnet_net33/actual_network.H:60-241, P:burn/pynucnet_net33/fill_rates.H:1759-1785.

**Recommendation: pisn.** *Confidence: read.*

### D. Composition and electron fraction

#### D1. NSE with the "T" switch

**burn.** NSE for all T >= `T_eos_low`. Between the two temperatures it is solved every step. Above
`T_eos_high` the EOS ignores `Yion`, and it is re-solved only when |ye - sum(Z Y)| > 1e-3.

**pisn.** NSE only between the two temperatures. Above `T_eos_high` the zone is skipped, so `Yion` is whatever
was advected.

**Why it matters.** While a zone is hot, deleptonization moves `ye` away from the stale `Yion`. When it cools
below `T_eos_high` during a hydro step, con2prim evaluates the blend **before** the burn loop can solve NSE.
In pisn that first evaluation uses a composition inconsistent with `ye`. burn limits the mismatch to 1e-3.

**Evidence.** B:Step.F90:460-482; P:Step.F90:440-458.

**Recommendation: burn.** *Confidence: read.*

#### D2. NSE with the "rho" switch

**burn.** None. The network runs at any T below `rho_eos_high`.

**pisn.** Optional `nse_T_min` (default 0 = off). Above it, and below `rho_eos_high`, `Yion` is set to NSE at
the **hydro `ye`**, with T solved so that e(T, Y_nse(T)) = eps.

**Why it matters.** It solves two problems. The network becomes stiff and slow near NSE. And inside the density
window the Helmholtz half follows the transport's `ye`, so both halves describe the same electron fraction.
*burn, uncommitted* stops overwriting `ye` in the window, but leaves exactly that mismatch. `nse_T_min` removes
it **only where T > nse_T_min**.

**Cost.** Each iteration calls NSE and the EOS, up to 300 times. It does not respect a "far from NSE" state,
so `nse_T_min` must stay above the temperatures where O and Si burning matter (3-5e9 K).

**Evidence.** B:Step.F90:458-464; P:Step.F90:459-513.

**Recommendation: pisn**, with a threaded loop and private work variables. *Confidence: read.*

#### D3. Masking neutrino interactions in M1

NuLib opacities assume NSE matter, so they should not act on network zones.

**burn.** On/off. Below `T_eos_low` (or at or below `rho_eos_low`) `eas`, `ies` and `epannihil` are all set to
zero, and the zone is skipped before any table call. Above, full strength.

**pisn.** Multiplies emission, absorption and scattering (`eas`) by w. It does **not** mask inelastic
scattering (`ies`) or pair processes (`epannihil`).

**Why it matters.**

- *Continuity.* pisn's factor is continuous through the window. burn jumps from 0 to 1 at one temperature.
- *Completeness.* In pisn, inelastic scattering and pair annihilation, if switched on, still exchange energy
  with network zones. Pair emission there would double count `sneut5` (C3).
- *Threading: a bug in pisn.* `w_table` is shared: it is declared in the routine but missing from the
  `PRIVATE` list of the OpenMP loop that writes and reads it. With more than one thread, a zone can be
  multiplied by **another zone's weight**. The trial merge inherits this.
- *Robustness.* pisn calls `nuc_eos_full` for the electron chemical potential even where w = 0, if inelastic
  scattering or pair kernels are on. `nuc_eos_full` **stops** below the table's lowest T or rho. burn's early
  exit avoids this.

**Evidence.** B:M1/M1_updateeas.F90:40-52; P:M1/M1_updateeas.F90:9, 35-38, 153-170, 248, 310.

**Recommendation: combine.** Keep burn's early exit for w = 0, and multiply all three arrays by w elsewhere.
Declare `w_table` private. Use one threshold definition: take w from `blend_weight` instead of repeating
the conditions.
*Confidence: read.*

#### D4. `ye` in network zones

**burn.** After the burn loop, `ye = sum(Z Y)` wherever NSE was not used. This is applied even if `do_burn`
and `do_network` are off. Problem for the "rho" switch: M1 is on above `rho_eos_low`, the overwrite extends
up to `rho_eos_high`, and M1's change of `ye` in between is erased every step (findings file, item 6).
*burn, uncommitted* restricts the overwrite to rho <= `rho_eos_low`.

**pisn.** Never overwrites `ye`. The code comment states the assumption: "no weak rates, so hydro ye and
sum(Z*Y) only agree as long as advection keeps them so".

**Why it matters.** pisn's assumption holds for aprox13. **It fails for net30 and net33** (C4):

1. `Yion` changes charge, but `ye` does not, so the two drift apart.
2. The neutrinos from those weak rates carry energy away. `rhs_f` returns it for the tabulated rates
   (`enu_weak`), but `burn_newton` uses it only for the optional `e_step`, which `burn_substep` does not request.
   It is never subtracted from eps, so matter is too hot by that amount. (The ReacLib weak rates are not in
   `enu_weak` at all.)

burn has (1) covered by the overwrite, and shares (2): it computes `e_step` but does not use it. With aprox13
neither matters.

**Evidence.** B:Step.F90:492-500; P:Step.F90:519-533, P:burn/burn.F90 (`burn_substep`, `burn_newton`),
P:burn/pynucnet_net33/wrapper.cpp.

**Recommendation: combine.** Where w = 0, the composition owns `ye`: use burn's overwrite, and subtract the
weak neutrino loss from eps (then C2's `prim2con`). Where w > 0, the hydro `ye` owns it, with `nse_T_min`
for the "rho" switch. `ye` still jumps to the composition's value when matter leaves the window, so lepton
number is not conserved at that crossing unless NSE has kept them equal. *Confidence: read; fix inferred.*

#### D5. Initial free nucleons

The progenitor has ye of about 0.43-0.50. aprox13 contains only N = Z nuclei, so it cannot represent ye < 0.5
unless free n and p are added.

**burn.** For zones without NSE: empties n and p, rescales sum(X) to 1, and sets `ye = sum(Z Y)`, which is
**exactly 0.5 for aprox13**. Zones with T >= `T_eos_low` ("T" switch) get NSE at the progenitor `ye` instead.
For the "rho" switch this included the dense table zones (findings item 7); *burn, uncommitted* keeps the
progenitor `ye` above `rho_eos_low`.

**pisn.** Fills free n and p so that the composition has the progenitor `ye` and all the mass.

| | burn | pisn |
|---|---|---|
| `ye` in cold zones | 0.5 (aprox13), not the progenitor's | the progenitor's |
| Composition | nuclei only | nuclei plus artificial free n, p |
| Energy offset | consistent with the nuclei | raised by about 8 MeV per artificial free nucleon |
| Effect | wrong electron pressure and lepton profile | wrong ion pressure and a bad energy zero: the inverted window in B2 |

**Why it matters.** Both are wrong with aprox13. burn's choice makes the state self-consistent, and pisn's
keeps the lepton number. 1% free nucleons by mass moves the offset by about 8e16 erg/g.
`nse_T_min` helps hot zones only.

**Evidence.** B:map_profile.F90:151-172; P:map_profile.F90:149-178.

**Recommendation: your decision.** I recommend net33, which contains n, p, Fe54, Fe56 and Ni58 and so represents
most of the range directly. No filling is then needed (pisn's filler does nothing when nspec = nspec_net),
but the composition file must supply a mixture that matches `ye`. With aprox13 I would keep burn's, because
the self-consistent state is better behaved. *Confidence: read; preference is a judgment.*

### E. Infrastructure

#### E1. con2prim

**burn.** Kastaun master-variable solve by default for GR without rotation; threaded; also completes the EOS
state, so later EOS sweeps are skipped. Romero otherwise. *burn, uncommitted*: errors fall back to Romero,
and a small step or bracket counts as converged only if the residual is small.

**pisn.** Romero only (the old Kastaun code is present, unused). Two fixes burn lacks:

1. The Newtonian branch now recovers `Yion` from q. In burn it does **not**, so the EOS there sees a stale
   composition. The pisn commit (506cbb7) reports a negative pressure and NaN fluxes from this.
2. The rest branch no longer stops for eps < 1e-10 with the table EOS. eps is normally negative for bound
   nuclei. In burn this stop can also be reached through Romero.

**Evidence.** B:con2prim.F90:11-18, 120, 282, 420-434; P:con2prim.F90:12, 115, 276, 429.

**Recommendation: burn, plus both fixes.** pisn's shipped runs are GR, so fix 1 needs its own Newtonian test.
*Confidence: read.*

#### E2. Mass fractions and energy budget

**burn.** `postStep_analysis` calls `nuc_eos_full` in every zone after every step. It **stops** if a zone is
colder than the table (findings item 4).

**pisn.** `fill_massfractions` uses the table only where w > 0, and the network composition elsewhere, mixed with
w. `energy_analysis` adds kinetic, thermal, gravitational and nuclear energy, yields (Ni56, O16, Si28), unbound
mass, outflow and maxima. `enuc_burn` and `enu_thermal` are written to burn.h5.

**Why it matters.** It removes a hard stop for cool outer layers. One gap remains: with the "rho" switch, w
depends only on density, so a window zone colder than the table still reaches `nuc_eos_full` and stops.
The energy sums are Newtonian style, and the thermal/nuclear split is meaningful only where Helmholtz is used.

**Evidence.** B:driver.F90:257; P:analysis.F90:325-458, P:driver.F90 (`postStep_analysis`).

**Recommendation: pisn**, with T clamped to the table's range in the call. *Confidence: read.*

#### E3. Restart

| | burn | pisn |
|---|---|---|
| Composition | `Yion` + A and Z of each species, checked | `Yion` |
| Without `Yion` | stops, or keeps initial (`restart_keep_initial_composition`) | stops |
| Time step | saves `dtp`, loads it into `dt`, calls `SetTimeStep` | saves `cs2`, **skips** the first `SetTimeStep` |
| Running sums | no | yes (nuclear energy, outflow, maxima) |
| Output directory | kept, HDF5 appended | wiped, also on restart |
| File name time | f11.7 (overflows at 1000 s) | f15.7 |

**Why it matters.** Both aim to reproduce the run bit by bit, by incompatible means. burn reloads the
**previous** step so that `SetTimeStep` recomputes the same dt. pisn reloads dt itself and skips the call.
If both are kept, dt becomes the previous step and is never recomputed: **the first step is wrong.**
pisn's wipe also runs on restart (P:start.F90:101), so a restart file inside the output directory is at risk.
*burn, uncommitted* avoids rewriting the restart file with dtp = 0.

**Evidence.** B:restart_H5.F90:96-115, 682, 818-835, 1244-1276, B:start.F90:106;
P:restart_H5.F90:668, 796, 1275-1281, P:GR1D.F90:35-42.

**Recommendation: combine.** Keep burn's species check, kept output directory and `dtp`; add pisn's
diagnostics, `cs2` and f15.7. Use **one** time-step method. I would keep pisn's skip (it needs no
recomputation) and then not load `dtp` into `dt`. Trim the appended output (findings item 10).
**Add an energy-convention tag:** files from both branches contain `Yion`, so its absence does not identify
an old file, and eps differs by ye m_e. *Confidence: read; no restart was run.*

#### E4. M1 speed and threading

**burn.** OpenMP loops around the EOS in con2prim, Step, `SetTimeStep`, `reconstruct` and the M1 update; a
threaded burn loop; vectorized inelastic scattering; 2x2 solves; reuse of the Jacobian; Aitken acceleration
of the closure; skipped work nobody reads. The commit messages report bit-identical results for threading
(1, 4, 8 threads) and roundoff to 1e-7 differences for the algebra changes.

**pisn.** None of this. Its M1 files equal the base, except `M1_updateeas` (D3). `reconstruct`, `prim2con`, the
fluxes, gravity and turbulence also equal the base.

**Why it matters.** Nothing in pisn competes here, so burn's versions apply directly. One dependency: burn skips
interior `cs2` in `SetTimeStep` with M1, relying on the state M1 left. pisn's new code must not change eps
after that without refreshing `cs2`. In C2 and C3 the change comes before M1, so it is fine.

**Evidence.** B:driver.F90:38-50, B:Step.F90:337, 454, B:reconstruct.F90:506; `git diff 7626d87 origin/pisn`.

**Recommendation: burn.** *Confidence: read; timings quoted from commits, not repeated.*

---

## 4. The energy pump (not a difference)

When the EOS inversion fails, `Step` and `reconstruct` add energy and retry. The comment says "< 0.01", but
`eps = eps + epsin0*1.0001` doubles it at the first try. The line is identical on master, base, burn and pisn.
On base, burn and pisn a failed `findtemp` stops first, so this failure does not reach it. *burn, uncommitted*
makes it reachable, with increments of 1e-4 |eps|. It is guarded only by `fake_neutrinos` and `do_leak_ros`,
both off in the M1 parameter file, so it is **active in M1 runs**. I recommend removing it.

---

## 5. How the differences interact

1. **A2 + E3.** Changing the energy zero invalidates old restart files, and nothing in the file says which zero
   it used. Add the tag first.
2. **C4 + D3 + D4 + D2.** They are one decision: who owns `ye`. w = 0: composition. w > 0: hydro. Taking part
   of one branch and part of the other gives double counting or lost leptons.
3. **C2 + C3 + D4.** Any change of eps after the burn (cooling, weak neutrino loss) needs `prim2con` before M1.
4. **B3 + E4.** `ds_ion` is written by every EOS call. In pisn the EOS loops are serial, so it is safe there.
   Under burn's threads it is a data race, with results that change from run to run. Make it an argument. The
   NSE loop in `Step` needs its variables (`tn_*`, `g_*`, `it_nse`, ...) declared private.
5. **B1 + A2 + D5.** All three move the Helmholtz energy relative to the table, hence the size of the jump
   between the two and how often the window is inverted (B2). Merge them before judging B2 or B3.
6. **D1 + `T_eos_low`.** The defaults differ (5.0e9 and 3.5e9 K). Set it explicitly in every test.

### Merge behaviour

A trial merge of the committed branches (no branch or file was changed) conflicts in 14 files. The more
dangerous parts are the ones that merge **without** a conflict:

- **`blend_weight`** takes (rho, T in MeV, w, dw/dT) on burn and (T in K, rho, w) on pisn. M1_updateeas and
  analysis keep pisn's call, and the trial `eos.F90` contains **both** definitions next to each other. These
  are external subroutines without an interface, so once one definition is removed, a wrong call can compile
  and give garbage. Use a new name for the surviving version.
- **`M1_updateeas`** ends up with both maskings active, and with pisn's `w_table` race.
- **`map_profile`** gets pisn's NSE condition together with burn's `ye` overwrite. burn's uncommitted edit
  changes the same lines.
- **`driver`** gets pisn's burn limiter and burn's threaded loop. The combination looks right, but was not run.
- **`eval_helm`** and `HelmEOS` also have different argument lists. eos.F90 conflicts, so this one is visible.

---

## 6. Decisions (made)

1. **Energy zero (A2): pisn's**, with the electron rest mass. Restart files carry an `eps_convention` tag,
   and files without it are refused.
2. **Initial composition (D5): neither burn's nor pisn's.** Above the NSE transition the progenitor `ye` is
   kept and evolved as if there were no network. Below it, the progenitor abundances are kept and the mass the
   network does not cover is filled with inert **Fe54 and Fe56** (or H1), so that `ye` is reproduced without
   free neutrons (8.2). A `ye` error up to 0.002 is accepted where the fill cannot match it exactly.
3. **Energy pump (section 4): removed.**

## 7. Not tested (updated)

The list written before the merge is replaced by section 8.6.

---

## 8. Results of the merge

### 8.1 What was done

Branch `burn-pisn` (pushed to `origin/burn-pisn`), worktree `~/GR1D_merge`, from `9ee6313`. `burn` and `pisn` are
unchanged. First-parent commits:

| Commit | Content |
|---|---|
| `0d064e4` | restart: do not rewrite the file a run restarted from |
| `eff17df` | "rho" switch: keep the hydro `ye` above `rho_eos_low` |
| `fdf9e8d` | EOS inversion failures returned to the caller |
| `be6c82d` | Kastaun residual check, fallback to Romero |
| `e1530d9` | energy pump removed |
| `944c458` | merge of `origin/pisn` (`da11a2f`), resolved as recommended in section 1 |
| `1d5c133` | inert Fe54/Fe56, fill of the missing progenitor mass (8.2) |
| `86ffc62` | restart: appended output trimmed; EOS tolerance on the thermal energy |
| `fca2acd` | parameter file documents the new options |
| `e32c2d9` | interface abundances normalized (8.3) |
| `0dcf4ca` | one energy zero in every build (8.4) |
| `0521e64` | composite EOS returns the table's neutrino chemical potential (8.7) |
| `bce90c7` | `con2prim_pt`, `con2prim_pt_rot`: `ye` limited before the EOS calls (8.7) |
| `161d021` | net30, net33: common constants (A1) |
| `6243142` | Makefile: build hint for a fresh checkout (8.7) |
| `13b7e0d` | output: neutrinosphere diagnostics zeroed before they exist (8.7) |

All tests use s13.6 with SFHo, NuLib (18 groups) and M1, `T_eos_low` = 5.0e9 K. Run data are in
`~/GR1D_merge/runs/` (ignored by git); the bounce-time study is in `~/GR1D_merge/runs/bt/`.

### 8.2 Initial composition

With only N = Z nuclei, matching a progenitor `ye` < 0.5 requires free neutrons. Their missing binding
energy (about 8 MeV per nucleon) puts the Helmholtz energy well above the table's in the blend window, so the
inversion lands on the wrong temperature. Error of the initial T in the window, against the progenitor:

| Version | Largest error |
|---|---|
| burn | +19% |
| pisn (at its default `T_eos_low` = 3.5e9 K) | −55% |
| merged, without Fe54/Fe56 | +18.5% |
| **merged, with Fe54/Fe56** | **0.5%** (one zone at a shell interface excepted) |

The fill changes `ye` by at most 0.00195 and adds no free neutrons. Of the original runs, burn stops at
`T_eos_low` = 3.5e9 K and pisn stops at 5.0e9 K in their first steps; the merged code runs at 5.0e9 K.

### 8.3 Composition drift and the crash: a flaw in burn too

**Observed.** The first merged run crashed at t = 0.3295 s, 71 ms after bounce, with `nuc_eos: ye > yemax`.
In infalling matter at about 740 km, `ye` had reached 0.597 (the progenitor never exceeds 0.500).

**Cause.** Each species is reconstructed with its own PPM limiter, so the interface abundances need not sum
to 1, and the species fluxes then do not add up to the mass flux. Con2prim divides correctly; the network
conserves sum X but does not restore it; NSE does restore it. So sum X drifted where neither applies, just
below `T_eos_low`, up to **1.14**. There `ye = sum(Z Y)`, so the excess mass became excess charge, and the
matter carried it into the table.

**burn has the same flaw.** Its sum X error reached 1-3% before bounce and its largest `ye` 0.51. It did not
crash in this run.

**Fix (`e32c2d9`).** The interface abundances are divided by their sum, so species fluxes add up to the mass
flux. With it, sum X stays within 4e-11 of 1 and the largest `ye` at its initial 0.4999, through 0.35 s
(92 ms after bounce). The fix does not move bounce (0.2584 s without, 0.2585 s with). Note that it sits
inside the `eoskey = 3` block, so other EOS choices are not covered.

**Not fixed.** The `ye` flux and the sum(Z Y) flux are still reconstructed separately and differ by up to
1e-3. This does not grow.

### 8.4 Bounce time

Your table-only runs (`~/test_fast`: `orig`, `fast`, `fast_quad_romero`) bounce at 0.2605961 s. The merged
code with network bounced at 0.2585 s, burn at 0.2640 s. burn is not used as a reference (8.3). Tests,
each changing one thing:

| Run | Code | Bounce [s] |
|---|---|---|
| your runs | table only | 0.2606 |
| T1 | burn, table only | 0.2606 (identical to yours) |
| T9 | burn-pisn before the merge (`e1530d9`), table only | 0.2606 |
| T8 | merged, table only, burn's constants | 0.2606 |
| T2 | merged, table only (old energy zero, see below) | 0.2601 |
| T11 | merged, table only, new energy zero | 0.2592 |
| T10 | merged, full, old energy zero | 0.2594 |
| **merged, full** | | **0.2585** |
| T3 | merged, burn's initial mapping | 0.2587 |
| T4 | merged, burn's M1 cutoff at `T_eos_low` | 0.2585 |
| T5 | merged, burn's Coulomb term (1/abar) | 0.2585 |
| T6 | merged, network off | 0.2587 |
| T7 | merged, `T_eos_low` = 4.5e9 K | 0.2581 |

**Breakdown**, from your runs to the merged code:

| Change | Shift | Shown by |
|---|---|---|
| Constants (CODATA values for G, Msun, k_B, MeV, m_u, hbar c) | −0.5 ms | T9 = T1, T8 = T1, T2 |
| Energy zero (electron rest mass in eps, A2) | −0.9 ms | T2 → T11, and T10 → merged |
| Outer core no longer treated as NSE matter | −0.65 ms | T11 → merged, and T2 → T10 |
| **Total** | **−2.1 ms** | 0.2606 → 0.2585 |

The two independent estimates of each shift agree within 0.06 ms. **None of them points to a bug.**

**Sensitivity.** The constants change by 1e-4 to 3e-4 and move bounce by 0.2%. Differences of about
0.2 ms (T3, T6) are at this level and not meaningful on their own.

**Energy zero in table-only builds.** Until `0dcf4ca` the table was put on the code's energy zero only when
the network was compiled in (`HAVE_BURN`), so table-only builds kept the table's own zero. That is why T2
showed no energy-zero shift. Now every build rescales the table, and `eos_table_mref` and
`eos_table_has_me` are required for `eoskey = 3`. **Table-only runs with `burn-pisn` will bounce about
1.4 ms earlier than with `burn`** (0.5 ms constants, 0.9 ms energy zero).

**Why the composite EOS bounces 0.65 ms earlier.** At t = 0 both runs have the same rho, T and `ye`, so
the pressure difference is pure EOS. Below the window the composite EOS gives 2-5% more pressure: Helmholtz
sees the real Si/O/Fe composition, which has more ions than the iron-group NSE composition the table assumes
at every temperature. That excess rises outward over about 1.2-1.6 Msun. Where it rises, it adds an
inward force −d(ΔP)/dr: 0.3-1.7% of gravity on the outer iron core, which squeezes the inner core. Further
out, where the excess is flat, the shells fall more slowly (about half the inward acceleration).
Measured acceleration over the first millisecond agrees with the force from the profiles. The inner core
(pure table in both) has the same `ye` and entropy in both runs until 0.1 s, so the difference is mechanical,
not neutrino physics. The location of the push depends on the blend window, consistent with T7.

### 8.5 Other checks

- My edits before the merge (con2prim, EOS errors, pump removed): bitwise identical to burn over 1000 steps.
- 1 vs 4 threads: bitwise identical.
- Restart vs uninterrupted run: differences up to 2e-8 (burn in the same test: 8e-3). Files with the old
  energy zero are refused.
- EOS round trips: no failures with the "rho" switch. With the "T" switch, cold unburnt O/Si above about
  1e8 g/cc inverts to the hot root (burn's rule, by design); s13.6 does not reach that region.
- Blend mode 2 ("rho" switch): first-law violation in the window drops from 37% to 0.6% (median).
- Post-bounce, s13.6 to 0.35 s: shock 138 km at 50 ms after bounce (burn 136 km), 152 km at 80 ms (burn
  144 km). The `flux>en` warnings of `do_implicit_step` appear in burn too (2425 in its run).

### 8.6 Not tested

- PISN physics (no He100 profile here); `sneut5` checked at one point only.
- net30 and net33 beyond 300 steps of s13.6 (8.8). With the "rho" switch, their weak rates change sum Z*Y in
  the density window while `ye` stays the hydro `ye`.
- Newtonian and rotating runs; the composite EOS error paths.
- Total energy and lepton number through the collapse, including the neutrinos.
- Hydrogen in the fill (the density cut removes the envelope in s13.6).

### 8.7 Review findings: status before the cluster runs

`docs/ULTRAREVIEW_FINDINGS.md` (review of `burn` against `master`), with the status on `burn-pisn`:

| # | Finding | Status |
|---|---|---|
| 1 | `nuc_eos_short` stops on a `findtemp` failure | fixed, `fdf9e8d` |
| 2 | Kastaun without recovery | fixed, `be6c82d` (residual check, fallback to Romero) |
| 3 | Romero paths do not limit `ye` | fixed: `con2prim_1` in the merge, the fallback solvers in `bce90c7` |
| 4 | `nuc_eos_full` below the table in `postStep_analysis` | fixed by pisn's `fill_massfractions` (table only where w > 0, T clamped) |
| 5 | HDF5 temperature stop at 1e-5 MeV | fixed: only where the table is used |
| 6, 7 | "rho" switch overwrites `ye` | fixed, `eff17df`, `1d5c133` |
| 8 | `xmunu` always 0 | fixed, `0521e64` |
| 9 | restart file rewritten with `dtp = 0` | fixed, `0d064e4` |
| 10 | appended output not trimmed on restart | fixed, `86ffc62` |

The review of the `pisn` merge base (energy-convention tag, `do_burn` default, `nse_sets.f90`, dead
timers, `get_energy_offset` header, Kastaun residual) is covered by the merge and by the commits in 8.1.
From this report, the items still open are those of 8.6.

Checks of the last commits (300 steps of s13.6, against `0dcf4ca`):
- Hydro, composition and burn output bitwise identical, with and without `HAVE_BURN`. Only `nuchem`
  changes: it equals a table-only run to 1e-11 (median) where the table weight is 1, and is 0 where the
  weight is 0.
- 1 vs 4 threads: every dataset of `xg.h5`, `dat.h5` and `burn.h5` bitwise identical. Before `13b7e0d`
  the neutrinosphere scalars and `M1_*_numluminosity_fluid_rad` held uninitialized memory during the
  collapse (also in `burn`), so they differed even between identical runs.
- A fresh clone builds after one step (below). Its tracked aprox13 network agrees with the locally
  generated one to roundoff (relative differences up to about 2e-7 in `enuc_burn`).

Building a fresh checkout (the network is generated and not in git under `src/burn/pynucnet`):

    cp -r src/burn/pynucnet_aprox13 src/burn/pynucnet
    make HAVE_BURN=1        # serial make: the Makefile has no complete module dependencies for -j

Parameter files need `eos_table_mref` and `eos_table_has_me` for `eoskey = 3` in every build. Restart
files written by `burn` are refused (energy convention).

### 8.8 Weak-rate networks (net30, net33)

They were refused at startup because the energy their weak rates give to neutrinos stayed in the gas: the
burn energy is the change of the mass-excess offset, which contains the whole Q value. Now
`burn_substep` returns that energy, `e_nu` [erg/g], from the network's `enu_weak` at the end of each
accepted substep (backward Euler, like the composition), and Step takes it out of `eps`. It is written as
`enu_weak` (burn output, restart), `lum_nu_weak` and `energy_nu_weak` (scalars), and enters the
`burn_dt_frac` limiter. These neutrinos are not transported (no M1 source). All weak rates of the two
networks are tabulated (n <-> p, Ni56 <-> Co56 <-> Fe56), and their gamma-heating columns are zero, so
`enu_weak` is the whole neutrino loss. Networks without free neutrons or Co56 (aprox13) skip the
evaluation.

`ye` follows the composition where the table weight is 0 (always, for the network zones of the "T"
switch). With the "rho" switch the network also runs in the density window, where the hydro `ye` and M1
own the leptons; the startup prints a warning.

Checks (300 steps of s13.6; a 33-species composition file built from the 13-species one, the rest filled
by `map_profile`):
- aprox13: every dataset bitwise identical to the previous commit (new datasets only). Table-only:
  unchanged.
- net33: 1 vs 4 threads bitwise identical. The loss sits in the hot (4.7-4.9e9 K) Si-shell zones with
  Ni56 and free protons, up to 2.5e14 erg/g/s (Ni56 and p electron captures). For the hottest zone the
  sum over the six tables, evaluated independently, gives the code's value to all printed digits.
- Restart at step 300 vs uninterrupted run to 400: `Yion` within 7e-8, `energy_nu_weak` within 5e-15.
  Restart files without the new datasets load (losses restart from 0).
- `lum_nu_weak` = 1.6e46 erg/s against `lum_nuc` = 1.4e50 erg/s. net33 starts with an endothermic burn
  transient (-1.8e48 erg in 0.14 ms): the aprox13 progenitor composition relaxing in the larger network,
  not the weak rates. A progenitor composition computed with net33 would avoid it.

