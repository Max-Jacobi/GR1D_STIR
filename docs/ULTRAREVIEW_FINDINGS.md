# Ultrareview findings: branch `burn` → `master`

Source: cloud ultrareview run on 2026-11-29 (55 files changed, +6933 / −1010).
All findings came back rated "normal" severity. None of them has been checked
against the code yet, so treat each one as a claim to verify.

Note: at review time four tracked files were missing from the working tree and
were uploaded as deleted: `helm_table.dat`, `src/helmeos/helm_table.dat`,
`profiles/s13.6_S16.short`, `profiles/s13.6_S16.short_compo`. Any finding that
depends on them should be read with that in mind.

Suggested priority, because each can abort or stall a production run: **1, 2, 4, 9**.

**Status on `burn-pisn`: all ten are fixed. See `docs/BURN_VS_PISN.md`, section 8.7.**

---

## A. Removed EOS-failure recovery

### 1. `nuc_eos_short` now stops instead of returning keyerr=667
- **Location:** `src/nuc_eos/nuc_eos.F90:228-231`
- **Claim:** When `findtemp` fails, `nuc_eos_short` calls `stop "Did not find temperature"`.
  On master it set `keyerr = keyerrt; return`. That made every caller's recovery path dead code:
  - `eos()` switches the zone to atmosphere when `atmo(i+1)/=0` (`eos.F90` ~606)
  - `reconstruction_eos_call` adds a little energy and retries up to 25 times (`reconstruct.F90` ~570-590)
  - the `Step.F90` eos_full sweep retries with a looser `rfeps` (lines ~350-381)
  - the new atomic atmo handling in `eos.F90` is unreachable
- **Trigger:** any `eoskey=3` run where `findtemp` fails to converge. `findtemp.F90:85-105`
  still returns 667, and `Step.F90:351-356` says this "can happen around bounce". It also
  affects builds without `HAVE_BURN`.
- **Suggested fix:** go back to returning `keyerr=keyerrt`, and let only the callers that
  cannot recover stop.

### 2. Default `con2prim_method='kastaun'` turns off the existing recovery and fallback
- **Locations:** `src/con2prim.F90:1028-1087`, `src/GR1D_module.F90:43` (default at ~133),
  `input_parser.F90:954` (the default is only overridden if the parameter is present)
- **Claim:** Every GR non-rotating parameter file without `con2prim_method` now uses Kastaun
  without the user noticing. Kastaun sets `c2p_state_complete = .true.` (`con2prim.F90:11-14`),
  so `Step.F90:336` skips the post-con2prim eos_full sweep and its energy-pump recovery. Kastaun:
  - stops as soon as `ke/=0` in `final_eos_state`
  - stops when the master solve does not converge
  - in `fmaster`, only prints EOS errors and keeps root-finding on an invalid pressure
  - has no reduced-tolerance retry like `con2prim_1` → `con2prim_pt`
- **Trigger:** a standard GR core-collapse run with an EOS inversion failure near bounce.
- **Suggested fix:** fall back to `con2prim_1`/Romero or the energy pump on failure, or keep
  `'romero'` as the default.

### 3. Romero con2prim paths no longer clamp `ye` before the EOS call
- **Locations (same pattern 4×):** `src/con2prim.F90:158`, `:330`, `:534`, `:682`
  (`ye(i)` is recomputed at `:90`, `:243`, `:496`, `:634`)
- **Claim:** On master, a global `call ApplyEOS_limits` came right before each `eos_full`
  in the iteration loops (base lines ~140, 308, 502, 638). The branch replaces it with the comment
  "No need to limit EOS variables here". With `limit_EoS_table=1`, a `ye` that overshoots during
  advection reaches `nuc_eos_short`'s hard stops (`nuc_eos.F90:197-203`, `ye > yemax` / `ye < yemin`).
  The Kastaun path has a per-zone clamp at `con2prim.F90:905`. `ApplyEOS_limits_everywhere`
  (`Step.F90:331`) only runs after con2prim returns.
- **Trigger:** `limit_EoS_table=1` together with GR rotating, `con2prim_method='romero'`, or the
  `con2prim_pt` / `con2prim_pt_rot` fallback.
- **Suggested fix:** call `ApplyEOS_limits_zone(i)` right after `ye(i)` is set, before each
  iteration loop.

---

## B. Hard stops on physically valid cold zones (`HAVE_BURN`)

### 4. `postStep_analysis` calls `nuc_eos_full` below the table's `tempmin`
- **Location:** `src/driver.F90:250-262` (also `leak_rosswog.F90:781`, `get_EOS_variables`,
  for HAVE_LEAK_ROS+HAVE_BURN)
- **Claim:** With HAVE_BURN, `composite_temp` / `bracketed_temp` (`eos.F90`) give
  Helmholtz-regime zones (T < `T_eos_low` = 5e9 K) temperatures as low as `t_floor` = 1e4 K.
  `postStep_analysis` (called from `GR1D.F90:44` after every step) runs
  `nuc_eos_full(..., keytemp=1)` on every interior zone, with no HAVE_BURN guard, and
  `nuc_eos_full` stops with "nuc_eos: temp < tempmin".
- **Trigger:** HAVE_BURN, `eoskey=3`, `limit_EoS_table=0` (shipped `parameters`, line 44), and any
  zone below `eos_tempmin` (~0.1 MeV ≈ 1.2e9 K for Hempel SFHo).
- **Suggested fix:** in HAVE_BURN builds, skip or replace the `nuc_eos_full` evaluation wherever
  the composite weight is < 1 (T < `T_eos_high`, or rho < 1.2*`eos_rhomin`), for example by
  setting the mass fractions from `Yion`.

### 5. Debug temperature guards in HDF5 output
- **Location:** `src/hdf5_output/output_HDF5.F90:85-99`
- **Claim:** `output_all_HDF5` stops with "temperature too low before eos" when
  temp < 1e-5 MeV (~1.16e5 K). That is above the allowed `t_floor` = 1e4 K (~8.6e-7 MeV).
  Master has no such check.
- **Trigger:** a HAVE_BURN run with cool, low-density outer zones (progenitor envelope or
  expanding ejecta).
- **Suggested fix:** remove the debug stops, or tie the bound to the EOS floor actually in use.

---

## C. Physics inconsistencies (`HAVE_BURN`)

### 6. Burn step overwrites the `ye` change M1 just made in the rho_eos_low..rho_eos_high window
- **Location:** `src/Step.F90:461-481` (and ~503, ~509-512)
- **Claim:** With `eos_switch='rho'`, `M1_updateeas` only zeroes eas/ies/epannihil for
  rho ≤ `rho_eos_low`. The burn loop skips only rho ≥ `rho_eos_high` (line 462) and runs
  `ye(i) = sum(zion*Yion(:,i))` outside the `do_burn .and. do_network` guard, then copies it into
  `q(i,4)`. `Yion` has no weak rates, so every step erases M1's ye change in that window.
  Lepton number is not conserved there.
- **Trigger:** HAVE_BURN, `eos_switch='rho'`, `do_M1` on, zones with
  `rho_eos_low` < rho < `rho_eos_high`.
- **Suggested fix:** use the same density threshold for the ye overwrite and for switching off M1
  interactions, or carry the M1 ye change into `Yion`.

### 7. `map_profile` overwrites `ye` in zones that Step treats as pure nuc_eos
- **Location:** `src/map_profile.F90:166-170` (progenitor ye mapped at `:108`; NSE branch at ~160)
- **Claim:** With `eos_switch='rho'`, every zone takes the else branch. Free n/p are zeroed and
  ye is set from the composition, which gives exactly 0.5 for an alpha-chain network such as
  aprox13. This includes zones at or above `rho_eos_high` (default 1e9 g/cc,
  `GR1D_module.F90:419`), which `Step.F90` skips (`cycle`). So the iron core starts at ye = 0.5
  instead of the progenitor's ~0.43-0.48.
- **Suggested fix:** apply the same `rho_eos_high` skip in `map_profile` that Step applies.

### 8. `nuc_helm_eos_short` always returns `xmunu = 0`
- **Location:** `src/eos.F90:761` (and 760-790; `composite_state` at ~1015-1016)
- **Claim:** `xmunu` is set to zero with no condition and never assigned again, even when w = 1
  (pure nuc_eos). `composite_state` computes `munu_n` via `nuc_eos_short` but drops it. So
  `nuchem(i)` is 0 everywhere, `eos(eosflag=9)` returns 0, `neutrino_pressure.F90` uses
  eta = 0 for rho > 2e12 (wrong `press_nu` / `dnupdr`), and the `nuchem` HDF5 output is all zeros.
- **Suggested fix:** when w > 0, pass `munu_n` back from `composite_state` (weighted by w, or at
  least when w = 1).

---

## D. Restart handling

### 9. Startup restart dump overwrites the source file with `dtp = 0`
- **Locations:** `src/restart_H5.F90:823-834` (reads at ~818-832), `start.F90:203`,
  `driver.F90:51` (only place `dtp` is assigned)
- **Claim:** `restart_init_h5` correctly reads `dt` from the file's `dtp`. Then `start.F90:203`
  calls `restart_output_h5` before any `SetTimeStep`. `generate_filename` builds the same
  name from the same nt/time, and `H5F_ACC_TRUNC_F` overwrites the restart file just loaded.
  The rewritten file has `dt` = the old dtp and `dtp` = 0 (the module variable has not been set).
  Because outdir is no longer wiped on restart, the file stays. A second restart from it sets
  dt = 0 → `SetTimeStep` keeps dt = min(..., 1.05*dtp) = 0, time never advances, and
  `dyedt_hydro` divides by zero.
- **Suggested fix:** don't rewrite the restart file at startup, or initialise `dtp` from the
  loaded value before writing.

### 10. HDF5 time series appended on restart without trimming
- **Locations:** `src/hdf5_output/hdf5_output_utils.F90:948` (`hdf5_output_init`, ~941-959),
  `start.F90:103-108`
- **Claim:** On restart, `hdf5_appending = have_xg .and. have_dat .and. have_burn`, and
  outdir is no longer `rm -rf`'d. New dumps are appended after the ones the crashed run wrote
  past the checkpoint time. The `/time` axis and the `/hydro`, `/M1`, `/fields` datasets then go
  backwards in time and contain duplicate times. `hdf5_to_text.py` and `Compactify_xgh5.py`
  pass these through unchanged.
- **Trigger:** a restart from any checkpoint older than the last dump. This is the usual case,
  since `dtout` / `dtout_scalar` < `dtout_restart`.
- **Suggested fix:** before appending, truncate or resize every appended dataset to the rows with
  time < the restart time.
