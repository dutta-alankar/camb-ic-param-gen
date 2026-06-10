# CAMB parameter migration: Feb15 CAMB → CAMB 1.6.7

This note documents how the matter-transfer / power-spectrum initial-conditions
parameters were migrated from the **old Feb15 CAMB**
(`/u/vrs/Tools/CAMB_Jul15/camb`) to the **modern CAMB 1.6.7** shipped with this
repo, and how closely the two versions reproduce each other's output.

| | path |
|---|---|
| Old binary | `/u/vrs/Tools/CAMB_Jul15/camb` |
| Old ini + dumps | [`ICsCamb/`](ICsCamb/) — params [`camb_massless_params.ini`](ICsCamb/camb_massless_params.ini) |
| New binary | `gadget-files/gadget4_development/examples/streaming-ic/stream/bin/camb` (CAMB 1.6.7) |
| New python env | `gadget-files/gadget4_development/examples/streaming-ic/stream` (uv venv) |
| New ini + dumps | [`ICsCambLatest/`](ICsCambLatest/) — params [`camb_massless_params_latest.ini`](ICsCambLatest/camb_massless_params_latest.ini) |
| Comparison script | [`compare_camb_dumps.py`](compare_camb_dumps.py) |
| Comparison plots | [`camb_compare_plots/`](camb_compare_plots/) |

---

## 1. Why a new ini was needed

The modern `camb` console script (CAMB 1.6.7) is a thin Python wrapper
(`camb/_command_line.py`) around the Fortran command-line driver. It reads a
`.ini` file in the same broad style as old CAMB, but several keys changed or
were removed. Running the old ini unchanged fails, the decisive change being:

> `use_physical = F` is **no longer supported**
> (`CAMB/fortran/camb.f90:446`: *"use_physical = F no longer supported. Use
> ombh2, omch2, omnuh2, omk"*).

The old ini specified **fractional** densities (`omega_baryon`, `omega_cdm`,
`omega_lambda`, `omega_neutrino`) with `use_physical = F`. The new version
requires **physical** densities (`ombh2 = Ω·h²`, etc.) plus curvature `omk`.

---

## 2. Parameter changes

### 2.1 Cosmological densities (the substantive change)

With `hubble = 68.0` ⇒ `h = 0.68`, `h² = 0.4624`:

| old (Feb15, `use_physical = F`) | new (1.6.7, physical) | value |
|---|---|---|
| `omega_baryon   = 0.04870` | `ombh2  = omega_baryon  · h²` | `0.02251888` |
| `omega_cdm      = 0.25730` | `omch2  = omega_cdm     · h²` | `0.11897552` |
| `omega_neutrino = 0.0`     | `omnuh2 = omega_neutrino · h²` | `0.0` |
| `omega_lambda   = 0.69400` | `omk = 1 − (Ω_b+Ω_c+Ω_Λ)` | `0.0` (flat) |

Note `Ω_b + Ω_c + Ω_Λ = 0.04870 + 0.25730 + 0.69400 = 1.0`, so the model is
flat ⇒ `omk = 0`. In the new version `Ω_Λ` is *derived* from closure
(`1 − Ω_m − Ω_r − Ω_k`) rather than specified explicitly.

### 2.2 Other required/format changes

| key | old | new | reason |
|---|---|---|---|
| `use_physical` | `F` | *(removed)* | not supported; physical densities now mandatory |
| `massive_neutrinos` | `0` | `0` (integer) | must now be an integer (or integer array) |
| `dark_energy_model` | *(implicit)* | `fluid` | explicit constant-`w` fluid model |
| `version_check` | `Feb15` | *(removed)* | no longer used |
| `Alens`, `DebugParam` | present | *(removed)* | obsolete |
| `AGauss1/2`, `zGauss1/2`, `wGauss1/2` | present | *(removed)* | Gaussian-recombination tweak keys gone |
| `do_lensing_bispectrum`, `do_primordial_bispectrum` | present | *(removed)* | not needed for transfer-only run |

### 2.3 Parameters kept identical

All physics/accuracy controls were carried over unchanged so the runs are
otherwise like-for-like:

- `scalar_amp(1) = 2.0768265e-09`, `scalar_spectral_index(1) = 0.969`,
  `pivot_scalar = pivot_tensor = 0.05`
- `temp_cmb = 2.7255`, `helium_fraction = 0.24`, `massless_neutrinos = 3.046`
- Reionization: `re_use_optical_depth = T`, `re_optical_depth = 0.0925`,
  `re_delta_redshift = 0.5`
- RECFAST: `RECFAST_fudge = 1.14`, `RECFAST_fudge_He = 0.86`,
  `RECFAST_Heswitch = 6`, `RECFAST_Hswitch = T`
- Transfer: `transfer_kmax = 500`, `transfer_k_per_logint = 64`,
  `transfer_high_precision = T`, `transfer_power_var = 7`,
  `transfer_interp_matterpower = F`, the same 10 output redshifts
- Accuracy: `accuracy_boost = 2`, `l_accuracy_boost = 2`, `l_sample_boost = 2`,
  `CMB_outputscale = 7.42835025e12`, `do_late_rad_truncation = F`,
  `high_accuracy_default = F`, `use_spline_template = F`

### 2.4 Output-file naming

Both versions build output names as `output_root + "_" + filename`
(`CAMB/fortran/camb.f90:689`). With `output_root = ./camb_massless` the dumps
are e.g. `camb_massless_z0.000000_transfer_k.dat`, identical between versions.
The only structural difference: **new dumps carry a one-line `#` column header**;
the data layout is otherwise the same 13-column transfer file
(`k/h, CDM, baryon, photon, nu, mass_nu, total, no_nu, total_de, Weyl, v_CDM,
v_b, v_b-v_c`) and 2-column power file (`k/h, P`).

---

## 3. How to reproduce

```bash
cd camb-ic-params
STREAM=../gadget-files/gadget4_development/examples/streaming-ic/stream

# 1. (re)generate the new dumps
cd ICsCambLatest
$STREAM/bin/camb camb_massless_params_latest.ini
cd ..

# 2. compare old vs new
$STREAM/bin/python compare_camb_dumps.py            # writes plots
$STREAM/bin/python compare_camb_dumps.py --no-plots # numbers only
```

The script matches every redshift present in **both** `ICsCamb/` and
`ICsCambLatest/`, log-log interpolates the (very slightly different) new k-grid
onto the old one, and reports the relative difference
`rel = |new − old| / |old|` per redshift and per column.

---

## 4. Comparison results

Both versions sample **1177 k-points** on a near-identical grid
(point-by-point k offset: median ≈ 1×10⁻⁵, max ≈ 6×10⁻⁵), so the differences
below are genuine version-to-version numerics, not grid/interpolation artefacts.

### 4.1 Matter power spectrum `P(k)`

| z | max rel | median rel | rms rel |
|---|---|---|---|
| 127.000000 | 1.43e-03 | 4.36e-05 | 4.82e-04 |
| 86.312721  | 1.44e-03 | 4.39e-05 | 4.81e-04 |
| 58.558681  | 1.42e-03 | 4.67e-05 | 4.81e-04 |
| 39.626801  | 1.41e-03 | 4.35e-05 | 4.81e-04 |
| 26.712785  | 1.45e-03 | 4.67e-05 | 4.81e-04 |
| 17.903740  | 1.42e-03 | 4.84e-05 | 4.82e-04 |
| 11.894820  | 1.42e-03 | 4.26e-05 | 4.82e-04 |
| 7.795952   | 1.46e-03 | 4.50e-05 | 4.82e-04 |
| 4.999988   | 1.43e-03 | 4.88e-05 | 4.82e-04 |
| 0.000000   | 1.48e-03 | 5.10e-05 | 5.02e-04 |

**Worst-case `P(k)` max-rel over all z: 1.48×10⁻³.**

### 4.2 Transfer functions (max rel over k)

| z | CDM | baryon | total | no_nu | v_CDM | v_b |
|---|---|---|---|---|---|---|
| 127.000000 | 7.16e-04 | 6.03e-04 | 7.06e-04 | 7.06e-04 | 7.10e-04 | 6.03e-04 |
| 86.312721  | 7.15e-04 | 6.06e-04 | 7.00e-04 | 7.00e-04 | 7.04e-04 | 6.42e-04 |
| 58.558681  | 7.11e-04 | 6.14e-04 | 7.00e-04 | 7.00e-04 | 7.02e-04 | 7.22e-04 |
| 39.626801  | 7.07e-04 | 6.44e-04 | 7.04e-04 | 7.04e-04 | 7.01e-04 | 7.54e-04 |
| 26.712785  | 7.07e-04 | 6.85e-04 | 7.04e-04 | 7.04e-04 | 7.02e-04 | 7.61e-04 |
| 17.903740  | 7.04e-04 | 7.10e-04 | 7.05e-04 | 7.05e-04 | 7.03e-04 | 7.57e-04 |
| 11.894820  | 7.08e-04 | 7.25e-04 | 7.09e-04 | 7.09e-04 | 7.07e-04 | 7.49e-04 |
| 7.795952   | 7.05e-04 | 7.31e-04 | 7.08e-04 | 7.08e-04 | 7.09e-04 | 7.43e-04 |
| 4.999988   | 7.06e-04 | 7.35e-04 | 7.11e-04 | 7.11e-04 | 7.09e-04 | 7.36e-04 |
| 0.000000   | 7.28e-04 | 7.51e-04 | 7.31e-04 | 7.31e-04 | 7.83e-04 | 7.90e-04 |

**Worst-case transfer max-rel over all z/columns: 7.90×10⁻⁴.**

### 4.3 Where the differences sit

- The **median** power difference is ≈ 4–5×10⁻⁵, essentially flat across all
  scales and redshifts — i.e. there is **no broadband offset**, which confirms
  the density conversion (§2.1) is correct. A wrong `ombh2`/`omch2`/`omk` would
  show up as a smooth, scale-dependent tilt, not as localized noise.
- The **worst** power point (1.5×10⁻³) is the single last k-bin at
  `k ≈ 503 h/Mpc` — the `transfer_kmax` edge, in the deep non-linear regime that
  is irrelevant for setting up linear initial conditions.
- Transfer functions agree to **≤ 8×10⁻⁴** everywhere.

### 4.4 Interpretation

The residual ~10⁻⁴–10⁻³ differences are **intrinsic to the CAMB version change**
(≈ a decade of refinements to recombination, neutrino treatment, ODE
sampling/accuracy internals) and cannot be tuned away from the ini. The
agreement is at the per-mille level or better across all output redshifts and
all transfer columns, so the new ini is a faithful drop-in replacement for the
old one for generating initial conditions.

---

## 5. Files produced

```
camb-ic-params/
├── CAMB_migration_README.md          # this document
├── compare_camb_dumps.py             # old-vs-new comparison script
├── ICsCamb/                          # old Feb15 CAMB ini + dumps (unchanged)
├── ICsCambLatest/
│   ├── camb_massless_params_latest.ini   # new CAMB 1.6.7 ini
│   └── camb_massless_z*_{transfer,power}_k.dat   # new dumps
└── camb_compare_plots/
    ├── power_z<z>.png                # P(k) overlay + residual, per redshift
    └── transfer_total_z<z>.png       # T_total(k) overlay + residual, per redshift
```
