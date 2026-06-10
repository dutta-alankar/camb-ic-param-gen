# camb-ic-param-gen

Migrate the CAMB matter–transfer / power-spectrum parameters used for generating
cosmological **initial conditions** from the old **Feb15 CAMB** to **CAMB 1.6.7**,
and quantify how closely the two versions reproduce each other's output.

The old ini relied on `use_physical = F` with fractional densities
(`omega_baryon`, `omega_cdm`, …), which modern CAMB no longer supports. This repo
provides the converted ini (physical densities `ombh2`/`omch2`/`omnuh2`/`omk`), a
comparison script, and the resulting dumps and plots.

## Layout

| path | what |
|---|---|
| [`ICsCamb/`](ICsCamb/) | old Feb15 CAMB ini + reference transfer/power dumps |
| [`ICsCambLatest/`](ICsCambLatest/) | new CAMB 1.6.7 ini ([`camb_massless_params_latest.ini`](ICsCambLatest/camb_massless_params_latest.ini)) + its dumps |
| [`compare_camb_dumps.py`](compare_camb_dumps.py) | diffs old vs new power & transfer dumps per redshift |
| [`camb_compare_plots/`](camb_compare_plots/) | overlay + residual PNGs per redshift |
| [`CAMB_migration_README.md`](CAMB_migration_README.md) | full write-up of the parameter changes and results |

## Quick start

```bash
# CAMB 1.6.7 console script + its python live in a venv:
STREAM=/path/to/streaming-ic/stream

# regenerate the new dumps
cd ICsCambLatest && $STREAM/bin/camb camb_massless_params_latest.ini && cd ..

# compare old vs new (writes plots to camb_compare_plots/)
$STREAM/bin/python compare_camb_dumps.py
```

## Result in one line

Agreement is at the per-mille level or better across all 10 output redshifts:
transfer functions match to **≤ 8×10⁻⁴**, the matter power spectrum to a
**median ~5×10⁻⁵** (worst ~1.5×10⁻³, only at the `transfer_kmax` edge). The
residual is intrinsic to the ~decade of CAMB-version numerics, not the parameter
conversion. See [CAMB_migration_README.md](CAMB_migration_README.md) for the full
tables and interpretation.

## License

[MIT](LICENSE) © 2026 Alankar Dutta
