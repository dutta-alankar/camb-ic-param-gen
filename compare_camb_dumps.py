#!/usr/bin/env python3
"""
Compare CAMB output dumps produced by the old Feb15 CAMB
(/u/vrs/Tools/CAMB_Jul15/camb, results stored in ./ICsCamb) with those
produced by the modern CAMB 1.6.x
(gadget-files/.../streaming-ic/stream/bin/camb, results stored in
./ICsCambLatest).

For every redshift that is present in *both* directories it compares:
  * the matter power spectrum   camb_massless_z<z>_power_k.dat   (k/h, P)
  * the transfer functions      camb_massless_z<z>_transfer_k.dat (k/h + 12 cols)

The two CAMB versions sample very slightly different k grids and the new
files carry a one-line "#" header, so the new curves are interpolated
(log-log) onto the old k grid before differencing.  Relative differences
  rel = |new - old| / |old|
are summarised (max / median / RMS) per redshift and per column, and
overlay + residual plots are written to ./camb_compare_plots/.

Run with the stream venv python, e.g.

  STREAM=../gadget-files/gadget4_development/examples/streaming-ic/stream
  $STREAM/bin/python compare_camb_dumps.py
"""

from __future__ import annotations

import glob
import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OLD_DIR = os.path.join(HERE, "ICsCamb")
NEW_DIR = os.path.join(HERE, "ICsCambLatest")
PLOT_DIR = os.path.join(HERE, "camb_compare_plots")

PREFIX = "camb_massless_z"

# Column names of the transfer file (CAMB 1.6.x ordering; the old Feb15
# files share the same 13-column layout).
TRANSFER_COLS = [
    "k/h", "CDM", "baryon", "photon", "nu", "mass_nu", "total",
    "no_nu", "total_de", "Weyl", "v_CDM", "v_b", "v_b-v_c",
]
# Transfer columns we report on (skip identically-zero mass_nu for massless run).
TRANSFER_REPORT = ["CDM", "baryon", "total", "no_nu", "v_CDM", "v_b"]


def load_table(path: str) -> np.ndarray:
    """Load a whitespace CAMB dump, ignoring '#' header/comment lines."""
    return np.loadtxt(path, comments="#")


def matched_redshifts(kind: str) -> list[str]:
    """Return sorted list of redshift tokens present in both dirs for `kind`
    in {"power", "transfer"}."""
    suffix = f"_{kind}_k.dat"

    def tokens(d):
        out = {}
        for p in glob.glob(os.path.join(d, f"{PREFIX}*{suffix}")):
            m = re.search(rf"{PREFIX}([0-9.]+){suffix}$", os.path.basename(p))
            if m:
                out[m.group(1)] = p
        return out

    old, new = tokens(OLD_DIR), tokens(NEW_DIR)
    common = sorted(set(old) & set(new), key=float, reverse=True)
    return [(z, old[z], new[z]) for z in common]


def interp_loglog(k_ref: np.ndarray, k_src: np.ndarray, y_src: np.ndarray) -> np.ndarray:
    """Interpolate y_src(k_src) onto k_ref. Log-log where strictly positive,
    otherwise fall back to lin-log (handles columns that change sign, e.g. Weyl)."""
    order = np.argsort(k_src)
    k_src, y_src = k_src[order], y_src[order]
    if np.all(y_src > 0):
        ly = np.interp(np.log(k_ref), np.log(k_src), np.log(y_src))
        return np.exp(ly)
    return np.interp(np.log(k_ref), np.log(k_src), y_src)


def rel_stats(old: np.ndarray, new_on_old: np.ndarray):
    """Relative-difference statistics on the overlapping k range."""
    denom = np.where(old != 0.0, np.abs(old), np.nan)
    rel = np.abs(new_on_old - old) / denom
    rel = rel[np.isfinite(rel)]
    if rel.size == 0:
        return dict(maxrel=np.nan, medrel=np.nan, rmsrel=np.nan)
    return dict(
        maxrel=float(np.max(rel)),
        medrel=float(np.median(rel)),
        rmsrel=float(np.sqrt(np.mean(rel ** 2))),
    )


def common_krange(k_old: np.ndarray, k_new: np.ndarray):
    lo = max(k_old.min(), k_new.min())
    hi = min(k_old.max(), k_new.max())
    return lo, hi


def compare_power(make_plots: bool):
    print("\n" + "=" * 78)
    print("MATTER POWER SPECTRUM  P(k)   [rel = |new-old|/|old|]")
    print("=" * 78)
    print(f"{'z':>12} {'Npts':>6} {'max rel':>12} {'median rel':>12} {'rms rel':>12}")
    rows = matched_redshifts("power")
    worst = 0.0
    for z, op, npth in rows:
        o = load_table(op)
        n = load_table(npth)
        ko, po = o[:, 0], o[:, 1]
        kn, pn = n[:, 0], n[:, 1]
        lo, hi = common_krange(ko, kn)
        mask = (ko >= lo) & (ko <= hi)
        pn_on_o = interp_loglog(ko[mask], kn, pn)
        s = rel_stats(po[mask], pn_on_o)
        worst = max(worst, s["maxrel"])
        print(f"{z:>12} {mask.sum():>6} {s['maxrel']:>12.3e} "
              f"{s['medrel']:>12.3e} {s['rmsrel']:>12.3e}")
        if make_plots:
            _plot_power(z, ko[mask], po[mask], pn_on_o)
    print(f"\nWorst-case power max-rel over all z: {worst:.3e}")
    return worst


def compare_transfer(make_plots: bool):
    print("\n" + "=" * 78)
    print("TRANSFER FUNCTIONS   [rel = |new-old|/|old|, max over k]")
    print("=" * 78)
    hdr = f"{'z':>12} " + " ".join(f"{c:>11}" for c in TRANSFER_REPORT)
    print(hdr)
    rows = matched_redshifts("transfer")
    worst = 0.0
    for z, op, npth in rows:
        o = load_table(op)
        n = load_table(npth)
        ko, kn = o[:, 0], n[:, 0]
        lo, hi = common_krange(ko, kn)
        mask = (ko >= lo) & (ko <= hi)
        line = f"{z:>12} "
        col_stats = {}
        for cname in TRANSFER_REPORT:
            ci = TRANSFER_COLS.index(cname)
            new_on_o = interp_loglog(ko[mask], kn, n[:, ci])
            s = rel_stats(o[mask, ci], new_on_o)
            col_stats[cname] = s
            worst = max(worst, s["maxrel"])
            line += f"{s['maxrel']:>11.2e} "
        print(line)
        if make_plots:
            _plot_transfer(z, ko[mask], o[mask, TRANSFER_COLS.index("total")],
                           interp_loglog(ko[mask], kn, n[:, TRANSFER_COLS.index("total")]))
    print(f"\nWorst-case transfer max-rel over all z/cols: {worst:.3e}")
    return worst


def _ensure_plotdir():
    os.makedirs(PLOT_DIR, exist_ok=True)


def _plot_power(z, k, p_old, p_new):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    _ensure_plotdir()
    fig, (a, b) = plt.subplots(2, 1, figsize=(7, 6), sharex=True,
                               gridspec_kw=dict(height_ratios=[3, 1]))
    a.loglog(k, p_old, label="old (ICsCamb)", lw=1)
    a.loglog(k, p_new, "--", label="new (ICsCambLatest)", lw=1)
    a.set_ylabel(r"$P(k)$"); a.legend(); a.set_title(f"P(k)  z={z}")
    b.semilogx(k, (p_new - p_old) / p_old)
    b.set_ylabel("rel.diff"); b.set_xlabel(r"$k/h$ [h/Mpc]")
    b.axhline(0, color="k", lw=0.5)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOT_DIR, f"power_z{z}.png"), dpi=110)
    plt.close(fig)


def _plot_transfer(z, k, t_old, t_new):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    _ensure_plotdir()
    fig, (a, b) = plt.subplots(2, 1, figsize=(7, 6), sharex=True,
                               gridspec_kw=dict(height_ratios=[3, 1]))
    a.loglog(k, t_old, label="old (ICsCamb)", lw=1)
    a.loglog(k, t_new, "--", label="new (ICsCambLatest)", lw=1)
    a.set_ylabel("T_total(k)"); a.legend(); a.set_title(f"transfer (total)  z={z}")
    b.semilogx(k, (t_new - t_old) / t_old)
    b.set_ylabel("rel.diff"); b.set_xlabel(r"$k/h$ [h/Mpc]")
    b.axhline(0, color="k", lw=0.5)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOT_DIR, f"transfer_total_z{z}.png"), dpi=110)
    plt.close(fig)


def main():
    import argparse
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-plots", action="store_true",
                    help="skip writing PNG comparison plots")
    args = ap.parse_args()
    make_plots = not args.no_plots

    print(f"OLD dir: {OLD_DIR}")
    print(f"NEW dir: {NEW_DIR}")
    wp = compare_power(make_plots)
    wt = compare_transfer(make_plots)
    if make_plots:
        print(f"\nPlots written to: {PLOT_DIR}")
    print("\nSUMMARY")
    print(f"  worst power    max-rel: {wp:.3e}")
    print(f"  worst transfer max-rel: {wt:.3e}")


if __name__ == "__main__":
    main()
