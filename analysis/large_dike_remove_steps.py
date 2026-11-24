"""Remove the phone's calibration steps from Bz in the large-dike runs.

In the large-dike data the magnetometer re-calibrates while recording, which
shows up as sudden steps (every ~0.41 s or a multiple of it, with no gap in
the recording). These are not real field changes.

Only Bz is used. stitch() walks through each run and, at every sample where
the Bz step is both larger than `thr` µT and much larger than the recent
sample-to-sample noise (10x the median of the previous `k` steps, plus 5 µT),
it shifts that sample and everything after it so Bz continues along the slope
of the previous `k` samples. A recalibration that moves Bz by less than that
is left in (a few µT at most).

The corrected Bz keeps each run's shape, not its absolute level: the level
before the first recalibration is itself off (-171 to +305 µT across runs).

The original run files in named_data/ are only read, never changed. Two
figures, no smoothing, in corrections/large-dike/ (kept apart from the data):
  - corrections/large-dike/large-dike_bz_steps_removed.png: all 60 runs, Bz raw on the left
    and with steps removed on the right, coloured by position.
  - corrections/large-dike/large-dike_bz_steps_removed_grid.png: one panel per run
    (positions down, runs 1-3 across), corrected Bz on its own scale, with
    the removed steps marked along the bottom.

Usage (from the repo root):
    python analysis/large_dike_remove_steps.py
"""
import re

import matplotlib.pyplot as plt
import numpy as np

from plot_btotal import REPO, load

RUN_DIR = REPO / "named_data" / "large-dike" / "1_positions-01-to-20"  # original data, read only
OUT_DIR = REPO / "corrections" / "large-dike"


def stitch(d, thr=20, k=5):
    """Return (corrected Bz array, list of jump times in s)."""
    z = d["Bz"].to_numpy(dtype=float).copy()
    t = d["time"].to_numpy(dtype=float)
    jumps = []
    for i in range(k + 1, len(z)):
        step = abs(z[i] - z[i - 1])
        prev = np.median(np.abs(np.diff(z[i - k - 1:i])))
        if step > thr and step > 10 * prev + 5:
            slope = (z[i - 1] - z[i - k - 1]) / (t[i - 1] - t[i - k - 1])
            pred = z[i - 1] + slope * (t[i] - t[i - 1])
            z[i:] += pred - z[i]
            jumps.append(t[i])
    return z, jumps


def main():
    runs = []
    for f in sorted(RUN_DIR.glob("*.csv")):
        pos, run = map(int, re.search(r"position-(\d+)-run-(\d)", f.name).groups())
        d = load(f)
        z, jumps = stitch(d)
        t = d["time"].to_numpy()
        x = d["distance_cm"].to_numpy()
        runs.append(dict(pos=pos, run=run, x=x, raw=d["Bz"].to_numpy(), z=z,
                         jump_x=x[np.searchsorted(t, jumps)]))
        first = f"{jumps[0]:5.2f}s" if jumps else "  -  "
        print(f"pos {pos:02d} run {run}: {len(jumps):2d} steps, first {first}, "
              f"corrected min {z.min():6.0f} max {z.max():6.0f}")
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. All runs: raw and corrected.
    cmap = plt.get_cmap("turbo")
    fig, ax = plt.subplots(1, 2, figsize=(18, 7), sharex=True)
    for r in runs:
        c = cmap((r["pos"] - 1) / 19 * 0.9 + 0.05)
        ax[0].plot(r["x"], r["raw"], ".", ms=1, color=c)
        ax[1].plot(r["x"], r["z"], ".", ms=1, color=c,
                   label=f"Pos {r['pos']:02d}" if r["run"] == 1 else None)
    ax[0].set_title("Bz, raw")
    ax[1].set_title("Bz, calibration steps removed")
    for a in ax:
        a.set_xlabel("Distance along profile (cm)")
        a.set_ylabel("Bz (µT)")
        a.grid(alpha=0.3)
        a.set_xlim(0, 90)
    ax[1].legend(fontsize=8, markerscale=10, ncols=2, loc="upper right")
    fig.suptitle(f"Large dike: positions 1-20, runs 1-3 ({len(runs)} runs), "
                 "colour = position", fontsize=14)
    out = OUT_DIR / "large-dike_bz_steps_removed.png"
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print(f"Saved {out.relative_to(REPO)}")

    # 2. One panel per run.
    positions = sorted({r["pos"] for r in runs})
    cols = sorted({r["run"] for r in runs})
    fig, axes = plt.subplots(len(positions), len(cols), figsize=(15, 2.1 * len(positions)),
                             squeeze=False, layout="constrained")
    for r in runs:
        ax = axes[positions.index(r["pos"]), cols.index(r["run"])]
        ax.plot(r["x"], r["z"], color="tab:blue", lw=0.6)
        lo, hi = ax.get_ylim()
        ax.plot(r["jump_x"], np.full(len(r["jump_x"]), lo), "|", color="tab:red", ms=6,
                clip_on=False)
        ax.set_ylim(lo, hi)
        ax.set_title(f"P{r['pos']:02d} run {r['run']}: {len(r['jump_x'])} steps removed",
                     fontsize=8.5)
        ax.tick_params(labelsize=7)
        ax.grid(alpha=0.3)
    for ax in axes[-1]:
        ax.set_xlabel("Distance along profile (cm)", fontsize=9)
    for ax in axes[:, 0]:
        ax.set_ylabel("Bz (µT)", fontsize=9)
    fig.suptitle(f"Large dike, all {len(runs)} runs: Bz with calibration steps removed "
                 "(each panel on its own scale; red ticks = removed steps)", fontsize=13)
    out = OUT_DIR / "large-dike_bz_steps_removed_grid.png"
    fig.savefig(out, dpi=110)
    print(f"Saved {out.relative_to(REPO)}")


if __name__ == "__main__":
    main()
