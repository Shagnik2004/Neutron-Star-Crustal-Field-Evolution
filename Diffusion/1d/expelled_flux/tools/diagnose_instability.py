#!/usr/bin/env python3
"""
diagnose_instability.py

Targeted diagnostics for the late-time artifact in the expelled-flux surface
field time series (the -30 floor -> -22 spike -> -30 floor feature visible in
the sigma_reduced_100x panel).

Usage:
    cd ~/Fortran/Diffusion/1d/expelled_flux
    python3 diagnose_instability.py

Optional:
    python3 diagnose_instability.py --glob 'output/sigma_reduced_*x_gmax*.dat'
    python3 diagnose_instability.py --profiles 'output/gprofile_*.dat'
"""

import argparse
import glob
import os
import sys

import numpy as np

# ----------------------------------------------------------------------------
# Tunables
# ----------------------------------------------------------------------------
CLAMP_TOL = 1e-9          # tolerance for "equals the floor value"
RISE_TOL = 0.05           # decades; rise larger than this after decay = flag
DECAY_TRIGGER = 3.0       # only look for rises after the curve has fallen this
                          # many decades below its peak
ROUNDOFF_DECADES = 15.5   # double precision loses all meaning below peak-~16


# ----------------------------------------------------------------------------
def load(path):
    """Load a two(plus)-column .dat file, skipping header lines robustly."""
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(("#", "!")):
                continue
            parts = line.split()
            try:
                rows.append([float(p) for p in parts])
            except ValueError:
                continue  # header text
    if not rows:
        raise ValueError(f"no numeric rows in {path}")
    width = min(len(r) for r in rows)
    return np.array([r[:width] for r in rows], dtype=float)


def infer_column_meaning(y):
    """Guess whether column 2 is log10(ratio) or the raw ratio."""
    if np.nanmin(y) < -1.0:
        return "log10"
    if np.nanmin(y) >= 0.0 and np.nanmax(y) <= 1.0 + 1e-12:
        return "linear"
    return "log10"


# ----------------------------------------------------------------------------
# Test A: clamp / floor detection
# ----------------------------------------------------------------------------
def test_clamp(y):
    lo = np.nanmin(y)
    n_at_floor = int(np.sum(np.abs(y - lo) < CLAMP_TOL))
    # Round numbers like -30.0 repeated many times = hard clamp in the writer
    is_clamp = n_at_floor > 5 and abs(lo - round(lo)) < 1e-6
    # "re-emergence": the curve sits at the floor, then climbs off it again
    at_floor = np.abs(y - lo) < CLAMP_TOL
    exits = int(np.sum((~at_floor[1:]) & at_floor[:-1]))
    return {
        "floor_value": lo,
        "n_at_floor": n_at_floor,
        "is_hard_clamp": is_clamp,
        "n_floor_exits": exits,
    }


# ----------------------------------------------------------------------------
# Test B: monotonic-decay violation (the actual artifact)
# ----------------------------------------------------------------------------
def test_monotonic_decay(x, y, floor):
    """After the curve has decayed well below its peak, any sustained RISE is
    unphysical for a purely diffusive (source-free) decay phase."""
    peak = np.nanmax(y)
    ipk = int(np.nanargmax(y))
    below = np.where(y[ipk:] < peak - DECAY_TRIGGER)[0]
    if below.size == 0:
        return None
    i0 = ipk + int(below[0])

    seg_x, seg_y = x[i0:], y[i0:]
    dy = np.diff(seg_y)
    rises = np.where(dy > RISE_TOL)[0]
    if rises.size == 0:
        return {"n_events": 0}

    # group consecutive rising indices into events
    events, cur = [], [rises[0]]
    for a, b in zip(rises[:-1], rises[1:]):
        if b == a + 1:
            cur.append(b)
        else:
            events.append(cur)
            cur = [b]
    events.append(cur)

    out = []
    for ev in events:
        i, j = ev[0], ev[-1] + 1
        amp = seg_y[j] - seg_y[i]
        from_floor = abs(seg_y[i] - floor) < CLAMP_TOL
        out.append(
            {
                "logt_start": seg_x[i],
                "logt_end": seg_x[j],
                "amplitude_decades": amp,
                "n_points": j - i + 1,
                "starts_at_floor": from_floor,
            }
        )
    return {"n_events": len(out), "events": out}


# ----------------------------------------------------------------------------
# Test C: round-off danger zone
# ----------------------------------------------------------------------------
def test_roundoff(y):
    """In double precision, a quantity computed by differencing O(1) values
    carries no significant digits once it is ~16 decades below the peak."""
    peak = np.nanmax(y)
    danger = peak - ROUNDOFF_DECADES
    n = int(np.sum(y < danger))
    return {"peak": peak, "danger_below": danger, "n_points_in_danger": n}


# ----------------------------------------------------------------------------
# Test D: cross-Q ordering
# ----------------------------------------------------------------------------
def test_ordering(series):
    """Higher Q should decay no slower than lower Q. Crossings during the
    decay phase (other than the trivial Q=0 flat case) indicate the curves
    are being driven by something other than the impurity term."""
    keys = sorted(series)
    if len(keys) < 2:
        return None
    # common grid
    xs = [series[k][0] for k in keys]
    lo = max(a.min() for a in xs)
    hi = min(a.max() for a in xs)
    grid = np.linspace(lo, hi, 400)
    Y = np.array([np.interp(grid, series[k][0], series[k][1]) for k in keys])
    # restrict to decay phase
    peak = Y.max()
    mask = grid > grid[np.argmax(Y.max(axis=0) < peak - DECAY_TRIGGER)]
    bad = []
    for a in range(len(keys) - 1):
        d = Y[a][mask] - Y[a + 1][mask]  # expect >= 0 (lower Q decays slower)
        if np.any(d < -RISE_TOL):
            frac = float(np.mean(d < -RISE_TOL))
            bad.append((keys[a], keys[a + 1], frac))
    return bad


# ----------------------------------------------------------------------------
# Test E: spatial profile diagnostics (only if snapshots exist)
# ----------------------------------------------------------------------------
def test_profiles(paths):
    """Rigorous instability tests that only work on g(x,t), not on the scalar
    surface field:
      - L2 norm must be non-increasing between injections (pure diffusion)
      - Nyquist (sawtooth) mode amplitude must not grow
      - total variation normalised by sup-norm must not grow
    """
    print("\n" + "=" * 72)
    print("SPATIAL PROFILE DIAGNOSTICS")
    print("=" * 72)
    prev = None
    grew_l2 = grew_nyq = grew_tv = 0
    for p in sorted(paths):
        try:
            d = load(p)
        except Exception as e:
            print(f"  skip {p}: {e}")
            continue
        g = d[:, 1] if d.shape[1] > 1 else d[:, 0]
        n = g.size
        l2 = float(np.sqrt(np.sum(g ** 2)))
        sup = float(np.max(np.abs(g))) or 1.0
        nyq = float(abs(np.sum(g * (-1.0) ** np.arange(n))) / n / sup)
        tv = float(np.sum(np.abs(np.diff(g))) / sup)
        sign_flips = int(np.sum(np.diff(np.sign(g[g != 0])) != 0))
        if prev is not None:
            if l2 > prev[0] * (1 + 1e-10):
                grew_l2 += 1
            if nyq > prev[1] * (1 + 1e-10):
                grew_nyq += 1
            if tv > prev[2] * (1 + 1e-10):
                grew_tv += 1
        prev = (l2, nyq, tv)
        print(
            f"  {os.path.basename(p):<34s} "
            f"L2={l2:.4e}  nyquist={nyq:.4e}  TV/sup={tv:.4e}  "
            f"sign_flips={sign_flips}"
        )
    print(f"\n  L2 increased in {grew_l2} intervals  "
          f"(should be 0 between injections)")
    print(f"  Nyquist mode grew in {grew_nyq} intervals  "
          f"(nonzero => grid-scale oscillation)")
    print(f"  TV/sup grew in {grew_tv} intervals  "
          f"(nonzero => new structure being created)")


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--glob", default="output/sigma_reduced_*x_gmax*.dat")
    ap.add_argument("--profiles", default=None)
    args = ap.parse_args()

    paths = sorted(glob.glob(args.glob))
    if not paths:
        print(f"No files matched {args.glob!r}", file=sys.stderr)
        sys.exit(1)

    by_family = {}
    for p in paths:
        fam = os.path.basename(p).split("_gmax")[0]
        by_family.setdefault(fam, {})[os.path.basename(p)] = None

    print("=" * 72)
    print("SURFACE-FIELD TIME SERIES DIAGNOSTICS")
    print("=" * 72)

    for p in paths:
        d = load(p)
        x, y = d[:, 0], d[:, 1]
        kind = infer_column_meaning(y)
        if kind == "linear":
            y = np.log10(np.maximum(y, 1e-300))

        clamp = test_clamp(y)
        mono = test_monotonic_decay(x, y, clamp["floor_value"])
        ro = test_roundoff(y)

        fam = os.path.basename(p).split("_gmax")[0]
        by_family[fam][os.path.basename(p)] = (x, y)

        print(f"\n--- {os.path.basename(p)}  (column 2 read as {kind}) ---")
        print(f"  n_points = {len(x)}, log t range "
              f"[{x.min():.3f}, {x.max():.3f}]")
        print(f"  floor value            : {clamp['floor_value']:.6f}"
              f"   points at floor: {clamp['n_at_floor']}")
        if clamp["is_hard_clamp"]:
            print("  *** HARD CLAMP DETECTED — the writer is flooring the "
                  "output. Any sign information is already lost. ***")
        if clamp["n_floor_exits"] > 0:
            print(f"  *** {clamp['n_floor_exits']} FLOOR-EXIT EVENT(S): the "
                  "curve leaves the floor after reaching it. ***")

        if mono is None:
            print("  decay phase never reached; monotonicity test skipped")
        elif mono["n_events"] == 0:
            print("  monotonic decay: OK (no rises during decay phase)")
        else:
            print(f"  *** {mono['n_events']} NON-MONOTONIC RISE(S) during "
                  "decay: ***")
            for e in mono["events"]:
                verdict = ("1-2 points => round-off / output artifact"
                           if e["n_points"] <= 2
                           else "multi-point => resolved dynamical feature")
                print(f"      log t {e['logt_start']:.4f} -> "
                      f"{e['logt_end']:.4f}: +{e['amplitude_decades']:.3f} "
                      f"decades over {e['n_points']} pts"
                      f"{'  [from floor]' if e['starts_at_floor'] else ''}")
                print(f"        {verdict}")

        print(f"  round-off danger zone  : below {ro['danger_below']:.2f} "
              f"({ro['n_points_in_danger']} points) — values here are not "
              "significant in double precision")

    for fam, series in by_family.items():
        ser = {k: v for k, v in series.items() if v is not None}
        bad = test_ordering(ser)
        if bad:
            print(f"\n--- cross-Q ordering, family {fam} ---")
            for a, b, frac in bad:
                print(f"  *** {a} decays FASTER than {b} over "
                      f"{100*frac:.1f}% of the decay phase (ordering "
                      "violated) ***")
        elif bad is not None:
            print(f"\n--- cross-Q ordering, family {fam}: OK ---")

    if args.profiles:
        pp = sorted(glob.glob(args.profiles))
        if pp:
            test_profiles(pp)
        else:
            print(f"\nNo profile snapshots matched {args.profiles!r}")
    else:
        print("\n[ Spatial diagnostics skipped — rerun with "
              "--profiles 'output/gprofile_*.dat' if you have g(x,t) "
              "snapshots. These are the only rigorous instability tests. ]")


if __name__ == "__main__":
    main()
