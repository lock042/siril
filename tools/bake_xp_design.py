"""Bake the Gaia DR4 BP/RP external-calibration design matrices, merge weights
and input-correction tables at Siril's 343-pt 2 nm grid into a single C
source file: src/io/healpix/gaia_xp_design.c

DR4 uses 51 BP bases and 55 RP bases (B-splines, not DR3's 55/55 Hermite
functions), so the design matrices are not interchangeable with DR3 ones.

By default the design matrices and merge weights are taken verbatim from
GaiaXPy's own precomputed DR4 XpFilter (Siril's grid is every other sample of
GaiaXPy's 1 nm DR4 default grid), so they are bit-identical to what GaiaXPy's
default calibrate() uses. The independent reproduction in numpy_repro.py is
computed alongside as a cross-check, and the bake aborts if the two disagree
beyond XPFILTER_TOL. --source repro bakes the reproduction instead.

Re-run only when GaiaXPy's DR4 calibration configuration changes. Output is
deterministic: diff against the previous version to verify.

Usage:
    python3 tools/bake_xp_design.py [--out PATH] [--config-path GAIAXPY_CONFIG]

GAIAXPY_CONFIG is GaiaXPy's src/gaiaxpy/config directory (a GaiaXPy release
with DR4 support, i.e. containing calibrator_config/dr4/).
"""
import argparse
import hashlib
import os
import sys
import textwrap
import numpy as np
from os.path import join, dirname

# Reuse the validated reproduction (sibling module in tools/).
sys.path.insert(0, dirname(__file__))
from numpy_repro import (
    CONFIG_PATH as DEFAULT_CONFIG, SAMPLING, DR4_FILES, load_dr4_design,
    load_dr4_input_correction,
)

DEFAULT_OUT = "src/io/healpix/gaia_xp_design.c"

# Must match GAIA_XP_{BP,RP}_NBASES in src/io/healpix/gaia_xp_design.h and
# XPCTS_{BP,RP}_NBASES in src/io/healpix/xp_continuous.h.
BP_NBASES = 51
RP_NBASES = 55
XPSAMPLED_LEN = 343
# Max tolerated relative deviation from GaiaXPy's precomputed matrices.
XPFILTER_TOL = 1e-9


def file_sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()[:16]


def fmt_double_array(name, arr, ncols=4):
    """Emit a C 'const double name[] = { ... };' with the array values."""
    a = np.asarray(arr, dtype=np.float64).ravel()
    out = [f"const double {name}[{a.size}] = {{"]
    for i in range(0, a.size, ncols):
        chunk = a[i:i + ncols]
        out.append("    " + ", ".join(f"{v:.17e}" for v in chunk) + ",")
    out.append("};\n")
    return "\n".join(out)


def load_xpfilter(path):
    """GaiaXPy's precomputed DR4 matrices at Siril's grid, as
    (bp_design, rp_design, bp_merge, rp_merge). GaiaXPy stores its default-grid
    (336..1020 nm, 1 nm) bases samples-major."""
    with np.load(path, allow_pickle=False) as z:
        grid = z["config/XpMerge/sampleMeanWavelengths"]
        sel = np.searchsorted(grid, SAMPLING)
        if not np.array_equal(grid[sel], SAMPLING):
            sys.exit("XpFilter grid does not contain Siril's 2 nm grid")
        n = grid.size
        ref = {
            "bp_design": z["config/XpSampling/bpSampledBases"].reshape(n, BP_NBASES)[sel].T,
            "rp_design": z["config/XpSampling/rpSampledBases"].reshape(n, RP_NBASES)[sel].T,
            "bp_merge": z["config/XpMerge/bpWeights"][sel],
            "rp_merge": z["config/XpMerge/rpWeights"][sel],
        }
    # Contiguous copies so the baked row-major layout is basis-major.
    return tuple(np.ascontiguousarray(ref[k]) for k in ("bp_design", "rp_design", "bp_merge", "rp_merge"))


def cross_check(ref_tuple, ours_tuple):
    names = ("bp_design", "rp_design", "bp_merge", "rp_merge")
    for k, r, o in zip(names, ref_tuple, ours_tuple):
        o = np.nan_to_num(o)
        err = np.abs(o - r).max() / np.abs(r).max()
        print(f"  {k}: max |numpy_repro - GaiaXPy XpFilter| / max|ref| = {err:.3e}")
        if err > XPFILTER_TOL:
            sys.exit(f"{k} disagrees with GaiaXPy's precomputed DR4 matrices ({err:.3e})")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--config-path", default=DEFAULT_CONFIG)
    ap.add_argument("--source", choices=("xpfilter", "repro"), default="xpfilter",
                    help="bake GaiaXPy's precomputed matrices (default) or numpy_repro's")
    args = ap.parse_args()

    cfg = args.config_path
    paths = {k: join(cfg, v) for k, v in DR4_FILES.items()}

    xpf = load_xpfilter(paths["xpfilter"])
    rep = load_dr4_design(cfg)
    print("cross-checking numpy_repro against GaiaXPy precomputed matrices:")
    cross_check(xpf, rep)
    bp_d, rp_d, bp_w, rp_w = xpf if args.source == "xpfilter" else tuple(np.nan_to_num(a) for a in rep)
    assert bp_d.shape == (BP_NBASES, XPSAMPLED_LEN), bp_d.shape
    assert rp_d.shape == (RP_NBASES, XPSAMPLED_LEN), rp_d.shape
    assert bp_w.shape == (XPSAMPLED_LEN,) and rp_w.shape == (XPSAMPLED_LEN,)

    corr = load_dr4_input_correction(paths["corr"])
    bp_min, bp_max, bp_corr = corr["bp"]
    rp_min, rp_max, rp_corr = corr["rp"]
    assert bp_corr.shape[1] == BP_NBASES, bp_corr.shape
    assert rp_corr.shape[1] == RP_NBASES, rp_corr.shape
    for lo, hi in ((bp_min, bp_max), (rp_min, rp_max)):
        # Contiguous, ascending bins: the C runtime relies on this.
        assert np.all(lo < hi) and np.array_equal(lo[1:], hi[:-1])

    shas = {k: file_sha(p) for k, p in paths.items()}
    sha_lines = "\n".join(f" *   {k:<9}: {v}  ({DR4_FILES[k]})" for k, v in shas.items())

    header = textwrap.dedent("""\
    /*
     * gaia_xp_design.c — GENERATED by tools/bake_xp_design.py — do not edit by hand.
     *
     * Gaia DR4 external calibration on Siril's xp_sampled grid (336..1020 nm,
     * step 2 nm, {n} samples):
     *   - BP design matrix D[{nbp}][{n}] and RP design matrix D[{nrp}][{n}]
     *     (flattened row-major: index = basis_index * {n} + sample_index);
     *   - BP/RP merge weights;
     *   - the C5PPV-204 input-correction tables (an additive per-band correction
     *     vector, selected by the source's first coefficient).
     *
     * Source: GaiaXPy DR4 "basic" calibration configuration (BP v461z-q15,
     * RP v198u-q18, bases DIOPS-1620). Design matrices and merge weights: {src}.
     * Re-run the baker if those change.
     *
     * Source-file SHA256 prefixes (regen check):
    """).format(n=XPSAMPLED_LEN, nbp=BP_NBASES, nrp=RP_NBASES,
               src=("GaiaXPy's precomputed XpFilter, every other 1 nm sample (bit-identical "
                    "to GaiaXPy's default calibrate())") if args.source == "xpfilter"
               else "tools/numpy_repro.py independent reproduction") + sha_lines + "\n" + textwrap.dedent("""\
     *
     * Samples where a band's merge weight is zero are baked as 0.0 so the
     * runtime needs no edge handling.
     */

    #include "io/healpix/gaia_xp_design.h"

    """)

    body = "\n".join([
        fmt_double_array("gaia_xp_bp_design", bp_d),
        fmt_double_array("gaia_xp_rp_design", rp_d),
        fmt_double_array("gaia_xp_bp_merge", bp_w),
        fmt_double_array("gaia_xp_rp_merge", rp_w),
        fmt_double_array("gaia_xp_bp_corr_mag_min", bp_min),
        fmt_double_array("gaia_xp_bp_corr_mag_max", bp_max),
        fmt_double_array("gaia_xp_bp_corr", bp_corr),
        fmt_double_array("gaia_xp_rp_corr_mag_min", rp_min),
        fmt_double_array("gaia_xp_rp_corr_mag_max", rp_max),
        fmt_double_array("gaia_xp_rp_corr", rp_corr),
    ])

    text = header + body

    os.makedirs(dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w") as f:
        f.write(text)

    print(f"wrote {args.out}: {len(text.encode('utf-8')) / 1024:.1f} KB source")
    print(f"BP correction bins: {len(bp_min)}, RP correction bins: {len(rp_min)}")
    print("source SHA prefixes:")
    for k, v in shas.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
