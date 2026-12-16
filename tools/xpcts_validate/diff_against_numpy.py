"""Compare xpcts_validate's CSV output against the numpy_repro (Gaia DR4)
reconstruction.

The reference applies the DR4 input coefficient correction (C5PPV-204) and
the DR4 design matrices computed independently by numpy_repro, so this checks
the baked tables, the record layout (51 BP + 55 RP) and the C++ runtime.

Truncation regimes (pass --truncation, or let it be inferred from the CSV
name: trunc0 / truncm1 / trunc<N>):
  0  : all bases (51 BP, 55 RP; the production default)
  -1 : honour bp/rp_n_relevant_bases
  N  : forced N for both bands (capped per band)

Reports per-source band-integrated relative error, plus the per-sample max
in the SPCC range.

usage: diff_against_numpy.py <archive.csv> <c_output.csv> [--truncation N]
                             [--config-path GAIAXPY_CONFIG]
"""
import argparse
import csv
import re
import sys
import numpy as np
from os.path import join, dirname, basename

sys.path.insert(0, join(dirname(__file__), ".."))
from numpy_repro import (SAMPLING, CONFIG_PATH, DR4_FILES, load_dr4_design,
                         load_dr4_input_correction, apply_dr4_input_correction,
                         parse_paren_array, xpcts_band_coefficients,
                         XPCTS_BP_NBASES, XPCTS_RP_NBASES)

BANDS = [("B", 430, 490), ("V", 500, 580), ("R", 600, 680), ("I", 750, 870),
         ("Ha", 655, 660), ("OIII", 499, 502), ("BPw", 380, 640), ("RPw", 640, 950),
         ("Gw", 400, 850)]


def integ(flux, lo, hi):
    m = (SAMPLING >= lo) & (SAMPLING <= hi)
    return np.trapezoid(flux[m], SAMPLING[m])


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def band_n(trunc, hint, nmax):
    if trunc == -1:
        n = hint if hint > 0 else nmax
    elif trunc <= 0:
        n = nmax
    else:
        n = trunc
    return min(n, nmax)


def reconstruct(bp32, rp32, bp_n, rp_n, design, corr):
    """Mirror xpcts_to_xpsampled(): stored float32 coefficients, correction on
    present bands, then truncation."""
    bp_d, rp_d, bp_w, rp_w = design
    flux = np.zeros(SAMPLING.size)
    for c32, n, d, w, band in ((bp32, bp_n, bp_d, bp_w, "bp"), (rp32, rp_n, rp_d, rp_w, "rp")):
        if not np.any(c32):
            continue
        c = apply_dr4_input_correction(c32.astype(np.float64), corr[band])
        c[n:] = 0.0
        flux += (c @ d) * w
    return flux


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("archive_csv")
    ap.add_argument("c_csv")
    ap.add_argument("--truncation", type=int, default=None)
    ap.add_argument("--config-path", default=CONFIG_PATH)
    args = ap.parse_args()

    trunc = args.truncation
    if trunc is None:
        m = re.search(r"trunc(m?)(\d+)", basename(args.c_csv))
        trunc = (-int(m.group(2)) if m.group(1) else int(m.group(2))) if m else 0

    design = load_dr4_design(args.config_path)
    corr = load_dr4_input_correction(join(args.config_path, DR4_FILES["corr"]))

    coeffs = {}
    for row in read_csv(args.archive_csv):
        bp = xpcts_band_coefficients(parse_paren_array(row["bp_coefficients"]), XPCTS_BP_NBASES, "bp")
        rp = xpcts_band_coefficients(parse_paren_array(row["rp_coefficients"]), XPCTS_RP_NBASES, "rp")
        hint = lambda k: int(float(row[k])) if row.get(k) not in (None, "") else 0
        coeffs[int(row["source_id"])] = (bp, rp, hint("bp_n_relevant_bases"), hint("rp_n_relevant_bases"))

    print(f"\n=== truncation={trunc} ===")
    spcc_mask = (SAMPLING >= 380) & (SAMPLING <= 950)
    persamp_max, band_max = [], []
    for row in read_csv(args.c_csv):
        sid = (int(row["source_id_hi"]) << 32) | int(row["source_id_lo"])
        if sid not in coeffs:
            continue
        bp, rp, bp_h, rp_h = coeffs[sid]
        ref = reconstruct(bp, rp, band_n(trunc, bp_h, XPCTS_BP_NBASES),
                          band_n(trunc, rp_h, XPCTS_RP_NBASES), design, corr)
        c_flux = np.array([float(row[f"f{i}"]) for i in range(SAMPLING.size)])
        m = spcc_mask & (np.abs(ref) > 0)
        if m.any():
            persamp_max.append(np.max(np.abs((c_flux - ref)[m] / ref[m])))
        ref_int = np.array([integ(ref, lo, hi) for _, lo, hi in BANDS])
        c_int = np.array([integ(c_flux, lo, hi) for _, lo, hi in BANDS])
        ok = ref_int != 0
        if ok.any():
            band_max.append(np.max(np.abs((c_int - ref_int)[ok] / ref_int[ok])))

    if not band_max:
        sys.exit("no matching sources")
    persamp_max = np.array(persamp_max)
    band_max = np.array(band_max)
    print(f"  sources compared: {len(band_max)}")
    print(f"  per-sample max |rel err|: max-over-sources = {persamp_max.max():.3e},"
          f" p99-over-sources = {np.percentile(persamp_max, 99):.3e}")
    print(f"  band-integrated:          max = {band_max.max():.3e},"
          f" p99 = {np.percentile(band_max, 99):.3e}, med = {np.median(band_max):.3e}")
    if band_max.max() < 1e-9:
        print("  PASS: C++ runtime matches numpy reference")
    else:
        print("  FAIL: C++ runtime and numpy reference disagree")
        sys.exit(1)


if __name__ == "__main__":
    main()
