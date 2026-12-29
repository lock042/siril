"""
Independent numpy reproduction of GaiaXPy's external-calibration flux path,
built from first principles (Hermite recurrence, dispersion spline, inverse-
bases & transformation matrices, response-based normalisation, BP/RP linear
merge). Validated bit-faithfully against GaiaXPy's calibrate() output to
machine precision (~1e-13 max relative error), and used as both:

  - the reference implementation that tools/bake_xp_design.py invokes to
    generate src/io/healpix/gaia_xp_design.c, and
  - the truth source that tools/xpcts_validate/diff_against_numpy.py compares
    Siril's C++ runtime against.

The Hermite path (load_bases, build_design_matrix, merge_weights, main())
is the Gaia DR3 model; the "Gaia DR4" section implements the DR4 B-spline
model (51 BP / 55 RP bases) that the Siril runtime now uses.

Re-run the bake/diff scripts after editing this file. Path defaults below
assume a sibling GaiaXPy checkout; override via env vars or function args.
"""
import os
import csv
import numpy as np
from scipy import interpolate
from os.path import join

# Constants (mirror gaiaxpy.core.nature, gaiaxpy.core.satellite)
C = 2.99792458e8
PLANCK = 6.62607004e-34
TELESCOPE_PUPIL_AREA = 0.7278
HC_NM = 1.0e9 * C * PLANCK
BP_WL_LOW, BP_WL_HIGH = 330.0, 643.0
RP_WL_LOW, RP_WL_HIGH = 635.0, 1020.0

CONFIG_PATH = os.environ.get("GAIAXPY_CONFIG", "../GaiaXPy/src/gaiaxpy/config")
FIXTURE = os.environ.get("GAIAXPY_FIXTURE",
                         "../GaiaXPy/tests/files/xp_continuous/XP_CONTINUOUS_RAW.csv")
SAMPLING = np.arange(336.0, 1021.0, 2.0)
assert len(SAMPLING) == 343


# ---------- Hermite functions (orthonormal "physicist's" form) -------------
SQRT_4_PI = np.pi ** -0.25  # = 1/pi^(1/4)


def hermite_function_vec(n_max, x):
    """Return shape (n_max, len(x)) with rows psi_0..psi_{n_max-1} evaluated at x.

    Uses the stable two-term recurrence from GaiaXPy's _hermite_function:
        psi_0 = pi^(-1/4) * exp(-x^2/2)
        psi_1 = pi^(-1/4) * sqrt(2) * x * exp(-x^2/2)
        psi_n = sqrt(2/n) * x * psi_{n-1} - sqrt((n-1)/n) * psi_{n-2}
    """
    x = np.asarray(x, dtype=np.float64)
    out = np.empty((n_max, x.size), dtype=np.float64)
    out[0] = SQRT_4_PI * np.exp(-0.5 * x * x)
    if n_max > 1:
        out[1] = SQRT_4_PI * np.sqrt(2.0) * x * np.exp(-0.5 * x * x)
    for n in range(2, n_max):
        c1 = np.sqrt(2.0 / n)
        c2 = -np.sqrt((n - 1.0) / n)
        out[n] = c1 * x * out[n - 1] + c2 * out[n - 2]
    return out


# ---------- External instrument model loaders ------------------------------
def load_dispersion(path):
    arr = np.genfromtxt(path, delimiter=",")
    return arr[0], arr[1]  # wavelength, pseudo-wavelength


def load_response(path):
    arr = np.genfromtxt(path, delimiter=",")
    return arr[0], arr[1]


def parse_paren_array(s):
    """Parse '(a, b, ...)' or '[a, b, ...]'. Empty / missing -> empty array."""
    if not isinstance(s, str):
        return np.zeros(0, dtype=np.float64)   # NaN cell: band missing
    s = s.strip()
    if s[:1] in "([" and s[-1:] in ")]":
        s = s[1:-1]
    if not s.strip():
        return np.zeros(0, dtype=np.float64)
    return np.array([float(v) for v in s.split(",")], dtype=np.float64)


# Siril xp_continuous record layout (Gaia DR4): must match SourceEntryXPcts in
# src/io/healpix/xp_continuous.h.
XPCTS_BP_NBASES = 51
XPCTS_RP_NBASES = 55
XPCTS_RECORD_SIZE = 4 + 4 + 2 + 2 + 2 + 1 + 1 + 4 * XPCTS_BP_NBASES + 4 * XPCTS_RP_NBASES
assert XPCTS_RECORD_SIZE == 440


def xpcts_band_coefficients(coeff, n, band):
    """Coefficients for one band as stored in a SourceEntryXPcts record.

    A missing band (no coefficients) is stored as all zeros, which the Siril
    runtime treats as 'no data'. Any other length is an error: silently
    padding or truncating would put the coefficients in the wrong basis.
    """
    coeff = np.asarray(coeff, dtype=np.float64).ravel()
    if coeff.size == 0 or np.all(np.isnan(coeff)):
        return np.zeros(n, dtype=np.float32)
    if coeff.size != n:
        raise ValueError(f"{band}: expected {n} coefficients (Gaia DR4), got {coeff.size}")
    return coeff.astype(np.float32)


def load_bases(path):
    """Parse single-row CSV with parenthesised arrays.
    Columns: nBases, pwlRangeMin, pwlRangeMax, normRangeMin, normRangeMax,
             nInverseBasesCoefficients, inverseBasesCoefficients,
             nTransformedBases, transformationMatrix
    """
    import pandas as pd  # only needed for the DR3 CSV configs
    df = pd.read_csv(path)
    row = df.iloc[0]
    n_bases = int(row["nBases"])
    n_inv = int(row["nInverseBasesCoefficients"])
    n_tr = int(row["nTransformedBases"])
    inv = parse_paren_array(row["inverseBasesCoefficients"]).reshape(n_bases, n_inv)
    tr = parse_paren_array(row["transformationMatrix"]).reshape(n_bases, n_tr)
    return {
        "nBases": n_bases,
        "nInv": n_inv,
        "nTr": n_tr,
        "pwlRangeMin": float(row["pwlRangeMin"]),
        "pwlRangeMax": float(row["pwlRangeMax"]),
        "normRangeMin": float(row["normRangeMin"]),
        "normRangeMax": float(row["normRangeMax"]),
        "inverseBases": inv,
        "transformation": tr,
    }


# ---------- Build per-band design matrix on user grid ----------------------
def build_design_matrix(sampling, bases, disp_wl, disp_pwl, resp_wl, resp_r, weights):
    """Reproduce SampledBasisFunctions.from_external_instrument_model.

    Returns design_matrix of shape (nBases, len(sampling)).
    `weights` (length len(sampling)) zeroes out the Hermite evaluation where 0.
    """
    sampling = np.asarray(sampling, dtype=np.float64)
    weights = np.asarray(weights, dtype=np.float64)

    # 1. Linear rescale of pwl into the normalised Hermite domain.
    scale = ((bases["normRangeMax"] - bases["normRangeMin"]) /
             (bases["pwlRangeMax"] - bases["pwlRangeMin"]))
    offset = bases["normRangeMin"] - bases["pwlRangeMin"] * scale

    # 2. wl -> pwl via the dispersion spline (scipy splrep, default cubic).
    tck_disp = interpolate.splrep(disp_wl, disp_pwl, s=0)
    sampling_pwl = interpolate.splev(sampling, tck_disp, der=0)
    rescaled_pwl = sampling_pwl * scale + offset

    # 3. Hermite functions psi_0..psi_{nInv-1} at every rescaled position.
    H = hermite_function_vec(bases["nInv"], rescaled_pwl)  # (nInv, n_samples)
    H = H * (weights > 0)  # GaiaXPy zeroes contributions where weight==0

    # 4. design_matrix = transformation @ inverseBases @ H, shape (nBases, n_samples).
    interim = bases["inverseBases"] @ H                         # (nBases, n_samples)
    transformed = bases["transformation"] @ interim             # (nBases, n_samples)

    # 5. Response-based normalisation per output wavelength.
    tck_resp = interpolate.splrep(resp_wl, resp_r, s=0)
    r = interpolate.splev(sampling, tck_resp, der=0)
    norm = np.where(r > 0, HC_NM / (TELESCOPE_PUPIL_AREA * r * sampling), 0.0)
    design = transformed * norm  # broadcasts norm over rows

    return design


def merge_weights(sampling):
    """Reproduce calibrator.__create_merge for both bands."""
    s = np.asarray(sampling, dtype=np.float64)
    bp = np.where(s < RP_WL_LOW, 1.0,
         np.where(s > BP_WL_HIGH, 0.0,
                  1.0 - (s - RP_WL_LOW) / (BP_WL_HIGH - RP_WL_LOW)))
    rp = np.where(s < RP_WL_LOW, 0.0,
         np.where(s > BP_WL_HIGH, 1.0,
                  (s - RP_WL_LOW) / (BP_WL_HIGH - RP_WL_LOW)))
    return bp, rp


# ---------- Gaia DR4 ----------------------------------------------------------
# DR4 changes the external-calibration model completely (Montegriffo et al.
# 2026; GaiaXPy >= 3.x, sampled_basis_functions.get_bspline_design_matrix):
#   - the bases are cubic B-splines in pseudo-wavelength (no Hermite functions,
#     no pwl -> normalised-range rescale), defined by knots / order /
#     transformationMatrix in the shared DR4 "fluxCal" bases file;
#   - BP has 51 bases, RP has 55 (DR3 had 55 for both);
#   - dispersion and response are natural cubic splines on the response grid;
#   - the normalisation is HC / (lambda * R(lambda)), with no pupil area;
#   - the BP/RP merge crossover is 634..642 nm (DR3: 635..643 nm);
#   - coefficients get an additive, first-coefficient-binned input correction
#     (C5PPV-204) before calibration.
# Config files are the GaiaXPy NPZ files; paths are relative to its config dir.
DR4_BP_WL_HIGH, DR4_RP_WL_LOW = 642.0, 634.0
# GaiaXPy moved to the exact (CODATA 2018 / SI 2019) Planck constant along
# with DR4 support; the DR4 precomputed XpFilter matrices use it.
PLANCK_DR4 = 6.62607015e-34
HC_NM_DR4 = 1.0e9 * C * PLANCK_DR4
DR4_FILES = {
    "bp_bases": "calibrator_config/dr4/basic/bp_dr4_v461z-q15_bases.npz",
    "bp_disp":  "calibrator_config/dr4/basic/bp_dr4_v461z-q15_dispersion.npz",
    "bp_resp":  "calibrator_config/dr4/basic/bp_dr4_v461z-q15_response.npz",
    "rp_bases": "calibrator_config/dr4/basic/rp_dr4_v198u-q18_bases.npz",
    "rp_disp":  "calibrator_config/dr4/basic/rp_dr4_v198u-q18_dispersion.npz",
    "rp_resp":  "calibrator_config/dr4/basic/rp_dr4_v198u-q18_response.npz",
    "spline":   "fluxCal_DIOPS-1620_BS_opt_800K_NoErrorCorrection.npz",
    "xpfilter": "xp_filter/dr4/XpFilter_v461z-q15_v198u-q18.npz",
    "corr":     "input_correction/C5PPV-204_corrections.csv",
}


def load_table_npz(path):
    """Dispersion / response NPZ: data[0] = wavelength, data[1] = values."""
    with np.load(path, allow_pickle=False) as z:
        d = z["data"]
        return d[0].copy(), d[1].copy()


def load_bases_npz(path):
    with np.load(path, allow_pickle=False) as z:
        n = int(z["nBases"])
        n_inv = int(z["nInverseBasesCoefficients"])
        return {
            "nBases": n,
            "inverseBases": z["inverseBasesCoefficients"].reshape(n, n_inv).copy(),
        }


def load_spline_config(path, band):
    """B-spline basis definition for 'bp' or 'rp' from the DR4 fluxCal NPZ."""
    pre = f"basisDefinition/spline/{band}Config/"
    with np.load(path, allow_pickle=False) as z:
        knots = z[pre + "knots"].copy()
        order = int(z[pre + "order"])
        n = int(z[pre + "transformedSetDimension"])
        tr = z[pre + "transformationMatrix"].reshape(n, n).copy()
    assert len(knots) - order == n, (band, len(knots), order, n)
    return {"knots": knots, "order": order, "nBases": n, "transformation": tr}


def build_design_matrix_dr4(sampling, spline_cfg, bases, disp_pwl, resp_wl, resp_r, weights):
    """Reproduce GaiaXPy's get_bspline_design_matrix (DR4).

    Returns design matrix of shape (nBases, len(sampling)); columns where
    weights == 0 are zero.
    """
    from scipy.interpolate import BSpline, CubicSpline
    sampling = np.asarray(sampling, dtype=np.float64)
    knots, order, n = spline_cfg["knots"], spline_cfg["order"], spline_cfg["nBases"]
    bspline = BSpline(knots, np.eye(len(knots) - order), order - 1, extrapolate=True)
    # GaiaXPy uses the response wavelength grid as abscissa for both splines
    # (the two NPZ tables share the same grid).
    wl_to_pwl = CubicSpline(resp_wl, disp_pwl, bc_type="natural")
    resp = CubicSpline(resp_wl, resp_r, bc_type="natural")
    inv, tr = bases["inverseBases"], spline_cfg["transformation"]
    assert inv.shape == (n, n), inv.shape

    m = np.zeros((n, sampling.size), dtype=np.float64)
    for i in np.flatnonzero(np.asarray(weights) > 0.0):
        wl = sampling[i]
        v = float(resp(wl))
        v_norm = 1.0 / v if abs(v) > np.finfo(float).tiny else 0.0
        m[:, i] = inv @ (tr @ bspline(float(wl_to_pwl(wl)))) * (v_norm * HC_NM_DR4 / wl)
    return m


def merge_weights_dr4(sampling):
    """Reproduce calibrator._create_merge with the DR4 wavelength limits."""
    s = np.asarray(sampling, dtype=np.float64)
    frac = (s - DR4_RP_WL_LOW) / (DR4_BP_WL_HIGH - DR4_RP_WL_LOW)
    bp = np.where(s < DR4_RP_WL_LOW, 1.0, np.where(s > DR4_BP_WL_HIGH, 0.0, 1.0 - frac))
    rp = np.where(s < DR4_RP_WL_LOW, 0.0, np.where(s > DR4_BP_WL_HIGH, 1.0, frac))
    return bp, rp


def load_dr4_design(config_path=None, sampling=SAMPLING):
    """Return (bp_design, rp_design, bp_merge, rp_merge) for DR4 on `sampling`."""
    cfg = config_path or CONFIG_PATH
    p = {k: join(cfg, v) for k, v in DR4_FILES.items()}
    bp_w, rp_w = merge_weights_dr4(sampling)
    out = []
    for band, w in (("bp", bp_w), ("rp", rp_w)):
        _, pwl = load_table_npz(p[f"{band}_disp"])
        rwl, r = load_table_npz(p[f"{band}_resp"])
        out.append(build_design_matrix_dr4(sampling, load_spline_config(p["spline"], band),
                                           load_bases_npz(p[f"{band}_bases"]), pwl, rwl, r, w))
    return out[0], out[1], bp_w, rp_w


def load_dr4_input_correction(path):
    """Parse C5PPV-204: returns {band: (mag_min[nbins], mag_max[nbins], corr[nbins, nBases])},
    bins sorted by mag_min. The bin is selected with the source's first
    (uncorrected) coefficient, clipped to the table's outer limits, and the
    correction vector is *added* to the coefficients."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    out = {}
    for band in ("bp", "rp"):
        g = sorted((r for r in rows if r["xp"].strip() == band), key=lambda r: float(r["mag_min"]))
        out[band] = (np.array([float(r["mag_min"]) for r in g]),
                     np.array([float(r["mag_max"]) for r in g]),
                     np.stack([parse_paren_array(r["corr"]) for r in g]))
    return out


def apply_dr4_input_correction(coeff, table):
    """Mirror gaiaxpy.input_reader.input_correction.correct_coefficients for one
    band (first matching bin; bins share their boundary values)."""
    mag_min, mag_max, corr = table
    x = np.clip(coeff[0], mag_min[0], mag_max[-1])
    idx = int(np.flatnonzero((mag_min <= x) & (x <= mag_max))[0])
    return coeff + corr[idx]


# ---------- Fixture loader (parses the GaiaXPy CSV format) -----------------
def load_fixture_coefficients(path):
    import pandas as pd
    df = pd.read_csv(path)
    out = []
    for _, row in df.iterrows():
        bp_c = parse_paren_array(row["bp_coefficients"])
        rp_c = parse_paren_array(row["rp_coefficients"])
        out.append({
            "source_id": int(row["source_id"]),
            "bp": bp_c,
            "rp": rp_c,
            "bp_n_relevant": int(row["bp_n_relevant_bases"]),
            "rp_n_relevant": int(row["rp_n_relevant_bases"]),
        })
    return out


# ---------- Driver ---------------------------------------------------------
def main():
    bp_bases = load_bases(join(CONFIG_PATH, "bpC03_v375wi_bases.csv"))
    rp_bases = load_bases(join(CONFIG_PATH, "rpC03_v142r_bases.csv"))
    bp_disp = load_dispersion(join(CONFIG_PATH, "bpC03_v375wi_dispersion.csv"))
    rp_disp = load_dispersion(join(CONFIG_PATH, "rpC03_v142r_dispersion.csv"))
    bp_resp = load_response(join(CONFIG_PATH, "bpC03_v375wi_response.csv"))
    rp_resp = load_response(join(CONFIG_PATH, "rpC03_v142r_response.csv"))

    bp_w, rp_w = merge_weights(SAMPLING)

    bp_design = build_design_matrix(SAMPLING, bp_bases, *bp_disp, *bp_resp, bp_w)
    rp_design = build_design_matrix(SAMPLING, rp_bases, *rp_disp, *rp_resp, rp_w)

    sources = load_fixture_coefficients(FIXTURE)
    flux_test = np.zeros((len(sources), SAMPLING.size), dtype=np.float64)
    for i, s in enumerate(sources):
        bp_flux = s["bp"] @ bp_design
        rp_flux = s["rp"] @ rp_design
        flux_test[i] = bp_flux * bp_w + rp_flux * rp_w

    # Compare to reference.
    ref = np.load("/workspace/xpcts_work/gaiaxpy_reference.npz")
    flux_ref = ref["flux_full"]
    pos_ref = ref["pos"]
    assert np.array_equal(pos_ref, SAMPLING), "Reference grid mismatch"

    print(f"sources: {[s['source_id'] for s in sources]}")
    print(f"reference shape: {flux_ref.shape}, test shape: {flux_test.shape}")
    diff = flux_test - flux_ref
    rel = np.where(flux_ref != 0, diff / flux_ref, np.nan)
    abs_rel = np.abs(rel)
    print(f"\nPer-source results (full reconstruction, no truncation):")
    for i, s in enumerate(sources):
        finite = np.isfinite(abs_rel[i])
        print(f"  source {s['source_id']}:"
              f"  max |rel err| = {np.nanmax(abs_rel[i]):.3e}"
              f"  median |rel err| = {np.nanmedian(abs_rel[i]):.3e}"
              f"  max |abs err| = {np.max(np.abs(diff[i])):.3e}"
              f"  ref range = [{flux_ref[i].min():.3e}, {flux_ref[i].max():.3e}]")
        # Report worst sample location
        if finite.any():
            wmax = np.nanargmax(np.where(finite, abs_rel[i], -np.inf))
            print(f"    worst-rel sample idx {wmax} (lambda={SAMPLING[wmax]:.1f}nm),"
                  f" ref={flux_ref[i, wmax]:.3e}, test={flux_test[i, wmax]:.3e}")

    print(f"\nOverall: max |rel err| = {np.nanmax(abs_rel):.3e},"
          f" max |abs err| = {np.max(np.abs(diff)):.3e}")
    np.savez("/workspace/xpcts_work/numpy_repro.npz",
             source_id=np.array([s["source_id"] for s in sources]),
             flux=flux_test, pos=SAMPLING)


if __name__ == "__main__":
    main()
