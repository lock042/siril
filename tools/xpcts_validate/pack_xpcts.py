"""Pack an archive xp_continuous CSV (Gaia DR4) into a binary blob of
SourceEntryXPcts records that xpcts_validate.cpp can consume.

Gaia DR4 has 51 BP and 55 RP coefficients per source; any other count is
rejected. A band with no coefficients is stored as zeros (= missing). Stuffs
source_id into the ra_scaled/dec_scaled slots (upper/lower halves) purely so
the C harness can echo it back for matching.

The CSV needs source_id, bp_coefficients, rp_coefficients,
bp_n_relevant_bases and rp_n_relevant_bases columns, with arrays written as
"(a, b, ...)" or "[a, b, ...]".
"""
import argparse
import csv
import struct
import sys
from os.path import join, dirname

sys.path.insert(0, join(dirname(__file__), ".."))
from numpy_repro import (parse_paren_array, xpcts_band_coefficients,
                         XPCTS_BP_NBASES, XPCTS_RP_NBASES, XPCTS_RECORD_SIZE)

MAGIC = 0x58504354  # "XPCT"


def nrel(v):
    try:
        return min(max(int(float(v)), 0), 255)
    except (TypeError, ValueError):
        return 0


def pack_record(source_id, bp, rp, bp_nrel, rp_nrel):
    bp = xpcts_band_coefficients(bp, XPCTS_BP_NBASES, "bp")
    rp = xpcts_band_coefficients(rp, XPCTS_RP_NBASES, "rp")
    sid_hi = (source_id >> 32) & 0xFFFFFFFF
    sid_lo = source_id & 0xFFFFFFFF
    # Stuff source_id into ra/dec int32 slots (signed view doesn't matter — we
    # cast back to unsigned in the harness).
    ra = struct.unpack("<i", struct.pack("<I", sid_hi))[0]
    dec = struct.unpack("<i", struct.pack("<I", sid_lo))[0]
    header = struct.pack("<iihhhBB", ra, dec, 0, 0, 0, nrel(bp_nrel), nrel(rp_nrel))
    rec = header + bp.astype("<f4").tobytes() + rp.astype("<f4").tobytes()
    assert len(rec) == XPCTS_RECORD_SIZE
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("out_bin")
    ap.add_argument("--truncation", type=int, default=0,
                    help="0 = full (51 BP / 55 RP), -1 = use_hint, N = forced")
    args = ap.parse_args()

    blobs = []
    with open(args.csv, newline="") as f:
        for row in csv.DictReader(line for line in f if not line.startswith("#")):
            blobs.append(pack_record(int(row["source_id"]),
                                     parse_paren_array(row["bp_coefficients"]),
                                     parse_paren_array(row["rp_coefficients"]),
                                     row.get("bp_n_relevant_bases"),
                                     row.get("rp_n_relevant_bases")))

    with open(args.out_bin, "wb") as f:
        f.write(struct.pack("<IIIi", MAGIC, XPCTS_RECORD_SIZE, len(blobs), args.truncation))
        for b in blobs:
            f.write(b)
    print(f"wrote {len(blobs)} records ({len(blobs) * XPCTS_RECORD_SIZE} bytes data)"
          f" to {args.out_bin}, truncation={args.truncation}")


if __name__ == "__main__":
    main()
