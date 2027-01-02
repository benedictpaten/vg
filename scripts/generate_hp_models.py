#!/usr/bin/env python3
"""Generate compiled-in, RC-halved, 0.25 dB 1-byte quantized homopolymer error models.

Input: shasta2 CSV or CSV.gz model file(s) with header:
    base,strand,left,right,n,m,count,probability,logProbabilityDb

Encoding (binary payload before zlib level-9 compression):
    Header (16 bytes, little-endian):
        magic[4]   = b"HPM2"
        uint16_t   max_n
        uint16_t   max_m
        uint32_t   num_rows
        uint32_t   reserved (0)
    Priors:
        uint64_t   n_prior_counts[max_n + 1]  (pooled from left=*, right=* rows)
    Rows (num_rows entries, sorted by (base, left, right, n)):
        uint8_t    base   (A=0, C=1, G=2, T=3)
        uint8_t    left   (A=0, C=1, G=2, T=3, *=4)
        uint8_t    right  (A=0, C=1, G=2, T=3, *=4)
        uint8_t    n      (run length, 2..max_n)
        uint8_t    q[max_m + 1]  (q = clamp(round(-logProbabilityDb / 0.25), 0, 255))

Only strand 0 is stored; strand 1 is reconstructed by exact reverse-complement symmetry:
    (b, 0, l, r, n, m) <-> (comp(b), 1, comp(r), comp(l), n, m)
"""
import argparse
import csv
import gzip
import hashlib
import os
import struct
import zlib
from collections import defaultdict

BASE_CODE = {"A": 0, "C": 1, "G": 2, "T": 3}
FLANK_CODE = {"A": 0, "C": 1, "G": 2, "T": 3, "*": 4}
COMP = {"A": "T", "T": "A", "C": "G", "G": "C", "*": "*"}


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="ascii", newline="")
    return open(path, "r", encoding="ascii", newline="")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def encode_model(path, name, keep_flanks=True):
    digest = sha256_file(path)
    rows = defaultdict(dict)
    prior_counts = defaultdict(int)
    max_n = 0
    max_m = 0
    with open_text(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            b = row["base"].upper()
            s = int(row["strand"])
            l = row["left"].upper()
            r = row["right"].upper()
            n = int(row["n"])
            m = int(row["m"])
            cnt = int(row["count"])
            db = float(row["logProbabilityDb"])
            rows[(b, s, l, r, n)][m] = db
            if l == "*" and r == "*":
                prior_counts[n] += cnt
            if n > max_n:
                max_n = n
            if m > max_m:
                max_m = m

    # Verify reverse-complement symmetry across all present pairs.
    max_rc_diff = 0.0
    for (b, s, l, r, n), md in rows.items():
        if s != 0:
            continue
        rck = (COMP[b], 1, COMP[r], COMP[l], n)
        if rck not in rows:
            raise ValueError(f"{path}: missing RC partner {rck} for {(b, s, l, r, n)}")
        rmd = rows[rck]
        for m, db in md.items():
            if m not in rmd:
                raise ValueError(f"{path}: missing RC m={m} for {rck}")
            diff = abs(db - rmd[m])
            if diff > max_rc_diff:
                max_rc_diff = diff
    if max_rc_diff > 1e-4:
        raise ValueError(f"{path}: RC asymmetry max |dB diff| = {max_rc_diff:.6f} > 1e-4")

    # Select strand-0 rows (optionally wildcard-only flanks).
    keys = sorted(
        k for k in rows.keys()
        if k[1] == 0 and (keep_flanks or (k[2] == "*" and k[3] == "*"))
    )
    m_count = max_m + 1
    buf = bytearray()
    buf += struct.pack("<4sHHII", b"HPM2", max_n, max_m, len(keys), 0)
    for n in range(max_n + 1):
        buf += struct.pack("<Q", prior_counts.get(n, 0))
    for (b, s, l, r, n) in keys:
        md = rows[(b, s, l, r, n)]
        buf += struct.pack("<BBBB", BASE_CODE[b], FLANK_CODE[l], FLANK_CODE[r], n)
        qrow = bytearray(m_count)
        for m in range(m_count):
            db = md.get(m, -63.75)
            q = int(round(-db / 0.25))
            if q < 0:
                q = 0
            elif q > 255:
                q = 255
            qrow[m] = q
        buf += qrow

    compressed = zlib.compress(bytes(buf), level=9)
    return {
        "name": name,
        "source_file": os.path.basename(path),
        "source_sha256": digest,
        "max_n": max_n,
        "max_m": max_m,
        "num_rows": len(keys),
        "max_rc_diff": max_rc_diff,
        "raw": bytes(buf),
        "compressed": compressed,
    }


def format_byte_array(var_name, data, cols=32):
    lines = [f"static const uint8_t {var_name}[] = {{"]
    for i in range(0, len(data), cols):
        chunk = ", ".join(f"0x{b:02x}" for b in data[i:i + cols])
        lines.append(f"    {chunk},")
    lines.append("};")
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ont", required=True, help="ONT shasta2 CSV or CSV.gz model")
    ap.add_argument("--out-hpp", default="artifacts/hp_models_data.hpp")
    ap.add_argument("--out-cpp", default="artifacts/hp_models_data.cpp")
    args = ap.parse_args()

    ont = encode_model(args.ont, "ont", keep_flanks=True)
    print(
        f"ont: rows={ont['num_rows']} max_n={ont['max_n']} max_m={ont['max_m']} "
        f"rc_max_diff={ont['max_rc_diff']:.6f} raw={len(ont['raw'])/1024:.1f}KB "
        f"zlib={len(ont['compressed'])/1024:.1f}KB sha256={ont['source_sha256']}"
    )

    hpp = """#ifndef VG_HP_MODELS_DATA_HPP_INCLUDED
#define VG_HP_MODELS_DATA_HPP_INCLUDED

#include <cstddef>
#include <cstdint>
#include <string>

namespace vg {

/// Compiled-in, RC-halved, 0.25 dB 1-byte quantized shasta2 homopolymer error model payload.
/// Generated by scripts/generate_hp_models.py.
struct BuiltinHpModelData {
    const char* name;
    const char* source_file;
    const char* source_sha256;
    const uint8_t* compressed;
    size_t compressed_size;
    size_t uncompressed_size;
};

/// Return the built-in model entry for `name` (e.g. "ont" or "ont-r10.4.1-sup5.0.0"), or null.
const BuiltinHpModelData* find_builtin_hp_model(const std::string& name);

}  // namespace vg

#endif
"""

    cpp = f"""#include "hp_models_data.hpp"

// Generated by scripts/generate_hp_models.py — do not edit by hand.
// Source model: {ont["source_file"]}
// Origin: Shasta2 HomopolymerModel-ONT-R10.4.1-sup5.0.0-2026-09-28.csv, smoothed with
//         plegma scripts/smooth_hp_model.py (Two-Piece Skew Student-t, n=2..80, m=0..85).
// License: MIT License (plegma, https://github.com/kokyriakidis/plegma).
// Source SHA-256: {ont["source_sha256"]}
// Format: HPM2 (RC-halved, 0.25 dB 1-byte quantized, uint64 per-n pooled P(n) prior counts).
// Strand-0 rows: {ont["num_rows"]}, max_n={ont["max_n"]}, max_m={ont["max_m"]}, RC max |dB diff|={ont["max_rc_diff"]:.6f}
// Raw size: {len(ont["raw"])} bytes, zlib size: {len(ont["compressed"])} bytes

namespace vg {{

{format_byte_array("kOntModelZlib", ont["compressed"])}

static const BuiltinHpModelData kBuiltinOntModel = {{
    "ont",
    "{ont["source_file"]}",
    "{ont["source_sha256"]}",
    kOntModelZlib,
    sizeof(kOntModelZlib),
    {len(ont["raw"])},
}};

const BuiltinHpModelData* find_builtin_hp_model(const std::string& name) {{
    if (name == "ont" || name == "ont-r10.4.1-sup5.0.0") {{
        return &kBuiltinOntModel;
    }}
    return nullptr;
}}

}}  // namespace vg
"""

    with open(args.out_hpp, "w", encoding="utf-8") as f:
        f.write(hpp)
    with open(args.out_cpp, "w", encoding="utf-8") as f:
        f.write(cpp)


if __name__ == "__main__":
    main()
