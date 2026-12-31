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
import subprocess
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


def count_fasta_hp_priors(fasta_path, max_n):
    counts = defaultdict(int)
    def flush(parts):
        if not parts:
            return
        s = "".join(parts).upper()
        i, L = 0, len(s)
        while i < L:
            ch = s[i]
            j = i + 1
            while j < L and s[j] == ch:
                j += 1
            if ch in BASE_CODE and j - i >= 2:
                counts[min(j - i, max_n)] += 2  # both strands
            i = j
    with open_text(fasta_path) as f:
        parts = []
        for line in f:
            if line.startswith(">"):
                flush(parts)
                parts = []
            else:
                parts.append(line.strip())
        flush(parts)
    return counts



def read_prior_tsv(tsv_path):
    counts = defaultdict(int)
    meta = {}
    with open(tsv_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                if ":" in line[1:]:
                    k, v = line[1:].split(":", 1)
                    meta[k.strip()] = v.strip()
                continue
            if line.startswith("n\t"):
                continue
            n_str, c_str = line.split("\t")
            counts[int(n_str)] = int(c_str)
    return counts, meta


def derive_plegma_commit():
    try:
        out = subprocess.check_output(
            ["git", "ls-tree", "HEAD", "deps/plegma"], text=True, stderr=subprocess.DEVNULL
        ).strip()
    except Exception as exc:
        raise RuntimeError(
            "Could not derive deps/plegma commit from git ls-tree HEAD deps/plegma; "
            "pass --plegma-commit explicitly"
        ) from exc
    if not out:
        raise RuntimeError(
            "Could not derive deps/plegma commit from git ls-tree HEAD deps/plegma; "
            "pass --plegma-commit explicitly"
        )
    return out.split()[2][:7]


def encode_model(path, name, keep_flanks=True, override_prior_fasta=None, override_prior_tsv=None):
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

    prior_meta = {}
    if override_prior_fasta:
        prior_counts = count_fasta_hp_priors(override_prior_fasta, max_n)
    elif override_prior_tsv:
        prior_counts, prior_meta = read_prior_tsv(override_prior_tsv)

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
        "prior_meta": prior_meta,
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
    ap.add_argument("--hifi", required=True, help="HiFi shasta2 CSV or CSV.gz model")
    ap.add_argument("--hifi-prior-tsv", default="scripts/hifi_chr19_priors.tsv", help="Checked-in TSV of HiFi P(n) prior counts (default: scripts/hifi_chr19_priors.tsv)")
    ap.add_argument("--hifi-prior-fasta", default=None, help="Optional held-out reference FASTA overriding --hifi-prior-tsv")
    ap.add_argument("--plegma-commit", default=None, help="Optional plegma commit SHA override (default: derived from git ls-tree HEAD deps/plegma)")
    ap.add_argument("--ont-origin", default="Shasta2 HomopolymerModel-ONT-R10.4.1-sup5.0.0-2026-09-28.csv, smoothed with plegma scripts/smooth_hp_model.py (Two-Piece Skew Student-t, n=2..80, m=0..85)", help="Origin description for ONT model")
    ap.add_argument("--hifi-origin", default="HG002 CHM13 chr19 PacBio Revio HiFi self-calibrated (smoothed)", help="Origin description for HiFi model")
    ap.add_argument("--out-hpp", default="artifacts/hp_models_data.hpp")
    ap.add_argument("--out-cpp", default="artifacts/hp_models_data.cpp")
    args = ap.parse_args()

    ont = encode_model(args.ont, "ont", keep_flanks=True)
    print(
        f"ont: rows={ont['num_rows']} max_n={ont['max_n']} max_m={ont['max_m']} "
        f"rc_max_diff={ont['max_rc_diff']:.6f} raw={len(ont['raw'])/1024:.1f}KB "
        f"zlib={len(ont['compressed'])/1024:.1f}KB sha256={ont['source_sha256']}"
    )

    hifi = None
    if args.hifi:
        hifi = encode_model(args.hifi, "hifi", keep_flanks=True, override_prior_fasta=args.hifi_prior_fasta, override_prior_tsv=None if args.hifi_prior_fasta else args.hifi_prior_tsv)
        print(
            f"hifi: rows={hifi['num_rows']} max_n={hifi['max_n']} max_m={hifi['max_m']} "
            f"rc_max_diff={hifi['max_rc_diff']:.6f} raw={len(hifi['raw'])/1024:.1f}KB "
            f"zlib={len(hifi['compressed'])/1024:.1f}KB sha256={hifi['source_sha256']}"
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

/// Return the built-in model entry for `name` (e.g. "ont", "ont-r10.4.1-sup5.0.0",
/// "hifi", or "pacbio-revio-hifi-chr19cal"), or null.
const BuiltinHpModelData* find_builtin_hp_model(const std::string& name);

}  // namespace vg

#endif
"""

    hifi_block = ""
    hifi_lookup = ""
    hifi_header = ""
    plegma_commit = args.plegma_commit or derive_plegma_commit()
    if hifi is not None:
        if args.hifi_prior_fasta:
            prior_note = f"P(n) priors from {os.path.basename(args.hifi_prior_fasta)} (SHA-256 {sha256_file(args.hifi_prior_fasta)})"
        elif args.hifi_prior_tsv:
            pm = hifi.get("prior_meta", {})
            asm = pm.get("Assembly", "unknown")
            psha = pm.get("Source FASTA SHA-256", "unknown")
            prior_note = f"P(n) priors from {args.hifi_prior_tsv} ({asm}, FASTA SHA-256 {psha})"
        else:
            prior_note = "P(n) priors from model counts"
        hifi_header = (
            f"// HiFi source model: {hifi['source_file']}\n"
            f"// HiFi origin: {args.hifi_origin} ({prior_note}).\n"
            f"// HiFi repo commit: {plegma_commit} (MIT License).\n"
            f"// HiFi source SHA-256: {hifi['source_sha256']}\n"
            f"// HiFi strand-0 rows: {hifi['num_rows']}, max_n={hifi['max_n']}, max_m={hifi['max_m']}, RC max |dB diff|={hifi['max_rc_diff']:.6f}\n"
            f"// HiFi raw size: {len(hifi['raw'])} bytes, zlib size: {len(hifi['compressed'])} bytes\n"
        )
        hifi_block = (
            f"{format_byte_array('kHifiModelZlib', hifi['compressed'])}\n\n"
            f"static const BuiltinHpModelData kBuiltinHifiModel = {{\n"
            f"    \"hifi\",\n"
            f"    \"{hifi['source_file']}\",\n"
            f"    \"{hifi['source_sha256']}\",\n"
            f"    kHifiModelZlib,\n"
            f"    sizeof(kHifiModelZlib),\n"
            f"    {len(hifi['raw'])},\n"
            f"}};\n\n"
        )
        hifi_lookup = (
            "    if (name == \"hifi\" || name == \"pacbio-revio-hifi-chr19cal\") {\n"
            "        return &kBuiltinHifiModel;\n"
            "    }\n"
        )

    cpp = f"""#include "hp_models_data.hpp"

// Generated by scripts/generate_hp_models.py — do not edit by hand.
// Source model: {ont["source_file"]}
// Origin: {args.ont_origin}.
// License: MIT License (plegma, https://github.com/kokyriakidis/plegma).
// Source SHA-256: {ont["source_sha256"]}
// Format: HPM2 (RC-halved, 0.25 dB 1-byte quantized, uint64 per-n pooled P(n) prior counts).
// Strand-0 rows: {ont["num_rows"]}, max_n={ont["max_n"]}, max_m={ont["max_m"]}, RC max |dB diff|={ont["max_rc_diff"]:.6f}
// Raw size: {len(ont["raw"])} bytes, zlib size: {len(ont["compressed"])} bytes
{hifi_header}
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

{hifi_block}const BuiltinHpModelData* find_builtin_hp_model(const std::string& name) {{
    if (name == "ont" || name == "ont-r10.4.1-sup5.0.0") {{
        return &kBuiltinOntModel;
    }}
{hifi_lookup}    return nullptr;
}}

}}  // namespace vg
"""

    with open(args.out_hpp, "w", encoding="utf-8") as f:
        f.write(hpp)
    with open(args.out_cpp, "w", encoding="utf-8") as f:
        f.write(cpp)


if __name__ == "__main__":
    main()
