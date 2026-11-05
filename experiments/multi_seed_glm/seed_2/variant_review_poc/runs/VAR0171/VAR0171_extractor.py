#!/usr/bin/env python
"""Custom follow-up checks for VAR0171 chr11:63241221 G>A (modified copy of the
shared extractor's ideas, written from scratch in my own workdir):
  - per-read mismatch counts in ALT reads *excluding* the variant base itself
    (detects misaligned alt reads carrying extra mismatches)
  - indels (ins/del) touching the window pos-10..pos+10 (nearby indel context)
  - A-count at each neighboring offset -5..+5 across ALL reads at that position
    (local error-hotspot / neighboring variant check)
Run with the workspace venv python (-I)."""
import sys
import json

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM = "chr11"
POS = 63241221  # 1-based
ZERO = POS - 1
WORKDIR = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0171"


def summarize(handle, name):
    alt_extra_mm = []            # non-variant mismatches in alt reads
    ref_mm = []                  # mismatch counts in ref reads (excluding none; ref base matches ref)
    ins_near = 0
    del_near = 0
    neighbor_mm = {}             # offset -> [count of reads with a mismatch at that offset]
    n_alts = 0
    n_refs = 0
    for read in handle.fetch(CHROM, ZERO - 200, POS + 200):
        if (read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate):
            continue
        seq = read.query_sequence
        if not seq:
            continue
        cigs = read.cigartuples
        # indels within ±10bp of site
        rpos = read.reference_start
        for op, ln in cigs:
            if op in (2, 3):  # D or N
                if abs(rpos + ln / 2.0 - ZERO) <= 10:
                    del_near += 1
                rpos += ln
            elif op == 1:  # I
                if abs(rpos - ZERO) <= 10:
                    ins_near += 1
            elif op in (0, 7, 8):
                rpos += ln
        # per-base alignment over the aligned portion only (ignore N window for mismatch scan)
        pairs = read.get_aligned_pairs(with_seq=True)
        base_at_var = None
        mismatches = []
        for qpos, rp, rbase in pairs:
            if rp is None:
                continue
            if qpos is None:
                continue  # deletion in read: skip (counted above)
            if rp not in (None,):
                pass
            rb = rbase
            if rb in (None, "-"):
                continue
            qb = seq[qpos]
            if rp == ZERO:
                base_at_var = qb
            if qb != rb:
                mismatches.append((rp, qb, rb, read.mapping_quality, read.query_qualities[qpos] if read.query_qualities else None))
        if base_at_var is None:
            continue  # deleted at site
        if base_at_var == "A":
            n_alts += 1
            extra = [m for m in mismatches if m[0] != ZERO]
            alt_extra_mm.append(len(extra))
            if extra:
                for rp, qb, rb, mq, bq in extra:
                    d = rp - ZERO
                    neighbor_mm.setdefault(d, [0, qb, rb, mq, bq])
        elif base_at_var == "G":
            n_refs += 1
            for m in mismatches:
                rp, qb, rb, mq, bq = m
                d = rp - ZERO
                e = neighbor_mm.setdefault(d, [0, qb, rb, mq, bq])
                e[0] += 1
    return {
        "sample": name,
        "n_alt_reads": n_alts,
        "n_ref_reads": n_refs,
        "alt_reads_extra_mismatches_besides_variant": alt_extra_mm,
        "alt_reads_with_extra_mismatch": sum(1 for x in alt_extra_mm if x > 0),
        "insertions_within_10bp": ins_near,
        "deletions_within_10bp": del_near,
        "neighbor_mismatch_offsets(-5..+5)": {str(k): v for k, v in sorted(neighbor_mm.items()) if abs(k) <= 5},
    }


tumor = open_tumor()
normal = open_normal()
result = {"tumor": summarize(tumor, "tumor"), "normal": summarize(normal, "normal")}

with open(WORKDIR + "/evidence.json") as f:
    ev = json.load(f)
ev["custom_followup"] = result
with open(WORKDIR + "/evidence.json", "w") as f:
    json.dump(ev, f, indent=2)
print(json.dumps(result, indent=2))