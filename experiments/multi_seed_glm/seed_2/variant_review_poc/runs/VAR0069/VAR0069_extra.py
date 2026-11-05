#!/usr/bin/env python
"""Custom add-on views for VAR0069 (my own copy, run in my workdir).
Adds: mate corroboration at the locus via overlapping read pairs, fragment identity
among alt reads, and alt position within read. Uses only bam_access handles.
"""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS1, REF, ALT = "chr7", 12010615, "G", "A"
POS0 = POS1 - 1


import time


def collect(bam, tag):
    for attempt in range(6):
        try:
            return _collect(bam, tag)
        except (OSError, ValueError) as e:
            print(f"retry {tag} attempt {attempt}: {e}", file=sys.stderr)
            time.sleep(3)
    raise RuntimeError(f"{tag}: fetch failed after retries")


def _collect(bam, tag):
    alts = []
    recs = {}
    for read in bam.fetch(CHROM, POS0, POS0 + 1):
        if read.is_secondary or read.is_supplementary or read.is_duplicate or read.is_qcfail:
            continue
        if read.query_sequence is None:
            continue
        ref_positions = read.get_reference_positions(full_length=True)
        qpos = None
        for i, rp in enumerate(ref_positions):
            if rp == POS0:
                qpos = i
                break
        if qpos is None:
            continue
        base = read.query_sequence[qpos].upper()
        bq = read.query_qualities[qpos] if read.query_qualities is not None else None
        recs[read.query_name] = dict(base=base, bq=bq, rev=read.is_reverse,
                                     ref_start=read.reference_start,
                                     read_len=len(read.query_sequence), qpos=qpos)
        if base == ALT:
            alts.append(read)
    return alts, recs


def mate_view(bam, alts, tag, out):
    for r in alts:
        info = dict(sample=tag, qname=r.query_name, rev=r.is_reverse,
                    bq=r.query_qualities[r.get_reference_positions(full_length=True).index(POS0)],
                    ref_start=r.reference_start, mate_ref_start=r.next_reference_start)
        try:
            mate = bam.mate(r)
        except ValueError:
            info["mate"] = "unavailable"
            out.append(info); continue
        if mate.is_secondary or mate.is_supplementary or mate.is_duplicate:
            info["mate_flag"] = "supp/dup"
        mate_revs = mate.get_reference_positions(full_length=True)
        overlaps = POS0 in mate_revs
        info["mate_overlaps_locus"] = bool(overlaps)
        info["mate_spans_locus"] = bool(mate.reference_start <= POS0 < mate.reference_end)
        if overlaps:
            qpos = mate_revs.index(POS0)
            info["mate_base_at_locus"] = mate.query_sequence[qpos].upper()
            info["mate_bq"] = int(mate.query_qualities[qpos]) if mate.query_qualities else None
        else:
            info["mate_base_at_locus"] = None
        out.append(info)


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    extra = {"locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT, "mated_alt_reads": []}
    for bam, tag in ((bt, "tumor"), (bn, "normal")):
        alts, recs = collect(bam, tag)
        n = sum(1 for r in recs.values() if r["base"] == REF)
        print(f"{tag}: alt_reads={len(alts)} ref={n} depth={len(recs)}")
        mate_view(bam, alts, tag, extra["mated_alt_reads"])
    print(json.dumps(extra, indent=1))
    with open("extra_views.json", "w") as f:
        json.dump(extra, f, indent=1)


if __name__ == "__main__":
    main()