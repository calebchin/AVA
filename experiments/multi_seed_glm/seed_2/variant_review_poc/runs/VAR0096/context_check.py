#!/usr/bin/env python
"""Supplemental read-level context check for VAR0096 (my workdir copy of extractor is
VAR0096_extractor.py; this script adds: flanking window pileup and per-read mismatch
positions for alt reads). Uses only the shared bam_access helper."""
import json, os, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS, REF, ALT = "chr17", 52606256, "G", "A"
POS0 = POS - 1
WIN = 15

def fetch_window(bam):
    return list(bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                           stepper="nofilter", max_depth=100000,
                           min_base_quality=0, ignore_overlaps=False))

def read_matches_site(aln):
    return True  # pileup columns already restricted per base

def report(name, bam):
    # process columns inside one pass: pysam pileup columns cannot be read lazily
    alt_reads = []
    ref_reads_n = 0
    win = []
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=100000,
                          min_base_quality=0, ignore_overlaps=False):
        refpos = col.reference_pos
        if abs(refpos - POS0) > WIN:
            continue
        counts = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0, "del": 0}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qp = pr.query_position
            if pr.is_del:
                counts["del"] += 1
            elif pr.is_refskip:
                pass
            elif qp is not None and aln.query_sequence is not None:
                counts[aln.query_sequence[qp].upper()] += 1
            else:
                counts["N"] += 1
        win.append({"pos": refpos + 1, **counts})
        if refpos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qp].upper()
            bqs = aln.query_qualities
            bq = int(bqs[qp]) if bqs is not None else None
            entry = {"name": aln.query_name[:20], "base": base, "bq": bq,
                     "mapq": aln.mapping_quality, "rev": bool(aln.is_reverse),
                     "start": aln.reference_start + 1,
                     "cigar": aln.cigarstring}
            if base == ALT and bq is not None and bq >= 20:
                # mismatch positions via MD tag (reference bases not available without fasta)
                md = None
                try:
                    md = aln.get_tag("MD")
                except KeyError:
                    pass
                entry["md"] = md
                seq = aln.query_sequence
                entry["seq_span"] = seq[max(0, qp - 5):qp + 6]
                alt_reads.append(entry)
            else:
                ref_reads_n += 1
    out = {"sample": name, "window": win, "alt_reads": alt_reads, "ref_reads_n": ref_reads_n}
    return out

t = report("tumor", bam_access.open_tumor())
n = report("normal", bam_access.open_normal())
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0096/context_check.json", "w") as f:
    json.dump({"pos": POS, "ref": REF, "alt": ALT, "tumor": t, "normal": n}, f, indent=1)
print(json.dumps({"tumor": t, "normal": n}, indent=1)[:6000])