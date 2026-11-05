#!/usr/bin/env python
"""Custom read-level checks for VAR0045 beyond the shared extractor:
- local sequence context at the locus (from reference via pileup column ref span is
  not available; we reconstruct consensus from reads)
- per-alt-read detail: qpos position, CIGAR, mate strand, mismatches of the
  neighboring bases with low BQ on the same read (regional error signature)
- indel/other-base count in tumor at this site
"""
import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr7", 95038129, "T", "A"
POS0 = POS1 - 1

report = {}

def context_and_alts(bam, label, target_alt):
    fwd_ctx, rev_ctx = [], []
    other = {}
    alt_reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            qlen = aln.query_length or len(aln.query_sequence)
            is_rev = aln.is_reverse
            seq = aln.query_sequence
            quals = aln.query_qualities
            ctx = seq[max(0, qpos - 5):qpos] + "." + seq[qpos:qpos + 6]
            # count low-BQ (<20) mismatches vs ref at other positions in the read window
            low_mm = 0
            for i in range(max(0, qpos - 30), min(len(seq), qpos + 31)):
                if i == qpos:
                    continue
                q = quals[i] if quals is not None else 0
                if q < 20 and seq[i].upper() != REF:
                    # crude: any base that is not REF where BQ low; indels not counted
                    low_mm += 1
            other[base] = other.get(base, 0) + 1
            if base == target_alt and bq is not None:
                alt_reads.append(dict(
                    name=aln.query_name, strand="-" if is_rev else "+",
                    bq=bq, mapq=int(aln.mapping_quality), qpos=qpos, qlen=qlen,
                    end_dist_l=qpos, end_dist_r=qlen - 1 - qpos,
                    cigar=aln.cigarstring,
                    nm=(aln.get_tag("NM") if aln.has_tag("NM") else None),
                    mate_rev=aln.mate_is_reverse if aln.is_paired else None,
                    read1=aln.is_read1 if aln.is_paired else None,
                    proper=aln.is_proper_pair,
                    dup=aln.is_duplicate,
                    ctx_left=seq[max(0, qpos-10):qpos],
                    ctx_right=seq[qpos+1:qpos+11],
                    bq_at_pos=bq,
                    bq10=[int(q) for q in quals[max(0, qpos-5):qpos+6]] if quals else None,
                    low_bq_mm_within30=low_mm,
                    tid=aln.template_length,
                ))
    print(f"== {label}: base counts at {CHROM}:{POS1} ==", other, flush=True)
    for r in alt_reads:
        print(json.dumps(r), flush=True)
    return other, alt_reads

tb = bam_access.open_tumor()
nb = bam_access.open_normal()
t_other, t_alt = context_and_alts(tb, "tumor", ALT)
n_other, n_alt = context_and_alts(nb, "normal", ALT)

# context consensus from tumor reads (to detect homopolymer / context issues)
report["tumor_other"] = t_other
report["normal_other"] = n_other
report["tumor_alt_reads_detail"] = t_alt
report["normal_alt_reads_detail"] = n_alt

out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0045/extra_checks.json"
with open(out, "w") as f:
    json.dump(report, f, indent=2)
print("wrote", out)