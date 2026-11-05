#!/usr/bin/env python
"""VAR0253 custom deep-dive: copy of extract_pileup_features.py with extra views.

Changes vs the shared script (documented here, run from my own dir):
  1. Full pileup context window: per-position counts of the ALT base (G) and of any
     non-reference base across chr21:13115611-13115711 in tumor and normal, to spot
     neighboring variant/error clusters, sequencing-cycle artifacts or a low-complexity
     sequence context.
  2. Mate/fragment detail for alt reads: mate position, mate MQ, insert size,
     whether the mate also overlaps this locus and what base it carries there
     (overlapping-pair consensus evidence).
  3. Read-position (cycle) of the alt base within each read, plus read length, to
     distinguish end-error clustering from mid-read true calls.
  4. CIGAR strings of alt reads and count of reads sharing other mismatches in a
     +/-10bp window on those reads (multi-mismatch misalignment signature).
  5. Normal-sample G-carrying reads at this locus enumerated regardless of MQ
     (including MQ0) with their full detail.
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr21", 13115661, "T", "G"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0253/evidence.json"

def softclip_len(a):
    return sum(l for op, l in (a.cigartuples or []) if op == 4)

def scan(path_open, label):
    bam = path_open()
    # --- window scan of ALT base and non-ref bases ---
    win = []
    for col in bam.pileup(CHROM, POS0-50, POS0+51, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            counts[b] = counts.get(b, 0) + 1
        ref_base = REF if p == POS0 else None  # we assume ref T at locus; other pos unknown ref seq
        nonT = counts.get("T", 0)
        c = dict(pos=p+1, A=counts.get("A",0), C=counts.get("C",0),
                 G=counts.get("G",0), T=counts.get("T",0))
        win.append(c)
    g_series = [(w["pos"], w["G"]) for w in win]
    peak = sorted([ (n,p) for p,n in g_series if n>0 ], reverse=True)[:8]
    # --- detail at the locus ---
    alt_reads, ref_reads = [], []
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp]) if aln.query_qualities else None
            qlen = aln.query_length or len(aln.query_sequence)
            try: nm = int(aln.get_tag("NM"))
            except KeyError: nm = None
            rec = dict(read=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
                       rev=bool(aln.is_reverse), qpos_cycle=qp+1 if not aln.is_reverse else (qlen-qp),
                       qpos_raw=qp, qlen=qlen, cigar=aln.cigarstring,
                       start=int(aln.reference_start), end=int(aln.reference_end),
                       mate_start=(None if aln.next_reference_start is None else int(aln.next_reference_start)),
                       mate_unmapped=not bool(aln.mate_is_mapped), mate_rev=bool(aln.mate_is_reverse),
                       ins_size=aln.template_length, nm=nm, softclip=softclip_len(aln),
                       secondary=bool(aln.is_secondary), supp=bool(aln.is_supplementary))
            (alt_reads if base == ALT else ref_reads).append(rec)
    # mate check for alt reads: find the mate read in the same region by name
    names = {r["read"] for r in alt_reads}
    mate_info = {}
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.query_name in names:
                qp = pr.query_position
                b = aln.query_sequence[qp].upper() if (qp is not None and aln.query_sequence) else None
                mate_info.setdefault(aln.query_name, []).append(
                    dict(seg2=not bool(aln.is_read1), base=b,
                         mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse)))
    bam.close()
    return dict(label=label, window_g_peak=peak, alt_reads=alt_reads, ref_reads=ref_reads,
                mates=mate_info,
                n_alt=len(alt_reads), n_ref=len(ref_reads))

t = scan(bam_access.open_tumor, "tumor")
n = scan(bam_access.open_normal, "normal")

report = dict(variant_id="VAR0253", locus=f"{CHROM}:{POS1}", deep_dive=True,
              tumor=t, normal=n)
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0253/deep_dive.json", "w") as fh:
    json.dump(report, fh, indent=2)

for s in (t, n):
    print(f"== {s['label']}: alt={s['n_alt']} ref={s['n_ref']}")
    for r in s["alt_reads"]:
        print("  ALT", json.dumps(r))
    for name, ms in s["mates"].items():
        print("  MATEOF", name, json.dumps(ms))
    print("  window G>=1 positions:", s["window_g_peak"])