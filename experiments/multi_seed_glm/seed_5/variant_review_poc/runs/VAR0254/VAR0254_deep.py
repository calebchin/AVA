#!/usr/bin/env python
"""VAR0254 deep dive: template/mate structure of alt reads, misalignment context,
neighbor-site alt signal. Read-only; does not modify shared scripts."""
import sys, os, json
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 69019677, "T", "G"
POS0 = POS1 - 1

report = {}

def fetch_win(bam):
    start = POS0 - 200
    end = POS0 + 200
    return list(bam.fetch(CHROM, start, end))

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = fetch_win(bam)
    # alt-supporting reads at the exact locus
    alt_reads = []
    for aln in reads:
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        # find query pos at locus
        qpos = None
        for qp, rp in aln.get_aligned_pairs():
            if rp == POS0:
                qpos = qp
                break
        if qpos is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[qpos].upper()
        if base != ALT:
            continue
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        alnseq = aln.query_sequence
        # list all mismatches vs ref within the read (NM positions) -- approximate via
        # aligned pairs where query base != ref base
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        mate = None
        if aln.next_reference_start >= 0:
            mate = dict(chrom=bam.get_reference_name(aln.next_reference_id),
                        start=aln.next_reference_start + 1, rev=aln.mate_is_reverse)
        alt_reads.append(dict(
            qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
            mapq=aln.mapping_quality, ref_start=aln.reference_start + 1,
            ref_end=aln.reference_end, mate=mate, nm=nm, md=md,
            is_proper=aln.is_proper_pair,
        ))
    report[name] = dict(n_alt_reads=len(alt_reads), alt_reads=alt_reads,
                        n_fetched=len(reads))
    bam.close()

print(json.dumps(report, indent=2))
ev_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")
with open(ev_path) as fh:
    blob = json.load(fh)
blob["deep_dive"] = report
blob["deep_dive_note"] = ("custom features added by VAR0254_extractor copy / VAR0254_deep.py: "
                          "alt-read template structure (mate coordinates, MD/NM detail)")
with open(ev_path, "w") as fh:
    json.dump(blob, fh, indent=2)