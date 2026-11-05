#!/usr/bin/env python
"""Custom per-read context view for VAR0128 (copy of shared extractor approach,
rewritten to answer specific questions the default output leaves open):

  * identity of the 3 alt reads: read names, mate coords, insert size, qname
    overlap -- are the two same-start reads actually the two mates of ONE
    fragment (apparent duplicate pair) rather than 3 independent molecules?
  * sequence context +/-20 bp around chr10:115405496 as seen in the tumor reads
    (low-complexity / homopolymer / other recurrent mismatch context?)
  * all non-ref calls in a +/-25 bp tumor window, per read -- is this read set
    one of many noisy reads (context error clustering)?
  * forward-strand ref reads' error profile: does forward strand alone show
    recurrent miscalls (i.e. strand-specific chemistry artifact)?
"""
import os, sys, json, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr10", 115405496
POS0 = POS - 1
REF, ALT = "G", "T"

out = {}

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    # fetch reads overlapping a +/-25bp window, no filtering
    recs = []
    for aln in bam.fetch(CHROM, POS0 - 25, POS0 + 25):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        seq = aln.query_sequence
        if seq is None:
            continue
        qpos = None
        for qp, rp in aln.get_aligned_pairs(matches_only=False):
            if rp == POS0:
                qpos = qp
                break
        recs.append(dict(
            qname=aln.query_name, rev=aln.is_reverse, mapq=aln.mapping_quality,
            ref_start=int(aln.reference_start), cigar=aln.cigarstring,
            mate_ref=None if aln.mate_is_unmapped else int(aln.next_reference_start),
            tlen=aln.template_length, read1=aln.is_read1,
            qpos=qpos, qual=None if qpos is None else (int(aln.query_qualities[qpos])
                     if aln.query_qualities is not None else None),
            base=None if qpos is None else seq[qpos].upper(),
            nm=None,
        ))
        try:
            recs[-1]["nm"] = int(aln.get_tag("NM"))
        except KeyError:
            pass
    out[tag] = dict(n_reads_overlapping_51bp_window=len(recs))

    if tag == "tumor":
        # alt reads full detail
        alt = [r for r in recs if r["base"] == ALT]
        ref = [r for r in recs if r["base"] == REF]
        out["tumor_alt_reads"] = [
            dict(qname=r["qname"], rev=r["rev"], mapq=r["mapq"], bq=r["qual"],
                 ref_start=r["ref_start"], mate_ref=r["mate_ref"], tlen=r["tlen"],
                 read1=r["read1"], qpos=r["qpos"], cigar=r["cigar"], nm=r["nm"])
            for r in alt]
        # forward-strand ref reads: qpos distribution and NM distribution
        fwd_ref = [r for r in ref if not r["rev"]]
        rev_ref = [r for r in ref if r["rev"]]
        def qdist(rs):
            c = collections.Counter()
            for r in rs:
                qlen = None
                c[r["qpos"] if r["qpos"] is not None else "NA"] += 1
            return dict(c)
        out["fwd_ref_qpos_dist"] = qdist(fwd_ref)
        out["rev_ref_qpos_dist"] = qdist(rev_ref)
        out["fwd_ref_NM_max"] = max([r["nm"] or 0 for r in fwd_ref], default=None)
        out["ref_NM_hist"] = dict(collections.Counter(r["nm"] for r in ref))

        # consensus sequence context around the site from paired ref reads
        ctx = collections.defaultdict(collections.Counter)
        for r in ref:
            pass
        # need raw sequences; re-fetch
        ctx_counts = collections.defaultdict(collections.Counter)
        for aln in bam.fetch(CHROM, POS0 - 20, POS0 + 20):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if aln.query_sequence is None or aln.query_qualities is None:
                continue
            for qp, rp in aln.get_aligned_pairs(matches_only=True):
                if rp is None or abs(rp - POS0) > 20:
                    continue
                ctx_counts[rp][aln.query_sequence[qp].upper()] += 1
        context = {rp - POS0: dict(ctr) for rp, ctr in sorted(ctx_counts.items())}
        out["tumor_base_composition_-20..+20_rel_to_site"] = context

    bam.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_context.json"), "w") as fh:
    json.dump(out, fh, indent=2)

print(json.dumps(out, indent=2))