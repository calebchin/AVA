#!/usr/bin/env python
"""VAR0146 extra read-level views (my own additions, run from my dir).
Adds: qname/fragment identity of alt reads, which read end the alt site falls at,
mate overlap check, and a +-6bp neighborhood pileup context window."""
import sys, os, json, collections
import pysam

ROOT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc"
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import bam_access

CHROM, POS1, REF, ALT = "chr9", 73008278, "C", "T"
POS0 = POS1 - 1


def end_detail(aln, qpos):
    qlen = aln.query_length or len(aln.query_sequence)
    return dict(left_dist=qpos, right_dist=qlen - 1 - qpos, readlen=qlen,
                frac_from_left=round(qpos / qlen, 3))


def frag_info(bam, chrom, pos0, ref, alt, name):
    out = {"sample": name, "alt_reads": [], "ref_strand_fwd": 0, "ref_strand_rev": 0}
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            rec = dict(qname=aln.query_name, read1=bool(aln.is_read1), read2=bool(aln.is_read2),
                       rev=bool(aln.is_reverse), base=base, bq=bq,
                       mapq=int(aln.mapping_quality), mate_start=int(aln.next_reference_start),
                       ref_start=int(aln.reference_start),
                       tlen=int(aln.template_length) if aln.template_length is not None else None,
                       dup=bool(aln.is_duplicate), supp=bool(aln.is_supplementary),
                       sec=bool(aln.is_secondary))
            if base == alt and not (aln.is_duplicate or aln.is_secondary or aln.is_supplementary):
                rec["ends"] = end_detail(aln, qpos)
                out["alt_reads"].append(rec)
            elif base == ref and not (aln.is_duplicate or aln.is_secondary or aln.is_supplementary):
                if aln.is_reverse:
                    out["ref_strand_rev"] += 1
                else:
                    out["ref_strand_fwd"] += 1
    fam = collections.Counter(r["qname"] for r in out["alt_reads"])
    out["alt_qname_counts"] = dict(fam)
    out["distinct_qnames"] = len(fam)
    starts = collections.Counter((r["ref_start"], r["mate_start"]) for r in out["alt_reads"])
    out["alt_start_matestart_pairs"] = {str(k): v for k, v in starts.items()}
    return out


def neighborhood(bam, name, lo, hi):
    """Per-position base counts across [lo,hi] 0-based, to see local context."""
    counts = {}
    for col in bam.pileup(CHROM, lo, hi + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        c = collections.Counter()
        bqsum = collections.Counter()
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if qpos is None:
                continue
            b = aln.query_sequence[qpos].upper()
            if b is None:
                continue
            c[b] += 1
            if aln.query_qualities:
                bqsum[b] += int(aln.query_qualities[qpos])
        counts[p + 1] = dict(total=sum(c.values()),
                             **{b: n for b, n in sorted(c.items())})
    return {name: counts}


if __name__ == "__main__":
    report = dict(variant="VAR0146", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT)
    try:
        bt = bam_access.open_tumor()
        report["tumor"] = frag_info(bt, CHROM, POS0, REF, ALT, "tumor")
        report["tumor_neighborhood"] = neighborhood(bt, "tumor", POS0 - 6, POS0 + 6)
        bt.close()
        bn = bam_access.open_normal()
        report["normal"] = frag_info(bn, CHROM, POS0, REF, ALT, "normal")
        report["normal_neighborhood"] = neighborhood(bn, "normal", POS0 - 6, POS0 + 6)
        bn.close()
    finally:
        pass
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")
    with open(out_path) as fh:
        base = json.load(fh)
    base["extras"] = report
    with open(out_path, "w") as fh:
        json.dump(base, fh, indent=2)
    print(json.dumps(report, indent=2))