#!/usr/bin/env python
"""Derived read-level evidence for VAR0182 chr7:137907092 G>A.

Extra views NOT in the shared extractor (task permits a modified/private copy):
  1. qname-level fragment accounting for the tumor alt reads (mate double-count,
     overlap double count, start-clustered pairs).
  2. Whether each alt read's MATE also carries the alt allele at this position.
  3. Neighbor-pileup context at pos +/-5 in tumor and normal (per-base counts),
     to spot a wider mismatch/indel cluster that would suggest misalignment.
  4. NM distribution of REF reads in the tumor (is 1 mismatch typical there too).
Writes derived.json inside this directory. No labels, no external annotations.

Changes vs shared scripts/extract_pileup_features.py: separate scratch script,
uses bam_access directly (open by absolute path), adds qname/mate/context views.
"""
import json, os, sys, collections, statistics as st
import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 137907092, "G", "A"
POS0 = POS1 - 1
OUT = os.path.join(HERE, "derived.json")
REG_START, REG_END = POS0 - 200, POS0 + 201  # for context + mate queries


def pileup_at(bam, pos0):
    """base counts and per-read bases at one position (no filters)."""
    counts = collections.Counter()
    per_read = {}
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None or aln.query_sequence is None:
                counts["del/skip"] += 1
                continue
            b = aln.query_sequence[pr.query_position].upper()
            q = aln.query_qualities[pr.query_position] if aln.query_qualities is not None else None
            counts[b] += 1
            per_read[aln.query_name] = dict(base=b, bq=q, is_rev=aln.is_reverse,
                                            is_dup=aln.is_duplicate,
                                            ref_start=int(aln.reference_start),
                                            ref_end=int(aln.reference_end or aln.reference_start))
    return counts, per_read


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()

    # --- context: neighboring positions +/-5 in both samples ---
    context = {}
    for sample, bam in (("tumor", bt), ("normal", bn)):
        ctx = {}
        for d in range(-5, 6):
            c, _ = pileup_at(bam, POS0 + d)
            ctx[POS1 + d] = dict(c)
        context[sample] = ctx

    # --- qname/fragment accounting for the tumor alt reads ---
    alts, refs = [], []
    for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[pr.query_position].upper() != ALT:
                continue
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            mate_pos = aln.next_reference_start
            mate_same_pos = (mate_pos == POS0)
            try:
                mate_present = "T" if aln.is_proper_pair else "?"
            except Exception:
                mate_present = "?"
            alts.append(dict(qname=aln.query_name, is_rev=aln.is_rev_refread() if hasattr(aln, "is_rev_refread") else bool(aln.is_reverse),
                             ref_start=int(aln.reference_start), ref_end=int(aln.reference_end or aln.reference_start),
                             qlen=aln.query_length, mate_pos=int(mate_pos) if mate_pos >= 0 else None,
                             nm=nm, mapq=int(aln.mapping_quality),
                             bq=int(aln.query_qualities[pr.query_position]) if aln.query_qualities is not None else None))

    qnames = [a["qname"] for a in alts]
    dup_qnames = {q: n for q, n in collections.Counter(qnames).items() if n > 1}
    starts = sorted(a["ref_start"] for a in alts)
    start_clusters = []
    for s in starts:
        if start_clusters and s - start_clusters[-1][-1] <= 5:
            start_clusters[-1].append(s)
        else:
            start_clusters.append([s])
    clustered_pairs = [c for c in start_clusters if len(c) > 1]

    # --- do any alt reads' mates carry the alt too (query the mate region)? ---
    mates_with_alt = []
    for a in alts:
        mp = a["mate_pos"]
        if mp is None or mp < 0 or a["qname"] in dup_qnames:
            continue
        for read in bt.fetch(CHROM, mp, mp + 1):
            if read.query_name != a["qname"]:
                continue
            covered = read.reference_start <= POS0 < (read.reference_end or read.reference_start)
            if not covered:
                continue
            base_at = None
            off = POS0 - read.reference_start
            for op, l in read.cigartuples or []:
                if op == 0:
                    if off < l:
                        base_at = read.query_sequence[read.query_position0 + off] if False else None
                        # recompute via pileup-free path
                    break
            # simpler: use read.get_aligned_pairs-free approach via position mapping
            idx = None
            qpos = 0
            rpos = read.reference_start
            seq = read.query_sequence
            for op, l in read.cigartuples or []:
                if op == 0:
                    if rpos <= POS0 < rpos + l:
                        idx = qpos + (POS0 - rpos)
                        break
                    qpos += l; rpos += l
                elif op == 1:
                    qpos += l
                elif op == 2:
                    rpos += l
                elif op in (3,):
                    rpos += l
                elif op == 4:
                    qpos += l
            if idx is not None and seq is not None:
                base_at = seq[idx].upper()
                bq_at = int(read.query_qualities[idx]) if read.query_qualities is not None else None
            else:
                base_at, bq_at = ("del/skip", None)
            mates_with_alt.append(dict(qname=a["qname"], mate_base=base_at, mate_bq=bq_at))
            break

    # --- NM distribution of tumor REF reads (context for alt NM=1) ---
    ref_nm = []
    for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if (aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail
                    or pr.query_position is None or aln.query_sequence is None):
                continue
            if aln.query_sequence[pr.query_position].upper() == REF:
                try:
                    ref_nm.append(int(aln.get_tag("NM")))
                except KeyError:
                    pass

    def agg(v):
        v = [x for x in v if x is not None]
        if not v:
            return dict(n=0, mean=None, median=None, min=None, max=None)
        return dict(n=len(v), mean=round(float(st.mean(v)), 3), median=round(float(st.median(v)), 3),
                    min=float(min(v)), max=float(max(v)))

    out = dict(
        variant_id="VAR0182", locus=f"{CHROM}:{POS1}", change=f"{REF}>{ALT}",
        alt_reads_detail=alts,
        alt_qname_multiplicity=dup_qnames,
        distinct_qnames=len(set(qnames)),
        distinct_ref_starts=len(set(starts)),
        start_clusters_within_5bp=clustered_pairs,
        mates_querying_alt=mates_with_alt,
        tumor_ref_nm=agg(ref_nm),
        context=context,
        notes="qname/mate-allele/+-5bp-context views; alignment reads only, no external data",
    )
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(dict(
        distinct_qnames=out["distinct_qnames"],
        n_alt=len(qnames), dup_qnames=dup_qnames,
        start_clusters_within_5bp=clustered_pairs,
        mates_with_alt=mates_with_alt,
        ref_nm=agg(ref_nm)), indent=2))
    bt.close(); bn.close()


if __name__ == "__main__":
    main()