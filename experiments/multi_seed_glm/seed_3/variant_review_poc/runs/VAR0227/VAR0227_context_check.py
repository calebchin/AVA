#!/usr/bin/env python
"""Custom context view for VAR0227 (chr14:21068745 G>A), blind read-level judgement.
Added features beyond the shared extractor:
  - per-position mismatch profile among alt reads vs ref reads in a +/-20 bp window
    (is the alt read's other mismatch the same, i.e. a local error motif / read-family stack?)
  - sequence context around the locus as read from ref-supporting alignments
  -Mate-start positions of alt-read mates (fragment-level spread confirmation)
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS, REF, ALT = "chr14", 21068745, "G", "A"
WIN = 20

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    # Build reference sequence at the window as the majority base per aligned
    # position over all non-dup/secondary primary reads (pileup-free consensus), then
    # count mismatches per relative position separately for alt vs ref reads.
    # compute mismatch positions vs reference base obtained from the pair table
    # using aln.query_sequence[qp] vs reference base fetched from a built ref dict.
    ref_bases = {}
    for aln in bt.fetch(CHROM, POS - 1 - WIN, POS + WIN):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
            continue
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp not in ref_bases:
                # take reference base as the majority over many reads later
                ref_bases.setdefault(rp, collections.Counter()).update([aln.query_sequence[qp]])
    ref_seq = {rp: c.most_common(1)[0][0] for rp, c in ref_bases.items()}

    def profile(bam, min_count_alt):
        mismatches = collections.defaultdict(collections.Counter)  # rel_pos -> base -> count
        depth = collections.Counter()
        per_read = []
        for aln in bam.fetch(CHROM, POS - 1, POS):
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            pairs = aln.get_aligned_pairs(matches_only=True)
            qpos_at_site = None
            for qp, rp in pairs:
                if rp == POS - 1:
                    qpos_at_site = qp
                    break
            if qpos_at_site is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos_at_site].upper()
            bq = (aln.query_qualities[qpos_at_site] if aln.query_qualities else None)
            mm = []
            for qp, rp in aln.get_aligned_pairs(matches_only=True):
                if qp is None or rp is None:
                    continue
                if abs(rp - (POS - 1)) > WIN:
                    continue
                depth[rp] += 1
                q = aln.query_sequence[qp]
                # skip the variant position itself
                if rp == POS - 1:
                    continue
                r = ref_seq.get(rp)
                if r and q != r:
                    mismatches[rp - (POS - 1)][q] += 1
                    mm.append(rp - (POS - 1))
            per_read.append(dict(base=base, bq=bq, qname=aln.query_name,
                                 strand="-" if aln.is_reverse else "+",
                                 mism_rel=mm, start=aln.reference_start,
                                 mate=aln.next_reference_start,
                                 mapq=aln.mapping_quality))
        return mismatches, per_read

    mm_t, pr_t = profile(bt, 9)
    alt_reads = [r for r in pr_t if r["base"] == ALT]
    ref_reads = [r for r in pr_t if r["base"] == REF]
    alt_n = len(alt_reads)

    per_rel = {rel: dict(total=sum(c.values()), **{b: n for b, n in c.items()})
               for rel, c in sorted(mm_t.items(), key=lambda kv: kv[0])}

    # alt-read mismatch concentration: how many of the 9 alt reads share the same
    # additional mismatch at the same relative position
    conc = collections.Counter()
    for r in alt_reads:
        for m in r["mism_rel"]:
            conc[m] += 1

    print(json.dumps(dict(
        n_alt_reads=alt_n,
        window_rel_mismatches_all_reads=per_rel,
        alt_read_shared_mismatch_positions={str(k): v for k, v in sorted(conc.items())},
        alt_read_starts=[r["start"] for r in alt_reads],
        alt_read_mates=[r["mate"] for r in alt_reads],
        ref_read_starts_n=len(set(r["start"] for r in ref_reads)),
        context_20bp_left="".join(ref_seq.get(rp, "?") for rp in range(POS - 1 - WIN, POS - 1)),
        context_20bp_right="".join(ref_seq.get(rp, "?") for rp in range(POS, POS + WIN)),
    ), indent=1))

main()