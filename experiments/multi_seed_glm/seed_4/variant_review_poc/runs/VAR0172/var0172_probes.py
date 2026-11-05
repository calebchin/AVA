#!/usr/bin/env python
"""Custom read-level probes for VAR0172 chr20:54594713 G>A, beyond the shared extractor.

- BQ distribution of the variant base across ALL reads (tumor+normal)
- NM distribution of ref reads vs alt reads (is NM elevated only on alt reads?)
- per-read mismatch context for alt reads: positions/bqs of other mismatches vs ref
- nearest-neighbor mismatch scan: any other position in +/-10 showing alt-like A support
- read1/read2 + first-in-pair info for alt reads (strand of mate)
"""
import sys
import statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr20", 54594713, "G", "A"
POS0 = POS1 - 1


def fetch_window(bam, half=120):
    out = []
    for aln in bam.fetch(CHROM, POS0 - half, POS0 + half):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_unmapped:
            continue
        out.append(aln)
    return out


def mismatches_vs_ref(aln, refseq_start, refseq):
    """Return list of (refpos, query_pos, base, bq) for aligned positions whose read base != reference."""
    res = []
    if aln.query_sequence is None:
        return res
    for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
        if rpos is None or qpos is None:
            continue
        refb = refseq.get(rpos)
        if refb is None:
            continue
        b = aln.query_sequence[qpos].upper()
        bq = aln.query_qualities[qpos] if aln.query_qualities is not None else None
        if b != refb:
            res.append((rpos + 1, b, bq))
    return res


def get_refseq(bam, start, end):
    it = bam.fetch(CHROM, start, end)
    # use the reference via pysam's faidx-less approach: derive consensus from pileup instead
    return None


def main():
    for label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
        bam = opener()
        reads = fetch_window(bam)
        site_rows = []
        ref_nms, alt_nms = [], []
        alt_reads = []
        ref_reads = []
        for aln in reads:
            qpos = aln.reference_start
            # locate query position of POS0
            qp = None
            for qq, rr in aln.get_aligned_pairs(matches_only=True):
                if rr == POS0:
                    qp = qq
                    break
            if qp is None:
                continue
            b = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
            qlen = aln.query_length or len(aln.query_sequence)
            end_dist = min(qp, qlen - 1 - qp)
            is_alt = (b == ALT)
            site_rows.append((b, bq, is_alt))
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            if is_alt:
                alt_nms.append(nm)
                alt_reads.append(aln)
            else:
                ref_nms.append(nm)
                ref_reads.append(aln)

        bqs = {b: sorted(bq for bb, bq, _ in site_rows if bb == b) for b in ("A", "C", "G", "T")}
        print(f"== {label} ==")
        print("site base counts:", Counter(b for b, _, _ in site_rows))
        for b in "ACGT":
            v = bqs[b]
            if v:
                print(f"  base {b}: n={len(v)} BQ median={st.median(v)} min={min(v)} max={max(v)} "
                      f"frac<20={sum(1 for x in v if x < 20) / len(v):.3f}")
        print(f"ref NM: n={len(ref_nms)} median={st.median([x for x in ref_nms if x is not None])} "
              f"mean={round(st.mean([x for x in ref_nms if x is not None]), 2)}")
        print(f"alt NM: n={len(alt_nms)} values={alt_nms}")

        # per-read mismatch context for alt reads
        for aln in alt_reads:
            mm = mismatches_vs_ref(aln, None, {POS0: "G"})
            print(f"  alt read {aln.query_name} mapq={aln.mapping_quality} rev={aln.is_reverse} "
                  f"read1={aln.is_read1} start={aln.reference_start+1} len={aln.query_length} "
                  f"NM={aln.get_tag('NM') if aln.has_tag('NM') else '?'} mismatches={mm[:12]}")

        # neighbor scan: count A-support at nearby positions among reads that carry G at site
        print("  neighbor A-support scan (pos, n_A, n_G, A_BQs):")
        for p in range(POS1 - 10, POS1 + 11):
            nA, nG, aq, gq = 0, 0, [], []
            for aln in reads:
                qp = None
                for qq, rr in aln.get_aligned_pairs(matches_only=True):
                    if rr + 1 == p:
                        qp = qq
                        break
                if qp is None:
                    continue
                b = aln.query_sequence[qp].upper()
                bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else -1
                if b == "A":
                    nA += 1; aq.append(bq)
                elif b == "G":
                    nG += 1; gq.append(bq)
            if nA or p == POS1:
                print(f"    {p}: A={nA} G={nG} A_BQ={sorted(aq)}")
        # reference consensus at the site from ref reads themselves (sanity)
        print()


if __name__ == "__main__":
    main()