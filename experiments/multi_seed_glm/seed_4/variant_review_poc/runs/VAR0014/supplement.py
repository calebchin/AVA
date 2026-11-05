"""Supplementary custom check for VAR0014 (my own modified view, not the shared script).

Instead of the shared extractor's summary features, this builds a read-name-indexed
view over chr20:144400-144416:
  - majority(base==reference) per position from a pileup (tumor+normal separately),
  - which overlapping reads disagree with the majority at each position,
  - fragment/template start (leftmost end) of each alt-supporting read, and the
    base its mates carry at the locus,
  - base quality of every alt base in context.
Purpose: check whether the ALT-supporting reads are isolated errors with correlated
neighboring mismatches (misaligned read signature) or a coherent population.
"""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr20", 144408       # 1-based
P0 = POS - 1                       # 0-based target
WIN = 8                            # positions P0-WIN .. P0+WIN
start0, end0 = P0 - WIN, P0 + WIN + 1


def per_read_bases(bam):
    """name -> list of (refpos0, base, baseq) over the window, primary reads only."""
    per = {}
    for r in bam.fetch(CHROM, start0, end0):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if r.is_duplicate:
            pass  # still included, flagged
        if r.query_sequence is None:
            continue
        pl = r.get_reference_positions(full_length=True)
        rows = []
        for i, p in enumerate(pl):
            if p is not None and start0 <= p < end0:
                q = r.query_qualities[i] if r.query_qualities is not None else None
                rows.append((p, r.seq[i], q))
        if rows:
            per[r.query_name] = dict(read=r, rows=rows, dup=r.is_duplicate,
                                     pair_start=min(r.reference_start, r.next_reference_start or r.reference_start),
                                     mate_pos=r.next_reference_start, mate_name=r.query_name)
        # also fetch mate info lazily below via next pairs
    return per


def context(label, opener, target):
    bam = opener()
    per = per_read_bases(bam)
    print(f"\n=== {label}: target {'T' if target=='alt' else 'ALL'} reads ===")
    # majority per position
    maj = {}
    for p in range(start0, end0):
        c = collections.Counter()
        for v in per.values():
            for (rp, b, q) in v["rows"]:
                if rp == p:
                    c[b] += 1
        if c:
            maj[p] = c.most_common(1)[0]
    print("majority per pos:", {p + 1: b for p, b in maj.items()})
    # alt reads detail
    alt_reads = []
    for name, v in per.items():
        for (rp, b, q) in v["rows"]:
            if rp == P0 and b == target:
                alt_reads.append((name, v))
                break
    for name, v in alt_reads:
        mm = []
        for (rp, b, q) in v["rows"]:
            if rp != P0 and b != maj[rp][0]:
                mm.append((rp + 1, b, q))
        r = v["read"]
        print(f"  alt {name} strand={'-' if r.is_reverse else '+'} bq@locus={v['rows'][[x[0] for x in v['rows']].index(P0)][2]} "
              f"dup={v['dup']} matePos={r.next_reference_start+1 if r.next_reference_start else '?'} "
              f"NM={r.get_tag('NM') if r.has_tag('NM') else '?'} neighborMismatches={mm}")
    bam.close()


if __name__ == "__main__":
    context("TUMOR alt(C)", open_tumor, "C")
    context("NORMAL alt(C)", open_normal, "C")