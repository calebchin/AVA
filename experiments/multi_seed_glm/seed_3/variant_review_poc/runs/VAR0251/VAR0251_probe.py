"""Custom probe for VAR0251 chr9:61533648 T>G.

Extra views beyond the stock extractor:
  1. full per-read detail for every tumor read at the locus (incl. alt reads):
     cycle position of the alt base, CIGAR, flags, mate, 10bp sequence context
     around the alt base with per-base qualities.
  2. window scan [-50,+50]bp for OTHER non-ref alleles in tumor vs normal
     (clustered-context-error check).
  3. cycle position distribution of alt bases (read-end / cycle bias check).
"""
import sys
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr9", 61533648, "T", "G"
REGION = (CHROM, POS - 51, POS + 50)

tum = open_tumor()
nor = open_normal()

print("=" * 80)
print("A. TUMOR per-read detail at chr9:61533648")
print("=" * 80)
alt_rows = []
other_ct = Counter()
for r in tum.fetch(CHROM, POS - 1, POS):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    quals = r.query_qualities
    seq = r.query_sequence
    refpos = r.reference_start
    # map query offset for the locus
    off = None
    for qp, rp in r.get_aligned_pairs():
        if rp == POS - 1 and qp is not None:
            off = qp
            break
    if off is None:
        continue
    base = seq[off] if seq[off:].__len__() else "N"
    bq = quals[off]
    other_ct[base] += 1
    tag = "ALT" if base == ALT else ("ref" if base == REF else "OTHER")
    row = dict(
        kind=tag, strand="-" if r.is_reverse else "+", mapq=r.mapping_quality,
        refpos=refpos, cigar=r.cigarstring,
        bq=int(bq), nm=r.get_tag("NM") if r.has_tag("NM") else None,
        cig=r.cigarstring, qstart=r.query_alignment_start, off=off,
        cycle=off + 1, qlen=len(seq), mate_ref=[x for x in (r.next_reference_name,)]
        and r.next_reference_name or None, mate_pos=r.next_reference_start,
        pairflag=["dup" if r.is_duplicate else "", "proc" if r.is_proper_pair else "",
                  "sec" if r.is_secondary else "", "supp" if r.is_supplementary else "",
                  "qcfail" if r.is_qcfail else ""],
        refname=tum.get_reference_name(r.reference_id),
    )
    lo, hi = max(0, off - 10), min(len(seq), off + 11)
    row["ctx"] = ("" if r.is_reverse else "")
    row["ctx"] = seq[lo:hi]
    row["ctxq"] = list(quals[lo:hi])
    if tag == "ALT":
        alt_rows.append(row)

for i, row in enumerate(alt_rows, 1):
    print(f"alt#{i}: kind={row['kind']} strand={row['strand']} mapq={row['mapq']} "
          f"bq={row['bq']} nm={row['nm']} cigar={row['cig']} "
          f"cycle={row['cycle']}/{row['qlen']} qstart={row['qstart']}")
    print(f"   refstart={row['refpos']} mate={row['mate_ref']}:{row['mate_pos']} flags={[f for f in row['pairflag'] if f]}")
    print(f"   ctx(seq)={row['ctx']} ctx(Q)={[int(q) for q in row['ctxq']]}")

print("tumor base counts (incl. duplicates etc.):", dict(other_ct))

print()
print("=" * 80)
print("B. window scan -50..+50 : non-ref alleles per sample")
print("=" * 80)
for name, sam in (("tumor", tum), ("normal", nor)):
    print(f"-- {name} --")
    pos_ct = defaultdict(Counter)
    for r in sam.fetch(REGION[0], REGION[1], REGION[2]):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        quals = r.query_qualities
        seq = r.query_sequence
        if not seq:
            continue
        for qp, rp in r.get_aligned_pairs():
            if rp is None or qp is None or rp < REGION[1] or rp > REGION[2]:
                continue
            if not (r.reference_start <= rp == rp):  # trivial
                continue
            if not (rp <= r.reference_end - 1 if r.reference_end else True):
                continue
            b = seq[qp]
            if b in "ACGT" and quals[qp] >= 20:
                pos_ct[rp + 1][b] += 1
    for p in sorted(pos_ct):
        c = pos_ct[p]
        tot = sum(c.values())
        for b, n in sorted(c.items(), key=lambda kv: -kv[1]):
            if b != REF and p != POS:
                print(f"   pos={p} {b}: {n}/{tot}")
            elif p == POS:
                print(f"   pos={p} (cand) {b}: {n}/{tot}")

tum.close()
nor.close()