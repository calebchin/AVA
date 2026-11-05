"""VAR0059 deep-dive v2. Notes:
- BAM SEQ is reference-oriented even for reverse-strand reads: use stored bases directly.
- Focus: fragment identity of the 3 alt reads, mate confirmation, mismatch clustering,
  read-position spread, and the true local context.
"""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr11", 63614859, "C", "A"
POS0 = POS - 1

def fetch(bam, start0, end0):
    return [r for r in bam.fetch(CHROM, start0, end0)
            if not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate)]

def base_at(r, pos0):
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        if rpos == pos0:
            return r.query_sequence[qpos], r.query_qualities[qpos]
        if rpos > pos0:
            return None
    return None

def mismatches(r, w0, w1):
    out = []
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        if rpos is None or not (w0 <= rpos < w1):
            continue
        rb = r.query_sequence[qpos]
        out.append((rpos + 1, rb, r.query_qualities[qpos]))
    return out

tb = open_tumor(); nb = open_normal()

# --- pileup at site, tumor ---
for name, bam in (("TUMOR", tb), ("NORMAL", nb)):
    reads = fetch(bam, POS0 - 300, POS0 + 300)
    col = collections.Counter()
    strand = collections.Counter()
    for r in reads:
        b = base_at(r, POS0)
        if b:
            col[b[0]] += 1
            strand["+" if not r.is_reverse else "-"] += 1
    print(f"{name} site bases: {dict(col)}  strand: fwd={strand['+']} rev={strand['-']}")

# --- alt read detail + fragment identity ---
reads = fetch(tb, POS0 - 400, POS0 + 400)
alt = [(r, base_at(r, POS0)) for r in reads]
alt = [(r, b) for r, b in alt if b and b[0] == ALT]
print(f"\nTUMOR alt reads: {len(alt)}")
for r, (b, bq) in alt:
    print(f"  {r.query_name} strand={'-' if r.is_reverse else '+'} mapq={r.mapping_quality} "
          f"NM={r.get_tag('NM') if r.has_tag('NM') else '?'} bq={bq} "
          f"start={r.reference_start+1} end={r.reference_end} tlen={r.template_length} "
          f"end_dist={min(r.reference_end-POS, POS-r.reference_start+1)} cigar={r.cigarstring[:50]}")

# fragment starts among alt reads are all distinct? check pairs by template_length/qname
qnames = [r.query_name for r, _ in alt]
print("alt qnames:", qnames)
tlens = sorted(abs(r.template_length) for r, _ in alt)
print("alt |tlen| values (pair-mates of same fragment share |tlen| pairs):", tlens)

# --- mate confirmation ---
print("\nMate check:")
for r, (b, bq) in alt:
    if r.mate_is_unmapped:
        print(f"  {r.query_name}: mate unmapped")
        continue
    mr = r.next_reference_start
    mates = [x for x in fetch(tb, mr, mr + 1)
             if x.query_name == r.query_name and x.reference_start == mr]
    for m in mates:
        mb = base_at(m, POS0)
        covers = m.reference_start + 1 <= POS <= m.reference_end
        print(f"  {r.query_name} mate: covers={covers} base@site={mb[0] if mb else None} "
              f"bq={mb[1] if mb else None} strand={'-' if m.is_reverse else '+'} "
              f"mapq={m.mapping_quality} NM={m.get_tag('NM') if m.has_tag('NM') else '?'} "
              f"start={m.reference_start+1} end={m.reference_end}")

# --- mismatch clustering on alt vs ref reads (tumor) ---
print("\nPer-read mismatch counts vs reference across full read (NM) and in +/-10bp window around site:")
def window_mms(r, w0=POS0-10, w1=POS0+11):
    n = 0; det = []
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        if rpos is None or not (w0 <= rpos < w1):
            continue
        rb = r.query_sequence[qpos]
        # reference base at rpos via pileup majority recomputed once
        det.append((rpos+1, rb))
        n += 1
    return det

print("alt reads:")
for r, (b, bq) in alt:
    det = window_mms(r)
    print(f"  {r.query_name}: {det}")

# --- true local context: majority of stored (ref-oriented) bases, tumor ---
reads = fetch(tb, POS0 - 12, POS0 + 12)
ctx = []
for d in range(-10, 11):
    col = collections.Counter()
    for r in reads:
        binfo = base_at(r, POS0 + d)
        if binfo and binfo[1] >= 25:
            col[binfo[0]] += 1
    tot = sum(col.values())
    ctx.append(max(col, key=col.get) if tot else "N")
    print(f"  {d:+d}: {dict(col)}")
print("context -10..+10 (ref-oriented):", "".join(ctx[:10]), "[", ctx[10], "]", "".join(ctx[11:]))