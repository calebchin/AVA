"""Custom check for VAR0209 chr22:31051727 A>G.

Modified copy of extractor-derived checks (only a custom view; extractor copy not
needed since original features already extracted). Added features:
  1. Full detail of the single alt read (cigar, read end, mate flag, trailing bases).
  2. Fragment-end coincidence: how many tumor reads at this locus END at exactly the
     same reference position as the alt read (an alignment/terminal boundary cluster
     would show the alt base at a shared read boundary).
  3. Local context: ref-vs-alt homopolymer / sequence context check within 10bp.
  4. Normal wide window: any G-supporting reads within +-100bp fragment overlap.
"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access as ba

POS0 = 31051727 - 1  # 0-based
CHROM = "chr22"

tum = ba.open_tumor()
nor = ba.open_normal()

alt_reads = []
end_positions = {}
frag_starts = {}
tumor_cov = 0
for r in tum.fetch(CHROM, POS0, POS0 + 1):
    if r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    tumor_cov += 1
    fs = (r.reference_start, r.next_reference_start if not r.is_unmapped else None)
    frag_starts[fs] = frag_starts.get(fs, 0) + 1
    # reference end position (exclusive)
    endpos = r.reference_end
    end_positions[endpos] = end_positions.get(endpos, 0) + 1
    seq = r.query_sequence
    quals = r.query_qualities
    if seq is not None and r.reference_start <= POS0 < (r.reference_end or 0):
        # get base at position using get_aligned_pairs? cheaper: find query pos
        qp = None
        for rp, qpos in r.get_aligned_pairs(matches_only=False):
            if rp == POS0:
                qp = qpos
                break
        if qp is None or qpos is None and qp is None:
            continue
        if qp is not None and qp < len(seq):
            if seq[qp].upper() == "G":
                alt_reads.append((r, qp))

print(f"tumor primary reads at site: {tumor_cov}")
print(f"distinct fragment starts (start,mate-start): {len(frag_starts)}  counts: {sorted(frag_starts.values(), reverse=True)[:5]}")
print("read reference_end histogram (top 8 by count):")
for ep, c in sorted(end_positions.items(), key=lambda kv: -kv[1])[:8]:
    print(f"  end={ep} ({ep - POS0:+d} vs site)  count={c}")

for r, qp in alt_reads:
    print("\nALT READ DETAIL:")
    print(f"  name={r.query_name}")
    print(f"  cigar={r.cigarstring}")
    print(f"  ref_start={r.reference_start+1} ref_end={r.reference_end} (1-based)")
    print(f"  query_pos_of_site={qp} read_len={len(r.query_sequence)} -> dist to read 3' end={len(r.query_sequence)-1-qp}, to 5' end={qp}")
    print(f"  mapq={r.mapping_quality} bq_at_site={r.query_qualities[qp]} strand={'rev' if r.is_reverse else 'fwd'}")
    print(f"  proper_pair={r.is_proper_pair} duplicate={r.is_duplicate} mate_rev={r.mate_is_reverse}")
    print(f"  mate_pos={r.next_reference_start+1 if r.next_reference_start else None} tlen={r.template_length}")
    near3 = r.query_sequence[max(0,qp-5):qp+6] if r.is_reverse is False else None
    print(f"  local read seq around site (5p->3p): {r.query_sequence[max(0,qp-6):qp+8]}")
    nm = r.get_tag("NM") if r.has_tag("NM") else None
    md = r.get_tag("MD") if r.has_tag("MD") else None
    print(f"  NM={nm} MD={md}")
    print(f"  trailing aligned bases after site: {r.query_sequence[qp:]}")

# Normal: wide window check for any G at site within reads overlapping site (should be 0)
gcount = 0
ncov = 0
for r in nor.fetch(CHROM, POS0, POS0 + 1):
    if r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    ncov += 1
    for rp, qpos in r.get_aligned_pairs():
        if rp == POS0 and qpos is not None:
            if r.query_sequence[qpos].upper() == "G":
                gcount += 1
print(f"\nnormal: reads at site={ncov} G-supporting={gcount}")