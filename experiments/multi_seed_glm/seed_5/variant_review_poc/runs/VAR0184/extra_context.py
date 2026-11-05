"""Extra read-level context for VAR0184 chr2:227732226 G>T.
Features beyond the shared extractor:
  - non-alt mismatch profile of REF reads at this site (base composition / error context)
  - alt reads' mate support: does the mate overlap the locus and also show T?
  - alt reads' NM details: what positions differ from ref besides the variant
  - cycle position of the alt base along the read
  - nearby low-freq mismatches in a +-50bp window (context artifact check)
  - mean mismatch count of ref reads at this site (background error rate)
Run with: python -I (sys.path set inline to the read-only scripts dir).
"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 227732225, "G", "T"  # 0-based pos
WIN = 50

def summarize(name, pf):
    bam = pf()
    it = bam.fetch(CHROM, POS - WIN, POS + WIN + 1)
    site_alt = site_ref = 0
    ref_read_mismatch_pos = {}
    alt_info = []
    others = {}
    for r in it:
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if not (r.reference_start <= POS < r.reference_end):
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        offs = r.get_aligned_pairs(matches_only=True)
        base_at_site = None
        site_off = None
        mismatch_pos = []
        for qpos, rpos in offs:
            if rpos == POS:
                base_at_site = seq[qpos]
                site_off = qpos
            b = seq[qpos]
            rb = bam.get_reference_sequence(rpos).upper() if hasattr(bam, "get_reference_sequence") else None
            if rb and b.upper() != rb and rpos != POS:
                mismatch_pos.append((rpos - POS, b.upper(), int(qual[qpos])))
                ref_read_mismatch_pos[rpos - POS] = ref_read_mismatch_pos.get(rpos - POS, 0) + 1
        if base_at_site is None:
            continue
        if base_at_site.upper() == ALT:
            site_alt += 1
            mq = r.mapping_quality
            # mate overlap check
            mate_overlaps = False
            mate_alt = None
            if r.is_proper_pair and not r.is_unmapped:
                try:
                    m = bam.mate(r)
                except ValueError:
                    m = None
                if m is not None and not m.is_unmapped and m.reference_start <= POS < m.reference_end:
                    mate_overlaps = True
                    moffs = m.get_aligned_pairs(matches_only=True)
                    for qpos, rpos in moffs:
                        if rpos == POS:
                            mate_alt = m.query_sequence[qpos].upper() == ALT
            alt_info.append(dict(
                strand="-" if r.is_reverse else "+",
                site_bq=int(qual[site_off]),
                mq=mq,
                cycle=site_off + 1,
                read_len=r.query_length,
                nm=r.get_tag("NM") if r.has_tag("NM") else None,
                mismatches=mismatch_pos,
                mate_overlaps=mate_overlaps,
                mate_alt=mate_alt,
                start=r.reference_start,
                name=r.query_name,
            ))
        elif base_at_site.upper() == REF:
            site_ref += 1
        else:
            others[base_at_site.upper()] = others.get(base_at_site.upper(), 0) + 1
    print(f"=== {name} ===")
    print(f"site: ref={site_ref} alt={site_alt} other={others}")
    print(f"non-site mismatch positions among ALL reads (offset:count): "
          f"{dict(sorted(ref_read_mismatch_pos.items()))}")
    for a in alt_info:
        print(f"  alt {a['name']} strand={a['strand']} bq={a['site_bq']} mq={a['mq']} "
              f"cycle={a['cycle']}/{a['read_len']} nm={a['nm']} "
              f"mate_overlap={a['mate_overlaps']} mate_alt={a['mate_alt']} "
              f"start={a['start']} other_mm={a['mismatches']}")
    bam.close()

summarize("TUMOR", open_tumor)
summarize("NORMAL", open_normal)