"""VAR0268 custom read-level context checks (reads only; no labels/annotations)."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr14", 23248351
POS0 = POS1 - 1
FLANK = 8

def aligned_pairs(r):
    try:
        return r.get_aligned_pairs(with_seq=True)
    except TypeError:
        return [(p[0], p[1], None) for p in r.get_aligned_pairs()]

def profile(bam, name):
    print(f"== {name} ==")
    win_mismatch = collections.Counter()
    reads = []
    for r in bam.fetch(CHROM, POS0 - FLANK, POS0 + FLANK + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        ap = [(q, p, s) for (q, p, s) in aligned_pairs(r) if p is not None and q is not None]
        base_at = dict((p, r.query_sequence[q].upper()) for (q, p, s) in ap)
        ref_at = dict((p, s) for (q, p, s) in ap if s is not None)
        mism = []
        for p in range(POS0 - FLANK, POS0 + FLANK + 1):
            s = ref_at.get(p)
            if p in base_at and s is not None and s.isupper() and base_at[p] != s.upper():
                mism.append((p, s, base_at[p]))
        win_mismatch.update({p: 0 for p in range(POS0 - FLANK, POS0 + FLANK + 1)})
        for p, s, b in mism:
            win_mismatch[p] += 1
        reads.append({
            "start": r.reference_start,
            "name": r.query_name,
            "flag": r.flag,
            "strand": "-" if r.is_reverse else "+",
            "mate_start": r.next_reference_start,
            "template": r.template_length,
            "base_here": base_at.get(POS0, "?"),
            "bq_here": r.query_qualities[r.get_aligned_pairs()[0][0]] if False else None,
            "mism": [(p + 1, b, s) for p, s, b in mism],
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
        })
    print("window mismatch counts (pos:count, +/-8bp):")
    for p in sorted(win_mismatch):
        if win_mismatch[p] and (p != POS0):
            print(f"  chr14:{p+1}: {win_mismatch[p]} reads")
    alt = [x for x in reads if x["base_here"] == "T"]
    ref = [x for x in reads if x["base_here"] == "C"]
    print(f"depth={len(reads)} refC={len(ref)} altT={len(alt)}")
    for x in alt:
        print(f"  ALT start={x['start']} {x['strand']} mate_start={x['mate_start']} tlen={x['template']} "
              f"NM={x['nm']} other_mism={[(p,b,s) for p,b,s in x['mism'] if p != POS0+1]}")
    starts = collections.Counter((x['start'], x['strand']) for x in alt)
    print("alt (start,strand) counts:", dict(starts))
    templates = collections.Counter((x['start'], x['mate_start'], x['template']) for x in alt)
    print("alt (start,mate_start,tlen) template groups:", dict(templates))
    return alt

t = profile(bam_access.open_tumor(), "TUMOR")
n = profile(bam_access.open_normal(), "NORMAL")