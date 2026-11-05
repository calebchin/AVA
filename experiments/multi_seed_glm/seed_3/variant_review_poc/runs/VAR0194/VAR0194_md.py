"""VAR0194 follow-up #2: use MD tags to list true mismatches (incl. the ALT read) and
check for T-mismatch context in ref reads near the locus."""
import sys, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr6", 152157933, "G", "T"


def md_mismatches(rec):
    """return list of (refpos, observed_base) for true mismatches, using MD tag."""
    md = rec.get_tag("MD") if rec.has_tag("MD") else None
    if md is None:
        return None
    out = []
    rp = rec.reference_start
    qi = 0
    tokens = re.findall(r"(\d+)|([ACGTNacgtn]+)|(\^([A-Za-z]+))", md)
    seq = rec.query_sequence or ""
    cig = rec.cigartuples or []
    ci = 0
    # iterate md tokens over reference; query advances only on M ops
    num = 0
    for num_txt, sub, ins_txt, ins_bases in tokens:
        if num_txt:
            n = int(num_txt)
            rp += n
            # advance query by n through M ops
            adv = 0
            while adv < n:
                op, ln = cig[ci]
                if op in (0, 7, 8):
                    take = min(ln, n - adv)
                    qp_start = qi
                    qi += take
                    adv += take
                    if take == ln:
                        ci += 1
                    else:
                        cig[ci] = (op, ln - take)
                elif op in (2, 3):
                    if ln <= n - adv:
                        adv += ln
                        rp += 0  # already accounted: deletions are encoded in md as ^; skip
                        ci += 1
                    else:
                        break
                else:
                    break
        elif sub:
            # sub is at current ref position: the query base at that M slot
            if cig and cig[ci][0] in (0, 7, 8):
                b = seq[qi].upper()
                out.append((rp, b))
                qi += 1
                rp += 1
                if cig[ci][1] == 1:
                    ci += 1
                else:
                    cig[ci] = (cig[ci][0], cig[ci][1] - 1)
            else:
                rp += 1
        elif ins_txt:
            rp += len(ins_bases)
    return out


for label, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    bam = opener()
    print(f"== {label} ==")
    n_alt_reads = 0
    n_ref_reads_T_near = 0
    n_ref_reads_any_mm = 0
    total = 0
    for rec in bam.fetch(CHROM, POS - 1, POS):
        if rec.is_secondary or rec.is_supplementary or rec.is_duplicate:
            continue
        total += 1
        mm = md_mismatches(rec)
        if mm is None:
            continue
        hit = [p for p, b in mm if p == POS - 1]
        if hit:
            n_alt_reads += 1
            d = [p - (POS - 1) for p, b in mm]
            print(f"  read {rec.query_name} hits locus; mismatch dists(nm={rec.get_tag('NM')} if tagged): {d} "
                  f"bases={[b for p, b in mm]}")
        else:
            near = [((p - (POS - 1)), b, dict(mm)[p]) for p, b in mm if abs(p - (POS - 1)) <= 10]
            anymm = len(mm)
            if anymm:
                n_ref_reads_any_mm += 1
            if near:
                n_ref_reads_T_near += 1
                if n_ref_reads_T_near <= 6:
                    print(f"  ref read {rec.query_name} near-locus T mismatches (dist,base): {near}")
    print(f"  reads checked={total} alt-hits={n_alt_reads} ref-with-any-mismatch={n_ref_reads_any_mm} "
          f"ref-with-T-mismatch<=10bp={n_ref_reads_T_near}")