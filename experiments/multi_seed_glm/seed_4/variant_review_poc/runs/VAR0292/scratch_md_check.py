import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

POS0 = 105771431  # 0-based

def md_read(a):
    md = a.get_tag("MD") if a.has_tag("MD") else None
    return md

def mismatch_positions(a):
    """positions (1-based within read) where base != ref per MD string."""
    md = a.get_tag("MD") if a.has_tag("MD") else None
    if md is None:
        return None
    import re
    out = []
    p = 0
    qpos = 0
    i = 0
    num = ""
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c
        else:
            skip = int(num or 0)
            num = ""
            p += skip
            if c.isalpha():
                out.append((p, qpos + skip, a.is_reverse))
                p += 1
                qpos += skip + 1
                # careful: MD mismatch letters align to query skipping any I in cigar--approximate
            else:
                i_skip = i
                j = i
                while j < len(md) and (md[j].isdigit()):
                    d = ""
                    while j < len(md) and md[j].isdigit():
                        d += md[j]; j += 1
                    p += int(d)
                    if j < len(md) and (md[j] == "I"):
                        j += 1
                    elif j < len(md) and md[j].isalpha():
                        p += 1; j += 1
                i = j
                continue
        i += 1
        if num == "":
            pass
    return out

def gather(bam, tag, only_alt=None):
    print(f"== {tag}")
    for col in bam.pileup("chr14", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            b = a.query_sequence[q].upper()
            if only_alt == "alt" and b != "C":
                continue
            if only_alt == "alt":
                print("  ALT", a.query_name, "NM=", a.get_tag("NM") if a.has_tag("NM") else None,
                      "MD=", md_read(a), "qlen", len(a.query_sequence), "start", a.reference_start, "rev", a.is_reverse)
            elif only_alt is None and b == "C":
                pass
    if only_alt != "alt":
        # ref read samples with NM>0
        n = 0
        for col in bam.pileup("chr14", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                    continue
                q = pr.query_position
                if q is None or a.query_sequence is None:
                    continue
                b = a.query_sequence[q].upper()
                if b == "T" and a.has_tag("NM") and a.get_tag("NM") > 0 and n < 8:
                    n += 1
                    print("  REF", a.query_name, "NM=", a.get_tag("NM"), "MD=", md_read(a),
                          "qlen", len(a.query_sequence), "start", a.reference_start, "rev", a.is_reverse)

bt = bam_access.open_tumor()
gather(bt, "TUMOR ALT", "alt")
gather(bt, "TUMOR REF(nonzero NM)", "n/a")
bt.close()
bn = bam_access.open_normal()
gather(bn, "NORMAL ALT", "alt")
bn.close()