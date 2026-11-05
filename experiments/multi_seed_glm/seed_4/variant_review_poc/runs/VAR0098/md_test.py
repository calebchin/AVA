import re, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

POS0 = 127619598 - 1

def md_letters(md):
    out = []; pos = 0  # pos = count of ref bases consumed before this letter (0-based offset)
    for m in re.finditer(r"(\d+)|(\^([ACGTN]+))|([ACGTN])", md):
        if m.group(1): pos += int(m.group(1))
        elif m.group(2): pos += len(m.group(3))
        else: out.append(pos); pos += 1
    return out

for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print("##### %s" % tag)
    # consensus ref base per 0-based position in window, from clean reads (NM==0)
    consensus = {}
    for col in bam.pileup("chr3", POS0-70, POS0+70, stepper="nofilter", max_depth=100000,
                          min_base_quality=0, ignore_overlaps=False):
        c = collections.Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate: continue
            if pr.query_position is None or a.query_sequence is None: continue
            try:
                if int(a.get_tag("NM")) == 0:
                    c[a.query_sequence[pr.query_position].upper()] += 1
            except KeyError:
                pass
        if c: consensus[col.reference_pos] = c.most_common(1)[0][0]
    for col in bam.pileup("chr3", POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate: continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None: continue
            try:
                md = a.get_tag("MD")
            except KeyError: continue
            if md.isdigit(): continue
            rs = a.reference_start
            for off in md_letters(md):
                abs0 = rs + off  # 0-based candidate
                qbase_r2q = None
                for qpos, rpos in a.get_aligned_pairs():
                    if rpos == abs0:
                        qbase_r2q = a.query_sequence[qpos].upper() if qpos is not None else "DEL"
                # also test abs0-1 mapping
                qbase_m1 = None
                for qpos, rpos in a.get_aligned_pairs():
                    if rpos == abs0-1:
                        qbase_m1 = a.query_sequence[qpos].upper() if qpos is not None else "DEL"
                letter = md_letters[md_letters.index(off)] if False else off
                # md letter value: recompute by scanning
            print("  name...len=%d MQ=%d md=%s rs=%d" % (a.query_length, a.mapping_quality, md, rs))
            letvals = []
            pos = 0
            for m in re.finditer(r"(\d+)|(\^([ACGTN]+))|([ACGTN])", md):
                if m.group(1): pos += int(m.group(1))
                elif m.group(2): pos += len(m.group(3))
                else:
                    off = pos; pos += 1
                    for cand_lab, absm in (("off", rs + off), ("off-1", rs + off - 1)):
                        qc = None
                        for qpos, rpos in a.get_aligned_pairs():
                            if rpos == absm:
                                qc = a.query_sequence[qpos].upper() if qpos is not None else "DEL"
                        cons = consensus.get(absm) if cand_lab == "off" else consensus.get(absm - 1)
                        letvals.append((cand_lab, absm + 1, "mdletter=%s" % m.group(4), "query=%s" % qc,
                                        "consensus=%s" % ((cons or "NA"))))
            for v in letvals: print("      ", v)
    bam.close()