import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

VPOS0 = 70449439

def get_tag(aln, t):
    try:
        return aln.get_tag(t)
    except KeyError:
        return None

def md_positions(md):
    # returns list of (refpos0, refbase_plus, readbase_plus) mismatches via MD
    import re
    out = []
    i = 0; rp = 0; mds = re.finditer(r'(\d+)|(\^[ACGTNacgtn]+)|([ACGTNacgtn])', md)
    toks = [(m.group(1), m.group(2), m.group(3)) for m in mds]
    for num, dele, mis in toks:
        if num:
            rp += int(num)
        elif dele:
            n = len(dele) - 1
            out.append((None, None, "DEL"))
            rp += n
        elif mis:
            out.append(("MIS", None, None))
            rp += 1
    return out

def md_detail(aln, md, seq):
    # full parse returning per-mismatch refpos and bases (both aligned-forward)
    import re
    res = []
    rp = aln.reference_start
    qp = 0
    pos = 0
    cig = aln.cigartuples
    md_i = 0
    toks = [(m.group(0)) for m in re.finditer(r'(\d+)|(\^[A-Za-z]+)|([A-Za-z])', md)]
    qoff = 0
    for tok in toks:
        if tok[0].isdigit():
            n = int(tok)
            qoff += n
        elif tok[0] == '^':
            n = len(tok) - 1
        else:
            n = 1
            res.append((qoff, tok.upper()))
            qoff += 1
    return res  # (query_offset, ref_base_at_mismatch, forward oriented)

def scan(bam, name, want_alt=True):
    print(f"=== {name} ===")
    for col in bam.pileup("chr15", VPOS0, VPOS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            seq = aln.query_sequence or ""
            qpos = pr.query_position
            if qpos is None or qpos >= len(seq):
                base = "?"
            else:
                base = seq[qpos].upper()
            md = get_tag(aln, "MD")
            nm = get_tag(aln, "NM")
            mism = md_detail(aln, md, seq) if md else []
            rel = [(q, rb, (seq[q].upper() if q < len(seq) else "?"),
                    "VARIANT" if aln.reference_start + q == VPOS0 else "")
                   for q, rb in mism]
            line = (f"{base} start={aln.reference_start} strand={'-' if aln.is_reverse else '+'} "
                    f"NM={nm} cigarsub={md} mismatches=[{'; '.join(f'q{q}:ref{rb}>read{ab}{tag}' for q, rb, ab, tag in rel)}]")
            if (base == "G") == want_alt:
                print(line)

scan(bam_access.open_tumor(), "TUMOR")
scan(bam_access.open_normal(), "NORMAL")
