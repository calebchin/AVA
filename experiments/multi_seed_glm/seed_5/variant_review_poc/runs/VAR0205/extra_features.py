"""VAR0205 extra read-level features (modified/extended extractor pass).

Based on the shared extract_pileup_features.py (copied to VAR0205_extractor.py);
this scratch pass adds: ref-read NM comparison, per-read mismatch maps (MD tag),
shared-haplotype check among alt reads, mate-overlap support, and a +/-60bp
neighbor-mismatch window profile. Reads only the two alignment files.
"""
import json, os, sys, statistics as st
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 226013, "T", "C"
POS0 = POS1 - 1
WIN = 150


def parse_md_mismatches(aln):
    """Return list of (ref_pos0, ref_base, query_base) for substituion mismatches,
    walked jointly through CIGAR and MD (accurate with M ops; D/S handled)."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    cigar = aln.cigartuples
    if cigar is None:
        return None
    seq = aln.query_sequence
    if seq is None:
        return None
    out = []
    # tokenize MD: numbers, letters (sub), ^(bases) (deletion)
    import re
    ref_cur = aln.reference_start
    q_cur = 0
    toks = re.findall(r"(\d+)|([ACGTNacgtn])|(\^[ACGTNacgtn]+)", md.upper())
    cig_i = 0
    cig_op_len = 0
    ops_at = []  # flattened ops for ref/query walking
    for op, l in cigar:
        for _ in range(l):
            ops_at.append(op)
    # simpler: walk MD ref position and use query offset mapping via cigar M only
    # build ref_pos -> query_pos map for M/=/X ops, skipping I,S,H,D
    qpos_of_ref = {}
    rp = aln.reference_start
    qp = 0
    for op, l in cigar:
        if op in (0, 7, 8):  # M/=/X
            for k in range(l):
                qpos_of_ref[rp + k] = qp + k
            rp += l; qp += l
        elif op in (2,):  # D
            rp += l
        elif op == 4:  # S: consumes query, no ref
            qp += l
        elif op == 1:  # I
            qp += l
        elif op in (5, 6):  # H,P
            pass
    mdp = aln.reference_start
    for num, sub, dele in toks:
        if num:
            mdp += int(num)
        elif sub:
            qp2 = qpos_of_ref.get(mdp)
            if qp2 is not None and qp2 < len(seq):
                out.append((mdp, sub, seq[qp2].upper()))
            mdp += 1
        elif dele:
            mdp += len(dele)
    return out


def window_profile(mis_list):
    """offsets relative to candidate pos for mismatches excluding the variant itself"""
    return [p - POS0 for p, rb, qb in mis_list if not (p == POS0 and qb == ALT)]


def profile(bam, label):
    base = dict(name=label)
    reads = list(bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1))
    prim = []
    for a in reads:
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if a.reference_start is None or a.reference_end is None:
            continue
        if not (a.reference_start <= POS0 < a.reference_end):
            continue
        prim.append(a)

    # base at candidate position for each primary read
    info = []
    for a in prim:
        qpos = None
        rp = a.reference_start
        qp = 0
        for op, l in a.cigartuples:
            if op in (0, 7, 8):
                if rp <= POS0 < rp + l:
                    qpos = qp + (POS0 - rp)
                    break
                rp += l; qp += l
            elif op == 2:
                if rp <= POS0 < rp + l:
                    break
                rp += l
            elif op == 4:
                qp += l
            elif op == 1:
                qp += l
        base_at = None
        if qpos is not None:
            base_at = a.query_sequence[qpos].upper()
        mm = parse_md_mismatches(a)
        nm = a.get_tag("NM") if a.has_tag("NM") else None
        info.append(dict(aln=a, base=base_at, mm=mm, nm=nm,
                         mapq=a.mapping_quality, start=a.reference_start,
                         qname=a.query_name, rev=a.is_reverse))

    ref_r = [r for r in info if r["base"] == REF]
    alt_r = [r for r in info if r["base"] == ALT]
    base["n_alt_in_window"] = len(alt_r)
    base["n_ref_in_window"] = len(ref_r)

    # NM of ref reads (window reads that are REF at candidate and have no other
    # mismatch in window  => clean set) vs all ref reads
    nms_ref = [r["nm"] for r in ref_r if r["nm"] is not None]
    nms_ref_winonly = []
    for r in ref_r:
        if r["mm"] is None:
            continue
        w = window_profile(r["mm"])
        nms_ref_winonly.append(len(w))
    base["ref_read_nm"] = dict(n=len(nms_ref), mean=round(st.mean(nms_ref), 2) if nms_ref else None,
                               median=st.median(nms_ref) if nms_ref else None)
    base["ref_read_other_mismatch_count"] = dict(
        n=len(nms_ref_winonly), mean=round(st.mean(nms_ref_winonly), 2) if nms_ref_winonly else None,
        median=st.median(nms_ref_winonly) if nms_ref_winonly else None,
        frac_with_0=round(sum(1 for x in nms_ref_winonly if x == 0) / len(nms_ref_winonly), 3) if nms_ref_winonly else None)

    # alt reads: mismatches besides the variant
    alt_detail = []
    for r in alt_r:
        w = window_profile(r["mm"]) if r["mm"] is not None else None
        others = [(p - POS0, rb, qb) for p, rb, qb in (r["mm"] or []) if not (p == POS0 and qb == ALT)]
        # mate check
        mate_ok = None
        try:
            m = r["aln"].mate()
            mp = r["aln"].next_reference_start
            mate_ok = (m.reference_name if m else None, m.query_sequence if m else None)
        except Exception:
            pass
        alt_detail.append(dict(qname=r["qname"], start=r["start"], rev=r["rev"], mapq=r["mapq"],
                               nm=r["nm"], other_mm=others,
                               softclip=sum(l for op, l in r["aln"].cigartuples if op == 4),
                               ins=sum(l for op, l in r["aln"].cigartuples if op == 1),
                               end_dist=None))
    base["alt_details"] = alt_detail

    # shared non-variant mismatches among alt reads (haplotype/paralog signal)
    shared = Counter()
    for r in alt_r:
        if r["mm"] is None:
            continue
        for o in window_profile(r["mm"]):
            shared[o] += 1
    base["alt_shared_other_mismatches"] = dict(shared.most_common(15))

    # same for ref reads
    sharedr = Counter()
    for r in ref_r:
        if r["mm"] is None:
            continue
        for o in window_profile(r["mm"]):
            sharedr[o] += 1
    base["ref_shared_other_mismatches"] = dict(sharedr.most_common(15))

    # window mismatch profile: for each read, count mismatches in window (excluding variant)
    base["alt_frac_with_other_mm"] = (
        round(sum(1 for r in alt_r if r["mm"] is not None and window_profile(r["mm"])) / len(alt_r), 3) if alt_r else None)
    return base


def mate_support(bam, label):
    """For each alt read: find its mate (by name) and check mate base at POS if overlapping."""
    out = []
    names = set()
    altr = []
    for a in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if a.reference_start is None or a.reference_end is None or not (a.reference_start <= POS0 < a.reference_end):
            continue
        rp = a.reference_start; qp = 0; qpos = None
        for op, l in a.cigartuples:
            if op in (0, 7, 8):
                if rp <= POS0 < rp + l:
                    qpos = qp + (POS0 - rp); break
                rp += l; qp += l
            elif op == 2:
                if rp <= POS0 < rp + l:
                    break
                rp += l
            elif op == 4:
                qp += l
            elif op == 1:
                qp += l
        b = a.query_sequence[qpos].upper() if qpos is not None else None
        if b == ALT:
            names.add(a.query_name)
            altr.append(a)
    for a in altr:
        try:
            m = a.mate()
        except Exception:
            out.append(dict(qname=a.query_name, mate="missing")); continue
        d = dict(qname=a.query_name, mate_is_rev=m.is_reverse if m else None,
                 mate_mapq=m.mapping_quality if m else None)
        # mate base if mate overlaps POS
        if m and m.reference_start is not None and m.reference_end is not None and m.reference_start <= POS0 < m.reference_end:
            rp = m.reference_start; qp = 0; qpos = None
            if m.cigartuples:
                for op, l in m.cigartuples:
                    if op in (0, 7, 8):
                        if rp <= POS0 < rp + l:
                            qpos = qp + (POS0 - rp); break
                        rp += l; qp += l
                    elif op == 2:
                        if rp <= POS0 < rp + l:
                            break
                        rp += l
                    elif op == 4:
                        qp += l
                    elif op == 1:
                        qp += l
            d["mate_base_at_pos"] = m.query_sequence[qpos].upper() if qpos is not None and m.query_sequence else None
        else:
            d["mate_base_at_pos"] = "no_overlap"
        d["mate_mate_start"] = m.reference_start if m else None
        out.append(d)
    return out


rep = {}
bt = bam_access.open_tumor()
rep["tumor"] = profile(bt, "tumor")
rep["tumor_mates"] = mate_support(bt, "tumor")
bt.close()
bn = bam_access.open_normal()
rep["normal"] = profile(bn, "normal")
rep["normal_mates"] = mate_support(bn, "normal")
bn.close()

outp = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_features.json")
with open(outp, "w") as fh:
    json.dump(rep, fh, indent=2, default=str)
print("wrote", outp)
print(json.dumps(rep["tumor"]["ref_read_nm"]))
print(json.dumps(rep["tumor"]["ref_read_other_mismatch_count"]))
print("alt other-mm frac:", rep["tumor"]["alt_frac_with_other_mm"])
print("shared other mm (alt reads):", json.dumps(rep["tumor"]["alt_shared_other_mismatches"]))
print("shared other mm (ref reads):", json.dumps(rep["tumor"]["ref_shared_other_mismatches"]))
print("--- tumor alt details ---")
for d in rep["tumor"]["alt_details"]:
    print(d)
print("--- tumor mate support ---")
for d in rep["tumor_mates"]:
    print(d)
print("--- normal alt details ---")
for d in rep["normal"]["alt_details"]:
    print(d)
print("--- normal mate support ---")
for d in rep["normal_mates"]:
    print(d)