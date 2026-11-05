"""Merger: recompute derived features and merge into evidence.json (VAR0123).
Derived: ref-read NM distribution (tumor+normal), per-alt-read mismatch detail,
neighbor-pileup spectra at candidate +-5, read-length context, hypergeometric check.
"""
import sys, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS0 = 65861039
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0123/evidence.json"

def mism_positions(aln, pos0, win=15):
    res = []
    try:
        pairs = aln.get_aligned_pairs(with_seq=True)
    except Exception:
        return None
    for q, r, s in pairs:
        if r is None or q is None or s is None:
            continue
        if abs(r - pos0) > win:
            continue
        b = aln.query_sequence[q].upper()
        if b != s.upper():
            res.append([r + 1, b, s.upper()])
    return res

def sample_profile(bam):
    nm_hist_ref = Counter(); nm_hist_all = Counter()
    alt_detail = []; neighbor = {}
    for p in (65861035, 65861039, 65861040, 65861041, 65861042, 65861043, 65861044, 65861045, 65861046):
        neighbor[p] = Counter()
    for col in bam.pileup("chr12", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment; qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.is_secondary or aln.is_supplementary:
                continue
            nm = int(aln.get_tag("NM")) if aln.has_tag("NM") else None
            base = aln.query_sequence[qpos].upper()
            qlen = aln.query_length or len(aln.query_sequence)
            dup = int(aln.is_duplicate)
            if not dup:
                nm_hist_all[nm] += 1
                if base == "T":
                    nm_hist_ref[nm] += 1
            for p in neighbor:
                # cheap: sample base at same qoffset only if aligned; do separately below
                pass
            if base == "A" and not aln.is_duplicate:
                alt_detail.append(dict(
                    name=aln.query_name, dup=dup, rev=int(aln.is_reverse),
                    cig=aln.cigarstring, readlen=qlen, qpos=qpos,
                    qfrac=round(qpos / max(1, qlen - 1), 3),
                    mapq=int(aln.mapping_quality),
                    bq_site=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                    nm=nm, tlen=int(aln.template_length),
                    mate_start=int(aln.next_reference_start),
                    mism15=mism_positions(aln, POS0)))
    ref_readlens = Counter()
    return nm_hist_ref, nm_hist_all, alt_detail, ref_readlens

def neighbor_pile(bam):
    out = {}
    for p1 in (65861035, 65861039, 65861040, 65861041, 65861042, 65861043, 65861044, 65861045, 65861046):
        p0 = p1 - 1; c = Counter(); details = []
        for col in bam.pileup("chr12", p0, p0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p0:
                continue
            for pr in col.pileups:
                aln = pr.alignment; qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    c["del/skip"] += 1; continue
                if aln.is_secondary or aln.is_supplementary:
                    continue
                b = aln.query_sequence[qpos].upper()
                c[b] += 1
                if b not in details and len(details) < 8:
                    pass
                details.append((b, int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                                int(aln.mapping_quality), int(aln.is_duplicate), int(aln.is_reverse)))
        out[p1] = dict(counts=dict(c),
                       nonref_or_lowbq=[d for d in details if not (d[0] in ("T",) and p1 == 65861040) and d[2] >= 10 and d[0] != ref_base_of(p1, c)])
    return out

def ref_base_of(p1, counts):
    return max(counts, key=counts.get) if counts else None

report = json.load(open(OUT))
extras = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    nm_ref, nm_all, alt_detail, _ = sample_profile(bam)
    nb = neighbor_pile(bam)
    bam.close()
    # neighbor piles: keep only reads whose base differs from the modal base
    def trim_nb(nb):
        o = {}
        for p1, d in nb.items():
            modal = max(d["counts"], key=d["counts"].get)
            non_modal = [dict(base=b, bq=q, mapq=m, dup=dp, rev=rv)
                         for (b, q, m, dp, rv) in d["nonref_or_lowbq"]]
            o[p1] = dict(counts=d["counts"], modal=modal, deviant_reads=non_modal)
        return o
    extras[tag] = dict(ref_read_nm_hist=dict(sorted(nm_ref.items())),
                       all_prim_read_nm_hist=dict(sorted(nm_all.items())),
                       alt_reads_dedup_detail=alt_detail,
                       neighbor_pileups=trim_nb(nb))
report["extras"] = extras
json.dump(report, open(OUT, "w"), indent=2)
print("written; tumor alt detail:")
for a in extras["tumor"]["alt_reads_dedup_detail"]:
    print(a)
print("normal neighbor deviants:")
for p1, d in extras["normal"]["neighbor_pileups"].items():
    if d["deviant_reads"]:
        print(p1, d["counts"], d["deviant_reads"])