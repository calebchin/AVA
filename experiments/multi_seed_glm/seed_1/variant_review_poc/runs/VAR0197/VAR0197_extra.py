"""VAR0197 supplementary read-level checks (own copy; shared scripts untouched)."""
import sys, json
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr9", 134617418          # 1-based
pos0 = POS - 1
REF, ALT = "G", "T"
WIN = 30

def primary(reads):
    return [r for r in reads if not r.is_secondary and not r.is_supplementary]

def base_at(r):
    """(base, bq) of the read base at pos0, or None if not spanning."""
    if r.reference_start > pos0 or pos0 >= r.reference_end:
        return None
    qidx = None
    for q, rp in r.get_aligned_pairs():
        if rp == pos0:
            qidx = q
            break
    if qidx is None:
        return None
    seq = r.query_sequence
    if seq is None or qidx >= len(seq):
        return ("N", 0)
    bq = r.query_qualities[qidx] if r.query_qualities is not None and qidx < len(r.query_qualities) else 0
    return (seq[qidx].upper(), bq)

tumor = primary(open_tumor().fetch(CHROM, pos0, pos0 + 1))
normal = primary(open_normal().fetch(CHROM, pos0, pos0 + 1))

# --- 1) independent fragments among tumor alt reads ----------------------------
alt_records = []
for r in tumor:
    b = base_at(r)
    if b and b[0] == ALT:
        alt_records.append(dict(
            qname=r.query_name, strand="-" if r.is_reverse else "+",
            start=r.reference_start + 1, end=r.reference_end,
            mate_start=(r.next_reference_start + 1 if r.next_reference_start else None),
            tlen=r.template_length, bq=b[1], mapq=r.mapping_quality,
            NM=r.get_tag("NM") if r.has_tag("NM") else None,
            MD=r.get_tag("MD") if r.has_tag("MD") else None))

frags = defaultdict(list)
for rec in alt_records:
    frags[rec["qname"]].append(rec)
n_frags = len(frags)
multi = {qn: [dict(strand=x["strand"], start=x["start"]) for x in v]
         for qn, v in frags.items() if len(v) > 1}

# --- 2) window context: any other base positions with >=3 non-consensus reads --
def window_nonref(reads, label):
    per_pos = defaultdict(Counter)
    for r in reads:
        for q, rp in r.get_aligned_pairs():
            if q is None or rp is None:
                continue
            if abs(rp - pos0) <= WIN:
                per_pos[rp][r.query_sequence[q].upper()] += 1
    out = {}
    for rp, c in sorted(per_pos.items()):
        if rp == pos0:
            continue
        refb, altb = c.most_common(1)[0]
        n_alt = sum(n for b, n in c.items() if b != refb)
        if n_alt >= 3:
            out[rp + 1] = dict(ref=refb, counts=dict(c))
    return {label: out}

# --- 3) normal alt-bearing reads (any base != ref G) ---------------------------
norm_nonref = []
for r in normal:
    b = base_at(r)
    if b and b[0] not in (REF, None):
        norm_nonref.append(dict(qname=r.query_name, base=b[0], bq=b[1],
                                strand="-" if r.is_reverse else "+",
                                mapq=r.mapping_quality))

out = dict(
    tumor_primary=len(tumor), normal_primary=len(normal),
    tumor_alt_reads=alt_records, alt_fragments=n_frags,
    alt_reads_per_fragment=multi,
    window_other_positions=window_nonref(tumor, "tumor") | window_nonref(normal, "normal"),
    normal_nonref_reads=norm_nonref,
)
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0197/extra_evidence.json", "w") as f:
    json.dump(out, f, indent=1, default=str)
print("tumor alt reads:", len(alt_records), "| independent fragments:", n_frags)
for k, v in out.items():
    if k != "tumor_alt_reads":
        print(k, "->", json.dumps(v, default=str)[:400])