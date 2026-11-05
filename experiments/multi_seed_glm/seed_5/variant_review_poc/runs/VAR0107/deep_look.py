"""Custom deep-dive for VAR0107 chr14:33969764 T>G. Read-only analysis."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS = "chr14", 33969764  # 1-based
POS0 = POS - 1

def read_detail(sample_name, sam):
    out = []
    raws = []
    for r in sam.fetch(CHROM, POS0 - 60, POS0 + 60):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        pairs = r.get_aligned_pairs()
        # map reference pos -> query idx
        rp2qi = {p[1]: p[0] for p in pairs if p[1] is not None and p[0] is not None}
        if POS0 not in rp2qi:
            continue
        raws.append(r)
        qi = rp2qi[POS0]
        base = seq[qi] if qi < len(seq) else "N"
        bq = quals[qi] if qi < len(quals) else 0
        # mismatch positions (read vs ref) excluding deletions
        mism = []
        for p in pairs:
            if p[1] is None or p[0] is None:
                continue
            refb = r.get_reference_sequence()[p[1] - r.reference_start] if (p[1] - r.reference_start) < len(r.get_reference_sequence()) else None
            qb = seq[p[0]]
            if qb and refb and qb.upper() != refb.upper():
                mism.append((p[1] + 1, qb, refb, quals[p[0]]))
        out.append({
            "sample": sample_name,
            "qname": r.query_name,
            "flag": r.flag,
            "strand": "-" if r.is_reverse else "+",
            "mapq": r.mapping_quality,
            "start1": r.reference_start + 1,
            "mate_start": (r.next_reference_start + 1) if r.next_reference_start >= 0 else None,
            "len": r.query_length,
            "off5": min(qi, len(seq) - 1 - qi),
            "base": base, "bq": bq,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "mismatches": mism,
            "cigar": r.cigarstring,
            "insert_size": r.template_length,
        })
    return out, raws

tumor, tumor_raw = read_detail("tumor", open_tumor())
normal, normal_raw = read_detail("normal", open_normal())

res = {"tumor_alt_reads": [r for r in tumor if r["base"] == "G"],
       "tumor_other": [r for r in tumor if r["base"] not in ("G", "T")],
       "tumor_base_counts": collections.Counter(r["base"] for r in tumor),
       "tumor_n": len(tumor),
       "normal_base_counts": collections.Counter(r["base"] for r in normal),
       "normal_n": len(normal),
       "normal_non_T": [r for r in normal if r["base"] != "T"]}

# local sequence context from reference
sam = None
# get reference base context from reads spanning wider
ctx = collections.Counter()
for rr in open_tumor().fetch(CHROM, POS0 - 5, POS0 + 6):
    r = rr
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    seq = r.query_sequence
    pairs = r.get_aligned_pairs()
    rp2qi = {p[1]: p[0] for p in pairs if p[1] is not None and p[0] is not None}
    if POS0 in rp2qi:
        qi = rp2qi[POS0]
        if qi >= 5 and qi + 5 < len(seq):
            ctx[seq[qi - 5:qi] + "[" + seq[qi] + "]" + seq[qi + 1:qi + 6]] += 1
res["local_context_reflike"] = ctx.most_common(6)

# neighbor SNV-ish noise: count non-ref bases within +/-10 in tumor by position
neigh = collections.defaultdict(collections.Counter)
for r in tumor_raw:
    seq = r.query_sequence
    quals = r.query_qualities
    pairs = r.get_aligned_pairs()
    for p in pairs:
        if p[1] is None or p[0] is None:
            continue
        if POS0 - 10 <= p[1] <= POS0 + 10:
            neigh[p[1] + 1][seq[p[0]]] += 1
res["tumor_window_21bp"] = {p: dict(c) for p, c in sorted(neigh.items()) if len(c) > 1}

print(json.dumps(res, indent=1, default=lambda o: list(o)))
print("\n--- TUMOR ALT READS ---")
for r in res["tumor_alt_reads"]:
    print(json.dumps(r))
print("\n--- TUMOR OTHER (non T/G) ---")
for r in res["tumor_other"]:
    print(json.dumps(r))
print("\n--- TUMOR REF READS mism summary ---")
mismcnt = collections.Counter(len(r["mismatches"]) for r in tumor if r["base"] == "T")  # noqa
print("ref-read mismatch count dist:", dict(sorted(mismcnt.items())))
print("\n--- NORMAL non-T reads ---")
for r in res["normal_non_T"]:
    print(json.dumps(r))