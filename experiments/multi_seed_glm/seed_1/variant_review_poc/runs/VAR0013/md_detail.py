import sys, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr19", 11556735, "T", "C"
POS0 = POS1 - 1

targets = [
    "K00139:315:HKKFGBBXX:3:1202:22203:13763",
    "K00139:315:HKKFGBBXX:3:2115:23594:38956",
    "K00139:315:HKKFGBBXX:1:2117:27938:49223",
]

def md_positions(a):
    md = a.get_tag("MD")
    rp = a.reference_start + 1
    qi = 0
    out = []
    # parse token stream preserving order
    for m in re.finditer(r"(\d+)|([ACGTN])|(\^[ACGTRYSWKMBDHVN]+)", md):
        if m.group(1):
            k = int(m.group(1)); rp += k; qi += k
        elif m.group(2):
            # mismatch: need read base at query offset qi
            out.append((rp, qi, m.group(2)))
            rp += 1; qi += 1
        else:
            d = len(m.group(3)) - 1
            rp += d
    ifaces = {}
    for p, pair_q in a.get_aligned_pairs():
        if pair_q is not None:
            ifaces[pair_q] = p + 1
    return [(rp, qi2, rb_exp, a.query_sequence[qi2].upper() if qi2 < len(a.query_sequence) else "?")
            for (rp, qi2, rb_exp) in out]

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    for a in bam.fetch(CHROM, POS0 - 5, POS0 + 6):
        if a.query_name in targets and not a.is_secondary and not a.is_supplementary:
            print(tag, a.query_name, "cig", a.cigarstring, "MD", a.get_tag("MD"),
                  "NM", a.get_tag("NM"), "mq", a.mapping_quality,
                  "mismatches (refpos, into_read, expected_ref, read_base):",
                  md_positions(a))
    bam.close()