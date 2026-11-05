"""Supplemental read-level checks for VAR0032 chr16:14031338 G>A (my own copy/workdir only).
Adds: (1) reference context +-10bp around locus from read consensus, (2) per-read window
detail for alt reads: other mismatches/indels within +-15bp, read cycle position,
(3) tumor alt fraction by read position / mates' support, (4) normal window scan for
any low-level alt evidence.
"""
import sys, json, collections
SCR = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCR)
from bam_access import open_tumor, open_normal
import pysam

POS = 14031338  # 1-based
POS0 = POS - 1
WIN = 15

out = {"locus": "chr16:14031338 G>A"}

def scan(bam, label):
    rec = {"label": label}
    bamiter = bam.fetch("chr16", POS0 - 40, POS0 + 41)
    reads = [r for r in bamiter if not r.is_secondary and not r.is_supplementary and not r.is_duplicate]
    # per-read window: count mismatches to expected-ref pattern (we don't have fasta; instead
    # count indel operations and record the read's base at the locus and neighbors)
    indel_near = 0
    window_detail = []
    for r in reads:
        if r.reference_start > POS0 or r.reference_end is None or r.reference_end <= POS0:
            continue
        pairs = r.get_aligned_pairs()
        base = None
        for qp, rp in pairs:
            if rp == POS0 and qp is not None:
                base = r.query_sequence[qp]
        # indel ops overlapping POS0-WIN..POS0+WIN
        hit_indel = 0
        cig = r.cigartuples
        refpos = r.reference_start
        for op, oplen in cig:
            if op in (0, 7, 8):
                refpos += oplen
            elif op in (1, 4):
                pass  # insertion/softclip: no ref advance
            elif op in (2, 3):
                if refpos <= POS0 + WIN and refpos + oplen >= POS0 - WIN:
                    hit_indel += 1
                refpos += oplen
        if hit_indel:
            indel_near += 1
    rec["reads_overlapping"] = len(reads)
    rec["reads_with_indel_within_%dbp" % WIN] = indel_near

    # allele counts again but only non-dup, and split by first/second-in-pair and cycle quartile
    counts = collections.Counter()
    cycles = {"ref": [], "alt": []}
    mates = collections.Counter()
    for r in reads:
        if r.reference_start > POS0 or r.reference_end is None or r.reference_end <= POS0:
            continue
        b = None
        for qp, rp in r.get_aligned_pairs():
            if rp == POS0 and qp is not None:
                b = r.query_sequence[qp]
        if b is None:
            continue
        counts[b] += 1
        cyc = None
        for qp, rp in r.get_aligned_pairs():
            if rp == POS0 and qp is not None:
                cyc = qp / (r.infer_query_length() or 1)
        key = "alt" if b == "A" else "ref"
        if cyc is not None:
            cycles[key].append(round(cyc, 3))
        mates["alt" if key == "alt" else "ref"] += 1
    rec["base_counts_nondup"] = dict(counts)
    rec["alt_cycle_frac"] = {"n": len(cycles["alt"]), "values": cycles["alt"],
                             "mean": sum(cycles["alt"]) / len(cycles["alt"]) if cycles["alt"] else None}
    rec["ref_cycle_mean"] = sum(cycles["ref"]) / len(cycles["ref"]) if cycles["ref"] else None

    # alt-support among read1 vs read2 (independent fragments): if both mates of a fragment
    # overlap and support alt, that's corroboration; if only one, check the other mate's base.
    frag = {}
    for r in reads:
        if r.reference_start > POS0 or r.reference_end is None or r.reference_end <= POS0:
            continue
        b = None
        for qp, rp in r.get_aligned_pairs():
            if rp == POS0 and qp is not None:
                b = r.query_sequence[qp]
        if b is None:
            continue
        frag.setdefault(r.query_name, []).append((r.is_read2, b))
    alt_frag_both = alt_frag_one = 0
    for qname, obs in frag.items():
        altobs = [b for _, b in obs if b == "A"]
        if altobs and len(altobs) == len(obs):
            alt_frag_both += 1
    rec["fragments_overlapping"] = len(frag)
    rec["fragments_all_reads_alt"] = alt_frag_both
    out[label] = rec

scan(open_tumor(), "tumor")
scan(open_normal(), "normal")

# reference context: consensus of ref reads (all reads, majority base at each pos +-10)
bam = open_tumor()
ctx = {}
for p in range(POS0 - 10, POS0 + 11):
    c = collections.Counter()
    for r in bam.fetch("chr16", p, p + 1):
        if r.is_secondary or r.is_supplementary:
            continue
        for qp, rp in r.get_aligned_pairs():
            if rp == p and qp is not None:
                c[r.query_sequence[qp]] += 1
    ctx[p + 1] = c.most_common(1)[0][0] if c else None
out["reference_context_minus10_plus10_5to3"] = "".join(
    (ctx.get(p) or "?") for p in range(POS0 - 10, POS0 + 11)
)
out["ref_at_locus"] = ctx.get(POS)

print(json.dumps(out, indent=2))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0032/evidence_extra.json", "w") as f:
    json.dump(out, f, indent=2)