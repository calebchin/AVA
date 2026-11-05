"""Supplementary checks for VAR0132 chr15:57397684 C>T (my copy, not the shared script).

Checks:
 1. Background mismatch burden: NM distribution on REF reads (tumor + normal).
 2. Nearby indel activity: insert/delete pileup counts within +/-10 bp of the site.
 3. Local sequence context (reference bases +/-10 bp) for homopolymer / simple repeats.
 4. Alt-read fragment pairing: are alt fragments seen on both ends (overlap-independent support)?
"""
import collections, statistics as st, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1 = "chr15", 57397684
POS0 = POS1 - 1
OUT = {"variant_id": "VAR0132", "supplement": {}}

def nm_of(aln):
    try:
        return int(aln.get_tag("NM"))
    except KeyError:
        return None

def scan(bam, label, res):
    # 1) NM on ref-supporting primary reads at the site
    nms, alt_nms, alts = [], [], 0
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            b = a.query_sequence[qp].upper()
            n = nm_of(a)
            if b == "C":
                if n is not None: nms.append(n)
            elif b == "T":
                alts += 1
                alt_nms.append((n, bool(a.is_reverse), int(a.reference_start)))
    res[label + "_ref_nm"] = dict(n=len(nms), mean=round(st.mean(nms), 3) if nms else None,
                                  median=st.median(nms) if nms else None,
                                  max=max(nms) if nms else None,
                                  dist=dict(sorted(collections.Counter(nms).items())))
    res[label + "_alt_nm"] = dict(n=len(alt_nms), dist=dict(sorted(collections.Counter(x[0] for x in alt_nms).items())))

    # 2) nearby indel activity +/-10bp
    indels = collections.Counter()
    for col in bam.pileup(CHROM, POS0 - 10, POS0 + 11, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        refpos = col.reference_pos + 1
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            for op, ln in (a.cigartuples or []):
                if op in (1, 2):
                    indels[f"{refpos}:{'I' if op == 1 else 'D'}x{ln}"] += 1
    res[label + "_nearby_indels"] = dict(indels.most_common(10))

    # 4) alt fragments: count distinct fragments with >=1 alt read
    frags = collections.Counter()
    alts_starts = collections.defaultdict(list)
    for n, rev, start in alt_nms:
        frags[start] += 1
    multi = sum(1 for s, c in frags.items() if c >= 2)
    res[label + "_alt_fragments"] = dict(distinct_fragments=len(frags), frags_with_ge2_alt=multi)

for path, name, opener in ((None, "tumor", None),):
    pass

res = OUT["supplement"]
bam_t = bam_access.open_tumor()
bam_n = bam_access.open_normal()
scan(bam_t, "tumor", res)
scan(bam_n, "normal", res)

# 3) local reference context
ctx = {}
for b in bam_t.fetch(CHROM, POS0 - 10, POS0 + 11):
    s = b.seq
    if len(s) >= 21:
        res["local_ref_context_21bp"] = s
        res["ref_base_at_pos"] = s[10]
        break

for k, v in res.items():
    print(k, "=", json.dumps(v))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0132/supplement.json", "w") as f:
    json.dump(OUT, f, indent=2)