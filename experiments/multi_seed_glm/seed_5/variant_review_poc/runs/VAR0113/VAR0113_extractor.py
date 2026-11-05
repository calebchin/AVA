"""Custom read-level inspection for VAR0113 chr2:44942471 G>A.
Copies the shared extractor's data access approach; adds: mate info,
full CIGAR/read-end context, neighbor context, forward/ref-strand overlap,
per-read detail for ALL tumor reads and any normal neighbors."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 44942471, "G", "A"
out = {}

def dump(path_label, fh, include_neighbors=True):
    recs = []
    for r in fh.fetch(CHROM, POS - 200, POS + 200):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        # base at POS
        pos0 = POS - 1
        seq, qual = r.query_sequence, r.query_qualities
        blocks = r.get_blocks()
        inblock = [(s, e) for (s, e) in blocks if s <= pos0 < e]
        base = bqual = qidx = None
        if inblock:
            s, e = inblock[0]
            rp = r.reference_start
            qoff = 0
            for qop, qlen in r.cigartuples:
                if qop == 0:
                    if rp <= pos0 < rp + qlen:
                        qidx = qoff + (pos0 - rp)
                        base = seq[qidx]
                        bqual = qual[qidx]
                        break
                    rp += qlen
                    qoff += qlen
        recs.append({
            "name": r.query_name, "start": r.reference_start + 1, "end": r.reference_end,
            "strand": "-" if r.is_reverse else "+", "mapq": r.mapping_quality,
            "iflag": r.is_duplicate, "mate_start": (r.next_reference_start + 1),
            "cigar": r.cigarstring, "len_q": r.query_length,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "base": base, "bq": bqual,
            "dist_to_Lend": qidx if qidx is not None else None,
            "dist_to_Rend": (r.query_length - 1 - qidx) if qidx is not None else None,
            "softclip": r.cigartuples[0][1] if r.cigartuples[0][0] == 4 else 0,
        })
    return recs

tumor = dump("tumor", open_tumor())
normal = dump("normal", open_normal())

alt_t = [x for x in tumor if x["base"] == ALT]
ref_t = [x for x in tumor if x["base"] == REF]
print("TUMOR total primary:", len(tumor))
print("TUMOR alt reads:")
for x in alt_t:
    print(json.dumps(x))
print("\nTUMOR ref reads with low mapq or dup:")
for x in ref_t:
    if x["mapq"] < 60 or x["iflag"]:
        print(json.dumps(x))
print("\nNormal any non-G base:")
for x in normal:
    if x["base"] not in (None, REF):
        print(json.dumps(x))
print("\nTumor strand/fragment summary:")
print("fwd reads:", sum(1 for x in tumor if x["strand"] == "+"), "rev:", sum(1 for x in tumor if x["strand"] == "-"))
print("alt distinct qnames:", sorted(set(x["name"] for x in alt_t)))
print("alt distinct starts:", sorted(set(x["start"] for x in alt_t)))
print("alt read ends (ref end positions):", sorted(set(x["end"] for x in alt_t)))
# Do alt reads' reads extend past POS? i.e. variant near 3' end
for x in alt_t:
    n_after = 0
    if x["base"] == ALT:
        pass
print("alt dist_Rend values:", [(x["start"], x["dist_to_Lend"], x["dist_to_Rend"], x["strand"]) for x in alt_t])