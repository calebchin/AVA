import sys, json
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr5", 72430046  # 1-based
idx0 = POS - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0185/custom_view.json"

def scan(opener):
    # pass 1: reads spanning locus -> per-strand base distribution, NM by alt/ref, read lengths
    loc_fwd, loc_rev = Counter(), Counter()
    nm_by = defaultdict(Counter)
    readlen = Counter()
    spanning = []
    f = opener()
    for r in f.fetch(CHROM, idx0 - 30, idx0 + 30):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if not (r.reference_start <= idx0 < r.reference_end or r.reference_start <= idx0 - 1 < r.reference_end):
            continue
        strand = "+" if not r.is_reverse else "-"
        seq = r.query_sequence
        if not seq:
            continue
        base_at = {reft: seq[qpos] for qpos, reft in r.get_aligned_pairs(matches_only=True)}
        if idx0 not in base_at:
            continue
        (loc_fwd if strand == "+" else loc_rev)[base_at[idx0]] += 1
        is_alt = base_at[idx0] == "A"
        if is_alt:
            nm_by["alt"][strand] += 1
        else:
            nm_by["ref"][strand] += 1
        readlen[len(seq)] += 1
        spanning.append((r, strand, is_alt))
    # pass 2: local consensus per +/-30 offset (majority base), then non-consensus counts by strand
    offs = {}
    for r, strand, is_alt in spanning:
        seq = r.query_sequence
        for qpos, reft in r.get_aligned_pairs(matches_only=True):
            if -30 <= reft - idx0 <= 30:
                d = offs.setdefault(reft - idx0, {})
                d.setdefault(strand, Counter())[seq[qpos]] += 1
    err = {}
    for off, bystrand in sorted(offs.items()):
        row = {}
        for s, c in bystrand.items():
            tot = sum(c.values())
            maj, mc = c.most_common(1)[0]
            nonmaj = tot - mc
            row[f"{s}_n"] = tot
            row[f"{s}_nonmaj"] = nonmaj
            row[f"{s}_others"] = dict([("", "")
                                       for _ in []] or [(b, n) for b, n in c.items() if b != maj])
        if any(v for k, v in row.items() if k.endswith("_nonmaj")):
            err[off] = row
    f.close()
    return {"locus_bases_fwd": dict(loc_fwd), "locus_bases_rev": dict(loc_rev),
            "spanning_counts": dict(nm_by), "readlens": dict(readlen),
            "nonmajority_by_offset": err}

out = {"tumor": scan(open_tumor), "normal": scan(open_normal)}
print(json.dumps(out, indent=2, default=str))
with open(OUT, "w") as fh:
    json.dump(out, fh, indent=2, default=str)