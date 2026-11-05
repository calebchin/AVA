import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos, ref, alt = "chr5", 5822795, "C", "T"
p0 = pos - 1
W = 60  # +/- window bp for off-target mismatch scan

def scan(f):
    # first pass: column consensus across window (majority per position)
    colbases = collections.defaultdict(collections.Counter)
    reads_seen = set()
    for pileupcolumn in f.pileup(chrom, p0 - W, p0 + W + 1, truncate=False,
                                 stepper="samtools", min_base_quality=0):
        rpos = pileupcolumn.reference_pos
        if rpos is None or abs(rpos - p0) > W:
            continue
        for pr in pileupcolumn.pileups:
            try:
                if pr.is_refskip or pr.is_del or pr.query_position is None:
                    continue
                al = pr.alignment
                if al.is_unmapped or al.is_secondary or al.is_supplementary:
                    continue
                colbases[rpos][al.query_sequence[pr.query_position]] += 1
                reads_seen.add(al.query_name)
            except Exception:
                continue
    consensus = {r: c.most_common(1)[0][0] for r, c in colbases.items() if c}
    # second pass: per alt-read off-position mismatches
    alt_rows, ref_mismatch_reads = [], []
    off_alt = collections.Counter()
    off_ref = collections.Counter()
    for pileupcolumn in f.pileup(chrom, p0, p0 + 1, truncate=True,
                                 stepper="samtools", min_base_quality=0):
        for pileupcolumn in [pileupcolumn]:
            pass
        for pr in pileupcolumn.pileups:
            try:
                if pr.is_refskip or pr.is_del or pr.query_position is None:
                    continue
                al = pr.alignment
                if al.is_unmapped or al.is_secondary or al.is_supplementary:
                    continue
                call = al.query_sequence[pr.query_position]
            except Exception:
                continue
            if call == alt:
                mm = 0
                for qr, rpos in al.get_aligned_pairs(matches_only=True):
                    if rpos is None or abs(rpos - p0) > W or rpos == p0:
                        continue
                    cs = consensus.get(rpos)
                    try:
                        q = al.query_sequence[qr]
                    except Exception:
                        continue
                    if cs and q != cs:
                        mm += 1
                        off_alt[(rpos - p0)] += 1
                alt_rows.append({"name": al.query_name, "off_mismatches": mm,
                                 "mapq": al.mapping_quality,
                                 "insert_len": al.query_length})
            elif call == ref:
                mm = 0
                for qr, rpos in al.get_aligned_pairs(matches_only=True):
                    if rpos is None or abs(rpos - p0) > W or rpos == p0:
                        continue
                    cs = consensus.get(rpos)
                    try:
                        q = al.query_sequence[qr]
                    except Exception:
                        continue
                    if cs and q != cs:
                        mm += 1
                        off_ref[(rpos - p0)] += 1
                ref_mismatch_reads.append({"name": al.query_name, "off_mismatches": mm})
    return {"n_alt": len(alt_rows), "n_ref": len(ref_mismatch_reads),
            "alt_off_mismatch_hist": collections.Counter(r["off_mismatches"] for r in alt_rows),
            "ref_off_mismatch_hist": collections.Counter(r["off_mismatches"] for r in ref_mismatch_reads),
            "offtarget_hotspots_alt": dict(off_alt), "offtarget_hotspots_ref": dict(off_ref),
            "alt_insert_len_mean": (sum(r["insert_len"] for r in alt_rows) / len(alt_rows)) if alt_rows else None,
            "context_consensus_121bp": "".join(consensus.get(p0 + d, "?") for d in range(-3, 4))}

res = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = opener()
    res[name] = scan(f)
    f.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0016/custom_checks.json", "w") as fh:
    json.dump(res, fh, indent=1, default=lambda o: dict(o))
print(json.dumps(res, indent=1, default=lambda o: dict(o)))
