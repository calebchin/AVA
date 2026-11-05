"""Custom derived features for VAR0162 (chr8:83388879 C>T). Read-only view of the BAMs."""
import sys, os, json, statistics, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr8"
POS = 83388879            # 1-based
REF, ALT = "C", "T"
POS0 = POS - 1            # 0-based

out = {"custom_features": {}}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = opener()
    it = f.fetch(CHROM, POS0, POS0 + 1)
    rows = []
    for r in it:
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        try:
            refstart = r.reference_start
            pairs = r.get_aligned_pairs(matches_only=False)
        except Exception:
            continue
        # aligned_pairs yields (query_pos, ref_pos); find offset aligned to POS0
        idx = None
        for p, q in pairs:
            if p is not None and q == POS0:
                idx = p
                break
        # NM tag
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        # mismatch profile from MD tag: list of (refpos, altbase)
        mismatches = []
        if r.has_tag("MD"):
            md = r.get_tag("MD")
            refpos = refstart
            num = ""
            i = 0
            while i < len(md):
                c = md[i]
                if c.isdigit():
                    num += c
                    i += 1
                    continue
                refpos += int(num) if num else 0
                num = ""
                if c.isalpha():
                    mismatches.append((refpos, c, md[i:i+1]))
                    i += 1
                else:  # ^ for deleted ref bases
                    j = i + 1
                    dels = ""
                    while j < len(md) and md[j].isalpha():
                        dels += md[j]
                        j += 1
                    mismatches.append((refpos, "DEL", dels))
                    refpos += len(dels)
                    i = j
                    continue
                refpos += 1
                i += 0 if md[i-1:i] in "^" else 0
                i = i
                # careful: after alpha char, continue loop
        rows.append({
            "start": refstart,
            "strand": "+" if not r.is_reverse else "-",
            "mapq": r.mapping_quality,
            "nm": nm,
            "idx_at_site": idx,
            "read_len": r.query_length,
            "base": None if (idx is None or idx >= len(seq)) else seq[idx],
            "bq": None if (idx is None or qual is None or idx >= len(qual)) else int(qual[idx]),
            "softclip": r.query_alignment_start + (r.query_length - r.query_alignment_end),
            "mismatches": mismatches,
        })
    # summarize
    alts = [x for x in rows if x["base"] == ALT]
    refs = [x for x in rows if x["base"] == REF]
    ref_nms = [x["nm"] for x in refs if x["nm"] is not None]
    ref_bqs = [x["bq"] for x in refs if x["bq"] is not None]
    # ref read end-distance distribution (for comparison to alt)
    def enddist(x):
        return min(x["idx_at_site"], x["read_len"] - x["idx_at_site"] - 1)
    ref_endd = [enddist(x) for x in refs if x["idx_at_site"] is not None]
    alt_endd = [enddist(x) for x in alts if x["idx_at_site"] is not None]
    # reads with ANY low-BQ base (<20) at site for ref — overall BQ hist at site
    bq_hist = collections.Counter(x["bq"] for x in rows)
    # alt-read mismatch bases (excluding site itself) — look for a common pattern
    alt_mm = [x["mismatches"] for x in alts]
    # reads per reference start (duplicate-stack / start clustering), for alt reads
    starts = collections.Counter(x["start"] for x in alts)
    out["custom_features"][name] = {
        "n_primary_reads": len(rows),
        "ref_n": len(refs),
        "ref_baseq_hist": dict(bq_hist),
        "ref_nm_median": statistics.median(ref_nms) if ref_nms else None,
        "ref_nm_mean": round(statistics.mean(ref_nms), 2) if ref_nms else None,
        "ref_nm_max": max(ref_nms) if ref_nms else None,
        "ref_enddist_lt30_frac": round(sum(1 for d in ref_endd if d <= 30) / len(ref_endd), 3) if ref_endd else None,
        "ref_fwd_rev": [sum(1 for x in refs if x["strand"] == "+"), sum(1 for x in refs if x["strand"] == "-")],
        "alt_reads": alts,
        "alt_enddist": alt_endd,
        "alt_start_counter": dict(starts),
    }
    f.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0162/custom_features.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)

print(json.dumps(out, indent=2, default=str))