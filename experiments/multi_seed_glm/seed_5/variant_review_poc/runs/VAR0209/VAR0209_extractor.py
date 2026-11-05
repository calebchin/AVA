import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos, ref, alt = "chr22", 31051727, "A", "G"
pos0 = pos - 1

out = {"tumor": [], "normal": []}
for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    for r in fh.fetch(chrom, pos0, pos0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        # offset of the variant base in the read
        off = None
        refpos = r.reference_start
        qpos = 0
        for op, ln in r.cigartuples:
            if op in (0, 7, 8):
                if refpos <= pos0 < refpos + ln:
                    off = qpos + (pos0 - refpos)
                    break
                refpos += ln; qpos += ln
            elif op == 1 or op == 4:
                qpos += ln
            elif op in (2, 3, 6):
                refpos += ln
        info = {
            "qname": r.query_name, "start": r.reference_start, "end": r.reference_end,
            "strand": "+" if not r.is_reverse else "-",
            "mapq": r.mapping_quality, "cigar": r.cigarstring,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "base": None if off is None else seq[off],
            "bq": None if (off is None or quals is None) else quals[off],
            "end_dist": None if off is None else min(off, len(seq) - 1 - off),
            "read_len": None if off is None else len(seq),
            "alt": (None if off is None else seq[off] == alt),
        }
        # bases in last 10 bp of read for alt calls
        if info["alt"]:
            info["last10"] = seq[-10:] if not r.is_reverse else None
            info["last10_quals"] = list(quals[-10:]) if quals is not None else None
            info["mate_chr"], info["mate_pos"] = r.next_reference_name if r.is_paired else None, r.next_reference_start if r.is_paired else None
            info["proper_pair"] = r.is_proper_pair
            info["insert_size"] = r.template_length
        out[name].append(info)
    fh.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0209/custom_views.json", "w") as f:
    json.dump(out, f, indent=1)

# summary
for name in ("tumor", "normal"):
    altrows = [r for r in out[name] if r["alt"]]
    otherrows = [r for r in out[name] if r["base"] is not None and r["base"] not in (ref, alt)]
    ends = [(r["base"], r["end_dist"], r["read_len"]) for r in out[name] if r["end_dist"] is not None]
    end0 = [1 for r in out[name] if r["end_dist"] == 0]
    print(name, "total=", len(out[name]), "alt=", len(altrows), "other=", len(otherrows), "end0_count=", sum(end0))
    for r in altrows:
        print("  ALT:", {k: v for k, v in r.items() if k not in ("last10",)})
        print("  ALT last10:", r.get("last10"), "bqs:", r.get("last10_quals"))
        print("  ALT last3:", r["cigar"])
