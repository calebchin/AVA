import sys, json, statistics
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

chrom, pos, ref, alt = "chr7", 116662968, "G", "A"
pos0 = pos - 1

def end_dist(read):
    a = read.reference_start
    b = read.reference_end
    # distance from variant to nearest end, relative to read span
    return min(pos0 - a, b - 1 - pos0), b - a

out = {"tumor": {"ref": [], "alt": []}, "normal": {"ref": [], "alt": []}}
for name, op in (("tumor", open_tumor), ("normal", open_normal)):
    fh = op()
    for read in fh.fetch(chrom, pos0, pos):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if read.reference_start <= pos0 < (read.reference_end or 0):
            qpos = None
            for qp, rp in read.get_aligned_pairs(matches_only=True):
                if rp == pos0:
                    qpos = qp
                    break
            b = read.query_sequence[qpos] if qpos is not None else None
            d, span = end_dist(read)
            key = "alt" if b == alt else "ref"
            out[name][key].append({"end_dist": d, "span": span, "bq": (read.query_qualities[qpos] if qpos is not None else None),
                                   "mq": read.mapping_quality, "start": read.reference_start, "nm": read.get_tag("NM") if read.has_tag("NM") else None,
                                   "dup": read.is_duplicate, "strand": "+" if not read.is_reverse else "-",
                                   "mate_off": read.next_reference_start - read.reference_start if read.next_reference_start else None})
    fh.close()

def summarize(rows):
    if not rows: return None
    ds = sorted(r["end_dist"] for r in rows)
    frac30 = sum(1 for d in ds if d <= 30) / len(ds)
    frac5 = sum(1 for d in ds if d <= 5) / len(ds)
    return {"n": len(rows), "end_dist_med": statistics.median(ds), "end_dist_min": ds[0], "end_dist_max": ds[-1],
            "frac_within30": round(frac30, 3), "frac_within5": round(frac5, 3),
            "mean_span": round(sum(r["span"] for r in rows)/len(rows), 1),
            "distinct_starts": len(set(r["start"] for r in rows)),
            "dups": sum(1 for r in rows if r["dup"]),
            "strand_f_r": [sum(1 for r in rows if r["strand"]=="+"), sum(1 for r in rows if r["strand"]=="-")],
            "nm_hist": {str(k): sum(1 for r in rows if r["nm"]==k) for k in sorted(set(str(r["nm"]) for r in rows))},
            "bq_lt20": sum(1 for r in rows if (r["bq"] or 0) < 20)}

res = {s: {"ref": summarize(v["ref"]), "alt": summarize(v["alt"])} for s, v in out.items()}
# read length context: overall distribution of ref end_dist
with open("custom_check.json", "w") as f:
    json.dump({"summary": res, "tumor_alt_rows": out["tumor"]["alt"]}, f, indent=1)
print(json.dumps(res, indent=1))
