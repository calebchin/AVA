"""Mismatch pattern analysis for the 5 alt reads + mates, VAR0033."""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam, bam_access

CHROM, POS = "chr10", 129752541 - 1
res = {"tumor": [], "normal": []}

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    fh = opener()
    try:
        for r in fh.fetch(CHROM, POS, POS + 1):
            if r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            tags = dict(r.get_tags())
            md = tags.get("MD")
            nm = tags.get("NM")
            qpos = r.get_reference_positions(full_length=True)
            vi = None
            for qi, rp in enumerate(qpos):
                if rp == POS:
                    vi = qi
                    break
            seq = r.query_sequence
            if vi is None or seq is None or vi >= len(seq):
                continue
            base = seq[vi]
            # parse MD into (refpos, altbase) list
            mms = []
            if md and name == "tumor":
                cur = r.reference_start
                i = 0
                num = ""
                while i < len(md):
                    c = md[i]
                    if c.isdigit():
                        num += c; i += 1; continue
                    if num:
                        cur += int(num); num = ""
                    if c.isalpha():
                        if cur != POS or c.upper() != "C":
                            mms.append({"refpos": cur, "md": c.upper()})
                        cur += 1
                    elif c == "^":
                        j = i + 1
                        d = ""
                        while j < len(md) and md[j].isalpha():
                            d += md[j]; j += 1
                        mms.append({"refpos": cur, "md": "^" + d.upper()})
                        cur += len(d); i = j; continue
                    i += 1
            mate = None
            try:
                mate = r.next_reference_start
            except Exception:
                pass
            qual = r.query_qualities
            entry = {"strand": "-" if r.is_reverse else "+", "start": r.reference_start,
                     "mate_start": mate, "mq": r.mapping_quality, "bq": qual[vi] if qual is not None else None,
                     "nm": nm, "md": md, "mismatches": mms,
                     "mm_positions_rel_to_variant": sorted((m["refpos"] - POS) for m in mms if m["refpos"] != POS)}
            res[name].append(entry)
    finally:
        try:
            fh.close()
        except Exception:
            pass

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0033/altread_debug.json", "w") as f:
    json.dump(res, f, indent=2)
for n, rows in res.items():
    print(f"== {n}: {len(rows)} reads with base at site")
    for e in rows:
        print(e["strand"], "start", e["start"], "mate", e["mate_start"], "mq", e["mq"],
              "nm", e["nm"], "n_mm", len(e["mismatches"]),
              "mm_rel", e["mm_positions_rel_to_variant"])