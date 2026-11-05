"""BQ of non-variant mismatches inside the 5 tumor alt reads."""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam, bam_access

POS = 129752541 - 1
ALT_STARTS = {129752502, 129752507, 129752509, 129752524, 129752527}
out = []
fh = bam_access.open_tumor()
try:
    for r in fh.fetch("chr10", POS, POS + 1):
        if r.reference_start not in ALT_STARTS or r.is_secondary or r.is_supplementary:
            continue
        md = dict(r.get_tags()).get("MD")
        qpos = r.get_reference_positions(full_length=True)
        rmap = {rp: qi for qi, rp in enumerate(qpos) if rp is not None}
        seq, qual = r.query_sequence, r.query_qualities
        # parse MD
        cur = r.reference_start
        i, num, mms = 0, "", []
        while i < len(md):
            c = md[i]
            if c.isdigit():
                num += c; i += 1; continue
            if num:
                cur += int(num); num = ""
            if c.isalpha():
                qi = rmap.get(cur)
                mms.append({"refpos": cur, "ref": c.upper(), "obs": seq[qi].upper() if qi is not None else "?",
                            "bq": qual[qi] if qi is not None else None, "rel": cur - POS})
                cur += 1
            elif c == "^":
                j, d = i + 1, ""
                while j < len(md) and md[j].isalpha():
                    d += md[j]; j += 1
                mms.append({"refpos": cur, "del": d.upper(), "rel": cur - POS})
                cur += len(d); i = j; continue
            i += 1
        print("read start", r.reference_start, "len", len(seq), "MMs:")
        for m in mms:
            print("   ", m)
        out.append({"start": r.reference_start, "md": md, "mms": mms})
finally:
    fh.close()
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0033/altread_mm_bq.json", "w") as f:
    json.dump(out, f, indent=2)