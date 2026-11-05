import json, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 99761202, "A", "T"

def reads_at(handle):
    out = []
    for r in handle.fetch(CHROM, POS - 1, POS):
        if r.is_secondary or r.is_supplementary:
            continue
        pos0 = POS - 1
        off = None
        rp = r.reference_start
        forqp = 0
        for typ, length in r.cigartuples or []:
            if typ in (0, 7, 8):
                if rp <= pos0 < rp + length:
                    off = forqp + (pos0 - rp)
                    break
                rp += length; forqp += length
            elif typ in (1, 4):
                forqp += length
            elif typ in (2, 5):
                rp += length
        base = None
        bq = -1
        if r.query_qualities is None:
            continue  # read has no quality string; extractor's base calls come from sequence
        if off is not None and off < len(r.query_qualities):
            base, bq = r.query_sequence[off], r.query_qualities[off]
        out.append(dict(name=r.query_name, flag=r.flag, start=r.reference_start,
                        readLen=r.query_length, base=base, bq=bq, mq=r.mapping_quality,
                        nm=r.get_tag("NM") if r.has_tag("NM") else -1,
                        endL=off, endR=(r.query_length - 1 - off) if off is not None else None,
                        reverse=r.is_reverse, duplicate=r.is_duplicate))
    return out

t = reads_at(open_tumor())
n = reads_at(open_normal())
talt = [x for x in t if x["base"] == ALT]
tref = [x for x in t if x["base"] == REF]
ref_nm = sorted(x["nm"] for x in tref)
ref_bq = sorted(x["bq"] for x in tref)
ref_mq = sorted(x["mq"] for x in tref)

def med(v):
    n_ = len(v)
    return v[n_ // 2] if n_ % 2 else (v[n_ // 2 - 1] + v[n_ // 2]) / 2

derived = {
    "method": "custom script VAR0108_custom.py using bam_access (per-read CIGAR-based base/bq/nm/fetch dump, merged into evidence.json)",
    "tumor_ref_nm_median": med(ref_nm),
    "tumor_ref_nm_values": ref_nm,
    "tumor_ref_bq_median": med(ref_bq),
    "tumor_ref_mq": set(ref_mq),
    "tumor_alt_reads_flag": [x["flag"] for x in talt],
    "tumor_alt_reads_all_forward": all(not x["reverse"] for x in talt),
    "tumor_alt_endR_distances": [x["endR"] for x in talt],
    "tumor_alt_bq_values": [x["bq"] for x in talt],
    "tumor_alt_nm_values": [x["nm"] for x in talt],
    "tumor_alt_mq_values": [x["mq"] for x in talt],
    "tumor_alt_readLengths": [x["readLen"] for x in talt],
    "tumor_dup_reads_at_site": [x["start"] for x in t if x["duplicate"]],
    "normal_other_base_reads": [x for x in n if x["base"] not in (REF,)],
    "normal_alt_reads": [x for x in n if x["base"] == ALT],
}

ev = json.load(open("evidence.json"))
ev["derived"] = derived
json.dump(ev, open("evidence.json", "w"), indent=2, default=str)
print(json.dumps(derived, indent=2, default=str))