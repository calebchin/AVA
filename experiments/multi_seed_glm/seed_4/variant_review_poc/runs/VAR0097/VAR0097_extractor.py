"""Custom comparison features for VAR0097 (copy of shared extractor's data source,
extended with REF-read baselines and per-read mismatch detail)."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS = "chr19", 21636437
POS0 = POS - 1
REF, ALT = "G", "A"

def baseline(bam):
    """For every read covering the locus: which base it carries, end_dist, NM,
    read length, softclip, and the mismatch profile over the read."""
    out = []
    for r in bam.fetch(CHROM, POS0 - 1, POS0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_duplicate:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        if r.reference_start is None:
            continue
        # map reference position -> read offset
        refpos, roff, off = r.reference_start, 0, None
        for op, l in r.cigartuples or []:
            if op in (0, 7, 8):  # M/=/X
                if refpos <= POS0 < refpos + l:
                    off = roff + (POS0 - refpos)
                refpos += l; roff += l
            elif op in (2, 3):
                refpos += l
            elif op == 1:
                roff += l
        base = None
        if off is not None and off < len(seq):
            base = seq[off]
        # end distances (query length) and to-position distance
        qlen = len(seq)
        edist = min(off, qlen - 1 - off) if off is not None else None
        out.append({
            "base": base, "mapq": r.mapping_quality, "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "end_dist": edist, "off": off, "qlen": qlen, "start": r.reference_start,
            "strand": "+" if not r.is_reverse else "-",
            "softclip": (r.cigartuples[0][1] if r.cigartuples and r.cigartuples[0][0] == 4 else 0)
                        + (r.cigartuples[-1][1] if r.cigartuples and r.cigartuples[-1][0] == 4 else 0),
        })
    return out

def summarize(bam):
    reads = baseline(bam)
    ref_reads = [x for x in reads if x["base"] == REF]
    alt_reads = [x for x in reads if x["base"] == ALT]
    oth = [x for x in reads if x["base"] not in (REF, ALT)]
    def hist(vals):
        return dict(sorted(collections.Counter(vals).items()))
    summ = {
        "n_covering": len(reads),
        "ref_n": len(ref_reads), "alt_n": len(alt_reads), "other_n": len(oth),
        "ref_end_dist_hist": hist([x["end_dist"] for x in ref_reads]),
        "alt_end_dist_hist": hist([x["end_dist"] for x in alt_reads]),
        "ref_nm_hist": hist([x["nm"] for x in ref_reads]),
        "alt_nm_hist": hist([x["nm"] for x in alt_reads]),
        "ref_mapq_hist": hist([x["mapq"] for x in ref_reads]),
        "alt_mapq_hist": hist([x["mapq"] for x in alt_reads]),
        "ref_qlen_hist": hist([x["qlen"] for x in ref_reads]),
        "alt_qlen_hist": hist([x["qlen"] for x in alt_reads]),
        "ref_softclip_hist": hist([x["softclip"] for x in ref_reads]),
        "alt_softclip_hist": hist([x["softclip"] for x in alt_reads]),
        "alt_detail": [{"start": x["start"], "strand": x["strand"], "mapq": x["mapq"],
                        "nm": x["nm"], "end_dist": x["end_dist"], "off": x["off"],
                        "qlen": x["qlen"], "softclip": x["softclip"]} for x in alt_reads],
        "other_detail": [{"start": x["start"], "strand": x["strand"], "mapq": x["mapq"],
                          "nm": x["nm"], "end_dist": x["end_dist"], "base": x["base"]} for x in oth],
    }
    # fraction of ref reads with end_dist <= 5 and <=10
    for cap in (5, 10, 21):
        summ[f"ref_frac_enddist_le{cap}"] = (sum(1 for x in ref_reads if x["end_dist"] <= cap) / len(ref_reads)) if ref_reads else None
        summ[f"alt_frac_enddist_le{cap}"] = (sum(1 for x in alt_reads if x["end_dist"] <= cap) / len(alt_reads)) if alt_reads else None
    return summ

res = {}
tb = open_tumor(); nb = open_normal()
res["tumor"] = summarize(tb)
res["normal"] = summarize(nb)
# same-fragment check: for pairs where both mates cover the locus
def double_support(bam):
    starts = collections.Counter()
    for r in bam.fetch(CHROM, POS0 - 1, POS0 + 1):
        if r.query_sequence:
            refpos, roff, off = r.reference_start, 0, None
            for op, l in r.cigartuples or []:
                if op in (0, 7, 8):
                    if refpos <= POS0 < refpos + l:
                        off = roff + (POS0 - refpos)
                    refpos += l; roff += l
                elif op in (2, 3):
                    refpos += l
                elif op == 1:
                    roff += l
            if off is not None and off < len(r.query_sequence) and r.query_sequence[off] == "A":
                key = (r.query_name.split("/")[0], r.reference_start)
                starts[key] += 1
    nfrag = len(starts)
    nreads = sum(starts.values())
    return {"alt_reads": nreads, "distinct_names": nfrag,
            "names_with_both_mates": sum(1 for v in starts.values() if v >= 2)}
res["tumor_alt_fragment"] = double_support(tb)
res["normal_alt_fragment"] = double_support(nb)
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0097/extra_features.json", "w") as f:
    json.dump(res, f, indent=1)
print(json.dumps({k: v for k, v in res.items() if k.startswith(("tumor", "normal")) and not k.endswith("_detail")}, indent=1, default=str)[:4000])