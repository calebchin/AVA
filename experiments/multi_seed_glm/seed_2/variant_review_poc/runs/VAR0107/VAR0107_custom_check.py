"""Custom per-read sanity checks for VAR0107 chr14:33969764 T>G."""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, ALT = "chr14", 33969764, "G"


def analyze(bamfile, label):
    reads = []
    for read in bamfile.fetch(CHROM, POS - 1, POS):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        idx = None
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == POS - 1:
                idx = qp
                break
        if idx is None:
            continue
        base = read.query_sequence[idx].upper()
        end_dist = min(idx, read.query_length - 1 - idx)
        rel_pos = round(idx / max(read.query_length - 1, 1), 3)
        reads.append({
            "qname": read.query_name,
            "base": base,
            "alt": base == ALT,
            "strand": "-" if read.is_reverse else "+",
            "mapq": read.mapping_quality,
            "bq": read.query_qualities[idx],
            "end_dist": end_dist,
            "rel_pos": rel_pos,
            "read_len": read.query_length,
            "nm": read.get_tag("NM") if read.has_tag("NM") else None,
            "md": read.get_tag("MD") if read.has_tag("MD") else None,
            "start": read.reference_start,
            "dup": bool(read.is_duplicate),
        })
    alt = [r for r in reads if r["alt"]]
    ref = [r for r in reads if not r["alt"]]
    nms = [r["nm"] for r in ref if r["nm"] is not None]
    md_cig = {}
    # count MD mismatches besides the locus for alt reads
    for r in alt:
        md = r["md"]
        if isinstance(md, str):
            toks = []
            num = ""
            for c in md:
                if c.isdigit():
                    num += c
                else:
                    if num:
                        toks.append(int(num)); num = ""
                    toks.append(c)
            if num:
                toks.append(int(num))
            nm_other = sum(1 for t in toks if isinstance(t, str) and t.isupper())
            r["md_mismatch_count"] = nm_other
            # position of the variant within MD token stream
            i = 0
            for t in toks:
                if isinstance(t, int):
                    i += t
                elif t.upper() == "T":  # ref read base is T
                    pass
    return {"n_primary": len(reads), "n_alt": len(alt), "alt_reads": alt,
            "ref_nm_hist": dict(collections.Counter(nms)) if nms else {},
            "ref_nm_median": sorted(nms)[len(nms)//2] if nms else None,
            "n_ref": len(ref)}


with open_tumor() as t:
    tumor = analyze(t, "tumor")
with open_normal() as n:
    normal = analyze(n, "normal")

out = {"tumor": tumor, "normal": normal,
       "alt_qnames_tumor": [r["qname"] for r in tumor["alt_reads"]],
       "alt_qname_dupes": len([r["qname"] for r in tumor["alt_reads"]]) -
                          len(set(r["qname"] for r in tumor["alt_reads"]))}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0107/custom_check.json", "w") as f:
    json.dump(out, f, indent=2)

print("TUMOR n_primary", tumor["n_primary"], "n_alt", tumor["n_alt"], "ref_nm_hist", tumor["ref_nm_hist"])
print("NORMAL n_primary", normal["n_primary"], "n_alt", normal["n_alt"])
for r in tumor["alt_reads"]:
    print("ALT:", r["qname"], r["base"], r["strand"], "mapq", r["mapq"], "bq", r["bq"],
          "end_dist", r["end_dist"], "rel", r["rel_pos"], "len", r["read_len"],
          "nm", r["nm"], "start", r["start"], "dup", r["dup"])
    print("     MD:", r["md"])
altbases_hist = collections.Counter(r["base"] for r in tumor["alt_reads"])
print("qnames dupes:", out["alt_qname_dupes"])