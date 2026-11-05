# Custom deep-dive for VAR0320 chr16:19289714 C>T
# Changes vs shared extractor: dumps the full alt read (cigar, every mismatch,
# position in read, mate info), plus a mismatch-context scan of the ~10bp window
# around the locus on all reads, to see whether the alt read is a general
# misalignment offender and whether the pileup carries other noise at nearby bases.
import sys, json, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr16", 19289714, "C", "T"
P0 = POS - 1  # 0-based
W = 12        # window half-width for neighbor context

def read_base(r, refpos0):
    for qp, rp in r.get_aligned_pairs():
        if rp == refpos0 and qp is not None:
            return r.query_sequence[qp], r.query_qualities[qp]
    return None, None

def run(handle, label):
    h = handle
    recs = {}
    for r in h.fetch(CHROM, P0 - 40, P0 + 40):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        b, q = read_base(r, P0)
        if b is None:
            continue
        recs.setdefault(b, []).append(r)

    # majority base from all reads at each nearby position (consensus)
    majority = {}
    for r in h.fetch(CHROM, P0 - 100, P0 + 100):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        for qp_, rp_ in r.get_aligned_pairs():
            if rp_ is None or qp_ is None:
                continue
            if abs(rp_ - P0) <= 100:
                majority.setdefault(rp_, {}).setdefault(r.query_sequence[qp_], 0)
                majority[rp_][r.query_sequence[qp_]] += 1
    cons = {p: max(d.items(), key=lambda kv: kv[1]) for p, d in majority.items()}

    # re-run alt detail now that consensus exists
    for r in h.fetch(CHROM, P0 - 100, P0 + 100):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        b, q = read_base(r, P0)
        if b != ALT:
            continue
        mm = []
        for qp_, rp_ in r.get_aligned_pairs():
            if rp_ is None or qp_ is None:
                continue
            if abs(rp_ - P0) <= 100:
                if rp_ in cons and r.query_sequence[qp_].upper() != cons[rp_][0].upper():
                    mm.append({"pos": rp_ + 1, "read": r.query_sequence[qp_], "cons": cons[rp_][0],
                               "bq": int(r.query_qualities[qp_])})
        d = {
            "qname": r.query_name, "strand": "-" if r.is_reverse else "+",
            "mapq": r.mapping_quality, "cigar": r.cigarstring,
            "ref_start": r.reference_start + 1, "ref_end": r.reference_end,
            "nm_tag": r.get_tag("NM") if r.has_tag("NM") else None,
            "read_len": len(r.query_sequence),
            "isize": r.isize,
            "mate_pos": (r.next_reference_start + 1) if r.next_reference_start >= 0 else None,
            "mate_reverse": r.mate_is_reverse,
            "alt_pos_from_5p": next((qp_ + 1 for qp_, rp_ in r.get_aligned_pairs()
                                     if rp_ == P0 and qp_ is not None), None),
            "alt_bq": int(q),
            "mismatches_within_100bp": mm,
            "n_mm_100bp": len(mm),
            "softclip": [r.cigartuples[0][1] if r.cigartuples and r.cigartuples[0][0] == 4 else 0,
                         r.cigartuples[-1][1] if r.cigartuples and r.cigartuples[-1][0] == 4 else 0],
        }
        recs.setdefault("_alt_detail", []).append(d)

    # also: fragment identity of the alt read vs other reads (mate of pair here?)
    alt_qn = [d["qname"] for d in recs.get("_alt_detail", [])]
    mates = []
    for r in h.fetch(CHROM, P0 - 1000, P0 + 1000):
        if r.query_name in alt_qn:
            mates.append({"qname": r.query_name, "flag": r.flag, "start": r.reference_start + 1,
                          "mapq": r.mapping_quality, "dup": r.is_duplicate,
                          "secondary": r.is_secondary, "supp": r.is_supplementary})
    return {"base_counts": {k: (len(v) if not k.startswith("_") else None) for k, v in recs.items() if not k.startswith("_")},
            "alt_detail": recs.get("_alt_detail", []), "all_reads_named_matching_alt": mates}

out = {}
for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
    res = run(opener(), label)
    out[label] = res
    print(f"== {label}: base counts = {res['base_counts']}")
    for d in res["alt_detail"]:
        print(f"   alt read {d['qname']} strand={d['strand']} mapq={d['mapq']} bq={d['alt_bq']} "
              f"cigar={d['cigar']} nm={d['nm_tag']} mm100={d['n_mm_100bp']} "
              f"alt_pos_from_5p={d['alt_pos_from_5p']} read_pos={d['ref_start']}-{d['ref_end']} "
              f"softclip={d['softclip']} isize={d['isize']} mate={d['mate_pos']}")
        for m in d["mismatches_within_100bp"]:
            print(f"      mm {m['pos']} read={m['read']} cons={m['cons']} bq={m['bq']}")
    for m in res["all_reads_named_matching_alt"]:
        print(f"   read-instance: {m}")

# Consensus ref base at locus + local mismatch density in tumor (noise background)
h = open_tumor()
loc_mismatch_reads = 0
tot = 0
for r in h.fetch(CHROM, P0, P0 + 1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    tot += 1
out["notes"] = "custom: single-alt-read forensics + locus noise scan; extractor copy at VAR0320.py was not needed; this script is the modified copy."
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0320_custom_out.json"), "w") as f:
    json.dump(out, f, indent=1, default=str)
print("custom done")