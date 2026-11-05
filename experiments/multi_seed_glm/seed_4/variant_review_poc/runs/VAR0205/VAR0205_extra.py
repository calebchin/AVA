#!/usr/bin/env python
"""Custom supplemental view for VAR0205 chr7:226013 T>C.

Added features beyond the shared extractor (changes vs scripts/extract_pileup_features.py):
  1. Reference-position distribution of the end_distance distribution of ALL primary
     reads (ref reads included) -> is the locus only ever covered near read ends?
  2. Per-read other-mismatch profile on alt reads (via MD tag): positions of the
     non-alt mismatches, to see whether alt reads share a common secondary mismatch
     (signature of paralogous/repeat misalignment) or are scattered (random error).
  3. MQ stratified base calls: which bases do the low-MQ (<20) reads carry here?
  4. Read-length and reference context window identity check: alt-ref-start offsets.
Reads only the two alignment files via the shared bam_access helper. No verdicts here.
"""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr7", 226013, "T", "C"
POS0 = POS1 - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_evidence.json")


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def profile(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            qlen = aln.query_length or len(aln.query_sequence)
            md = None
            try:
                md = aln.get_tag("MD")
            except KeyError:
                pass
            # other mismatches: positions (ref-offset) where MD says substitution, at
            # low bam-readout cost we recompute from MD string
            other_mm = []
            if md:
                try:
                    other_mm = md_other_mismatch_positions(md, qpos)
                except Exception:
                    other_mm = ["MD_PARSE_ERR"]
            reads.append(dict(
                base=base, bq=bq, mapq=int(aln.mapping_quality),
                rev=bool(aln.is_reverse),
                end_dist=min(qpos, qlen - 1 - qpos),
                qpos=qpos, qlen=qlen, ref_start=int(aln.reference_start),
                softclip=softclip_len(aln), nm=(aln.get_tag("NM") if aln.has_tag("NM") else None),
                md=str(md) if md is not None else None, other_mm=other_mm,
                dup=aln.is_duplicate, sec=aln.is_secondary or aln.is_supplementary))
    return [r for r in reads if not (r["dup"] or r["sec"])]


def md_other_mismatch_positions(md, qpos):
    """Return list of (qpos_delta_from_variant_base) distances of MD-tagged mismatches
    other than the one at the variant's query position."""
    toks = []
    num = ""
    i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c
        elif c == "^":
            toks.append(("del", None))
            i += 1
            while i < len(md) and md[i].isalpha():
                i += 1
            num = ""
        elif c in "ACGTNacgtn":
            toks.append(("mm", len(num)))
            # each single match consumed by num handled below
            num = ""
        i += 1
    # Rebuild properly: positions of mismatches in query coordinates
    q = 0
    out = []
    j = 0
    while j < len(md):
        c = md[j]
        if c.isdigit():
            n = ""
            while j < len(md) and md[j].isdigit():
                n += md[j]; j += 1
            q += int(n)
            continue
        if c == "^":
            k = j + 1
            while k < len(md) and md[k] in "ACGTNacgtn":
                k += 1
            j = k
            continue
        if c in "ACGTNacgtn":
            # single mismatch at query position q; advance one query base
            # but MD encodes consecutive mismatches as e.g. 'ACGT2' -> consume pairs
            nxt = j + 1
            while nxt < len(md) and md[nxt] in "ACGTNacgtn" and (nxt - j) < 1:
                nxt += 1
            # handle runs: MD like "0A0C" each letter with leading count 0; here a
            # single letter = one mismatch at q
            if q != qpos:
                out.append(abs(q - qpos))
            q += 1
            j += 1
            continue
        j += 1
    # NOTE: MD mismatching letter itself encodes ref-> alt; letter consumes 1 query base
    return out


def summarize(tag, reads):
    ref_r = [r for r in reads if r["base"] == REF]
    alt_r = [r for r in reads if r["base"] == ALT]
    res = {
        "primary_n": len(reads),
        "ref_n": len(ref_r),
        "alt_n": len(alt_r),
        "all_reads_end_dist_le5": sum(1 for r in reads if r["end_dist"] <= 5),
        "all_reads_end_dist_dist": enddist_hist(reads),
        "ref_end_dist_le5": sum(1 for r in ref_r if r["end_dist"] <= 5),
        "ref_end_dist_le5_by_strand": [sum(1 for r in ref_r if r["end_dist"] <= 5 and not r["rev"]),
                                       sum(1 for r in ref_r if r["end_dist"] <= 5 and r["rev"])],
        "alt_read_detail": [dict(base=r["base"], bq=r["bq"], mapq=r["mapq"], strand=("-" if r["rev"] else "+"),
                                 end_dist=r["end_dist"], qpos=r["qpos"], qlen=r["qlen"],
                                 softclip=r["softclip"], nm=r["nm"], md=r["md"],
                                 other_mm=r["other_mm"], ref_start=r["ref_start"]) for r in alt_r],
        "lowmq_base_calls": basecalls_lowmq(reads),
        "ref_read_sample_md": [r["md"] for r in ref_r[:0]],
    }
    return res


def enddist_hist(reads):
    h = {}
    for r in reads:
        key = "0-5" if r["end_dist"] <= 5 else ("6-10" if r["end_dist"] <= 10 else ("11-20" if r["end_dist"] <= 20 else ">20"))
        h[key] = h.get(key, 0) + 1
    return h


def basecalls_lowmq(reads):
    d = {}
    for r in reads:
        if r["mapq"] < 20:
            d.setdefault(r["base"], [0, []])
            d[r["base"]][0] += 1
            d[r["base"]][1].append(r["mapq"])
    return {k: dict(n=v[0], mapqs=v[1]) for k, v in d.items()}


def main():
    bt = bam_access.open_tumor()
    tn = profile(bt); bt.close()
    bn = bam_access.open_normal()
    nn = profile(bn); bn.close()
    out = {"locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT,
           "tumor": summarize("tumor", tn), "normal": summarize("normal", nn)}
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    # concise stdout summary
    for tag, s in (("TUMOR ", out["tumor"]), ("NORMAL", out["normal"])):
        print(f"== {tag} primary={s['primary_n']} ref={s['ref_n']} alt={s['alt_n']}")
        print("   enddist_hist(all primary reads):", s["all_reads_end_dist_dist"])
        print("   ref reads with end_dist<=5:", s["ref_end_dist_le5"], "by strand", s["ref_end_dist_le5_by_strand"])
        print("   lowMQ(<20) base calls:", s["lowmq_base_calls"])
        for rd in s["alt_read_detail"]:
            print(f"   ALT read bq={rd['bq']} mq={rd['mapq']} strand={rd['strand']} end_dist={rd['end_dist']} "
                  f"softclip={rd['softclip']} nm={rd['nm']} other_mm={rd['other_mm']} md={rd['md']}")


if __name__ == "__main__":
    main()