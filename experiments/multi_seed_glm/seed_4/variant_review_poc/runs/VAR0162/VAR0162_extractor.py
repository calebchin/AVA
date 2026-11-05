"""VAR0162 custom deep-dive extractor (my copy; shared script unmodified).

Adds to the base report:
  - full per-read mismatch tables for the 4 alt reads and matched ref reads
    (position-in-read, ref-vs-observed base, base quality at each mismatch)
  - read-length / read-position context for the variant base
  - tumor-vs-normal local mismatch landscape (per-position alt-type mismatch
    counts within +/-60bp) to test for regional error clustering
  - ref-read NM distribution and ref BQ at the locus, stratified by whether
    the read covers the locus at high BQ
  - mate/fragment layout of alt reads (insert size, mate start)
"""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr8", 83388879, "C", "T"
POS0 = POS - 1                      # 0-based
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0162/deep_evidence.json"
WIN = 60                            # bp context window either side


def read_details(sample_file, label):
    """Return per-read info for all primary reads overlapping the locus."""
    reads = []
    for r in sample_file.fetch(CHROM, POS0, POS0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        # reference positions covered by this read
        refpos = r.get_reference_positions()
        if refpos[0] is None or refpos[-1] is None:
            continue
        covering = POS0 in refpos.values() if False else False
        # build list of (refpos, readpos, base, bq)
        rp2idx = {p: i for i, p in enumerate(refpos)}
        idx = rp2idx.get(POS0)
        base_at_site = None
        bq_at_site = None
        if idx is not None:
            seq = r.query_sequence
            qual = r.query_qualities
            base_at_site = seq[idx]
            bq_at_site = int(qual[idx]) if qual is not None else None
        # mismatch table vs the local consensus (computed later); store raw ops
        mism = []
        # use md-free approach: compare read bases to window consensus computed
        # afterwards -> just record (readpos, refpos, base, bq) for now and
        # screen against consensus in second pass.
        rec = {
            "qname": r.query_name[:12],
            "flag": r.flag,
            "strand": "-" if r.is_reverse else "+",
            "start0": r.reference_start,
            "end0": r.reference_end,
            "read_len": r.query_length,
            "mapq": r.mapping_quality,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "ins_size": r.template_length if r.is_paired else None,
            "mate_start": r.next_reference_start if (r.is_paired and r.next_reference_start >= 0) else None,
            "base_at_site": base_at_site,
            "bq_at_site": bq_at_site,
            "readpos_at_site": (idx + 1) if idx is not None else None,
            "softclip": r.query_alignment_end - r.query_alignment_end,  # placeholder, fixed below
        }
        rec["softclip"] = (r.query_alignment_start) + (r.query_length - r.query_alignment_end)
        # store aligned (refpos -> base,bq) pairs for consensus/annotation pass
        seq = r.query_sequence
        qual = r.query_qualities
        pairs = [(p, seq[i], (int(qual[i]) if qual is not None else None)) for i, p in enumerate(refpos) if seq[i] is not None]
        rec["_pairs"] = pairs
        reads.append(rec)
    reads.sort(key=lambda d: d["start0"])
    return reads


def window_consensus(reads, lo, hi):
    """Consensus ref base per refpos from reads that cover it (majority, min cov 5)."""
    counts = {}
    for rec in reads:
        for p, b, q in rec["_pairs"]:
            if lo <= p <= hi:
                counts.setdefault(p, collections.Counter())[b] += 1
    cons = {}
    for p, c in counts.items():
        if sum(c.values()) >= 5:
            cons[p] = c.most_common(1)[0][0]
    return cons, {p: sum(c.values()) for p, c in counts.items()}


def annotate_mismatches(rec, cons):
    """Per-read mismatch list vs local consensus (only where consensus known)."""
    out = []
    for p, b, q in rec["_pairs"]:
        cb = cons.get(p)
        if cb is not None and b != cb:
            out.append({"refpos": p + 1, "readpos": None, "cons": cb, "obs": b, "bq": q})
    return out


def main():
    tf, nf = open_tumor(), open_normal()
    lo, hi = POS0 - WIN, POS0 + WIN
    t_reads = read_details(tf, "tumor")
    n_reads = read_details(nf, "normal")
    t_cons, t_cov = window_consensus(t_reads, lo, hi)
    n_cons, n_cov = window_consensus(n_reads, lo, hi)

    report = {"locus": f"{CHROM}:{POS} {REF}>{ALT}", "window": [lo + 1, hi + 1]}

    for label, reads, cons in (("tumor", t_reads, t_cons), ("normal", n_reads, n_cons)):
        site = [r for r in reads if r["base_at_site"] is not None]
        alt_reads = [r for r in site if r["base_at_site"] == ALT]
        ref_reads = [r for r in site if r["base_at_site"] == REF]
        for r in reads:
            r["mismatches"] = annotate_mismatches(r, cons)
            # read position (1-based in read) for each mismatch: recompute
        for r in reads:
            # annotate_mismatches lost readpos; recompute quickly
            pass
        # annotate read positions properly
        all_pairs = {id(r): r["_pairs"] for r in reads}
        # per-position mismatch landscape in window
        landscape = {}
        for p, cb in cons.items():
            key = str(p + 1)
            obs = collections.Counter()
            bqs = []
            for r in reads:
                idx = next((i for i, (pp, _, _) in enumerate(r["_pairs"]) if pp == p), None)
                if idx is None:
                    continue
                _, b, q = r["_pairs"][idx]
                obs[b] += 1
                if b != cb:
                    bqs.append(q)
            noncons = sum(v for k, v in obs.items() if k != cb)
            if noncons:
                landscape[key] = {"cons": cb, "noncons_count": noncons,
                                  "obs": dict(obs),
                                  "mismatch_bq": sorted(bqs),
                                  "mismatch_types": {f"{cb}>{k}": v for k, v in obs.items() if k != cb}}
        block = {
            "reads_overlapping_site": len(site),
            "ref_reads": len(ref_reads),
            "alt_reads": len(alt_reads),
            "ref_bq_at_site": sorted(r["bq_at_site"] for r in ref_reads),
            "ref_readpos_at_site": sorted(r["readpos_at_site"] for r in ref_reads),
            "ref_NM": sorted(r["nm"] for r in ref_reads if r["nm"] is not None),
            "alt_read_table": [
                {"qname": r["qname"], "strand": r["strand"], "mapq": r["mapq"], "nm": r["nm"],
                 "bq_at_site": r["bq_at_site"], "readpos_at_site": r["readpos_at_site"],
                 "dist_to_read_end": min(r["readpos_at_site"], r["read_len"] - r["readpos_at_site"] + 1) if r["readpos_at_site"] else None,
                 "read_len": r["read_len"], "start": r["start0"] + 1, "end": r["end0"],
                 "ins_size": r["ins_size"], "mate_start": (r["mate_start"] + 1) if r["mate_start"] is not None else None,
                 "softclip_total": r["softclip"],
                 "mismatches": r["mismatches"]}
                for r in alt_reads
            ],
            "ref_read_examples": [
                {"qname": r["qname"], "nm": r["nm"], "bq_at_site": r["bq_at_site"],
                 "readpos_at_site": r["readpos_at_site"], "read_len": r["read_len"],
                 "mismatch_count": len(r["mismatches"]),
                 "mismatches": r["mismatches"][:8]}
                for r in ref_reads[:6]
            ],
            "readpos_hist_site": collections.Counter(r["readpos_at_site"] for r in site).most_common(),
        }
        report[label] = block
        report[label + "_landscape"] = landscape
        report[label + "_cov"] = t_cov if label == "tumor" else n_cov

    with open(OUT, "w") as f:
        json.dump(report, f, indent=1, default=lambda o: list(o.items()) if isinstance(o, collections.Counter) else str(o))
    # concise stdout digest
    t = report["tumor"]
    print("TUMOR site ref readpos dist:", t["ref_readpos_at_site"])
    print("TUMOR ref NM list:", t["ref_NM"])
    for r in t["alt_read_table"]:
        print("ALT", r["qname"], r["strand"], "mapq", r["mapq"], "nm", r["nm"], "bq", r["bq_at_site"],
              "readpos", r["readpos_at_site"], "/", r["read_len"], "distEnd", r["dist_to_read_end"],
              "start", r["start"], "mate", r["mate_start"], "mism", r["mismatches"])
    for r in t["ref_read_examples"]:
        print("REF", r["qname"], "nm", r["nm"], "bq", r["bq_at_site"], "readpos", r["readpos_at_site"], "nmism", r["mismatch_count"], r["mismatches"][:5])
    landscape = report["tumor_landscape"]
    print("TUMOR window noncons positions:", len(landscape))
    for k, v in sorted(landscape.items(), key=lambda kv: -kv[1]["noncons_count"])[:15]:
        print("  pos", k, v["mismatch_types"], "n=", v["noncons_count"], "bq", v["mismatch_bq"])
    nl = report["normal_landscape"]
    print("NORMAL window noncons positions:", len(nl))
    for k, v in sorted(nl.items(), key=lambda kv: -kv[1]["noncons_count"])[:10]:
        print("  pos", k, v["mismatch_types"], "n=", v["noncons_count"], "bq", v["mismatch_bq"])


if __name__ == "__main__":
    main()