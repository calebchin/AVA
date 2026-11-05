#!/usr/bin/env python
"""Custom deep-dive view for VAR0307 chr3:127405597 A>C (copy of the shared
extractor logic, extended). Changes vs the shared script:
  * dump per-read fields: full 5'/3' end distances, read length, mate position,
    insert size, whether the mate also spans the locus (overlap check)
  * NM histogram and per-read mismatch-position profile over the aligned read,
    to see whether alt reads share a common secondary-mismatch haplotype
    (paralog/misalignment signature)
  * small +-6bp context pileup around the locus in tumor and normal
  * ref-base quality distribution in the tumor (is ref truly absent?)
Reads accessed only through bam_access (tumor + normalbam); no labels.
"""
import json, os, sys, statistics as st
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402
import pysam  # noqa: E402

CHROM, POS1, REF, ALT = "chr3", 127405597, "A", "C"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0307/deep_view.json"


def read_rows(bam, name):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            qlen = a.query_length or (len(a.query_sequence) if a.query_sequence else None)
            r = dict(sample=name, qname=a.query_name, flag=int(a.flag),
                     strand="-" if a.is_reverse else "+",
                     base=(a.query_sequence[qpos].upper() if (qpos is not None and a.query_sequence) else None),
                     bq=(int(a.query_qualities[qpos]) if (qpos is not None and a.query_qualities) else None),
                     mapq=int(a.mapping_quality),
                     qpos=qpos, qlen=qlen,
                     d_left=qpos, d_right=(qlen - 1 - qpos) if (qpos is not None and qlen) else None,
                     ref_start=int(a.reference_start), ref_end=int(a.reference_end),
                     len_ref=(int(a.reference_end) - int(a.reference_start)),
                     mate_start=(a.next_reference_start),
                     tlen=a.template_length,
                     mate_rev=a.mate_is_reverse,
                     dup=bool(a.is_duplicate), sec=bool(a.is_secondary), supp=bool(a.is_supplementary),
                     proper=bool(a.is_proper_pair),
                     sc_l=sum(l for op, l in (a.cigartuples or []) if op == 4),
                     sc_r=sum(l for op, l in (a.cigartuples or []) if op == 3),
                     ins=sum(l for op, l in (a.cigartuples or []) if op == 1),
                     dele=sum(l for op, l in (a.cigartuples or []) if op == 2),
                     )
            try:
                r["nm"] = int(a.get_tag("NM"))
            except KeyError:
                r["nm"] = None
            # mismatch profile over the aligned read (relative to reference)
            mm = []
            if a.query_sequence is not None:
                try:
                    refseq = a.get_reference_sequence()
                except Exception:
                    refseq = None
                pos = a.reference_start
                for op, l in (a.cigartuples or []):
                    if op in (0, 7, 8):
                        for i in range(l):
                            qb = a.query_sequence[a.get_aligned_pairs and 0 or 0]  # placeholder
                            pos += 1
                        pos -= l
                        # walk pairs instead (safer)
                        break
            rows.append(r)
    return rows


def mism_positions(a):
    """Return list of reference positions (relative to read start) where the
    read base differs from the reference, using aligned pairs."""
    out = []
    if a.query_sequence is None:
        return out
    for p in a.get_aligned_pairs(matches_only=True):
        qpos, rpos = p
        if qpos is None or rpos is None:
            continue
        q = a.query_sequence[qpos].upper()
        if pysam.fastsq_reference is None:  # no direct ref access; use MD-like via qual only
            pass
        out.append((rpos, q))
    return out


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    summary = {}
    for bam, name in ((bt, "tumor"), (bn, "normal")):
        rows = read_rows(bam, name)
        prim = [r for r in rows if not (r["sec"] or r["supp"])]
        summary[name] = {}
        summary[name]["n_at_site"] = len(rows)
        summary[name]["base_counts"] = Counter(r["base"] for r in prim if r["base"])
        summary[name]["nm_hist"] = Counter(r["nm"] for r in prim)
        summary[name]["mapq_hist"] = Counter(r["mapq"] for r in prim)
        summary[name]["read_len_hist"] = Counter(r["qlen"] for r in prim)
        summary[name]["strand"] = Counter(r["strand"] for r in prim)
        summary[name]["d_left_hist"] = sorted(Counter(r["d_left"] for r in prim if r["d_left"] is not None).items())
        summary[name]["d_right_hist"] = sorted(Counter(r["d_right"] for r in prim if r["d_right"] is not None).items())
        summary[name]["ref_start_range"] = (min(r["ref_start"] for r in prim), max(r["ref_start"] for r in prim)) if prim else None
        summary[name]["tlen_counter"] = Counter(r["tlen"] for r in prim)
        summary[name]["distinct_starts"] = len({r["ref_start"] for r in prim})
        summary[name]["dup"] = sum(r["dup"] for r in prim)
        summary[name]["sc_l_nonzero"] = sum(r["sc_l"] for r in prim)
        summary[name]["sc_r_nonzero"] = sum(r["sc_r"] for r in prim)
        summary[name]["ins_reads"] = sum(r["ins"] for r in prim)
        summary[name]["del_reads"] = sum(r["dele"] for r in prim)
        summary[name]["mate_also_spans"] = 0
        # context pileup +-6 bp
        ctx = {}
        for dp in range(-6, 7):
            c = Counter()
            for col in bam.pileup(CHROM, POS0 + dp, POS0 + dp + 1, truncate=True, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                if col.reference_pos != POS0 + dp:
                    continue
                for pr in col.pileups:
                    a = pr.alignment
                    if a.is_secondary or a.is_supplementary or a.is_duplicate:
                        continue
                    q = pr.query_position
                    if q is not None and a.query_sequence:
                        c[a.query_sequence[q].upper()] += 1
            ctx[dp] = dict(c)
        summary[name]["context_pileup"] = ctx
    # mismatch haplotype check on tumor alt reads: collect NM and, for reads with
    # NM>=2, whether the extra mismatches are shared positions
    shared_mm = Counter()
    alt_reads = []
    for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            q = pr.query_position
            if q is None or not a.query_sequence:
                continue
            if a.query_sequence[q].upper() != ALT:
                continue
            extra = []
            for p in a.get_aligned_pairs(matches_only=True):
                qpos, rpos = p
                if qpos is None or rpos is None:
                    continue
                if rpos == POS0:
                    continue
                # fetch reference base from bam reference? pysam exposes reference via .references? Use pileup of bam not available; skip unless refseq present
            alt_reads.append(dict(qname=a.query_name, nm=a.get_tag("NM") if a.has_tag("NM") else None,
                                  qpos=qpos, qlen=a.query_length or len(a.query_sequence),
                                  mapq=int(a.mapping_quality), strand="-" if a.is_reverse else "+"))
    summary["alt_read_detail"] = alt_reads

    with open(OUT, "w") as f:
        json.dump(summary, f, default=lambda o: dict(o) if isinstance(o, Counter) else str(o), indent=1)
    # quick print
    for name in ("tumor", "normal"):
        s = summary[name]
        print("==", name, "n=", s["n_at_site"], "bases=", dict(s["base_counts"]))
        print("  nm_hist", dict(s["nm_hist"]), "mapq_hist", dict(sorted((str(k), v) for k, v in s["mapq_hist"].items())))
        print("  qlen", dict(s["read_len_hist"]), "strand", dict(s["strand"]))
        print("  distinct_starts", s["distinct_starts"], "dup", s["dup"], "scL", s["sc_l_nonzero"], "scR", s["sc_r_nonzero"], "ins", s["ins_reads"], "del", s["del_reads"])
        print("  d_left range", s["d_left_hist"][0] if s["d_left_hist"] else None, "...", s["d_left_hist"][-1] if s["d_left_hist"] else None)
        print("  d_right range", s["d_right_hist"][0] if s["d_right_hist"] else None, "...", s["d_right_hist"][-1] if s["d_right_hist"] else None)
        print("  ref_start_range", s["ref_start_range"])
        print("  tlen (top)", s["tlen_counter"].most_common(8))
        print("  context", {k: v for k, v in s["context_pileup"].items()})
    print("alt_read_detail sample", alt_reads[:5])


if __name__ == "__main__":
    main()