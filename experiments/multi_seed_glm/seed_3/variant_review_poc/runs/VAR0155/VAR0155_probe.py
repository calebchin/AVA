#!/usr/bin/env python
"""VAR0155 deep probe: background C>A error structure + mate evidence at chr5:30647180."""
import sys, os, json
from collections import Counter, defaultdict

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access
import pysam

V = dict(chrom="chr5", pos=30647180, ref="C", alt="A")
POS0 = V["pos"] - 1


def pileup_col(bam):
    """All primary reads covering the locus with their base/bq/etc."""
    out = []
    for col in bam.pileup(V["chrom"], POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                out.append(dict(qname=a.query_name, base=None))
                continue
            bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            out.append(dict(qname=a.query_name, base=a.query_sequence[qpos].upper(), bq=bq,
                            rev=a.is_reverse, mapq=a.mapping_quality,
                            start=int(a.reference_start),
                            end_dist=min(qpos, (a.query_length or len(a.query_sequence)) - 1 - qpos),
                            nm=nm, next_start=int(a.next_reference_start or -1)))
    return out


def neighbor_error_profile(bam, sample, window=200):
    """Counts of reads showing A at reference-C positions in [pos-window, pos+window],
    split by strand, end distance, and bq. Background C>A error structure."""
    counts = defaultdict(lambda: dict(depth=0, altA=0, fwd_depth=0, fwd_A=0,
                                      rev_depth=0, rev_A=0, A_near_end=0, A_bq_below=0,
                                      allC_A_ends=[]))
    region = (V["pos"] - 1 - window, V["pos"] + window)
    for col in bam.pileup(V["chrom"], region[0], region[1], stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p1 = col.reference_pos + 1
        if not (region[0] <= p1 <= region[1]):
            continue
        # reference base at this position per read consensus context: use the C check
        # only when the overwhelming majority of reads show C or the ref base is C per
        # the pileup consensus -- we cannot read the reference genome, so we treat
        # majority base as the reference base.
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            base = a.query_sequence[qpos].upper()
            strand = "fwd" if not a.is_reverse else "rev"
            c = counts[p1]
            c["depth"] += 1
            c[f"{strand}_depth"] += 1
            bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else 0
            qlen = a.query_length or len(a.query_sequence)
        # after per-read pass: decide the consensus base
        # (do not add alt counts in this loop -- separate pass below)
        pass
    # second pass per position to compute consensus and error counts
    out = []
    for p1, c in counts.items():
        if c["depth"] < 20:
            continue
        out.append((p1, c))
    return out


def detailed_neighbor_profile(bam, sample, window=200):
    """Per-position: majority base, count of A miscalls, their strand/bq/end_dist (majority==C only)."""
    rows = defaultdict(list)
    region = (V["pos"] - 1 - window, V["pos"] + window)
    for col in bam.pileup(V["chrom"], region[0], region[1], stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p1 = col.reference_pos + 1
        if not (region[0] <= p1 <= region[1]):
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            base = a.query_sequence[qpos].upper()
            bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else 0
            qlen = a.query_length or len(a.query_sequence)
            rows[p1].append((base, bq, a.is_reverse, min(qpos, qlen - 1 - qpos), a.mapping_quality))
    res = []
    for p1, rs in sorted(rows.items()):
        counts = Counter(b for b, *_ in rs)
        if not counts or counts["C"] < 30:
            continue
        majority, maj_n = counts.most_common(1)[0]
        if majority != "C" or maj_n < 0.9 * len(rs):
            continue  # only positions where C is the clear reference
        A_reads = [(bq, rev, ed, mq) for b, bq, rev, ed, mq in rs if b == "A"]
        rec = dict(pos=p1, depth=len(rs), A=len(A_reads))
        if A_reads:
            rec["A_detail"] = A_reads[:20]
            rec["A_rev"] = sum(1 for _, rev, _, _ in A_reads if rev)
            rec["A_near_end10"] = sum(1 for _, _, ed, _ in A_reads if ed <= 10)
            rec["A_bq_lt20"] = sum(1 for bq, _, _, _ in A_reads if bq < 20)
        res.append(rec)
    return res


def main():
    report = {}
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        cols = pileup_col(bam)
        bases = Counter(r["base"] for r in cols)
        named = [r for r in cols if r.get("base") == "A"]
        # ref-read NM background
        ref_nms = [r["nm"] for r in cols if r.get("base") == "C" and r.get("nm") is not None]
        ref_ed = [r["end_dist"] for r in cols if r.get("base") == "C"]
        # mate check: for each A-frag start, find other reads from the same fragment (via qname)
        qname_map = defaultdict(list)
        for r in cols:
            qname_map[r["qname"]].append(r)
        mates = {}
        for r in named:
            sibs = qname_map[r["qname"]]
            mates[r["qname"]] = [(s.get("base"), s.get("rev"), s.get("start")) for s in sibs]
        # neighbor profile
        neigh = detailed_neighbor_profile(bam, label)
        A_at_ends_fwd = sum(1 for n in neigh for x in n.get("A_detail", []) if not x[2] and x[3] <= 10)
        A_at_ends_rev = sum(1 for n in neigh for x in n.get("A_detail", []) if x[2] and x[3] <= 10)
        A_fwd = sum(1 for n in neigh for x in n.get("A_detail", []) if not x[2])
        A_rev = sum(1 for n in neigh for x in n.get("A_detail", []) if x[2])
        nC_positions = len(neigh)
        avg_depth = (sum(n["depth"] for n in neigh) / nC_positions) if nC_positions else 0
        # background C>A rate on rev reads at end_dist<=10, from neighbor C positions
        revC_end10_reads = 0
        report[label] = dict(
            base_counts_at_site=dict(bases),
            alt_reads_named=[dict(qname=r["qname"], bq=r.get("bq"), rev=r.get("rev"),
                                  start=r.get("start"), end_dist=r.get("end_dist"),
                                  nm=r.get("nm"), next_start=r.get("next_start"))
                             for r in named],
            alt_read_siblings_at_site=mates,
            ref_read_nm=dict(n=len(ref_nms), mean=round(sum(ref_nms) / len(ref_nms), 3) if ref_nms else None,
                             max=max(ref_nms) if ref_nms else None),
            neighbor_C_positions=nC_positions,
            neighbor_avg_depth=round(avg_depth, 1),
            neighbor_A_fwd=A_fwd, neighbor_A_rev=A_rev,
            neighbor_A_end10_fwd=A_at_ends_fwd, neighbor_A_end10_rev=A_at_ends_rev,
            neighbor_A_examples=[n for n in neigh if n.get("A", 0) > 0][:30],
        )
        bam.close()
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe_results.json"), "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    print(json.dumps(report, indent=2, default=str)[:6000])


if __name__ == "__main__":
    main()