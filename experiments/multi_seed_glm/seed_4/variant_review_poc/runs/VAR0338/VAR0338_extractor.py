"""VAR0338 custom view: full per-read context for chr7:97951035 T>C.

Adds to the shared extractor's features:
- raw read records for all reads overlapping the site (qname, cigar, NM, mapq, mismatches)
- window-level base composition and mismatch-density around the site (150bp flank)
- alt-read mismatch positions to detect clustered misalignment (mis-mapped segment)
"""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS0 = "chr7", 97951035 - 1  # 0-based
REF, ALT = "T", "C"
FLANK = 150


def mismatches(read):
    out = []
    qpos = 0
    rpos = read.reference_start
    for op, ln in read.cigarstats and zip(
        [c[0] for c in read.cigartuples] if read.cigartuples else [],
        [c[1] for c in read.cigartuples] if read.cigartuples else [],
    ) or []:
        pass
    return out


def walk(read):
    """Yield (ref_pos, query_pos, base, ref_base) for M/=/X ops."""
    seq = read.query_sequence
    qual = read.query_qualities
    ref = read.get_reference_sequence()
    qpos = 0
    rpos = read.reference_start
    for op, ln in (read.cigartuples or []):
        if op in (0, 7, 8):  # M = X
            for i in range(ln):
                if 0 <= rpos + i < len(ref):
                    out.append((rpos + i, qpos + i, seq[qpos + i], ref[rpos + i]))
            qpos += ln
            rpos += ln
        elif op in (1,):  # I
            qpos += ln
        elif op in (2,):  # D
            rpos += ln
        elif op in (4,):  # S
            qpos += ln
        else:
            pass
    return qpos and None


def read_details(read, ref_seq):
    seq = read.query_sequence
    qual = read.query_qualities
    mism = []
    qpos = 0
    rpos = read.reference_start
    for op, ln in (read.cigartuples or []):
        if op in (0, 7, 8):
            for i in range(ln):
                rr = ref_seq[rpos + i] if 0 <= rpos + i < len(ref_seq) else ""
                if rr and seq[qpos + i].upper() != rr.upper():
                    mism.append({"refpos": rpos + i + 1, "offset": rpos + i - POS0,
                                 "ref": rr, "alt": seq[qpos + i],
                                 "bq": qual[qpos + i] if qual else None})
            qpos += ln
            rpos += ln
        elif op == 1:
            mism.append({"ins": ln, "refpos": rpos + 1})
            qpos += ln
        elif op == 2:
            mism.append({"del": ln, "refpos": rpos + 1})
            rpos += ln
        elif op == 4:
            qpos += ln
        elif op == 5:
            pass
    return mism


def main():
    ref_seq_cache = {}
    report = {}
    for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
        f = opener()
        # reference sequence around the site: use read-aligned reference via pysam.get_reference_sequence
        try:
            ref_seq = f.get_reference_sequence(CHROM, max(0, POS0 - FLANK), POS0 + FLANK).upper()
        except Exception:
            ref_seq = ""
        site_reads = []
        for read in f.fetch(CHROM, POS0 - FLANK, POS0 + FLANK):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.reference_start > POS0 or read.reference_end <= POS0:
                continue
            base = None
            qpos = 0
            rpos = read.reference_start
            for op, ln in (read.cigartuples or []):
                if op in (0, 7, 8):
                    if rpos <= POS0 < rpos + ln:
                        base = read.query_sequence[qpos + (POS0 - rpos)].upper()
                        bq = read.query_qualities[qpos + (POS0 - rpos)]
                    qpos += ln
                    rpos += ln
                elif op == 1:
                    qpos += ln
                elif op == 2:
                    rpos += ln
                elif op == 4:
                    qpos += ln
            end_dist = min(POS0 - read.reference_start, read.reference_end - 1 - POS0)
            site_reads.append({
                "qname": read.query_name,
                "flag": read.flag,
                "mate_rev": bool(read.mate_is_reverse),
                "mapq": read.mapping_quality,
                "base": base,
                "bq": bq if base else None,
                "start": read.reference_start + 1,
                "end": read.reference_end,
                "end_dist": end_dist,
                "nm": read.get_tag("NM") if read.has_tag("NM") else None,
                "softclip": (read.query_alignment_start or 0) + (len(read.query_sequence) - (read.query_alignment_end or len(read.query_sequence))),
                "mismatches": read_details(read, ref_seq) if base and base == ALT else [],
                "insert_size": read.template_length,
            })
        site_reads.sort(key=lambda r: (r["base"] != ALT, r["start"]))
        # window base composition ±10 and ±25
        win = collections.Counter()
        win25 = collections.Counter()
        n_win = n_win25 = 0
        for read in f.fetch(CHROM, POS0 - 60, POS0 + 60):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            qpos = 0
            rpos = read.reference_start
            for op, ln in (read.cigartuples or []):
                if op in (0, 7, 8):
                    for i in range(ln):
                        p = rpos + i
                        if POS0 - 10 <= p <= POS0 + 10:
                            win[read.query_sequence[qpos + i].upper()] += 1
                            n_win += 1
                        if POS0 - 25 <= p <= POS0 + 25:
                            win25[read.query_sequence[qpos + i].upper()] += 1
                            n_win25 += 1
                    qpos += ln
                    rpos += ln
                elif op == 1:
                    qpos += ln
                elif op == 2:
                    rpos += ln
                elif op == 4:
                    qpos += ln
        report[name] = {
            "site_reads": site_reads,
            "window10_bases": dict(win),
            "window25_bases": dict(win25),
        }
        f.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0338/custom_evidence.json", "w") as fh:
        json.dump(report, fh, indent=2)
    for name, rep in report.items():
        print("==", name)
        for r in rep["site_reads"]:
            if r["base"] == ALT or r["base"] is None:
                print(json.dumps(r))
        print("window10:", rep["window10_bases"], "window25:", rep["window25_bases"])


if __name__ == "__main__":
    main()