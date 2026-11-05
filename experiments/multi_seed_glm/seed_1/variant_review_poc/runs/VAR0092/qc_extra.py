#!/usr/bin/env python
import json
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0092")

CHROM, POS0 = "chr11", 108864493 - 1


def mean_bq(aln):
    if aln.query_qualities is None:
        return None
    qs = list(aln.query_qualities)
    return sum(qs) / len(qs) if qs else None


def scan(bam, label, span=60):
    reads = [r for r in bam.fetch(contig=CHROM, start=POS0, stop=POS0 + 1)
             if not (r.is_secondary or r.is_supplementary or r.is_duplicate)
             and r.query_sequence and r.query_qualities is not None]
    from md_analysis import decode_md, base_at
    alt = [r for r in reads if base_at(r, POS0) == "T"]
    ref = [r for r in reads if base_at(r, POS0) == "G"]
    out = dict(sample=label,
               alt_read_meanBQ=[round(mean_bq(r), 1) for r in alt],
               ref_read_meanBQ_median=sorted(mean_bq(r) for r in ref)[len(ref)//2],
               ref_read_meanBQ_min=None, ref_read_meanBQ_lt25=0,
               alt_reads_rev=[r.is_reverse for r in alt],
               alt_reads_read1=[r.is_read1 for r in alt])
    mb = sorted(mean_bq(r) for r in ref)
    out["ref_read_meanBQ_min"] = round(mb[0], 1)
    out["ref_read_meanBQ_lt25"] = sum(1 for v in mb if v < 25)

    # window: positions (other than the site) showing a single-read T non-ref call with
    # low BQ, i.e. isolated low-quality T errors -> damage/cluster hotspot context
    iso_t = []
    for p in range(POS0 - span, POS0 + span + 1):
        if p == POS0:
            continue
        tots = 0
        ts = []
        for r in reads:
            off = None
            refl, qoff = r.reference_start, 0
            for op, l in (r.cigartuples or []):
                if op in (0, 7, 8):
                    if refl <= p < refl + l: off = qoff + (p - refl); break
                    refl += l; qoff += l
                elif op == 1: qoff += l
                elif op in (2, 3):
                    refl += l
                    if refl > p: break
                elif op == 4: qoff += l
            if off is None:
                continue
            tots += 1
            if r.query_sequence[off].upper() == "T":
                ts.append((round(mean_bq(r), 1), int(r.query_qualities[off])))
        if ts and len(ts) <= 2:
            iso_t.append(dict(offset=p - POS0, n=len(ts), depth=tots,
                              mean_read_bqs=[t[0] for t in ts],
                              site_bqs=[t[1] for t in ts]))
    out["isolated_low_count_T_calls_in_window"] = iso_t
    out["n_isolated_T_positions"] = len(iso_t)
    return out


def main():
    import bam_access
    bt = bam_access.open_tumor(); bn = bam_access.open_normal()
    res = scan(bt, "tumor"), scan(bn, "normal")
    bt.close(); bn.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0092/qc_extra.json", "w") as fh:
        json.dump(res, fh, indent=2)
    for r in res:
        alt_iso_t = [p for p in r["isolated_low_count_T_calls_in_window"]
                     if any(b < 20 for b in p["site_bqs"])]
        print(r["sample"], "altReadMeanBQ=", r["alt_read_meanBQ"],
              "refMedianMeanBQ=", r["ref_read_meanBQ_median"], "refMinMeanBQ=", r["ref_read_meanBQ_min"])
        print("   isolated 1-2-read T positions in +/-60bp window:", r["n_isolated_T_positions"],
              " of which with site-BQ<20:", len(alt_iso_t))
        for p in alt_iso_t[:12]:
            print("     ", p)
    print("written qc_extra.json")


if __name__ == "__main__":
    main()
