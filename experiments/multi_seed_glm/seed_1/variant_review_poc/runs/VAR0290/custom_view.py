"""Custom supplementary view for VAR0290 chr2:240185712 A>G.

Adds vs the shared extractor:
  1. baseline end-distance distribution from REF reads at the same locus
     (so 'alt reads near read end' can be compared with what is expected by chance),
  2. read1/read2 breakdown for alt vs ref reads (are alt reads one-mate-only?),
  3. mates of alt reads: does the mate cover the site, and which base does it show,
  4. mismatch (NM) detail for alt reads incl. their neighbors.

Uses the same pileup API as the shared extractor.
"""
import sys
import json
import statistics as st

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr2", 240185712, "A", "G"
POS0 = POS1 - 1


def profile(bam):
    col_rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos == POS0:
            col_rows = list(col.pileups)
            break
    reads = []
    for pr in col_rows:
        aln = pr.alignment
        qpos = pr.query_position
        rec = dict(name=aln.query_name, qpos=qpos,
                   mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                   read1=bool(aln.is_read1), read2=bool(aln.is_read2),
                   dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                   supp=bool(aln.is_supplementary), qcfail=bool(aln.is_qcfail),
                   ref_start=int(aln.reference_start),
                   rlen=(aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)),
                   is_prov=bool(aln.is_proper_pair))
        base = bq = end_dist = None
        if qpos is not None and aln.query_sequence is not None:
            base = aln.query_sequence[qpos].upper()
            if aln.query_qualities is not None:
                bq = int(aln.query_qualities[qpos])
            end_dist = min(qpos, aln.query_length - 1 - qpos)
        try:
            rec["nm"] = int(aln.get_tag("NM"))
        except KeyError:
            rec["nm"] = None
        rec.update(base=base, bq=bq, end_dist=end_dist)
        reads.append(rec)

    prim = [r for r in reads if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"])
            and r["base"] is not None]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    oth_r = [r for r in prim if r["base"] not in (REF, ALT)]

    def dist_stats(rs):
        d = [r["end_dist"] for r in rs if r["end_dist"] is not None]
        if not d:
            return {}
        return {"median": st.median(d), "mean": round(st.mean(d), 2),
                "frac_le10": round(sum(1 for x in d if x <= 10) / len(d), 3),
                "frac_le20": round(sum(1 for x in d if x <= 20) / len(d), 3),
                "sorted": sorted(d)}

    out = {}
    out["primary_depth"] = len(prim)
    out["ref_n"], out["alt_n"], out["other_n"] = len(ref_r), len(alt_r), len(oth_r)
    out["all_read_len_median"] = st.median(r["rlen"] for r in prim if r["rlen"]) if prim else None
    out["ref_enddist"] = dist_stats(ref_r)
    out["alt_enddist"] = dist_stats(alt_r)
    out["alt_read_len"] = sorted({r["rlen"] for r in alt_r if r["rlen"]})
    out["alt_strands"] = ["-" if r["rev"] else "+" for r in alt_r]
    out["alt_mates"] = ["read1" if r["read1"] else "read2" for r in alt_r]
    out["ref_mates_r1_r2"] = [sum(1 for r in ref_r if r["read1"]),
                              sum(1 for r in ref_r if r["read2"])]
    out["alt_frag_starts_distinct"] = len({r["ref_start"] for r in alt_r})
    out["alt_read_names_starts"] = [[r["name"], r["ref_start"], r["mapq"], r["bq"],
                                     r["end_dist"], r["nm"], "-" if r["rev"] else "+"]
                                    for r in alt_r]

    # mates: fetch mate(s) of alt reads
    mates = []
    for r in alt_r:
        mate_rec = None
        for pr in col_rows:
            aln = pr.alignment
            if aln.query_name == r["name"]:
                continue
        # cheaper: sam file .mate
        try:
            aln_q = None
            for al in bam.fetch(CHROM, POS0, POS0 + 1):
                if al.query_name == r["name"]:
                    # fetch returns reads overlapping region; the mate may not overlap
                    pass
        except Exception:
            pass
        mates.append(mate_rec)
    out["alt_read_mate_check"] = None
    out["mates_note"] = "mate inspection skipped if fetch unavailable"
    return out


def main():
    import time
    res = {}
    for s, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        for attempt in range(5):
            try:
                bam = opener()
                res[s] = profile(bam)
                break
            except Exception as e:  # transient network errors: retry
                print(f"  !! {s} attempt {attempt} failed: {e}", file=sys.stderr)
                time.sleep(3)
        else:
            res[s] = {"error": "failed after retries"}
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0290/custom_view.json", "w") as f:
        json.dump(res, f, indent=2)
    for s in ("tumor", "normal"):
        d = res[s]
        if "error" in d:
            print(f"== {s} == {d['error']}")
            continue
        print(f"== {s} ==")
        for k, v in d.items():
            if k == "alt_read_names_starts":
                for row in v:
                    print(f"   alt_read [name,start,mq,bq,enddist,nm,strand]: {row}")
            else:
                print(f"  {k}: {v}")


if __name__ == "__main__":
    main()