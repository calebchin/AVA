"""Extra read-level features for VAR0217 chr13:42710567 A>G. Own copy; read-only access."""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr13", 42710567, "A", "G"
POS0 = POS1 - 1

def softclip(a):
    if a.cigartuples is None: return 0
    return sum(l for op, l in a.cigartuples if op == 4)

def base_at(a, pos0):
    """return (base,bq,qpos) or (None,None,None) if deleted/skipped/not covering"""
    if not (a.reference_start <= pos0 < a.reference_end or 0):
        pass
    for qpos, rpos in a.get_aligned_pairs(matches_only=False):
        pass
    return None

def look(bam, label):
    out = {"label": label, "other_rows": [], "alt_rows": [], "ref_rows": [],
           "mate_alt_support": [], "ref_nm": [], "mismatch_context": {}}
    col_pos_seen = set()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = bq = endd = None
            if qpos is not None and a.query_sequence is not None:
                base = a.query_sequence[qpos].upper()
                bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
                qlen = a.query_length or len(a.query_sequence)
                endd = min(qpos, qlen - 1 - qpos)
            row = dict(base=base, bq=bq, mapq=int(a.mapping_quality), end_dist=endd,
                       rev=bool(a.is_reverse), dup=bool(a.is_duplicate),
                       sec=bool(a.is_secondary), supp=bool(a.is_supplementary),
                       qcfail=bool(a.is_qcfail), start=int(a.reference_start),
                       name=a.query_name, nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None),
                       sc=softclip(a))
            if a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            if base is None:
                continue  # deletion/skip
            if a.is_duplicate:
                out.setdefault("dup_rows", []).append(row)
                if base == ALT:
                    out["alt_rows"].append(row)
                continue
            if base == ALT:
                out["alt_rows"].append(row)
            elif base == REF:
                out["ref_rows"].append(row)
                if row["nm"] is not None:
                    out["ref_nm"].append(row["nm"])
            else:
                out["other_rows"].append(row)
    # mismatch context: count mismatches per alt read and their positions relative to variant
    alts = out["alt_rows"]
    # gather per alt read: aligned pairs with mismatches near the locus
    for row in alts[:20]:
        row["other_mismatches_within15"] = None
        row["total_mismatches_seen"] = None
        row["mate_supports_alt"] = None
    n_ref = len(out["ref_rows"])
    out["ref_nm_agg"] = dict(n=len(out["ref_nm"]),
                             mean=round(st.mean(out["ref_nm"]), 2) if out["ref_nm"] else None,
                             max=max(out["ref_nm"]) if out["ref_nm"] else None)
    return out

def count_mismatches_near(bam, label, window=20):
    """For alt reads, count base mismatches vs ref within +/- window bp using pileup columns."""
    # simple approach: for each column in window, record which reads disagree with the consensus ref base
    ref_seq_guess = {}  # consensus base per column (majority)
    per_read_mismatch = {}
    per_read_names = {}
    cols = []
    for col in bam.pileup(CHROM, POS0 - window, POS0 + window + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        rpos = col.reference_pos
        counts = {}
        readbases = []
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_qcfail or a.is_duplicate:
                continue
            qp = pr.query_position
            if qp is None:
                continue
            b = a.query_sequence[qp].upper()
            readbases.append((a.query_name, b, int(a.mapping_quality)))
            counts[b] = counts.get(b, 0) + 1
        if not counts:
            continue
        cons = max(counts, key=counts.get)
        cols.append((rpos, cons, counts))
        for name, b, mq in readbases:
            if b != cons:
                per_read_mismatch.setdefault(name, []).append(rpos)
    return [(rpos, cons, counts) for rpos, cons, counts in cols], per_read_mismatch

def main():
    bt = bam_access.open_tumor(); bn = bam_access.open_normal()
    report = {"tumor": look(bt, "tumor"), "normal": look(bn, "normal")}
    # alt reads: NM and positions of other mismatches near locus (tumor)
    cols_t, mm_t = count_mismatches_near(bt, "tumor")
    cols_n, mm_n = count_mismatches_near(bn, "normal")
    for name, rows in (("tumor", report["tumor"]["alt_rows"]), ("normal", report["normal"]["alt_rows"])):
        for r in rows:
            mm = (mm_t if name == "tumor" else mm_n).get(r["name"], [])
            near = [p for p in mm if abs(p - POS0) <= 15 and p != POS0]
            r["other_mismatch_positions_within15"] = near
            r["total_mm_near"] = len(mm)
    # consensus column content near locus (to view context and confirm ref base)
    keep = [c for c in cols_t if abs(c[0] - POS0) <= 6]
    report["tumor_consensus_window"] = [
        dict(pos1=c[0] + 1, cons=c[1],
             counts={k: v for k, v in sorted(c[2].items())}) for c in keep]
    keepn = [c for c in cols_n if abs(c[0] - POS0) <= 6]
    report["normal_consensus_window"] = [
        dict(pos1=c[0] + 1, cons=c[1],
             counts={k: v for k, v in sorted(c[2].items())}) for c in keepn]
    # mate support: for each tumor alt read, fetch its mate region and check base at POS
    mate = []
    for r in report["tumor"]["alt_rows"]:
        try:
            it = bt.fetch(CHROM, POS0, POS0 + 1)
        except Exception as e:
            mate.append(dict(name=r["name"], error=str(e))); continue
        # find read by name among reads covering the site (mate not necessarily here).
        # Instead use __iter__ over mate region via mate reference: need pysam record -> use a.find_pileup? Simpler: scan reads with start near mate pos is complex; use pileup of read's mate coords from the record stored earlier. We skip heavy approach: re-fetch the read itself from bam by name range around site.
        mate.append(dict(name=r["name"]))
    report["note"] = "mate-support check requires per-record handles; see alt_rows for context mismatches instead"
    bt.close(); bn.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0217/extra_features.json", "w") as f:
        json.dump(report, f, indent=2)
    for label in ("tumor", "normal"):
        d = report[label]
        print(f"== {label}: alt primary reads={len(d['alt_rows'])} ref={len(d['ref_rows'])} other={len(d['other_rows'])}")
        for r in d["other_rows"]:
            print("  OTHER:", r)
        for r in d["alt_rows"]:
            print("  ALT:", {k: r[k] for k in ("base","bq","mapq","end_dist","rev","dup","start","nm","sc","other_mismatch_positions_within15","total_mm_near")})
        for r in d.get("dup_rows", []):
            print("  DUP:", r)
        print("  ref_nm_agg:", d["ref_nm_agg"])
    print("tumor consensus window:", json.dumps(report["tumor_consensus_window"]))
    print("normal consensus window:", json.dumps(report["normal_consensus_window"]))

if __name__ == "__main__":
    main()