#!/usr/bin/env python
"""VAR0169 derived read-level features. Opens alignment files only, via bam_access."""
import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr11", 42294699, "A", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0169/derived.json"

def sc_len(a):
    return sum(l for op, l in (a.cigartuples or []) if op == 4)

def profile(bam, label):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            base = a.query_sequence[qpos].upper() if qpos is not None and a.query_sequence else None
            bq = int(a.query_qualities[qpos]) if qpos is not None and a.query_qualities else None
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            reads.append(dict(
                base=base, bq=bq, mapq=int(a.mapping_quality), rev=a.is_reverse,
                qpos=qpos, qlen=(a.query_length or (len(a.query_sequence) if a.query_sequence else None)),
                nm=nm, softclip=sc_len(a), qname=a.query_name,
                ref_start=int(a.reference_start), mate_ref=int(a.next_reference_start),
                mate_rev=a.mate_is_reverse, insize=a.template_length))
    out = dict(label=label, n=len(reads))
    for b in (REF, ALT):
        rs = [r for r in reads if r["base"] == b]
        nms = [r["nm"] for r in rs if r["nm"] is not None]
        out[f"{b}_n"] = len(rs)
        out[f"{b}_nm"] = dict(n=len(nms), med=st.median(nms) if nms else None,
                              min=min(nms) if nms else None, max=max(nms) if nms else None)
    # qpos of alt reads relative to read start, by strand
    alts = [r for r in reads if r["base"] == ALT]
    out["alt_detail"] = [dict(strand=("-" if r["rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
                              nm=r["nm"], qpos=r["qpos"], qlen=r["qlen"],
                              frac=r["qpos"] / (r["qlen"] - 1) if (r["qpos"] is not None and r["qlen"]) else None,
                              qname=r["qname"], ref_start=r["ref_start"], mate_ref=r["mate_ref"],
                              insize=r["insize"]) for r in alts]
    # ref-read NM histogram (context: is NM=1 common in this region?)
    refnms = [r["nm"] for r in reads if r["base"] == REF and r["nm"] is not None]
    hist = {}
    for v in refnms:
        hist[v] = hist.get(v, 0) + 1
    out["ref_nm_hist"] = {str(k): v for k, v in sorted(hist.items())}
    # ref read end_dist spread for comparison
    for tag, rs in (("ref", [r for r in reads if r["base"] == REF]), ("alt", alts)):
        ds = []
        for r in rs:
            if r["qpos"] is not None and r["qlen"]:
                ds.append(min(r["qpos"], r["qlen"] - 1 - r["qpos"]))
        out[f"{tag}_end_dist_med"] = st.median(ds) if ds else None
    # fragment grouping among alt reads: distinct qnames, overlap-dedup (same qname both mates)
    qn_alt = {}
    for r in alts:
        qn_alt.setdefault(r["qname"], []).append(r)
    out["alt_distinct_qnames"] = len(qn_alt)
    out["alt_qnames_multi"] = {k: len(v) for k, v in qn_alt.items() if len(v) > 1}
    # alt reads by ref_start distance: any adjacent-start stack (single fragment's both mates = 1 qname)
    out["alt_ref_starts"] = sorted(r["ref_start"] for r in alts)
    return out

def mate_check(bam, alts):
    """For each alt read, fetch its mate pair and see what base the mate carries (if it overlaps site)."""
    res = []
    for d in alts:
        qn = d["qname"]
        found = None
        for r in bam.fetch(CHROM, POS0 - 500, POS0 + 500):
            if (r.query_name == qn and not (r.is_secondary or r.is_supplementary)
                    and int(r.reference_start) != d["ref_start"]):
                if r.reference_start <= POS0 < r.reference_end and r.query_sequence:
                    tp = r.reference_start
                    idx = None
                    for op, l in (r.cigartuples or []):
                        if op in (0, 7, 8):
                            if tp <= POS0 < tp + l:
                                idx = (POS0 - tp) if op in (0, 7) else None
                                break
                            tp += l
                        elif op == 1:
                            pass
                        elif op == 2 or op == 3:
                            tp += l
                        elif op == 4:
                            pass
                        else:
                            break
                    if idx is not None:
                        found = dict(mate_rev=r.is_reverse, base=r.query_sequence[idx].upper(),
                                     bq=int(r.query_qualities[idx]), ref_start=int(r.reference_start))
        res.append(dict(qname=qn, mate=found))
    return res

rep = {}
tumor = None
bt = bam_access.open_tumor()
rep["tumor"] = profile(bt, "tumor")
alts_t = rep["tumor"]["alt_detail"]
try:
    rep["tumor"]["mate_check"] = mate_check(bt, alts_t)
except Exception as e:
    rep["tumor"]["mate_check"] = f"error: {e}"
bt.close()
bn = bam_access.open_normal()
rep["normal"] = profile(bn, "normal")
# normal: any T at position incl. low-BQ? (primary ref A count already from extractor) also check other bases
rn = [r["base"] for r in []]
bn.close()
# window context: per-read mismatch map +-10bp in tumor (base composition at neighbors)
rep["note"] = "window context not needed unless flagged"
with open(OUT, "w") as f:
    json.dump(rep, f, indent=2)
print(json.dumps(rep, indent=2))