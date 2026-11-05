#!/usr/bin/env python
"""VAR0105 follow-up dump: identities/qualities of alt-read mismatches and
per-column (tumor + normal) base composition within +/-10bp of the locus."""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS0 = 65909012 - 1
CHROM = "chr5"
EVID = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0105/evidence.json"
LO, HI = POS0 - 10, POS0 + 11


def dump(bam, tag):
    cons = collections.defaultdict(collections.Counter)
    reads = []
    for aln in bam.fetch(CHROM, LO, HI):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail or aln.query_sequence is None:
            continue
        if not (LO <= aln.reference_start < HI) and not (POS0 - 0 <= POS0 < HI):
            pass
        seq = aln.query_sequence.upper()
        qual = aln.query_qualities
        cig = aln.cigartuples or []
        rpos, qpos = aln.reference_start, 0
        col = {}
        cigma = {}
        for op, l in cig:
            if op in (0, 7, 8):
                for i in range(l):
                    rp, qp = rpos + i, qpos + i
                    if LO <= rp < HI:
                        col[rp] = seq[qp]
                        cigma[(rp, seq[qp])] = int(qual[qp]) if qual is not None else 0
                rpos += l; qpos += l
            elif op in (1, 4):
                qpos += l
            elif op in (2, 3):
                rpos += l
            elif op in (5, 6):
                pass
            else:
                break
        if not col:
            continue
        for rp, b in col.items():
            if qual is None or True:
                cons[rp][b] += 1
        reads.append(dict(qname=aln.query_name, is_rev=aln.is_rev if hasattr(aln, "is_rev") else aln.is_reverse,
                          mapq=int(aln.mapping_quality), bases=col, bq=cigma,
                          ref_start=int(aln.reference_start),
                          nm=(lambda t: (int(t), aln.get_tag("NM"))[1] if aln.has_tag("NM") else None)(aln.get_tag("NM")) if False else (int(aln.get_tag("NM")) if aln.has_tag("NM") else None)))
    percol = {rp: dict(cons[rp]) for rp in sorted(cons)}
    return percol, reads


def main():
    bt = bam_access.open_tumor()
    tcol, treads = dump(bt, "tumor")
    bt.close()
    bn = bam_access.open_normal()
    ncol, nreads = dump(bn, "normal")
    bn.close()

    altreads = [r for r in treads if r["bases"].get(POS0) == "T"]
    refreads = [r for r in treads if r["bases"].get(POS0) == "A"]
    out = dict(per_column_tumor={}, per_column_normal={})
    # consensus from normal for mismatch annotation
    consensus = {rp: max(c.items(), key=lambda kv: kv[1])[0] for rp, c in ncol.items()
                 if max(c.values()) >= 5}
    n_consensus = {}
    for rp in sorted(set(ncol) | set(tcol)):
        n_consensus[rp] = dict(normal=ncol.get(rp, {}), tumor=tcol.get(rp, {}), cons=consensus.get(rp))
    out["per_column_pm10"] = n_consensus
    out["alt_read_mismatch_detail"] = []
    for r in altreads:
        mm = []
        for rp in sorted(r["bases"]):
            if rp in consensus and r["bases"][rp] != consensus[rp]:
                mm.append(dict(offset=rp - POS0, refbase=consensus[rp], readbase=r["bases"][rp],
                               bq=r["bq"].get((rp, r["bases"][rp])), strand=("-" if r["is_rev"] else "+"),
                               mapq=r["mapq"], nm=r["nm"], ref_start=r["ref_start"], qname=r["qname"]))
        refmatch = []
        for rp in sorted(r["bases"]):
            if rp in consensus and r["bases"][rp] == consensus[rp]:
                refmatch.append(rp - POS0)
        out["alt_read_mismatch_detail"].append(dict(qname=r["qname"], mismatches=mm,
                                                    covered_offsets=len(r["bases"]),
                                                    aligned_match_offsets=refmatch[:40]))
    out["ref_read_mismatch_summary"] = []
    for r in refreads:
        mm = [rp - POS0 for rp in sorted(r["bases"]) if rp in consensus and r["bases"][rp] != consensus[rp]]
        if mm:
            out["ref_read_mismatch_summary"].append(dict(qname=r["qname"], offsets=mm,
                                                         strand=("-" if r["is_rev"] else "+"), mapq=r["mapq"]))
    with open(EVID) as fh:
        evid = json.load(fh)
    evid["derived"]["mismatch_bases_pm10"] = out
    with open(EVID, "w") as fh:
        json.dump(evid, fh, indent=2)
    slim = {k: v for k, v in out.items() if k != "alt_read_mismatch_detail"}
    print(json.dumps(out["alt_read_mismatch_detail"], indent=1))
    print("== columns with non-uniform support (offset, tumor counts, normal counts, consensus) ==")
    for rp in sorted(out["per_column_pm10"]):
        d = out["per_column_pm10"][rp]
        tn, nn = d["tumor"], d["normal"]
        if len(tn) > 1 or len(nn) > 1:
            print(rp - POS0, "tumor:", dict(tn), " normal:", dict(nn), " cons:", d["cons"])


if __name__ == "__main__":
    main()