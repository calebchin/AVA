#!/usr/bin/env python
"""Modified extractor for VAR0100 (chr16:4764292 A>G), pass 3: mate + context checks."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr16", 4764292
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0100"


def readset(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = a.query_sequence[qpos].upper() if (qpos is not None and a.query_sequence) else None
            bq = int(a.query_qualities[qpos]) if (qpos is not None and a.query_qualities) else None
            rows.append(dict(
                qname=a.query_name, base=base, bq=bq, qpos=qpos,
                ref_start=int(a.reference_start), ref_end=int(a.reference_end),
                rev=bool(a.is_reverse), mapq=int(a.mapping_quality),
                r1=bool(a.is_read1), r2=bool(a.is_read2),
                mate_start=int(a.next_reference_start), tlen=int(a.template_length or 0),
                nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                cigar=a.cigarstring, dup=a.is_duplicate))
    return rows


T = readset(bam_access.open_tumor())
N = readset(bam_access.open_normal())
alts_T = [r for r in T if r["base"] == "G"]
alts_N = [r for r in N if r["base"] == "G"]
out = dict(locus=f"{CHROM}:{POS1}", tumor=dict(n=len(T), nG=len(alts_T)), normal=dict(n=len(N), nG=len(alts_N)))

# mate bases at the site (any read covering the site, by qname)
def site_by_qname(bam):
    d = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            d[a.query_name] = (a.query_sequence[qp].upper(),
                               int(a.query_qualities[qp]) if a.query_qualities else None,
                               bool(a.is_reverse), int(a.reference_start), int(a.reference_end))
    return d

tq = site_by_qname(bam_access.open_tumor())
tbam = bam_access.open_tumor()
nq = site_by_qname(bam_access.open_normal())

# scan mates of alt reads across +-150bp window
mates_of_alt = {r["qname"] for r in alts_T}
mate_flags = {r["qname"]: (r["r1"], r["r2"]) for r in alts_T}
mate_scan = collections.defaultdict(dict)
for col in tbam.pileup(CHROM, POS0 - 150, POS0 + 150, stepper="nofilter",
                       max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    p = col.reference_pos
    for pr in col.pileups:
        a = pr.alignment
        qp = pr.query_position
        if qp is None or a.query_sequence is None or a.query_name not in mates_of_alt:
            continue
        if (a.is_read1, a.is_read2) != mate_flags[a.query_name]:
            mate_scan[a.query_name][p - POS0] = (a.query_sequence[qp].upper(),
                                                 int(a.query_qualities[qp]) if a.query_qualities else None)
tbam.close()
out["tumor"]["alt"] = [dict(qname=r["qname"], start=r["ref_start"], end=r["ref_end"], qlen=None,
                            qpos=r["qpos"], bq=r["bq"], mapq=r["mapq"], rev=r["rev"],
                            r1=r["r1"], r2=r["r2"], mate_start=r["mate_start"], tlen=r["tlen"],
                            nm=r["nm"], cigar=r["cigar"], site_from_tq=tq.get(r["qname"]),
                            mate_bases_window=mate_scan.get(r["qname"], {}))
                       for r in alts_T]
out["normal"]["alt"] = [dict(qname=r["qname"], start=r["ref_start"], end=r["ref_end"], qpos=r["qpos"],
                             bq=r["bq"], mapq=r["mapq"], rev=r["rev"], r1=r["r1"], r2=r["r2"])
                        for r in alts_N]
# also: do any qnames in NORMAL match tumor alt qnames (unlikely cross-sample)? skip.

# context consensus +-30
tbam3 = bam_access.open_tumor()
cons = {}
for col in tbam3.pileup(CHROM, POS0 - 30, POS0 + 30, stepper="nofilter",
                        max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    p = col.reference_pos
    cb = collections.Counter(pr.alignment.query_sequence[pr.query_position].upper()
                             for pr in col.pileups
                             if pr.query_position is not None and pr.alignment.query_sequence)
    cons[p] = cb.most_common(1)[0][0]
tbam3.close()
out["context_60"] = "".join(cons.get(p, ".") for p in range(POS0 - 30, POS0 + 30))
out["site_ref"] = cons.get(POS0)

# reads at site ending at 4764299 (tumor and normal)
out["tumor"]["reads_at_site_by_end"] = sorted(
    (r["base"], "R" if r["rev"] else "F", "r1" if r["r1"] else ("r2" if r["r2"] else "?"), r["qname"], r["bq"], r["mapq"])
    for r in T)
out["normal"]["reads_at_site_by_end_Gs"] = [r for r in N if r["base"] == "G"]

with open(f"{OUT}/extra_diag3.json", "w") as fh:
    json.dump(out, fh, indent=1)

print("== tumor alt reads ==")
for r in out["tumor"]["alt"]:
    print(json.dumps(r))
print("== normal alt reads ==", json.dumps(out["normal"]["alt"]))
print("site_ref:", out["site_ref"])
print("context +-30:", out["context_60"])
print("tumor reads at site (base, strand, mate, qname, bq, mq):")
for x in out["tumor"]["reads_at_site_by_end"]:
    print("  ", x)