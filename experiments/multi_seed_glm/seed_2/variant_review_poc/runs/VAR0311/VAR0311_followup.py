"""Focused follow-ups for VAR0311 (pileup-only, read-keyed):
  1. Per-column majority consensus over POS0-60..POS0+60 (BQ>=25, primary, no dup).
  2. For each ALT read, mismatches vs consensus: count + shared-offset analysis.
  3. For a background sample of REF reads: mismatch counts vs consensus (same metric).
  4. Neighboring minority alleles (consensus non-majority fraction per column) to spot
     nearby variant/misalignment hotspots and check the del_or_skip event in normal.
  5. Read names of alt reads (tumor vs normal overlap).
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr7", 57956026
LO, HI = POS0 - 60, POS0 + 60

def collect(sample, openf):
    bam = openf()
    cols = {}
    for col in bam.pileup(CHROM, LO, HI, stepper="nofilter", max_depth=100000,
                          min_base_quality=25, ignore_overlaps=False):
        off = col.reference_pos - POS0
        per = collections.defaultdict(list)  # off -> base -> [(qname, strand, bq)]
        dsk = 0
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if pr.query_position is None or a.query_sequence is None:
                dsk += 1
                continue
            b = a.query_sequence[pr.query_position].upper()
            if b in "ACGT":
                per[b].append((a.query_name, a.is_reverse))
        tot = sum(len(v) for v in per.values())
        if tot:
            cols[off] = dict(counts={b: len(v) for b, v in per.items()},
                             fwd={b: sum(1 for _, r in v if not r) for b, v in per.items()},
                             names={b: [q for q, _ in v] for b, v in per.items()},
                             del_skip=dsk, tot=tot)
    bam.close()
    return cols

out = {}
for sample, openf in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    cols = collect(sample, openf)
    # local consensus
    cons = {}
    minor = []
    for off, c in sorted(cols.items()):
        top, ntop = max(c["counts"].items(), key=lambda kv: kv[1])
        cons[off] = top
        frac = round(ntop / c["tot"], 4)
        if frac < 0.95 and abs(off) <= 2:
            minor.append(dict(off=off, counts=c["counts"], fwd=c["fwd"], frac=frac,
                              names=c["names"]))
    out[f"{sample}_local_consensus_ok"] = True
    # per-read bases within window: qname -> {off: (base,bq)} -- need bq, refetch with bq stored
    # mismatch vs consensus per read: re-derive using stored names is not enough, so
    # rebuild a second pass keyed by read.
    bam = openf()
    readbases = collections.defaultdict(dict)
    readmeta = {}
    for col in bam.pileup(CHROM, LO, HI, stepper="nofilter", max_depth=100000,
                          min_base_quality=0, ignore_overlaps=False):
        off = col.reference_pos - POS0
        if off not in cons:
            continue
        c = cols[off]
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if pr.query_position is None or a.query_sequence is None:
                continue
            b = a.query_sequence[pr.query_position].upper()
            bq = int(a.query_qualities[pr.query_position]) if a.query_qualities else 0
            if b not in "ACGT" or bq < 25:
                continue
            readbases[(sample, a.query_name)][off] = b
            readmeta[(sample, a.query_name)] = (a.is_reverse, a.reference_start, a.query_name)
    bam.close()
    # mismatch profiles
    def mism(qn):
        d = readbases.get((sample, qn), {})
        return dict(count=sum(1 for off, b in d.items() if cons[off] != b),
                    offsets=sorted([off for off, b in d.items() if cons[off] != b]),
                    n_covered=len(d))
    alt_names = set()
    for off in cols:
        alt_names |= set(cols[off]["names"].get("G", []))
    res = {"consensus_minor_near_locus": minor[:6],
           "alt_read_names": sorted(alt_names),
           "alt_mm": {},
           "ref_mm_bg": {},
           "cols_del_skip_near": {off: cols[off]["del_skip"] for off in cols
                                  if cols[off]["del_skip"] and abs(off) <= 10}}
    for qn in sorted(alt_names):
        res["alt_mm"][qn] = mism(qn)
    bg = [mism(q) for (s, q), m in readmeta.items() if s == sample and q in alt_names]
    refq = [q for (s, q) in readbases if s == sample and q not in alt_names]
    sample_ref_mm = []
    for s, q in list(readmeta.keys()):
        if s != sample:
            continue
        d = readbases[(s, q)]
        c = sum(1 for off, bb in d.items() if cons[off] != bb)
        sample_ref_mm.append(c)
    import statistics as st
    mm_all = [m["count"] for m in [mism(q) for (s, q) in readmeta if s == sample]]
    res["per_read_mm_vs_consensus"] = dict(
        n_reads=len(mm_all), mean=round(st.mean(mm_all), 2), median=st.median(mm_all),
        max=max(mm_all), frac_zero_mm=round(sum(1 for v in mm_all if v == 0) / len(mm_all), 3))
    out[f"{sample}"] = res

# cross-sample name overlap among alt reads
tn = set(out["tumor"]["alt_read_names"])
nn = set(out["normal"]["alt_read_names"])
out["alt_name_overlap_tumor_normal"] = sorted(tn & nn)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0311/evidence.json") as f:
    ev = json.load(f)
ev["extra"]["consensus_followups"] = out
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0311/evidence.json", "w") as f:
    json.dump(ev, f, indent=2)
out.pop("tumor", None)
print(json.dumps({"tumor_summary": out.get("tumor") or {}, "normal": out.get("normal"),
                  "overlap": out["alt_name_overlap_tumor_normal"]}, indent=2))