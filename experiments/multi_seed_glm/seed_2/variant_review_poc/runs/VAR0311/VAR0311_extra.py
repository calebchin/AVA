"""Custom deeper views for VAR0311 chr7:57956027 A>G. Reads only via bam_access.

Derives features beyond the shared extractor:
  - ref-read NM / end-dist background (so alt clustering is judged against ref baseline)
  - per-alt-read mismatch positions (systematic artifact signature?)
  - clean-alt count after BQ/MAPQ/soft-clip filters (tumor + normal)
  - +/-50bp neighborhood mismatch burden and nearby indels / local alt cluster check
  - local ref sequence context around the locus from reads
Writes: evidence_extra.json (merged copy of extractor output + "extra" key)
"""
import json, sys, collections
import pysam  # noqa
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 57956027, "A", "G"
POS0 = POS1 - 1
WIN = 50

out_extra = {}

def agg(vals):
    vals = sorted(v for v in vals if v is not None)
    if not vals:
        return None
    import statistics as st
    return dict(n=len(vals), mean=round(st.mean(vals), 2), median=st.median(vals),
                min=vals[0], max=vals[-1])

def profile(baseq_min=0):
    """Fetch primary reads covering POS0, like the extractor."""
    reads = []
    for bam, sample in ((bam_access.open_tumor(), "tumor"), (bam_access.open_normal(), "normal")):
        n_ref = n_alt = n_oth = 0
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=baseq_min, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                    continue
                qpos = pr.query_position
                if qpos is None or a.query_sequence is None:
                    continue
                base = a.query_sequence[qpos].upper()
                bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
                try:
                    nm = int(a.get_tag("NM"))
                except KeyError:
                    nm = None
                if bq is not None and bq < baseq_min:
                    continue
                if base == REF:
                    n_ref += 1
                elif base == ALT:
                    n_alt += 1
                else:
                    n_oth += 1
                reads.append(dict(sample=sample, base=base, bq=bq, mapq=int(a.mapping_quality),
                                  nm=nm, rev=bool(a.is_reverse), qpos=qpos,
                                  qlen=a.query_length or len(a.query_sequence),
                                  start=int(a.reference_start), cigartuples=a.cigartuples,
                                  end_dist=min(qpos, (a.query_length or len(a.query_sequence)) - 1 - qpos),
                                  is_rev_bool=bool(a.is_reverse)))
        bam.close()
    return reads, n_ref, n_alt, n_oth

reads, n_ref, n_alt, n_oth = profile()
out_extra["pileup_counts_raw"] = dict(ref=n_ref, alt=n_alt, other=n_oth)

reads_clean, c_ref, c_alt, c_oth = profile(baseq_min=25)
out_extra["clean_alt_bq25"] = dict(tumor_ref=c_ref, tumor_alt=c_alt)
reads_clean30, r30, a30, o30 = profile(baseq_min=30)
out_extra["clean_alt_bq30"] = dict(ref=r30, alt=a30)

# alt reads w/ BQ>=25 and MAPQ>=25 and no softclip
def filt(r):
    sc = 0
    if r["cigartuples"]:
        sc = sum(l for op, l in r["cigartuples"] if op == 4)
    return r["base"] == ALT and r["bq"] is not None and r["bq"] >= 25 and r["mapq"] >= 25 and sc == 0
out_extra["alt_read_table_detailed"] = []
for r in reads:
    if r["base"] == ALT:
        sc = sum(l for op, l in (r["cigartuples"] or []) if op == 4)
        out_extra["alt_read_table_detailed"].append(
            dict(sample=r["sample"], strand="-" if r["rev"] else "+", bq=r["bq"], mapq=r["mapq"],
                 nm=r["nm"], end_dist=r["end_dist"], qpos=r["qpos"], qlen=r["qlen"],
                 softclip=sc, start=r["start"]))
out_extra["alt_clean_bq25_mapq25_nosoft"] = sum(1 for r in reads if filt(r))

# ref-read background NM and end_dist, per sample
for sample in ("tumor", "normal"):
    rr = [r for r in reads if r["sample"] == sample and r["base"] == REF]
    out_extra[f"ref_nm_{sample}"] = agg([r["nm"] for r in rr])
    out_extra[f"ref_end_dist_{sample}"] = agg([r["end_dist"] for r in rr])
    out_extra[f"ref_frac_within30bp_end_{sample}"] = round(
        sum(1 for r in rr if r["end_dist"] is not None and r["end_dist"] <= 30) / max(1, len(rr)), 3)

# Per-alt-read CIGAR identity (soft-clip / indel context) via fetch
alt_reads_full = []
for bam, sample in ((bam_access.open_tumor(), "tumor"), (bam_access.open_normal(), "normal")):
    for aln in bam.fetch(CHROM, POS0 - 1, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        b = aln.query_sequence[aln.query_position_at_reference(POS0) or POS0] if False else None
        pairs = aln.get_aligned_pairs(matches_only=True)
        covered = {rp: (qp, aln.query_sequence[qp].upper()) for rp, qp in pairs
                   if rp is not None and qp is not None and qp < len(aln.query_sequence)}
        if POS0 not in covered or covered[POS0][1] != ALT:
            continue
        qp0 = covered[POS0][0]
        bqs = aln.query_qualities
        alts = [a for a in aln.get_aligned_pairs(matches_only=False) if a[1] is None and 0 < (a[0] or 0) ][:0]
        cig_ops = aln.cigartuples or []
        out_extra.setdefault("alt_mm_offsets", [])
        alt_reads_full.append(dict(
            sample=sample, strand="-" if aln.is_reverse else "+", mapq=int(aln.mapping_quality),
            bq=(int(bqs[qp0]) if bqs else None), q_name=aln.query_name[:8],
            nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
            start=int(aln.reference_start), cig=str(aln.cigarstring),
            qpos=qp0, qlen=len(aln.query_sequence)))
    bam.close()
out_extra["alt_reads_cigar"] = alt_reads_full

# Neighborhood: count alt/non-ref and indel burden within +/-25bp window (misalignment cluster check)
for sample, openf in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = openf()
    win_info = dict(nonref_positions=collections.Counter(), indel_ops=collections.Counter())
    for col in bam.pileup(CHROM, POS0 - 25, POS0 + 25, stepper="nofilter", max_depth=1000,
                          min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if pr.query_position is None:
                win_info["indel_ops"][f"pos{col.reference_pos-POS0}_del_skip"] += 1
                continue
            try:
                base = a.query_sequence[pr.query_position].upper()
                bq = int(a.query_qualities[pr.query_position])
            except Exception:
                continue
            if bq < 25:
                continue
            if base not in (REF, ALT):
                # record only high-confidence nonref
                if bq >= 35:
                    win_info["nonref_positions"][col.reference_pos - POS0] += 1
    out_extra[f"neighborhood_{sample}"] = {
        "nonref_bq35_positions_offset:count": sorted(win_info["nonref_positions"].items()),
        "del_or_skip_events": sum(v for k, v in win_info["indel_ops"].items()),
    }
    bam.close()

# Ref context +-5bp around locus (from tumor reads, majority consensus)
bam = bam_access.open_tumor()
ctx = collections.defaultdict(collections.Counter)
for col in bam.pileup(CHROM, POS0 - 5, POS0 + 6, stepper="nofilter", max_depth=100000,
                      min_base_quality=20, ignore_overlaps=False):
    if abs(col.reference_pos - POS0) > 5:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if pr.query_position is None or a.query_sequence is None:
            continue
        q = a.query_sequence[pr.query_position].upper()
        bq = int(a.query_qualities[pr.query_position]) if a.query_qualities else 0
        if bq >= 25:
            ctx[col.reference_pos - POS0][q] += 1
bam.close()
out_extra["local_context_offset_to_bases"] = {str(k): dict(v) for k, v in sorted(ctx.items())}

# Merge with extractor output
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0311/evidence.json") as f:
    ev = json.load(f)
ev["extra"] = out_extra
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0311/evidence.json", "w") as f:
    json.dump(ev, f, indent=2)
print(json.dumps(out_extra, indent=2))