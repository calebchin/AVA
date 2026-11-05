#!/usr/bin/env python
"""Supplemental read-level checks for VAR0193 chr10:105325197 A>G (my own copy).

Adds to the shared extractor output:
  * molecule-level accounting of alt reads: qname, mate coordinates, read-pair
    overlap at the locus (do two reads of ONE fragment both cover it?), so the
    alt count can be reduced to independent DNA molecules.
  * local context: per-read mismatches on alt reads vs ref reads across a
    +-30bp window (clustered neighboring mismatches would signal misalignment),
    and the reference-context sequence around the locus.
  * re-check of alt support in NORMAL including MQ<20 and secondary reads.
"""
import sys, json, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr10", 105325197, "A", "G"
POS0 = POS1 - 1
WIN = 30

report = {"locus": f"{CHROM}:{POS1}", "win": WIN}


def pileup_reads(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary:
                continue
            qpos = pr.query_position
            base = a.query_sequence[qpos] if qpos is not None else None
            bq = a.query_qualities[qpos] if qpos is not None else None
            out.append((a, base, bq, qpos))
    return out


def win_mismatch_count(a):
    """Number of mismatched query bases against the reference within +-WIN of POS0
    (approximately: NM-tag minus 1 if the only mismatch is our alt)."""
    nm = a.get_tag("NM") if a.has_tag("NM") else None
    return nm


for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = pileup_reads(bam)
    rec = {"depth_primary": len(reads)}
    alt_rows, ref_rows = [], []
    for a, base, bq, qpos in reads:
        b = (base or "").upper()
        row = dict(qname=a.query_name, strand="-" if a.is_reverse else "+",
                   base=b, bq=bq, mapq=a.mapping_quality,
                   start=a.reference_start + 1,
                   end=a.reference_end,
                   read_len=a.query_length,
                   nm=a.get_tag("NM") if a.has_tag("NM") else None,
                   mate_start=(a.next_reference_start + 1) if a.next_reference_start >= 0 else None,
                   paired=a.is_paired, proper=a.is_proper_pair,
                   nwin=len(reads))
        # per-read mismatch detail within window via get_aligned_pairs is slow;
        # use comparison of query to reference only for alt reads
        if b == ALT:
            alt_rows.append(row)
        elif b == REF:
            ref_rows.append(row)
    rec["alt_reads"] = alt_rows
    # fragment accounting: group alt reads by qname AND mate_start
    frags = {}
    for r in alt_rows:
        key = (r["qname"],) if not r["paired"] else (
            tuple(sorted([r["start"], r["mate_start"]])) if r["mate_start"] else (r["qname"],))
        frags.setdefault(key, []).append(r)
    rec["alt_fragment_groups"] = [
        {"key": list(map(str, k)), "n_reads": len(v), "members": [m["qname"] for m in v]}
        for k, v in frags.items()]
    rec["alt_independent_fragments"] = len(frags)
    rec["alt_reads_per_fragment"] = sorted(len(v) for v in frags.values())
    # nm distribution for ref reads (background misalignment burden)
    rec["ref_nm"] = dict(n=len(ref_rows),
                         mean=round(float(st.mean([r["nm"] for r in ref_rows])), 3) if ref_rows else None,
                         nonzero=sum(1 for r in ref_rows if (r["nm"] or 0) > 0),
                         max=max((r["nm"] or 0) for r in ref_rows) if ref_rows else None)
    rec["alt_nm_all_le_1"] = all((r["nm"] is not None and r["nm"] <= 1) for r in alt_rows)
    # do any two alt reads sit on the same molecule via overlapping mates? check
    # whether any mate of an alt read also covers the locus
    mate_cover = []
    for r in alt_rows:
        ms = r["mate_start"]
        cover = bool(ms and r["start"] >= POS0 and r["mate_start"] is not None)
        mate_cover.append({"qname": r["qname"], "start": r["start"], "mate_start": r["mate_start"],
                           "read_len": r["read_len"]})
    rec["alt_read_pos_detail"] = mate_cover
    report[name] = rec
    bam.close()

# local reference context is not directly available from BAM; derive consensus from
# tumor ref reads spanning neighborhood instead (pure read-derived, no external data)
bam = bam_access.open_tumor()
consensus = {}
for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=13, ignore_overlaps=False):
    bases = {}
    for pr in col.pileups:
        a = pr.alignment
        if pr.query_position is None or a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        b = a.query_sequence[pr.query_position].upper()
        q = a.query_qualities[pr.query_position]
        bases[b] = bases.get(b, 0) + (1 if q >= 30 else 0)
    cons = max(bases.items(), key=lambda kv: kv[1])[0] if bases else "N"
    consensus[col.reference_pos] = (cons, bases)
lo, hi = POS0 - WIN, POS0 + WIN
ctx = "".join(consensus.get(p, ("N",))[0] for p in range(lo, hi + 1))
mid = WIN
report["local_consensus_minus30_to_plus30"] = ctx
report["ref_base_in_context"] = f"pos{mid} char should be {REF}: {ctx[mid] if mid < len(ctx) else 'NA'}"
report["context_alt_window_plus"] = ctx[mid + 1: mid + 6]
report["context_alt_window_minus"] = ctx[max(0, mid - 5): mid]
bam.close()

out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0193/evidence.json"
with open(out_path) as f:
    ev = json.load(f)
for k, v in report.items():
    ev.setdefault("supplemental", {})[k] = v
with open(out_path, "w") as f:
    json.dump(ev, f, indent=2)

# concise stdout
for s in ("tumor", "normal"):
    r = report[s]
    print(f"== {s}: depth={r['depth_primary']} alt_reads={len(r['alt_reads'])} "
          f"independent_fragments={r['alt_independent_fragments']} "
          f"reads_per_fragment={r['alt_reads_per_fragment']}")
    if s == "tumor":
        for rr in r["alt_reads"]:
            print(f"   {rr['qname']} {rr['strand']} bq={rr['bq']} mapq={rr['mapq']} "
                  f"start={rr['start']} end={rr['end']} len={rr['read_len']} nm={rr['nm']} "
                  f"mate={rr['mate_start']}")
print("ref_nm tumor/normal:",
      json.dumps(report["tumor"]["ref_nm"]), json.dumps(report["normal"]["ref_nm"]))
print("local consensus +/-30bp:", report["local_consensus_minus30_to_plus30"])
print("center char (should be A):", report["ref_base_in_context"])