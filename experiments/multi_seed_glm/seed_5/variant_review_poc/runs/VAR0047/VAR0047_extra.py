#!/usr/bin/env python
"""VAR0047 extra read-level features (my copy; reads only the two alignment files)."""
import sys, os, json, statistics as st
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS1 = "chr8", 70554019
POS0 = POS1 - 1
REF, ALT = "A", "T"

def local_window(bam, chrom, pos0, half=30):
    """count mismatches per read within pos0±half (excluding the variant base itself)."""
    for col in bam.pileup(chrom, pos0 - half, pos0 + half + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        yield col

def analyze(bam, label):
    out = {}
    # gather all reads overlapping +/-30bp window
    win_reads = defaultdict(dict)  # qname -> {pos: (base, bq)}
    alts_here = []  # per-read detail at variant site
    for col in local_window(bam, CHROM, POS0):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            win_reads[aln.query_name][p] = (base, bq)
            if p == POS0 and base == ALT:
                qlen = aln.query_length or len(aln.query_sequence)
                nm = None
                try: nm = int(aln.get_tag("NM"))
                except KeyError: pass
                xa = None
                try: xa = aln.get_tag("XA")
                except KeyError: pass
                sa = None
                try: sa = aln.get_tag("SA")
                except KeyError: pass
                # position within read: distance to left / right end
                alts_here.append(dict(
                    qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                    read_num=(2 if aln.is_read2 else 1), mapq=int(aln.mapping_quality), bq=bq,
                    qpos=qpos, qlen=qlen, dist_left=qpos, dist_right=qlen-1-qpos,
                    dist_end=min(qpos, qlen-1-qpos), ref_start=int(aln.reference_start),
                    mate_start_raw=aln.next_reference_start,
                    proper=aln.is_proper_pair, nm=nm, xa=xa, sa=sa,
                    cigar=aln.cigarstring))
    out["alt_reads"] = alts_here
    qnames = [r["qname"] for r in alts_here]
    out["n_alt_reads"] = len(qnames)
    out["n_distinct_qnames"] = len(set(qnames)) if qnames else 0
    out["read_num_counts"] = dict(Counter(r["read_num"] for r in alts_here))
    # molecule count: distinct qnames (fragment) & distinct (start, mate_start) pairs
    frags = set((r["qname"]) for r in alts_here)
    mols = set((r["qname"], r["mate_start_raw"]) for r in alts_here)
    out["distinct_fragments"] = len(frags)
    out["distinct_start_mate_pairs"] = len(mols)
    # local mismatch burden per alt read within +/-30 bp (excluding variant base)
    mism = []
    other_var_positions = Counter()
    ref_consensus = Counter()
    for r in alts_here:
        d = win_reads.get(r["qname"], {})
        mm = 0
        for p, (base, bq) in d.items():
            if p == POS0:
                continue
            ref_consensus[p] += 0  # placeholder
        mism.append(0)
    # rebuild per-read mismatches: need reference; derive consensus of REF reads at each window pos
    ref_per_pos = defaultdict(Counter)
    for qn, d in win_reads.items():
        for p, (base, bq) in d.items():
            if base == REF or True:
                ref_per_pos[p][base] += 1
    consensus = {p: c.most_common(1)[0][0] for p, c in ref_per_pos.items()}
    for r in alts_here:
        d = win_reads.get(r["qname"], {})
        mm = sum(1 for p, (base, bq) in d.items() if p != POS0 and p in consensus and base != consensus[p])
        r["window_mismatches_excl_pos"] = mm
        for p, (base, bq) in d.items():
            if p != POS0 and base == ALT:
                other_var_positions[p] += 1
    out["alt_window_mismatch"] = dict(
        n=len(alts_here),
        mean=round(st.mean([r["window_mismatches_excl_pos"] for r in alts_here]), 2) if alts_here else None,
        max=max([r["window_mismatches_excl_pos"] for r in alts_here], default=None))
    ref_mw = []
    for qn, d in win_reads.items():
        if d.get(POS0, (None,))[0] == REF:
            mm = sum(1 for p, (base, bq) in d.items() if p != POS0 and p in consensus and base != consensus[p])
            ref_mw.append(mm)
    out["ref_window_mismatch"] = dict(n=len(ref_mw),
        mean=round(st.mean(ref_mw), 2) if ref_mw else None,
        max=max(ref_mw, default=None))
    out["other_T_positions_in_T_reads_window30"] = {str(k+1): v for k, v in other_var_positions.items()}
    # sequence context around variant (consensus of reads in window)
    lo = min(consensus) if consensus else POS0
    hi = max(consensus) if consensus else POS0
    ctx = "".join(consensus.get(p, "?") for p in range(POS0-10, POS0+11))
    out["context_pm10_consensus"] = ctx
    out["variant_base_in_context_idx"] = 10
    # homopolymer check around variant
    hp = 1
    for off in range(1, 6):
        if consensus.get(POS0 - off) == REF: hp += 1
        else: break
    hp2 = 1
    for off in range(1, 6):
        if consensus.get(POS0 + off) == REF: hp2 += 1
        else: break
    out["ref_homopolymer_span"] = hp + hp2 - 1
    # per-read alt table condensed
    out["alt_detail"] = [{k: r[k] for k in
        ("qname","strand","read_num","mapq","bq","dist_left","dist_right","dist_end","ref_start","mate_start_raw","proper","nm","xa","sa","window_mismatches_excl_pos")}
        for r in alts_here]
    return out

res = {}
bt = bam_access.open_tumor()
res["tumor"] = analyze(bt, "tumor"); bt.close()
bn = bam_access.open_normal()
res["normal"] = analyze(bn, "normal"); bn.close()
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0047/extras.json", "w") as fh:
    json.dump(res, fh, indent=2)

for s in ("tumor", "normal"):
    r = res[s]
    print(f"== {s} == n_alt_reads={r['n_alt_reads']} distinct_qnames={r['n_distinct_qnames']} distinct_start_mate_pairs={r['distinct_start_mate_pairs']} read_num={r['read_num_counts']}")
    for d in r["alt_detail"]:
        print("   ", {k: d[k] for k in ("qname","strand","read_num","mapq","bq","dist_left","dist_right","ref_start","mate_start_raw","nm","window_mismatches_excl_pos","xa")})
    print("   alt window mism (mean/max):", r["alt_window_mismatch"], " ref window mism:", r["ref_window_mismatch"])
    print("   context pm10:", r["context_pm10_consensus"], " var at idx", r["variant_base_in_context_idx"], " homopolymer span:", r["ref_homopolymer_span"])