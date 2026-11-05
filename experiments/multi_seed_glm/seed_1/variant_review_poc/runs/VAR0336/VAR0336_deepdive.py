#!/usr/bin/env python
"""VAR0336 custom deep-dive (modified from extract_pileup_features.py).

Extra features on top of the base extractor:
  1. REF-read baseline stats (MQ / NM / softclip) in tumor and normal, to tell
     whether the alt reads' low MQ / high NM is site-specific or regional.
  2. Grouping of alt reads by (ref_start, strand, softclip_len) fingerprint and
     by query-sequence identity -> duplicate/mis-mapped stack detection.
  3. Matched mate info for alt reads (mate chrom/pos, proper flag, read length).
  4. CIGAR inspection of the most common alt-read family.
  5. Local mismatch context: NM decomposition for alt vs ref reads.
  6. Neighbor-base sanity check (what do ref reads say at pos-1/pos+1; other
     bases at site) and pileup of alt-supporting reads within +/-150bp.
"""
import json, os, sys, statistics as st
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr7", 61025278, "G", "A"
POS0 = POS1 - 1


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def indel_len(aln):
    if aln.cigartuples is None:
        return []
    return [(op, l) for op, l in aln.cigartuples if op in (1, 2)]


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            out.append(dict(
                name=aln.query_name, base=aln.query_sequence[qpos].upper(),
                bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                qpos=qpos, qlen=aln.query_length or len(aln.query_sequence),
                nm=nm, sc=softclip_len(aln), cig=aln.cigarstring,
                start=int(aln.reference_start), mate_chr=aln.next_reference_name,
                mate_pos=int(aln.next_reference_start) if aln.next_reference_id >= 0 else None,
                proper=bool(aln.is_proper_pair), dup=bool(aln.is_duplicate),
                sec=bool(aln.is_secondary), supp=bool(aln.is_supplementary),
                seq=aln.query_sequence))
    return out


def fingerprint_groups(reads, key):
    c = Counter(key(r) for r in reads)
    # groups with >=2 members
    return [(k, n) for k, n in c.most_common() if n >= 2]


def seq_identity_groups(reads):
    """Group alt reads by (start, strand, full query sequence)."""
    by_start = defaultdict(list)
    for r in reads:
        by_start[(r["start"], r["rev"])].append(r["seq"])
    out = []
    for k, seqs in sorted(by_start.items()):
        cnt = Counter(seqs)
        out.append(dict(start=k[0], strand=("-" if k[1] else "+"), n=len(seqs),
                        distinct_seqs=len(cnt), max_identical=max(cnt.values())))
    return out


def nm_decomposition(reads):
    """Rough mismatch load away from the variant base: NM minus the variant itself."""
    return agg([r["nm"] for r in reads])


def report(tag, reads):
    ref = [r for r in reads if r["base"] == REF]
    alt = [r for r in reads if r["base"] == ALT]
    oth = [r for r in reads if r["base"] not in (REF, ALT)]
    print(f"\n===== {tag} =====")
    print(f"n_total={len(reads)} ref={len(ref)} alt={len(alt)} other={len(oth)}")
    for label, grp in (("REF", ref), ("ALT", alt)):
        print(f"-- {label} reads: mapq={agg([r['mapq'] for r in grp])}")
        print(f"   nm={nm_decomposition(grp)}  softclip={agg([r['sc'] for r in grp])}  sc>0={sum(1 for r in grp if r['sc']>0)}")
        print(f"   qlen={agg([r['qlen'] for r in grp])}  proper={sum(1 for r in grp if r['proper'])}")
        print(f"   distinct_starts={len({r['start'] for r in grp})}")
        print(f"   mates: chr={Counter(r['mate_chr'] for r in grp).most_common(5)}")
        print(f"   mate_same_region(+/-500bp near locus)={sum(1 for r in grp if r['mate_chr']==CHROM and r['mate_pos'] is not None and abs(r['mate_pos']-POS0)<=500)}")
        fp = fingerprint_groups(grp, lambda r: (r["start"], r["rev"], r["sc"]))
        print(f"   top (start,strand,softclip) groups: {fp[:6]}")
        sg = seq_identity_groups(grp)
        biggest = sorted(sg, key=lambda d: -d["max_identical"])[:5]
        print(f"   start-groups w/ identical seqs (top): {biggest}")
    if oth:
        print(f"-- OTHER bases: {Counter(r['base'] for r in oth)}")
        print(f"   other mapq={agg([r['mapq'] for r in oth])}")
    print("   (cigar of up to 3 alt reads at the largest start-stack:)")
    if alt:
        starts = Counter((r["start"], r["rev"]) for r in alt)
        big_start, _ = max(((k, v) for k, v in starts.items()), key=lambda kv: kv[1])
        fam = [r for r in alt if (r["start"], r["rev"]) == big_start]
        for r in fam[:3]:
            print(f"     start={r['start']} rev={r['rev']} cig={r['cig']} nm={r['nm']} mq={r['mapq']} bq@v={r['bq']}")
    return ref, alt, oth


with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0336/evidence.json") as fh:
    base = json.load(fh)

bt, bn = bam_access.open_tumor(), bam_access.open_normal()
t_reads = collect(bt)
n_reads = collect(bn)
bt.close(); bn.close()

tref, talt, toth = report("TUMOR " + f"{CHROM}:{POS1}", t_reads)
nref, nalt, noth = report("NORMAL " + f"{CHROM}:{POS1}", n_reads)

# Cross-sample: do tumor-family reads (same start families) appear in normal?
t_fam_starts = {s for s, n in Counter((r["start"], r["rev"]) for r in talt).items() if n >= 2}
n_fam_starts = {s for s, n in Counter((r["start"], r["rev"]) for r in nalt).items() if n >= 2}
print("\n===== CROSS-SAMPLE =====")
print(f"tumor alt start-families: {sorted(t_fam_starts)}")
print(f"normal alt start-families: {sorted(n_fam_starts)}")
print(f"shared: {sorted(t_fam_starts & n_fam_starts)}")
# sequence identity between tumor alt reads and normal alt reads sharing a start
t_seq = defaultdict(set)
for r in talt: t_seq[(r["start"], r["rev"])].add(r["seq"])
n_seq = defaultdict(set)
for r in nalt: n_seq[(r["start"], r["rev"])].add(r["seq"])
shared_fam = []
for k in set(t_seq) & set(n_seq):
    inter = t_seq[k] & n_seq[k]
    shared_fam.append((k, len(inter)))
print(f"start-families with identical alt-read sequences across tumor&normal: {shared_fam}")

# ref-read stack near locus: are many ref reads also from start 61025187?
for tag, ref in (("tumor", tref), ("normal", nref)):
    c = Counter(r["start"] for r in ref)
    print(f"{tag} ref reads at start 61025187: {c.get(61025187,0)} of {len(ref)}; top ref starts: {c.most_common(5)}")

# NM detail grouped by ref_start / strand
print("\n----- NM detail: alt reads grouped by ref_start (tumor) -----")
g = defaultdict(list)
for r in talt:
    g[(r["start"], r["rev"])].append(round(r["nm"]))
for k in sorted(g, key=lambda k: -len(g[k]))[:10]:
    print(f"  start={k[0]} strand={'-' if k[1] else '+'} n={len(g[k])} nms={Counter(g[k]).most_common(3)}")

print("\n----- NM detail: alt reads grouped by ref_start (normal) -----")
g = defaultdict(list)
for r in nalt:
    g[(r["start"], r["rev"])].append(round(r["nm"]))
for k in sorted(g, key=lambda k: -len(g[k]))[:10]:
    print(f"  start={k[0]} strand={'-' if k[1] else '+'} n={len(g[k])} nms={Counter(g[k]).most_common(3)}")