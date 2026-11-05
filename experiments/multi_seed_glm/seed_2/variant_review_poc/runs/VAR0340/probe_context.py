#!/usr/bin/env python
"""Custom context probe for VAR0340 (chr2:70857554 A>T). v2: single fetch per sample."""
import os, sys, json, collections

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS, REF, ALT = "chr2", 70857554, "A", "T"
WIN = 40
pos0 = POS - 1


def fetch_reads(bam, fstart, fend):
    rows = []
    for aln in bam.fetch(CHROM, fstart, fend):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        seq = aln.query_sequence
        pos = [pair for pair in (aln.get_aligned_pairs() or [])
               if pair[0] is not None and pair[1] is not None]
        base = nm = None
        for rp, qpos in pos:
            if rp == pos0:
                base = seq[qpos].upper() if seq else None
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        # mismatch positions inside the window (vs whatever the pileup consensus is,
        # we take raw base identity per read: report bases seen per position per read)
        win_obs = [(rp, seq[q].upper()) for (rp, q) in pos if fstart <= rp <= fend and seq is not None]
        rows.append(dict(start=int(aln.reference_start), mapq=int(aln.mapping_quality),
                         rev=bool(aln.is_reverse), nm=nm, site_base=base, win_obs=win_obs,
                         end_dist=None))
    return rows


def summarize(rows, label):
    site = [r for r in rows if r["site_base"]]
    # per-position base counts across window
    per_pos = collections.defaultdict(collections.Counter)
    for r in rows:
        for rpb, b in r["win_obs"]:
            per_pos[rpb][b] += 1
    # a "divergent haplotype" look: positions where >10% of reads disagree with the majority
    discordant = []
    for p in sorted(per_pos):
        n = sum(per_pos[p].values())
        if n < 10:
            continue
        top, topn = per_pos[p].most_common(1)[0]
        second, secondn = (per_pos[p].most_common(2)[1] if len(per_pos[p]) > 1 else ("", 0))
        if secondn / n > 0.10:
            discordant.append(dict(pos=p + 1, n=n, top=f"{top}:{topn}", other=f"{second}:{secondn}"))
    nm_counts = collections.Counter(r["nm"] for r in rows)
    # per-read mismatch count within window using majority base as implicit reference
    per_read_win_mm = []
    for r in rows:
        seen = {p: c for p, c in per_pos.items()}
        mm = 0
        for rpb, b in r["win_obs"]:
            if sum(per_pos[rpb].values()) >= 10 and b != per_pos[rpb].most_common(1)[0][0]:
                mm += 1
        per_read_win_mm.append(mm)
    return dict(label=label, site_total=len(site),
                site_bases=dict(collections.Counter(r["site_base"] for r in site)),
                site_mapq_median=sorted(r["mapq"] for r in rows)[len(rows) // 2],
                nm_counts=dict(nm_counts),
                per_read_window_mismatch_median=sorted(per_read_win_mm)[len(per_read_win_mm) // 2] if per_read_win_mm else None,
                per_read_window_mismatch_max=max(per_read_win_mm) if per_read_win_mm else None,
                discordant_positions=discordant)


bt = bam_access.open_tumor()
bn = bam_access.open_normal()
rows_t = fetch_reads(bt, pos0 - WIN, pos0 + WIN + 1)
rows_n = fetch_reads(bn, pos0 - WIN, pos0 + WIN + 1)
bt.close(); bn.close()
out = {"probe": "window-context v2 VAR0340", "win_bp": WIN,
       "tumor": summarize(rows_t, "tumor"), "normal": summarize(rows_n, "normal")}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0340/probe_context.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))