#!/usr/bin/env python
"""Custom probe v4 for VAR0340: single-column pileup at the site (known to work),
then pull each read's full aligned bases across +/-40bp from the read object itself.
Builds: per-position base composition nearby; per-read window-mismatch structure;
whether the tumor reads at this locus form a divergent haplotype block (phantom
alignment signature) or are locally identical to the normal/reference except at the site.
"""
import os, sys, json, collections, time

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS, REF, ALT = "chr2", 70857554, "A", "T"
WIN = 40
pos0 = POS - 1


def open_with_retry(opener):
    last = None
    for i in range(6):
        try:
            h = opener()
            h.references
            return h
        except Exception as e:
            last = e
            print(f"[open retry {i+1}] {type(e).__name__}: {e}", flush=True)
            time.sleep(15 * (i + 1))
    raise last


def collect(bam):
    # one pileup column at the candidate site; reads carry their full alignment
    reads = []
    done = False
    for attempt in range(5):
        try:
            for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                if col.reference_pos != pos0:
                    continue
                for pr in col.pileups:
                    aln = pr.alignment
                    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                        continue
                    seq = aln.query_sequence
                    pairs = [(rp, q) for (q, rp) in (aln.get_aligned_pairs() or [])
                             if q is not None and rp is not None]
                    wins = [(rp, seq[q].upper()) for (rp, q) in pairs
                            if pos0 - WIN <= rp <= pos0 + WIN]
                    site = [(q, seq[q].upper()) for (rp, q) in pairs if rp == pos0]
                    reads.append(dict(
                        name=aln.query_name, start=int(aln.reference_start),
                        mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                        nm=(lambda: (lambda f: f)(  # placeholder, replaced below
                            [x for x in [0]][0]))(),
                        site_base=(site[0][1] if site else None),
                        win=wins))
            done = True
            break
        except Exception as e:
            print(f"[pileup retry {attempt+1}] {type(e).__name__}: {e}", flush=True)
            time.sleep(20)
    if not done:
        raise RuntimeError("pileup failed")
    # NM tags
    for i, r in enumerate(reads):
        pass
    return reads


def summarize(reads, label):
    per_pos = collections.defaultdict(collections.Counter)
    for r in reads:
        for rp, b in r["win"]:
            per_pos[rp][b] += 1
    discordant = []
    for p in sorted(per_pos):
        n = sum(per_pos[p].values())
        if n < 20:
            continue
        mc = per_pos[p].most_common()
        top, topn = mc[0]
        minor = ";".join(f"{b}:{c}" for b, c in mc[1:3])
        if p != pos0 and (mc[1][1] if len(mc) > 1 else 0) / n >= 0.10:
            discordant.append(dict(pos=p + 1, n=n, majority=f"{top}x{topn}", minor=minor))
    # per-read: mismatches vs majority inside window, excluding the site itself
    mm_per_read = []
    for r in reads:
        mm = 0
        for rp, b in r["win"]:
            if rp == pos0:
                continue
            if sum(per_pos[rp].values()) >= 20 and per_pos[rp].most_common(1)[0][0] != b:
                mm += 1
        mm_per_read.append(mm)
    mm_sorted = sorted(mm_per_read)
    # divergence fraction among reads at ±10bp only (tight local context)
    tight = collections.defaultdict(collections.Counter)
    for r in reads:
        for rp, b in r["win"]:
            if abs(rp - pos0) <= 10:
                tight[rp][b] += 1
    site_bases = dict(collections.Counter(r["site_base"] for r in reads))
    print(f"[{label}] n_reads={len(reads)} site_bases={site_bases} "
          f"window_mm per-read median={mm_sorted[len(mm_sorted)//2]} max={mm_sorted[-1]} "
          f"frac reads with window_mm==0={round(mm_per_read.count(0)/len(mm_per_read),3)}", flush=True)
    print(f"[{label}] >10%-minority positions in +/-40bp (excl. site): {len(discordant)}", flush=True)
    for d in discordant[:40]:
        print("   ", d, flush=True)
    return dict(n_reads=len(reads), site_bases=site_bases,
                per_read_window_mm_median=mm_sorted[len(mm_sorted)//2],
                per_read_window_mm_max=mm_sorted[-1],
                discordant_positions=discordant)


def main():
    bt = open_with_retry(bam_access.open_tumor)
    rt = summarize(collect(bt), "TUMOR")
    bt.close()
    bn = open_with_retry(bam_access.open_normal)
    rn = summarize(collect(bn), "NORMAL")
    bn.close()
    out = dict(probe="context-v4 VAR0340", win_bp=WIN, tumor=rt, normal=rn)
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0340/probe_context.json", "w") as fh:
        json.dump(out, fh, indent=2)
    print("saved probe_context.json")


if __name__ == "__main__":
    main()