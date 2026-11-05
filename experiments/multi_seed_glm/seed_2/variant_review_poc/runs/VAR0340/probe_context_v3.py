#!/usr/bin/env python
"""Custom context probe v3 for VAR0340: column-by-column pileup (remote stream friendly)."""
import os, sys, json, collections, time, functools

def with_retry(fn, tries=5, delay=10):
    last = None
    for i in range(tries):
        try:
            return fn()
        except Exception as e:
            last = e
            print(f"[retry {i+1}/{tries}] {type(e).__name__}: {e}", flush=True)
            time.sleep(delay * (i + 1))
    raise last

def open_with_retry(opener):
    last = None
    for i in range(6):
        try:
            h = opener()
            # validate header by touching it
            h.references
            return h
        except Exception as e:
            last = e
            print(f"[open retry {i+1}] {type(e).__name__}: {e}", flush=True)
            time.sleep(15 * (i + 1))
    raise last

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS, REF, ALT = "chr2", 70857554, "A", "T"
WIN = 40
pos0 = POS - 1


def pileup_columns(bam, cols, cb):
    for p in cols:
        for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    continue
                cb(p, aln, qpos)


def analyze(bam, label):
    per_pos = collections.defaultdict(collections.Counter)
    read_mm = collections.defaultdict(set)   # ref_start(+strand? use id) -> set of disc positions
    def cb(p, aln, qpos):
        base = aln.query_sequence[qpos].upper()
        per_pos[p][base] += 1
        qual = aln.query_qualities[qpos] if aln.query_qualities is not None else None
        if base != "N":
            pass
        read_mm[(int(aln.reference_start), bool(aln.is_reverse))].add((p, base))
    # first pass: base composition per column
    pileup_columns(bam, range(pos0 - WIN, pos0 + WIN + 1), cb)
    cols = {p: dict(per_pos[p]) for p in sorted(per_pos)}
    depths = {p: sum(per_pos[p].values()) for p in sorted(per_pos)}
    discordant = []
    for p in sorted(per_pos):
        n = sum(per_pos[p].values())
        if n < 20:
            continue
        mc = per_pos[p].most_common()
        top, topn = mc[0]
        secondn = mc[1][1] if len(mc) > 1 else 0
        if secondn / n >= 0.10 and p != pos0:
            discordant.append(dict(pos=p + 1, n=n, top=f"{top}:{topn}",
                                   minor=";".join(f"{b}:{c}" for b, c in mc[1:3])))
    print(f"[{label}] window positions={len(per_pos)} min_depth={min(depths.values()) if depths else None} max_depth={max(depths.values()) if depths else None}", flush=True)
    print(f"[{label}] non-majority positions (>=10% minor): {len(discordant)}")
    for d in discordant:
        print(f"    {d}")
    return dict(depths_at_site=depths.get(pos0), discordant=discordant)

bt = open_with_retry(bam_access.open_tumor)
bn = open_with_retry(bam_access.open_normal)
res = {"tumor": with_retry(lambda: analyze(bt, "TUMOR")),
       "normal": with_retry(lambda: analyze(bn, "NORMAL"))}
bt.close(); bn.close()
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0340/probe_context.json", "w") as fh:
    json.dump(res, fh, indent=2)