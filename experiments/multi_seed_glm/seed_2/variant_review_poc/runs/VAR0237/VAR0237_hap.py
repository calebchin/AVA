#!/usr/bin/env python
"""VAR0237 fifth view (my workdir): per-read local haplotype over +-60bp around
the candidate, from MD tags.  Groups tumor reads by their (29359345, 29359346)
calls and reports each read's MD-mismatch positions in the window, so we can
tell whether the 29359263/29359310 mismatches ride on the shared germline
haplotype (=> locus-real reads) or only on the T-reads (=> misaligned reads).
Uses the shared bam_access helper read-only.
"""
import json, re, sys, time
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM = "chr20"
POS1 = 29359345
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0237/VAR0237_hap.json"
MARGIN = 60


def retry(fn, tries=8, pause=10):
    last = None
    for attempt in range(1, tries + 1):
        try:
            return fn()
        except Exception as e:
            last = e
            print(f"[retry {attempt}/{tries}] {type(e).__name__}: {e}", file=sys.stderr)
            time.sleep(pause)
    raise last


def md_positions(md, read1_pos):
    if md is None:
        return None
    pos = read1_pos
    out = []
    for tok in re.findall(r"(\d+|[A-Z]+|\^[A-Za-z]+)", md):
        if tok.isdigit():
            pos += int(tok)
        elif tok.startswith("^"):
            pos += len(tok) - 1
        else:
            for _ in tok:
                out.append(pos + 1)  # 1-based
                pos += 1
    return out


def reads_with_calls(bam, margin=MARGIN):
    """Per primary read covering the site: its MD-mismatch positions within
    +-MARGIN of the candidate, MQ, NM, and its actual base call AT
    29359345 and 29359346 (via aligned pairs)."""
    def go():
        out = {}
        for aln in bam.fetch(CHROM, POS0 - margin, POS0 + margin):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail or aln.is_unmapped:
                continue
            seq = aln.query_sequence
            md = None
            try:
                md = aln.get_tag("MD")
            except KeyError:
                pass
            mism = md_positions(md, int(aln.reference_start))
            ap = aln.get_aligned_pairs()
            call0 = None
            call1 = None
            call_a = None  # call at 29359263
            call_b = None  # call at 29359310
            for qq, rq in ap:  # pysam aligned pairs are (query_pos, ref_pos)
                if rq in (POS0, POS0 + 1, (29359263 - 1), (29359310 - 1)) and qq is not None:
                    if rq == POS0:
                        call0 = seq[qq].upper()
                    elif rq == POS0 + 1:
                        call1 = seq[qq].upper()
                    elif rq == 29359262:
                        call_a = seq[qq].upper()
                    elif rq == 29359309:
                        call_b = seq[qq].upper()
            if call0 is None:
                continue  # doesn't cover the candidate site
            local_mism = [p for p in (mism or []) if POS0 - margin <= p - 1 <= POS0 + margin]
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            out[aln.query_name + f"#{int(aln.reference_start)}"] = dict(
                a0=call0, a1=call1, s263=call_a, s310=call_b,
                mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse), nm=nm,
                ref_start=int(aln.reference_start),
                md_mism=local_mism)
        return out
    return retry(go)


def summarize(tag, rmap):
    groups = defaultdict(list)
    for qn, r in rmap.items():
        groups[f"{r['a0']}_{r['a1']}"].append(r)
    print(f"=== {tag} ===")
    print(f"reads covering site: {len(rmap)}")
    for g, rows in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        mq = sorted(r["mapq"] for r in rows)
        mism_counts = Counter(len(r["md_mism"]) for r in rows)
        pos263 = Counter(r["s263"] for r in rows)
        pos310 = Counter(r["s310"] for r in rows)
        print(f"group {g}: n={len(rows)} mapq={mq} "
              f"#mismatch-in-window={dict(sorted(mism_counts.items()))} "
              f"call263={dict(pos263)} call310={dict(pos310)}")
        for r in rows:
            print(f"    {r['ref_start']} {'R' if r['rev'] else 'F'} mq={r['mapq']:2d} nm={r['nm']} "
                  f"mism={r['md_mism']}")
    # any call at 29359346 A but 29359345 G -> A-haplotype reads
    return groups


def main():
    out = dict(margin=MARGIN)
    bt = bam_access.open_tumor()
    out["tumor"] = reads_with_calls(bt)
    bt.close()
    bn = bam_access.open_normal()
    out["normal"] = reads_with_calls(bn)
    bn.close()
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    summarize("TUMOR", out["tumor"])
    summarize("NORMAL", out["normal"])


if __name__ == "__main__":
    main()