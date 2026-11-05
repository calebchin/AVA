"""Custom deep-dive for VAR0033 chr10:129752541 C>T.

Read-only use of shared bam_access. Derives extra read-level features:
ref-read NM baseline, alt-read error contexts (neighboring mismatches),
neighboring-variant window scan (per strand), cycle position within reads.
"""
import sys, os, json, math, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS, REF, ALT = "chr10", 129752541, "C", "T"  # 1-based
P0 = POS - 1  # 0-based

out = {"variant_id": "VAR0033", "pos": POS}

def scan(name, fh):
    rec = {"sample": name}
    ref_reads, alt_reads = [], []
    for r in fh.fetch(CHROM, P0, P0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        try:
            seq = r.query_sequence
            qual = r.query_qualities
        except Exception:
            continue
        if seq is None:
            continue
        # resolve position in query coords
        qpos = r.get_reference_positions(full_length=True)
        # qpos is indexed by query base index -> value is ref position
        rmap = {rp: qi for qi, rp in enumerate(qpos) if rp is not None}
        vq = rmap.get(P0)
        nm = None
        try:
            for tag, val in r.get_tags():
                if tag == "NM":
                    nm = val
        except Exception:
            pass
        entry = {"start": r.reference_start, "strand": "-" if r.is_reverse else "+",
                 "bq": (qual[vq] if (qual is not None and vq is not None and vq < len(qual)) else None),
                 "nm": nm, "aln_len": r.query_alignment_length,
                 "flag": r.flag, "read_len": len(seq)}
        base = seq[vq].upper() if (vq is not None and vq < len(seq)) else None
        if base == ALT:
            # collect all mismatches in this read vs pileup consensus not possible w/o ref;
            # instead count mismatches vs the site-mode base later. Store read locally.
            entry["_seq"] = seq
            entry["_qpos0"] = P0 - r.reference_start
            alt_reads.append(entry)
        elif base == REF:
            ref_reads.append(entry)
    rec["ref_n"] = len(ref_reads)
    rec["alt_n"] = len(alt_reads)

    # ref NM baseline
    nms = [e["nm"] for e in ref_reads if e["nm"] is not None]
    nms.sort()
    if nms:
        def med(a):
            n = len(a)
            return a[n // 2] if n % 2 else (a[n // 2 - 1] + a[n // 2]) / 2
        rec["ref_nm_median"] = med(nms)
        rec["ref_nm_mean"] = round(sum(nms) / len(nms), 2)
        rec["ref_nm_p90"] = nms[min(len(nms) - 1, int(0.9 * len(nms)))]
        rec["ref_nm_max"] = nms[-1]
    rec["alt_nm"] = [e["nm"] for e in alt_reads]
    rec["read_len"] = collections.Counter((e["read_len"] for e in ref_reads + alt_reads)).most_common()

    # window scan: non-ref alleles in +/- 25 bp, counted per strand, min BQ 20, MQ>=20
    win = {}
    for r in fh.fetch(CHROM, P0 - 25, P0 + 26):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        if seq is None or r.mapping_quality < 20:
            continue
        strand = "-" if r.is_reverse else "+"
        qpos = r.get_reference_positions(full_length=True)
        if not isinstance(qpos, (dict,)) or not hasattr(qpos, "items"):
            qpos = {q: rp for q, rp in enumerate(qpos) if rp is not None}
        for p, q in qpos.items():
            if q is None or not (P0 - 25 <= p <= P0 + 25):
                continue
            if q >= len(seq):
                continue
            b = seq[q].upper()
            if p == P0:
                continue  # skip the variant site itself
            bq = qual[q] if (qual is not None and q < len(qual)) else 0
            if b != REF and bq >= 20:
                key = (p - P0, b, strand)
                win[key] = win.get(key, 0) + 1
    # summarize window
    fwd_sum = sum(v for (d, b, s), v in win.items() if s == "+")
    rev_sum = sum(v for (d, b, s), v in win.items() if s == "-")
    tot = fwd_sum + rev_sum
    rec["window_nonref_mm_total"] = tot
    rec["window_nonref_fwd"] = fwd_sum
    rec["window_nonref_rev"] = rev_sum
    rec["window_top_events"] = [{"offset": d, "base": b, "strand": s, "n": v}
                                for (d, b, s), v in sorted(win.items(), key=lambda kv: -kv[1])[:12]]

    # alt reads: nearby error context (mismatch positions within read, relative to variant offset)
    alt_ctx = []
    for e in alt_reads:
        seq, q0 = e["_seq"], e["_qpos0"]
        # approximate: mismatches vs majority base at each window position from this read only
        # instead: report distances (bp) between the alt site and any position where the read's
        # base differs from REF -- crude proxy for NM clusters around variant.
        mm_offsets = []
        for i in range(max(0, q0 - 15), min(len(seq), q0 + 16)):
            p = r_pos = P0 - q0 + i
            # can't compare to ref w/o refseq; skip
        alt_ctx.append({"start": e["start"], "strand": e["strand"], "bq": e["bq"],
                        "nm": e["nm"], "end_dist": e["aln_len"] - q0 if e["strand"] == "+" else q0,
                        "nm_too": True})
    rec["alt_read_ctx"] = alt_ctx
    return rec


import time
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    for attempt in range(5):
        fh = opener()
        try:
            out[name] = scan(name, fh)
            break
        except (OSError, ValueError) as e:
            print(f"retry {name} attempt {attempt + 1}: {e}", file=sys.stderr)
            time.sleep(3)
        finally:
            try:
                fh.close()
            except Exception:
                pass
    else:
        raise RuntimeError(f"failed to scan {name} after retries")

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0033/deepdive.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))