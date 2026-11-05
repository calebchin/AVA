#!/usr/bin/env python
"""Corrected deep-dive for VAR0101 chr2:241193889 C>T (get_aligned_pairs is
(qpos, refpos)).

Adds: full per-read mismatch profile vs MD-derived reference, read-end geometry,
window context mismatches, fragment-level checks.
"""
import sys, statistics as st
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POS0 = 241193888  # 0-based
POS1 = 241193889
WIN = 80

def load(bam):
    out = []
    for a in bam.fetch("chr2", POS0, POS0 + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        pairs = [(q, rp) for q, rp in a.get_aligned_pairs(matches_only=True)]
        qpos = None
        for q, rp in pairs:
            if rp == POS0:
                qpos = q
                break
        if qpos is None or a.query_sequence is None:
            continue
        refseq = a.get_reference_sequence()  # ref bases aligned to read, MD-derived
        mms = []
        for q, rp in pairs:
            if rp is None or abs(rp - POS0) > WIN:
                continue
            refb = refseq[rp - a.reference_start].upper() if refseq else "?"
            obs = a.query_sequence[q].upper()
            if obs != refb and obs != "N":
                bq = a.query_qualities[q] if a.query_qualities else None
                d5 = q
                d3 = a.query_length - 1 - q
                mms.append(dict(offset=rp - POS0, ref=refb, obs=obs, bq=int(bq) if bq is not None else None,
                                d5=d5, d3=d3))
        out.append(dict(name=a.query_name, qpos=qpos, qlen=a.query_length,
                        base=a.query_sequence[qpos].upper(),
                        bq=int(a.query_qualities[qpos]) if a.query_qualities else None,
                        mq=int(a.mapping_quality), rev=a.is_reverse,
                        cigar=a.cigarstring, start=int(a.reference_start),
                        nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                        mms=mms, readlen_span=int(a.reference_end - a.reference_start)))
    return out

def main():
    for name, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
        bam = opener()
        rows = load(bam)
        alt = [r for r in rows if r["base"] == "T"]
        ref = [r for r in rows if r["base"] == "C"]
        oth = [r for r in rows if r["base"] not in ("C", "T")]
        print(f"\n==== {name} ===={str} " if False else f"\n==== {name} ====")
        print(f"primary covering: {len(rows)}  ref={len(ref)} alt={len(alt)} other={len(oth)}")
        print("-- ALT reads (full geometry + window mismatches) --")
        for r in sorted(alt, key=lambda x: x["start"]):
            dmin = min(r["qpos"], r["qlen"] - 1 - r["qpos"])
            mm = ";".join(f"{m['ref']}>{m['obs']}@{m['offset']:+d} BQ{m['bq']} d5={m['d5']} d3={m['d3']}"
                          for m in r["mms"]) or "none"
            print(f"  {r['name'][:28]} {r['cigar']:>10} qlen={r['qlen']} qpos={r['qpos']} dEnd={dmin} "
                  f"rev={r['rev']} MQ={r['mq']} BQ={r['bq']} start={r['start']} NMtag={r['nm']} "
                  f"winMMs({len(r['mms'])}): {mm}")
        print("-- REF read baseline --")
        refmms = [len(r["mms"]) for r in ref]
        if refmms:
            print(f"  window-MM per ref read: med={st.median(refmms)} mean={st.mean(refmms):.2f} "
                  f"max={max(refmms)} frac0={sum(1 for c in refmms if c == 0) / len(refmms):.2f}")
        # where on the read do NON-site window mismatches fall, alt vs ref (site itself excluded)
        pos_alt = Counter(); pos_ref = Counter()
        for r in alt:
            for m in r["mms"]:
                if m["offset"] != 0:
                    pos_alt[m["offset"]] += 1
        for r in ref:
            for m in r["mms"]:
                if m["offset"] != 0:
                    pos_ref[m["offset"]] += 1
        near_alt = [m for r in alt for m in r["mms"] if m["offset"] != 0]
        near_ref = [m for r in ref for m in r["mms"] if m["offset"] != 0]
        print(f"  non-site window mismatches: alt reads {len(near_alt)} over "
              f"{len(alt)} reads; ref reads {len(near_ref)} over {len(ref)} reads")
        # low-level artifact context: any OTHER position with forward-strand-only T-mismatches?
        ctx = defaultdict(Counter)
        for r in rows:
            for m in r["mms"]:
                if m["offset"] != 0:
                    ctx[m["offset"]][(m["ref"] + ">" + m["obs"], "R" if r["rev"] else "F")] += 1
        hot = []
        for off, c in sorted(ctx.items()):
            if sum(c.values()) >= 3 and len(c) == 1:
                (k, s), n = list(c.items())[0]
                hot.append((off, k, s, n))
        print("  context positions with >=3 mismatches all in one class:", hot[:10])
        bam.close()

if __name__ == "__main__":
    main()