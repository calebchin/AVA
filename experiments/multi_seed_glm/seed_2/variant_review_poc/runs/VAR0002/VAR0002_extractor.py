"""Supplementary read-level views for VAR0002 (chr11:132583025 G>A).

Alignment access via the shared, read-only bam_access helper. For TUMOR and
NORMAL, from ONE fetch of a +/-200bp region:
  1) NM tag distribution of ALL reads covering the site (ref vs alt) - is
     NM=1 on alt reads just the variant itself, or do ref reads also carry
     NM=1 (neighboring systematic mismatch)?
  2) MD-tag mismatch positions per read, relative to the variant ref offset
     (is alt support accompanied by extra mismatches nearby?).
  3) per-base pileup counts at pos and neighbors -1..+5, from in-memory reads.
  4) read1/read2 x strand orientation of ref vs alt support.
"""
import json
import sys
import time

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")

import pysam  # noqa: E402
from bam_access import open_tumor, open_normal  # noqa: E402

POS = 132583025  # 1-based
CHROM = "chr11"
POS0 = POS - 1
REF = "G"
FLANK = 200


def md_mismatch_positions(read):
    """0-based reference-relative mismatch offsets from the MD tag."""
    md = None
    for tag, val in read.get_tags():
        if tag == "MD":
            md = val
            break
    if md is None:
        return None
    out = []
    ref_idx = read.reference_start  # 0-based
    num = ""
    for c in md + "\0":
        if c.isdigit():
            num += c
            continue
        if num:
            ref_idx += int(num)
            num = ""
        if c in "ACGTacgt":
            out.append(ref_idx)
            ref_idx += 1
        elif c == "^":
            pass  # deletion bases follow; caller reads them literally, harmless
        elif c == "\0":
            break
    return out


def sample_view(bam):
    reads = [r for r in bam.fetch(CHROM, POS0 - FLANK, POS + FLANK)
             if not (r.is_duplicate or r.is_secondary or r.is_supplementary
                     or r.is_unmapped)]
    at_site = []
    for r in reads:
        if r.reference_end is None or not (r.reference_start <= POS0 < r.reference_end):
            continue
        pairs = {rp: qp for qp, rp in r.get_aligned_pairs(matches_only=False)
                 if rp is not None and qp is not None}
        # base at pos and neighbors (skip indels naturally: missing -> None)
        bases = {}
        for d in range(-5, 6):
            t = POS0 + d
            if t in pairs:
                qp = pairs[t]
                bases[d] = r.query_sequence[qp]
        base = bases.get(0)
        if base is None:
            continue
        bq = int(r.query_qualities[pairs[POS0]]) if POS0 in pairs else None
        at_site.append({
            "qname": r.query_name,
            "base": base,
            "bq": bq,
            "strand": "-" if r.is_reverse else "+",
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "md_rel": [m - POS0 for m in (md_mismatch_positions(r) or [])],
            "start": r.reference_start,
            "mq": r.mapping_quality,
            "read": "R1" if r.is_read1 else "R2",
        })

    neighbors = {}
    site_reads_by_name = {r["qname"] for r in at_site}
    for r in reads:
        if r.query_name not in site_reads_by_name:
            continue
    # neighbor counts from the at_site rows' computed bases
    for row in at_site:
        pass
    nb = {}
    for d in range(-5, 6):
        c = {}
        for row in reads:
            pass
    # simple: count bases per neighbor offset from per-read recomputation
    nb = {}
    for d in range(-5, 6):
        c = {}
        for r in reads:
            if r.reference_end is None or not (r.reference_start <= POS0 + d < r.reference_end):
                continue
            pairs = {rp: qp for qp, rp in r.get_aligned_pairs(matches_only=False)
                     if rp is not None and qp is not None}
            t = POS0 + d
            if t not in pairs:
                continue
            b = r.query_sequence[pairs[t]]
            c[b] = c.get(b, 0) + 1
        nb[d] = c

    return {"at_site": at_site, "neighbors": nb}


def main():
    res = {}
    for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
        bam = None
        for attempt in range(6):
            try:
                bam = opener()
                v = sample_view(bam)
                break
            except Exception as e:
                print(f"# {name} attempt {attempt} failed: {e}", flush=True)
                time.sleep(3 * (attempt + 1))
        if bam is None:
            raise RuntimeError(f"could not read {name} after retries")
        bam.close()
        ref_rows = [r for r in v["at_site"] if r["base"] == REF]
        alt_rows = [r for r in v["at_site"] if r["base"] != REF]
        ori = {}
        for r in v["at_site"]:
            k = ("R1" if r["read"] == "R1" else "R2") + ("+" if r["strand"] == "+" else "-")
            ori.setdefault(k, {}).setdefault(r["base"], 0)
            ori[k][r["base"]] += 1
        res[name] = {
            "depth": len(v["at_site"]),
            "orientation_base_counts": ori,
            "nm_ref": sorted(r["nm"] for r in ref_rows if r["nm"] is not None),
            "nm_non_ref": sorted(r["nm"] for r in alt_rows if r["nm"] is not None),
            "nonref_rows": alt_rows,
            "ref_md_extra_mismatch_reads": sum(
                1 for r in ref_rows
                if any(o != 0 for o in r["md_rel"])),
            "ref_md_offsets_rel_all": sorted(
                o for r in ref_rows for o in r["md_rel"]),
            "neighbors": {str(d): c for d, c in v["neighbors"].items()},
        }

    out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0002/supplementary_view.json"
    with open(out_path, "w") as f:
        json.dump(res, f, indent=1)

    for name, s in res.items():
        print(f"# {name}: depth={s['depth']}")
        print(f"  orientation={s['orientation_base_counts']}")
        print(f"  nm_ref={s['nm_ref']}")
        print(f"  nm_nonref={s['nm_non_ref']}")
        print(f"  ref reads w/ extra MD mismatches={s['ref_md_extra_mismatch_reads']}")
        print(f"  ref MD mismatch offsets rel to pos={s['ref_md_offsets_rel_all']}")
        print(f"  nonref rows={json.dumps(s['nonref_rows'])}")
        for d, c in sorted(s["neighbors"].items(), key=lambda kv: int(kv[0])):
            print(f"  neighbor d={int(d):+d}: {c}")
    print(f"# written {out_path}")


if __name__ == "__main__":
    main()