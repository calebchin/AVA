"""Custom context view for VAR0327 (chr5:77993444 C>G).
Scratch analysis script written in this run's private workdir.
Computes:
  - per-base pileup counts across a +/-40bp window in TUMOR and NORMAL
  - per-read mismatch positions relative to the reference
  - fragment-start/strand structure
No verdict is emitted here.
"""
import os
import sys
import time

_WORKDIR = os.path.dirname(os.path.abspath(__file__))
# shared read-only access layer under the workspace scripts dir (per task brief)
_SCRIPTS = os.path.join(os.path.dirname(_WORKDIR), "..", "scripts")
_SCRIPTS = os.path.abspath(os.path.join(_WORKDIR, "..", "..", "scripts"))
sys.path.insert(0, _SCRIPTS)
from bam_access import open_tumor, open_normal  # noqa: E402

import pysam  # noqa: E402

CHROM = "chr5"
POS = 77993444            # 1-based
REF = "C"
ALT = "G"
FLANK = 40
REF_START = POS - FLANK
REF_END = POS + FLANK


def load_reference_fasta():
    """The alignment header carries the reference sequence names/lengths only,
    so we pull the local context from the reads themselves (consensus)."""
    return None


def per_base_counts(f, sample):
    counts = {}
    nread = {}
    for r in f.fetch(CHROM, REF_START, REF_END):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        for qp, refp in r.get_aligned_pairs(matches_only=True, with_seq=False):
            if not (REF_START <= refp < REF_END):
                continue
            base = seq[qp]
            q = quals[qp] if quals is not None else -1
            d = counts.setdefault(refp, {})
            d[base] = d.get(base, 0) + 1
            rd = nread.setdefault(refp, 0)
            nread[refp] += 1
            if base not in (REF, "C"):
                pass
    return counts, nread


def mismatch_positions(f, sample, limit=60):
    out = []
    for r in f.fetch(CHROM, REF_START, REF_END):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        if not (r.reference_start < POS <= r.reference_end):
            continue
        pairs = r.get_aligned_pairs(matches_only=True, with_seq=False)
        seq = r.query_sequence
        quals = r.query_qualities
        mism = []
        for qp, refp in pairs:
            if seq[qp].upper() != REF_C_AT(refp):
                mism.append((refp - POS, seq[qp], quals[qp] if quals is not None else None))
        out.append({
            "sample": sample,
            "strand": "-" if r.is_reverse else "+",
            "start": r.reference_start + 1,
            "is_reverse": r.is_reverse,
            "n_mismatch": len(mism),
            "mismatches_rel": [(off - 1 if False else off, b) for off, b, _q in [(m[0], m[1], m[2]) for m in mism]],
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "length": r.query_alignment_length,
        })
        if len(out) >= limit:
            break
    return out


def ref_base_from_reads(f):
    """Return the consensus base at POS from this sample's reads."""
    c = {}
    for r in f.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        pos_in_read = POS - 1 - r.reference_start
        seq = r.query_sequence
        qpos = r.get_aligned_pairs(matches_only=False, with_seq=False)
        for qp, refp in qpos:
            if refp == POS - 1:
                b = seq[qp]
                c[b] = c.get(b, 0) + 1
                break
        else:
            c["none"] = c.get("none", 0) + 1
    return c


def ref_seq_lookup():
    """Build a simple reference base lookup from the aligned reads' MD tags
    is complex; instead use CIGAR-aligned query base comparison against the
    most common consensus, and additionally check MD tags where present."""
    return None


def _REF_C_AT(refp):
    # placeholder: filled by caller via closure (see run())
    return REF_CALL[0]


REF_CALL = ["C"]


def collect_mismatches_with_reference(f, sample, refseq_map, limit=200):
    """refseq_map: dict refpos(0-based) -> reference base, derived from MD tags."""
    rows = []
    for r in f.fetch(CHROM, REF_START, REF_END):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        if not (r.reference_start < POS <= r.reference_end):
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        mism = []
        for qp, refp in r.get_aligned_pairs(matches_only=True, with_seq=False):
            refb = refseq_map.get(refp)
            if refb is None or refb == "N":
                continue
            if seq[qp].upper() != refb:
                mism.append((refp - (POS - 1), seq[qp], quals[qp] if quals is not None else None))
        rows.append({
            "sample": sample,
            "strand": "-" if r.is_reverse else "+",
            "start1": r.reference_start + 1,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "n_mismatch_in_window": len(mism),
            "mism_rel1base": [(off, b) for off, b, _q in mism],
        })
        if len(rows) >= limit:
            break
    return rows


def reference_map_from_md(f, span_lo, span_hi, limit=80):
    """Build refpos->refbase map from MD tags of aligned reads."""
    m = {}
    for r in f.fetch(CHROM, span_lo, span_hi):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        if not r.has_tag("MD"):
            continue
        md = r.get_tag("MD")
        refp = r.reference_start
        i = 0
        num = ""
        while i < len(md):
            ch = md[i]
            if ch.isdigit():
                num += ch
                i += 1
                continue
            if num:
                refp += int(num)
                num = ""
            if ch == "^":
                i += 1
                while i < len(md) and md[i].isalpha():
                    refp += 1
                    i += 1
                continue
            # mismatch letter: this reference base equals the MD letter
            if ch.isalpha():
                m[refp] = ch.upper()
                refp += 1
                i += 1
        if len(m) > 200:
            break
    return m


def run():
    report = {}
    for opener, name in ((open_tumor, "tumor"), (open_normal, "normal")):
        for attempt in range(4):
            try:
                f = opener()
                refmap = reference_map_from_md(f, REF_START, REF_END)
                counts, nread = per_base_counts(f, name)
                mism = collect_mismatches_with_reference(f, name, refmap, limit=70)
                f.close()
                break
            except (OSError, IOError) as e:
                print(f"[{name}] attempt {attempt} failed: {e}", flush=True)
                if attempt == 3:
                    raise
                time.sleep(3)
        window = {}
        for p in sorted(counts):
            window[p - (POS - 1)] = {"pos": p + 1, "depth": nread[p],
                                     "A": counts[p].get("A", 0), "C": counts[p].get("C", 0),
                                     "G": counts[p].get("G", 0), "T": counts[p].get("T", 0),
                                     "other": {k: v for k, v in counts[p].items() if k not in "ACGT"}}
        report[name] = {
            "md_refmap_size": len(refmap),
            "window_counts": {str(k): v for k, v in sorted(window.items())},
            "read_mismatch_rows": mism,
        }
        f.close()
    import json
    outp = os.path.join(_WORKDIR, "context_view.json")
    with open(outp, "w") as fh:
        json.dump(report, fh, indent=1)
    # concise stdout summary
    for name in ("tumor", "normal"):
        w = report[name]["window_counts"]
        print(f"== {name} window ({len(w)} positions) ==")
        offstr = []
        for k in sorted(w, key=int):
            v = w[k]
            if v == {"pos": v["pos"], "depth": None}:
                pass
            nonref = v["A"] + v["G"] + v["T"]
            if name == "tumor" and k == "1":
                continue
            if v["depth"] > 0:
                tag = "" if v["C"] == v["depth"] else " <MIX>"
                if v["C"] < v["depth"]:
                    offstr.append(f"{k}:{v['C']}/{v['depth']} A={v['A']} G={v['G']} T={v['T']}{tag}")
        # only print positions that are not all-C (tumor) / focus on non-ref
        print("\n".join(offstr[:60]))
        print("-- mismatch rows (first 12) --")
        for row in report[name]["read_mismatch_rows"][:12]:
            print(row)


if __name__ == "__main__":
    run()