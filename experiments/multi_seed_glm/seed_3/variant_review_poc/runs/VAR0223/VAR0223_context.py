"""VAR0223 custom context checks (derived view; reads only, no labels).
Extra features beyond the base extractor:
  1. Local mismatch background: per-position non-ref base counts in +/-150bp of
     the locus in tumor, to detect a misalignment/mapping-artifact hotspot.
  2. For each alt read: positions of ALL mismatches (to see what the NM=2 extra
     mismatch is and whether it is low-BQ end noise).
  3. Fragment-level support: read-name pairing of alt reads -> do both mates of
     a fragment independently support alt (overlap concordance)?
  4. Sequence context (trinucleotide) around the locus; local homopolymer runs.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS, REF, ALT = "chr6", 119669708, "C", "T"
FNAME = json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0223/evidence.json"))

out = {"mismatch_background": [], "alt_read_mismatches": [], "fragment_support": {},
       "context_notes": [], "ref_read_mismatch_profile": None}

def getref(bt):
    try:
        return bt.get_reference_sequence() if hasattr(bt, "get_reference_sequence") else None
    except Exception:
        return None

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

for label, bf in (("tumor", bt), ("normal", bn)):
    pile = {}
    refseq = None
    for r in bf.fetch(CHROM, POS - 150, POS + 149):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        try:
            ref_aln = r.get_aligned_pairs(with_seq=True)
        except Exception:
            continue
        tags = dict(r.get_tags()) if r.has_tag("NM") and not isinstance(r.get_tags()[0], str) else {}
        try:
            nm = r.get_tag("NM")
        except KeyError:
            nm = None
        for q, refpos, base in ref_aln:
            if refpos is None or base is None:
                continue
            p1 = refpos + 1  # 1-based
            if POS - 120 <= p1 <= POS + 120:
                d = pile.setdefault(refpos + 1, collections.Counter())
                if base.upper() != REF.upper() or p1 != POS:
                    d[base.upper()] += 1
                d["__cov__"] += 1
    # summarize background
    bg = []
    for p in sorted(pile):
        c = pile[p]
        cov = c["__cov__"]
        nonref = sum(v for k, v in c.items() if not k.startswith("__") and k != REF.upper())
        is_locus = (p in (POS, POS - 1 + 1)) and p == POS
        if nonref > 0:
            bg.append({"pos": p, "cov": cov, "nonref": nonref,
                       "top_nonref": {k: v for k, v in c.items() if not k.startswith("__") and k != "__cov__" and k != REF.upper()},
                       "is_locus": p == POS})
    out["mismatch_background"].append({"sample": label, "nonref_positions": bg[:40],
                                       "n_nonref_positions": len(bg)})
# per-read mismatch detail for alt reads in tumor
frag = collections.defaultdict(list)
for r in bt.fetch(CHROM, POS - 5, POS + 5):
    if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
        continue
    pairs = r.get_aligned_pairs(with_seq=True)
    b = None
    for q, refpos, rb in pairs:
        if refpos == POS - 1 and q is not None:
            b = r.query_sequence[q].upper()
    if b != ALT:
        continue
    mm = []
    for q, refpos, rb in pairs:
        if q is None or refpos is None or rb is None:
            continue
        qb = r.query_sequence[q].upper()
        if qb != rb.upper():
            bq = r.query_qualities[q]
            dist_end = min(q, len(r.query_sequence) - 1 - q)
            mm.append({"pos": refpos + 1, "ref>obs": f"{rb.upper()}>{qb}", "bq": bq,
                       "dist_read_end": dist_end})
    frag[r.query_name].append({"strand": "-" if r.is_reverse else "+", "mismatches": mm,
                               "start": r.reference_start})
out["alt_read_mismatches"] = [v for v in frag.values() for _ in [0]]
out["fragment_support"] = {"n_fragments_with_alt": len(frag),
                            "n_fragments_both_mates_alt": sum(1 for v in frag.values() if len(v) > 1),
                            "n_fragments_single_alt": sum(1 for v in frag.values() if len(v) == 1)}
# reference context ±3 around locus from an alt read
for r in bt.fetch(CHROM, POS - 1, POS):
    if not (r.is_duplicate or r.is_secondary or r.is_supplementary):
        pairs = r.get_aligned_pairs(with_seq=True)
        ctx = {}
        for q, refpos, rb in pairs:
            if refpos is not None and rb is not None and POS - 4 <= refpos + 1 <= POS + 4:
                ctx[refpos + 1] = rb.upper()
        out["context_notes"].append({"read": r.query_name, "context_1based": ctx})
        break

json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0223/VAR0223_context.json", "w"), indent=1)
# compact human view
for s in out["mismatch_background"]:
    print(f"== {s['sample']}: {s['n_nonref_positions']} nonref positions within +/-120bp")
    for e in s["nonref_positions"]:
        tag = " <-- LOCUS" if e["is_locus"] else ""
        print(f"   pos {e['pos']}: cov={e['cov']} nonref={e['nonref']} {e['top_nonref']}{tag}")
print("alt fragments:", out["fragment_support"])
for v in out["alt_read_mismatches"]:
    for mate in v:
        print("alt read", mate["strand"], "start", mate["start"], "mismatches:", mate["mismatches"])
print("context:", out["context_notes"])