"""Custom probe for VAR0142 (my own modified view, in my working dir).

Uses bam_access (shared read-only helper) ONLY to open the two BAMs; here I
derive extra read-level features not in the stock extractor:
  1. per-alt-read mismatch inventory from the MD tag (which ref positions/bases
     mismatch, and whether mismatch signatures recur across reads)
  2. CIGAR indel inventory on alt reads (nearby indels -> local misalignment)
  3. a +/-40bp window profile: per-position non-reference base counts, to see a
     nearby variant/mismatch cluster that could drive the signal
  4. mate coords of alt reads (mate overlap / same-pair stacking)
  5. per-read query bases around the locus +/-6bp (context of the alt base)

Writes /Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0142/context_probe.json
"""
import json, os, sys, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr8", 138692120, "A", "G"
POS0 = POS1 - 1
FLANK = 40


def softclip(a):
    if a.cigartuples is None:
        return 0
    return sum(l for op, l in a.cigartuples if op == 4)


def indels(a):
    out = []
    if a.cigartuples is None:
        return out
    qpos, rpos = 0, a.reference_start
    for op, l in a.cigartuples:
        if op == 0:  # M
            qpos += l; rpos += l
        elif op == 1:  # I
            out.append(dict(kind="I", ref_pos=rpos, len=l)); qpos += l
        elif op == 2 or op == 3:  # D / N
            out.append(dict(kind=("D" if op == 2 else "N"), ref_pos=rpos, len=l)); rpos += l
        elif op == 4:
            qpos += l
        else:
            break
    return out


def mismatches_from_md(a):
    """Return list of (ref_pos, ref_base, query_base) mismatches via MD tag."""
    try:
        md = a.get_tag("MD")
    except KeyError:
        return None
    ref = a.get_reference_sequence()  # needs MD; pysam gives ref for aligned part
    pairs = a.get_aligned_pairs(with_seq=True)
    out = []
    qs = a.query_sequence.upper()
    for qpos, rpos, rbase in pairs:
        if qpos is not None and rpos is not None and rbase is not None:
            rbase = rbase.upper()
            qb = qs[qpos]
            if qb != rbase:
                out.append(dict(ref_pos=rpos, ref=rbase, query=qb))
    return out


def probe_sample(bam):
    res = dict()
    win_lo, win_hi = POS0 - FLANK, POS0 + FLANK + 1
    # --- window pileup: per-position base counts on primary reads
    counts = collections.defaultdict(collections.Counter)
    for col in bam.pileup(CHROM, win_lo, win_hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail):
                if pr.query_position is not None:
                    counts[p][aln.query_sequence[pr.query_position].upper()] += 1
    res["window_profile"] = []
    for p in sorted(counts):
        c = counts[p]
        tot = sum(c.values())
        top = c.most_common()
        res["window_profile"].append(
            dict(pos=p + 1, total=tot,
                 top=[[b, n] for b, n in top],
                 nonref=[b for b, n in top if b not in ("A", "C", "G", "T")]))
    # --- reads covering the locus
    alt_reads, ref_summary = [], dict(nm=collections.Counter(), mapq=collections.Counter())
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qb = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            try:
                md = aln.get_tag("MD")
            except KeyError:
                md = None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            entry = dict(base=qb, bq=bq, mapq=int(aln.mapping_quality),
                         rev=bool(aln.is_reverse), nm=nm, md=md,
                         cig=aln.cigarstring, softclip=softclip(aln),
                         start=int(aln.reference_start) + 1,
                         qpos_at_locus=qpos,
                         qlen=aln.query_length,
                         mate_ref=int(aln.next_reference_start) + 1,
                         mate_unmapped=bool(aln.mate_is_unmapped),
                         read_nm_mismatches=mismatches_from_md(aln) if qb == ALT else None,
                         read_indels=indels(aln) if qb == ALT else None,
                         )
            if qb == ALT:
                alt_reads.append(entry)
            else:
                ref_summary["nm"][nm] += 1
                ref_summary["mapq"][int(aln.mapping_quality)] += 1
    res["alt_reads_detailed"] = alt_reads
    res["ref_nm_hist"] = dict(ref_summary["nm"])
    return res


def main():
    out = dict(variant_id="VAR0142", chrom=CHROM, pos=POS1, ref=REF, alt=ALT, flank=FLANK)
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        out[name] = probe_sample(bam)
        bam.close()
    dst = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0142/context_probe.json"
    with open(dst, "w") as fh:
        json.dump(out, fh, indent=2)
    # console summary
    for name in ("tumor", "normal"):
        r = out[name]
        print(f"== {name}: alt reads with MD detail = {len(r['alt_reads_detailed'])}")
        for e in r["alt_reads_detailed"]:
            mm = e["read_nm_mismatches"]
            mmstr = "" if mm is None else " ".join(f"{m['ref']}{m['ref_pos']}>{m['query']}" for m in (mm or []))
            ind = " ".join(f"{i['kind']}{i['len']}@{i['ref_pos']}" for i in (e["read_indels"] or []))
            print(f"  {e['base']} start={e['start']} rev={int(e['rev'])} qpos={e['qpos_at_locus']}/{e['qlen']} "
                  f"BQ={e['bq']} MQ={e['mapq']} NM={e['nm']} MD={e['md']} cig={e['cig']} "
                  f"mate={e['mate_ref']} mism=[{mmstr}] ind=[{ind}]")
    print("window mismatches (positions with >5% non-ref):")
    for name in ("tumor", "normal"):
        for w in out[name]["window_profile"]:
            tot = w["total"]
            nr = sum(n for b, n in w["top"] if b not in ("A", "C", "G", "T"))
            if nr / tot > 0.02:
                print(f"  {name} pos={w['pos']} nonref={nr}/{tot} " +
                      " ".join(f"{b}:{n}" for b, n in w["top"]))
    print("output:", dst)


if __name__ == "__main__":
    main()