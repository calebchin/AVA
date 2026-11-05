#!/usr/bin/env python
"""Extra evidence for VAR0254 chr5:69019677 T>G (custom, not part of shared scripts).

Derives, at this locus only:
  - per-alt-read detail incl. mate lookup: which base the mate of each alt-supporting
    fragment carries (does the same fragment support the variant on both ends?)
  - ref-read NM distribution (baseline) vs alt-read NM
  - MD/NM mismatch positions of alt reads (is the alt base the ONLY mismatch?)
  - +-50bp neighborhood: other mismatch sites shared by alt reads (misalignment/paralog hint)
  - tumor-vs-normal alt read name comparison
  - insert-size sanity for alt fragments
"""
import json, os, sys, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 69019677, "T", "G"
POS0 = POS1 - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")


def col_map(bam, start, end):
    """site -> list of (aln, qpos) for primary reads with a base there."""
    d = collections.defaultdict(list)
    for col in bam.pileup(CHROM, start, end, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            d[col.reference_pos].append((aln, pr.query_position))
    return d


def profile(bam, name):
    pos_d = col_map(bam, POS0, POS0 + 1)
    cols = pos_d.get(POS0, [])
    alts, refs = [], []
    for aln, qpos in cols:
        base = aln.query_sequence[qpos].upper()
        rec = dict(
            name=aln.query_name, base=base, strand="-" if aln.is_reverse else "+",
            mapq=int(aln.mapping_quality),
            bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
            start=int(aln.reference_start), end=int(aln.reference_end),
            cigar=aln.cigarstring, flag=aln.flag,
            mate_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
            mate_chr=aln.next_reference_id,
            tlen=int(aln.tlen),
            insert=aln.infer_read_length(),
        )
        try:
            rec["nm"] = int(aln.get_tag("NM"))
        except KeyError:
            rec["nm"] = None
        try:
            rec["md"] = aln.get_tag("MD")
        except KeyError:
            rec["md"] = None
        if base == ALT:
            alts.append(rec)
        else:
            refs.append(rec)
    refs = [dict(r) for r in refs]
    # mate lookup: fetch mate region for each alt read, find its record, get base at POS
    mate_info = {}
    for a in alts:
        info = None
        try:
            for aln in bam.fetch(CHROM, POS0, POS0 + 1):
                if aln.query_name == a["name"] and aln.is_reverse:  # opposite-end record
                    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                        if col.reference_pos != POS0:
                            continue
                        for pr in col.pileups:
                            if pr.alignment.query_name == a["name"]:
                                if pr.query_position is not None:
                                    info = dict(
                                        strand="-" if pr.alignment.is_reverse else "+",
                                        base=pr.alignment.query_sequence[pr.query_position].upper(),
                                        start=int(pr.alignment.reference_start),
                                        mapq=int(pr.alignment.mapping_quality),
                                    )
                    break
        except Exception as e:
            info = dict(error=str(e))
        mate_info[a["name"]] = info
    # neighborhood mismatch profile +-50bp: alt-read set vs ref-read set
    win = 50
    nb = {}
    nb_cols = col_map(bam, POS0 - win, POS0 + win + 1)
    alt_names = {a["name"] for a in alts}
    for p in range(POS0 - win, POS0 + win + 1):
        cell = nb_cols.get(p, [])
        if len(cell) < 5:
            continue
        cons = collections.Counter()
        for aln, qpos in cell:
            cons[aln.query_sequence[qpos].upper()] += 1
        refc = cons.most_common(1)[0]
        noncons = sum(c for b, c in cons.items() if b != refc[0])
        alt_reads_noncons = 0
        for aln, qpos in cell:
            if aln.query_name in alt_names and aln.query_sequence[qpos].upper() != refc[0]:
                alt_reads_noncons += 1
        nb[p] = dict(cons=refc[0], n=refc[1], noncons=noncons,
                     alt_reads_noncons=alt_reads_noncons)
    noncons_sites = [dict(pos=k + 1, **v) for k, v in nb.items() if v["noncons"] >= 2]
    return dict(sample=name, depth=len(cols), n_alt=len(alts),
                alts=alts, alt_mate_bases=mate_info,
                ref_nm=dict((str(k), v) for k, v in collections.Counter(r["nm"] for r in refs).items()),
                noncons_neighborhood=noncons_sites,
                neighborhood=dict((k + 1, v) for k, v in sorted(nb.items())))


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    t = profile(bt, "tumor"); n = profile(bn, "normal")
    bt.close(); bn.close()
    out = dict(locus=f"{CHROM}:{POS1}", extra=dict(tumor=t, normal=n))
    # merge into evidence.json copy
    with open(OUT) as fh:
        base = json.load(fh)
    base["extra_fragments_check"] = out["extra"]
    with open(OUT, "w") as fh:
        json.dump(base, fh, indent=2)
    # concise printout
    for s in ("tumor", "normal"):
        d = out["extra"][s]
        print(f"== {s}: depth={d['depth']} n_alt={d['n_alt']} ref_nm_counter={dict(d['ref_nm'])}")
        for a in d["alts"]:
            print("  ALT", {k: a[k] for k in ("name","strand","bq","mapq","start","end","cigar","nm","md","mate_start","tlen")}, "mate@locus=", d["alt_mate_bases"][a["name"]])
        print("  nonconforming sites +-50bp:", d["noncons_neighborhood"][:20])
    names_t = {a["name"] for a in out["extra"]["tumor"]["alts"]}
    names_n = {a["name"] for a in out["extra"]["normal"]["alts"]}
    print("alt read-name overlap tumor/normal:", sorted(names_t & names_n))


if __name__ == "__main__":
    main()
