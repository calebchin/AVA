#!/usr/bin/env python
"""My own extra read-level views for VAR0148 (my copy, in my workdir).

Changes vs shared script: pileup-based per-read detail (read1/read2, template
names for mate corroboration, MD-tag mismatch-position motif sharing, NM
distribution of ref reads, query position of variant base, local +-15bp window
minor-allele clutter profile).
"""
import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr13", 110954574, "C", "T"
POS0 = POS1 - 1


def md_mismatch_ref_offsets(md):
    if md is None:
        return None
    res, cur, i = [], 0, 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            j = i
            while j < len(md) and md[j].isdigit():
                j += 1
            cur += int(md[i:j]); i = j
        elif c == "^":
            j = i + 1
            while j < len(md) and not md[j].isdigit():
                j += 1
            cur += (j - i - 1); i = j
        else:
            res.append(cur); cur += 1; i = j + 1
    return res


def collect(bam, chrom, p0):
    reads = {}
    for col in bam.pileup(chrom, p0, p0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != p0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            seq = aln.query_sequence
            quals = aln.query_qualities
            if seq is None or pr.query_position is None:
                continue
            md = aln.get_tag("MD") if aln.has_tag("MD") else None
            refpos = {}
            for rp, qp in aln.get_aligned_pairs():
                if rp is not None and qp is not None:
                    refpos[qp] = rp  # query pos -> ref pos (aligned pairs querypos in stored orientation)
            reads[aln.to_string() if False else aln.query_name] = dict(
                name=aln.query_name,
                base=seq[pr.query_position].upper(),
                bq=int(quals[pr.query_position]) if quals is not None else None,
                qpos=pr.query_position, qlen=aln.query_length,
                mapq=int(aln.mapping_quality), is_rev=aln.is_reverse,
                is_r1=aln.is_read1, is_r2=aln.is_read2,
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                md=md, seq=seq, quals=quals, refpos=refpos,
                cigar=aln.cigartuples, tlen=aln.template_length,
            )
    return reads


for label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    reads = collect(bam, CHROM, POS0)
    rs = list(reads.values())
    alt = [r for r in rs if r["base"] == ALT]
    ref = [r for r in rs if r["base"] == REF]
    other = [r for r in rs if r["base"] not in (REF, ALT)]
    print(f"\n=== {label} primary={len(rs)} ref={len(ref)} alt={len(alt)} other={len(other)}")

    print("ALT-read detail (motif / molecule level):")
    for r in alt:
        off = r["qpos"] - r["ref_start"] if r["qpos"] is not None else None  # ref-offset of variant (0-based from read start)
        mm = md_mismatch_ref_offsets(r["md"])
        other_mms = []
        for o in (mm or []):
            rp = r["ref_start"] + o
            if rp == POS0:
                continue
            # find query pos for that ref pos
            qp = None
            for k, v in r["refpos"].items():
                if v == rp:
                    qp = k; break
            if qp is not None and r["seq"]:
                other_mms.append((rp, r["seq"][qp].upper(), r["quals"][qp] if r["quals"] else None))
        print(f"  {r['name']} bq={r['bq']} mapq={r['mapq']} strand={'-' if r['is_rev'] else '+'} "
              f"({'R1' if r['is_r1'] else 'R2'}) start={r['ref_start']} qlen={r['qlen']} "
              f"var_qpos={r['qpos']} end_dist={min(r['qpos'], r['qlen']-1-r['qpos'])} nm={r['nm']} "
              f"md={r['md']} OTHER_MISMATCHES={other_mms}")

    # molecule-level corroboration: mates of alt reads sharing the exact template
    names = {r["name"] for r in alt}
    mates = []
    for r in alt:
        m = reads.get(r["name"])
        if m is not None and m is not r:
            pass
    # templates with BOTH mates at the locus
    per_template = {}
    for r in rs:
        per_template.setdefault(r["name"], []).append(r)
    both = {k: v for k, v in per_template.items() if len(v) > 1}
    print(f"templates with both mates overlapping the site: {[(k, [(x['base'], x['bq']) for x in v]) for k, v in both.items()]}")
    print(f"alt reads from distinct templates: {len({r['name'] for r in alt})}/{len(alt)}")

    # alt read1/read2 split (systematic-context errors often align to one read-number)
    print(f"alt read1={sum(1 for r in alt if r['is_r1'])} read2={sum(1 for r in alt if r['is_r2'])} "
          f"ref read1={sum(1 for r in ref if r['is_r1'])} ref read2={sum(1 for r in ref if r['is_r2'])}")
    print(f"ref read1/read2 fwd split: " + str([
        (s, sum(1 for r in ref if r['is_r' + s] and not r['is_rev']),
         sum(1 for r in ref if r['is_r' + s] and r['is_rev'])) for s in ('1', '2')]))

    # NM burden comparison
    def dist(v):
        v = [x for x in v if x is not None]
        return f"mean={st.mean(v):.2f} med={st.median(v)} max={max(v)} | {sum(1 for x in v if x==0)}/0 {sum(1 for x in v if x==1)}/1 {sum(1 for x in v if x>1)}/>1" if v else "n/a"
    print(f"ref NM: {dist([r['nm'] for r in ref])}")
    print(f"alt NM: {dist([r['nm'] for r in alt])}")

    # how many reads' MD has a substitution at the VARIANT offset (regardless of base)
    nmm = 0
    for r in rs:
        mm = md_mismatch_ref_offsets(r["md"])
        if mm is not None and (POS0 - r["ref_start"]) in mm:
            nmm += 1
    print(f"reads whose MD lists a substitution at the variant ref-offset: {nmm}/{len(rs)}")

    # window +-15bp: minor-allele clutter (context / misalignment richness)
    pile = bam.pileup(CHROM, POS0 - 15, POS0 + 15, stepper="nofilter",
                      max_depth=100000, min_base_quality=0)
    win = []
    for col in pile:
        counts = {}
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or pr.query_position is None:
                continue
            s = a.query_sequence
            if s is None:
                continue
            b = s[pr.query_position].upper()
            counts[b] = counts.get(b, 0) + 1
        mb = max(counts, key=counts.get)
        minor = {k: v for k, v in counts.items() if k != mb}
        if minor:
            win.append(f"{col.reference_pos+1}:{mb}{''.join(f'{k}{v}' for k, v in sorted(minor.items()))}")
    print("window (+-15bp) minor-allele clutter:", win)
    bam.close()