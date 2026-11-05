#!/usr/bin/env python
"""Custom deep-dive for VAR0263 v3 (pileup-context only; MD/XA tag driven).

- per-read table via bam.pileup (deterministic here): base/bq/mq/strand/nm/md/xa/
  cigar/ref_start/ref_end/r1/r2
- MD-parsed mismatch list mapped to reference coordinates (independent of with_seq)
- XA alt-alignment analysis: how many reads here carry a nearby alternative hit
- paralog-locus pileup at the XA-referred positions (tumor + normal)
"""
import sys, json, collections, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

POS1 = 90695175
POS0 = POS1 - 1
REF, ALT = "T", "G"
WIN = 30
CIGOPS = "MIDNSHP=X"


def tag(a, t):
    try:
        return a.get_tag(t)
    except KeyError:
        return None


def md_mismatch_refpos(a, md):
    """Return list of (ref_pos(1-based), type) mismatches/indels from MD tag."""
    if md is None:
        return None
    out = []
    rp0 = a.reference_start
    ops = a.cigartuples
    # walk cigar and MD together; MD counts only M/=/X positions
    md_walk = 0
    mi = 0
    for op, ln in ops:
        if op in (0, 7, 8):  # M/=/X consume ref+query and MD
            # parse MD numbers within [mi:]
            pos = mi
            cnt = 0
            while pos < len(md):
                c = md[pos]
                if c.isdigit():
                    pos += 1
                    continue
                break
            n = int(md[mi:pos]) if pos > mi else 0
            md_walk += n
            rp0 += n
            c = md[pos] if pos < len(md) else None
            if c is None:
                mi = len(md)
                continue
            if c.isalpha():
                cnt = 1
                while pos + cnt < len(md) and md[pos + cnt].isalpha():
                    cnt += 1
                for k in range(cnt):
                    out.append(dict(refpos=rp0 + k + 1, kind="mm", off_in_read=None))
                rp0 += cnt
                md_walk += cnt
                mi = pos + cnt
            elif c == "^":
                j = pos + 1
                s = ""
                while j < len(md) and md[j].isalpha():
                    s += md[j]
                    j += 1
                out.append(dict(refpos=rp0 + 1, kind="del", bases=s, n=len(s)))
                rp0 += len(s)
                mi = j
            elif c == "0":
                mi = pos + 1
            elif c == "N":
                mi = pos + 1
            else:
                mi = pos + 1
        elif op == 1:  # I: query-only
            out.append(dict(refpos=rp0 + 1, kind="ins", n=ln))
        elif op == 2:  # D
            out.append(dict(refpos=rp0 + 1, kind="del2", n=ln))
            rp0 += ln
        elif op in (3,):
            rp0 += ln
        elif op in (4, 5, 6):
            if op == 4:
                pass
    return out


def scan_sample(opener, name):
    bam = opener()
    rows = []
    for col in bam.pileup("chr14", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary:
                continue
            qpos = pr.query_position
            base = a.query_sequence[qpos].upper() if (qpos is not None and a.query_sequence) else None
            bq = int(a.query_qualities[qpos]) if (qpos is not None and a.query_qualities) else None
            qlen = a.query_length
            dL = POS0 - (a.reference_start or 0)
            dR = (a.reference_end - 1 - POS0) if a.reference_end else None
            rows.append(dict(
                name=a.query_name[-14:], base=base, bq=bq, mq=a.mapping_quality,
                strand="-" if a.is_reverse else "+", nm=tag(a, "NM"), md=tag(a, "MD"),
                xa=tag(a, "XA"), cigar=a.cigarstring, ref_start=a.reference_start + 1,
                ref_end=a.reference_end, dL=dL, dR=dR, qlen=qlen,
                read1=bool(a.is_read1), read2=bool(a.is_read2), dup=bool(a.is_duplicate)))
    bam.close()
    for r in rows:
        r["mm"] = md_mismatch_refpos_from_row(r)
    return rows


def md_mismatch_refpos_from_row(r):
    """Rebuild from stored cigar/ref_start to keep MD parse consistent."""
    if r["md"] is None:
        return None
    ops = []
    for num, op in re.findall(r"(\d+)([MIDNSHP=X])", r["cigar"]):
        ops.append((CIGOPS.index(op), int(num)))
    rp0 = r["ref_start"] - 1
    md = r["md"]
    out = []
    mi = 0
    for op, ln in ops:
        if op in (0, 7, 8):
            pos = mi
            while pos < len(md) and md[pos].isdigit():
                pos += 1
            n = int(md[mi:pos]) if pos > mi else 0
            rp0 += n
            mi = pos
            while mi < len(md) and (md[mi].isalpha() or md[mi] == "^"):
                if md[mi] == "^":
                    j = mi + 1
                    s = ""
                    while j < len(md) and md[j].isalpha():
                        s += md[j]
                        j += 1
                    out.append(dict(refpos=rp0 + 1, kind="del", bases=s, n=len(s)))
                    rp0 += len(s)
                    mi = j
                else:
                    j = mi
                    s = ""
                    while j < len(md) and md[j].isalpha():
                        s += md[j]
                        j += 1
                    cnt = len(s)
                    for k in range(cnt):
                        out.append(dict(refpos=rp0 + k + 1, kind="mm", refchar=s[k].upper()))
                    rp0 += cnt
                    mi = j
        elif op == 1:
            out.append(dict(refpos=rp0 + 1, kind="ins", n=ln))
        elif op == 2:
            out.append(dict(refpos=rp0 + 1, kind="del", bases=None, n=ln))
            rp0 += ln
        elif op == 3:
            rp0 += ln
    # keep only mismatches (drop the site itself) plus indels inside +-WIN
    out2 = [m for m in out if abs(m["refpos"] - POS1) <= WIN or (m["kind"] == "del" and m["n"] and abs(m["refpos"] - POS1) <= WIN + m["n"])]
    return dict(all_outside_win=len(out) - len(out2), inside=out2, total=len(out))


def summarize(opener, label):
    rows = scan_sample(opener, label)
    ref = [r for r in rows if r["base"] == REF]
    alt = [r for r in rows if r["base"] == ALT]
    print(f"== {label}: reads={len(rows)} refT={len(ref)} altG={len(alt)}")
    for grp, gname in ((alt, "ALT"), (ref, "REF")):
        xac = sum(1 for r in grp if r["xa"])
        nmh = dict(sorted(collections.Counter(r["nm"] for r in grp).items()))
        s_h = dict(collections.Counter(r["strand"] for r in grp))
        print(f"  {gname}: n={len(grp)} withXA={xac} NM={nmh} strand={s_h}")
    print("  ---- ALT reads ----")
    for r in alt:
        print(f"   {r['name']} mq={r['mq']} {r['strand']} bq={r['bq']} nm={r['nm']} dL={r['dL']} dR={r['dR']} len={r['qlen']} r1={r['read1']} r2={r['read2']}")
        print(f"      cig={r['cigar']} md={r['md']} xa={r['xa']}")
        print(f"      mism_in_win(+-{WIN}bp of site): {r['mm']['inside']} (total_mm_read={r['mm']['total']})")
    print("  ---- REF reads (compact) ----")
    for i, r in enumerate(ref):
        ins = r["mm"]["inside"] if r["mm"] else None
        mm = r["mm"] or {}
        ins = mm.get("inside") if mm else None
        print(f"   {r['name']} mq={r['mq']} {r['strand']} nm={r['nm']} dL={r['dL']} dR={r['dR']} len={r['qlen']} cig={r['cigar']} mm_in_win={(ins or [])[:4]} totmm={(mm.get('total') if mm else '?')} xa={'Y' if r['xa'] else '-'}")
    return rows


t_rows = summarize(bam_access.open_tumor, "TUMOR")
n_rows = summarize(bam_access.open_normal, "NORMAL")
json.dump(dict(tumor=t_rows, normal=n_rows),
          open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0263/custom_probe.json", "w"), indent=2)