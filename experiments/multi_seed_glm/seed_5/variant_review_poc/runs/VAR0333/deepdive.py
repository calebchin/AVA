"""VAR0333 deep-dive: extra read-level features beyond the shared extractor."""
import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 84553147, "G", "T"
POS0 = POS - 1

def analyze(bam, name):
    counts = {}; per=[]; nm_ref=[]; bq_ref=[]; length_alt=[]; posfracs=[]
    allreads=0; lowbq_pos=0; ref_bq_med=None
    for read in bam.fetch(CHROM, POS0-1, POS):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        counts["fwd" if not read.is_reverse else "rev"] = counts.get("fwd" if not read.is_reverse else "rev", 0)+1
        # position of locus within read
        rp = read.get_reference_positions(full_length=False)
        idx = [i for i, p in enumerate(rp) if p == POS0]
        seq = read.query_sequence; qual = read.query_qualities
        if not idx:
            continue
        i = idx[0]
        allreads += 1 if False else 0
        base = seq[i]; bq = qual[i]
        dist_from_5 = i; dist_from_3 = len(seq) - 1 - i
        d = min(dist_from_5, dist_from_3)
        readlen = read.query_length
        bqs = qual
        entry = dict(base=base, bq=int(bq), mapq=read.mapping_quality, fwd=not read.is_reverse,
                     d5=dist_from_5, d3=dist_from_3, dmin=d, readlen=readlen, nm=read.get_tag("NM"))
        if base == ALT:
            # per-alt detail: mismatch pattern
            mism = []
            for qp in read.get_aligned_pairs(matches_only=False):
                pass
            per.append(entry)
        else:
            if base == REF:
                nm_ref.append(read.get_tag("NM")); bq_ref.append(int(bq))
            if bq < 20:
                lowbq_pos += 1
    def med(x): return st.median(x) if x else None
    print(f"== {name} ==")
    n=len(per)
    print(f"alt reads: {n}")
    for e in per: print("  ALT", e)
    nm_all = nm_ref + [e['nm'] for e in per]
    print(f"  ref-NM median={med(nm_ref)} mean={st.mean(nm_ref):.2f} n={len(nm_ref)}  alt-NM median={med([e['nm'] for e in per])}")
    print(f"  ref-BQ mean={st.mean(bq_ref):.1f} median={med(bq_ref)} lowBQ(<20) at site among ref reads={lowbq_pos}/{len(bq_ref)}")
    if per:
        print(f"  alt dmin median={med([e['dmin'] for e in per])} readlen set={sorted(set(e['readlen'] for e in per))}")
        print(f"  alt fwd/rev = {sum(1 for e in per if e['fwd'])}/{sum(1 for e in per if not e['fwd'])}")
    # context: consensus sequence around site from a spanning read
    for read in bam.fetch(CHROM, POS0-1, POS):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate or read.is_reverse:
            continue
        rp = read.get_reference_positions(full_length=False)
        if POS0-5 in rp and POS0+5 in rp:
            i0 = rp.index(POS0)
            i1 = rp.index(POS0+5)
            ctx = read.query_sequence[i0-5:i1+1]
            print(f"  context(-5..+5 of site, from spanning read): {ctx}")
            break

t = open_tumor(); analyze(t, "TUMOR"); t.close()
n = open_normal(); analyze(n, "NORMAL"); n.close()