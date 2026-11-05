"""Scan tumor reads around the locus: per-strand C>A and G>T mismatch spectra
(oxidative-damage / strand-artifact check) using a consensus reference built
from the union of reads (no MD tag needed), and confirm alt reads' single mismatch."""
import sys, os, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bam_access import open_tumor, open_normal

CHROM, POS = "chr2", 42934941
POS0 = POS - 1
WIN = 60


def load(sam):
    reads = [r for r in sam.fetch(CHROM, POS0 - WIN, POS0 + WIN)
             if not r.is_secondary and not r.is_supplementary and not r.is_duplicate]
    if len(reads) < 40:
        raise RuntimeError(f"truncated fetch: only {len(reads)} reads")
    # per-offset base votes (reads overlapping that offset)
    votes = collections.defaultdict(collections.Counter)
    obs = {}
    for i, r in enumerate(reads):
        for pair in r.get_aligned_pairs(with_seq=False):
            qpos, rp = pair[0], pair[1]
            if qpos is None or rp is None or not (POS0 - WIN <= rp <= POS0 + WIN):
                continue
            votes[rp][r.query_sequence[qpos]] += 1
            obs.setdefault(i, {})[rp] = r.query_sequence[qpos]
    cons = {rp: c.most_common(1)[0][0] for rp, c in votes.items() if sum(c.values()) >= 3}
    return reads, obs, cons


def scan(name, sam):
    reads, obs, cons = load(sam)
    spec = collections.defaultdict(collections.Counter)
    tot = collections.Counter()
    for i, r in enumerate(reads):
        strand = "-" if r.is_reverse else "+"
        for rp, b in obs.get(i, {}).items():
            if rp not in cons:
                continue
            tot[strand] += 1
            if b.upper() != cons[rp].upper():
                spec[strand][(cons[rp].upper(), b)] += 1
    print(f"== {name}: 6+vote consensus over {len(cons)} pos; calls per strand {dict(tot)}")
    for s in ("+", "-"):
        print(f"  strand {s} mismatches:", {f"{k[0]}>{k[1]}": v for k, v in sorted(spec[s].items(), key=lambda x: -x[1])})
    return reads, obs, cons


tr, tobs, tcons = None, None, None
sam = open_tumor()
tr, tobs, tcons = scan("tumor", sam)
# alt reads: list all mismatch offsets vs consensus
print("\ntumor alt-read mismatch offsets vs consensus (locus = 0):")
for i, r in enumerate(tr):
    o = tobs.get(i, {})
    if o.get(POS0) == "A":
        rel = [rp - POS0 for rp, b in o.items() if rp in tcons and b.upper() != tcons[rp].upper()]
        print(f"  {r.query_name}: NM_tag={r.get_tag('NM') if r.has_tag('NM') else '?'} mismatch_offsets={sorted(rel)}")
sam.close()

sn = open_normal()
scan("normal", sn)
sn.close()