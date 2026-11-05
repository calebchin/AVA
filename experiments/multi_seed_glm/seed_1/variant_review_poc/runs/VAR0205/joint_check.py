"""Follow-up: for tumor/normal reads supporting C at chr7:226013, profile their
aligned bases over 226005-226025 (mismatch-block / local-misalignment check),
and check overlap with reads supporting A at 226016."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 226013
LO, HI = 226003, 226027


def base_at(read, pos1):
    qp = read.get_reference_positions(full_length=False)
    try:
        qi = qp.index(pos1 - 1)
    except ValueError:
        return None
    return read.query_sequence[qi]


# reference consensus from normal (majority at each window position)
nbam = open_normal()
nreads = [r for r in nbam.fetch("chr7", LO - 5, HI + 5)
          if not r.is_unmapped and not r.is_secondary and not r.is_supplementary]
consensus = {}
for p in range(LO, HI + 1):
    c = {}
    for r in nreads:
        b = base_at(r, p)
        if b:
            c[b] = c.get(b, 0) + 1
    consensus[p] = max(c, key=c.get)
nbam.close()
refseq = "".join(consensus[p] for p in range(LO, HI + 1))
print("window consensus (normal-majority) 226003-226027:", refseq)

for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    reads = [r for r in bam.fetch("chr7", POS - 1, POS)
             if not r.is_unmapped and not r.is_secondary and not r.is_supplementary]
    reads16 = [r for r in bam.fetch("chr7", 226015, 226016)
               if not r.is_unmapped and not r.is_secondary and not r.is_supplementary
               and r.mapping_quality >= 30]
    alt16_names = set(r.query_name for r in reads16 if base_at(r, 226016) == "A")
    bam.close()
    alt13 = [r for r in reads if base_at(r, POS) == "C"]
    print(f"--- {label}: {len(alt13)} reads with C at 226013; MQ>=30 reads with A at 226016: {len(alt16_names)}")
    for r in alt13:
        seq = "".join((base_at(r, p) or "*") for p in range(LO, HI + 1))
        diffs = "".join("." if base_at(r, p) in (None, consensus[p]) else (base_at(r, p) or "?").lower() for p in range(LO, HI + 1))
        in16 = "A16+" if r.query_name in alt16_names else "    "
        print(f"  {r.query_name:>38s} {in16} mq={r.mapping_quality:2d} nm={r.get_tag('NM') if r.has_tag('NM') else '?'}")
        print("      seq:", seq)
        print("      dif:", diffs)