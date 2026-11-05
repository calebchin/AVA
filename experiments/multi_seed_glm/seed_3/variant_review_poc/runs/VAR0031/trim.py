import json
d = json.load(open("adjudication.json"))
d["verdict_object"]["justification"] = ("Tumor shows 3/38 G reads at 7.9% VAF. Two are clean: single-mismatch reads (NM=1, MD=13C39 and 7C47) with BQ 32/42, MQ 40/43, opposite strands, distinct fragment starts, no softclip. A third read (variant 1bp from read start, NM=3) reads as misalignment and was discounted, leaving 2 independent-molecule high-quality reads. End-clustering is not enriched versus this short-read pileup (40% of ref reads are also within 13bp of an edge). Normal has zero credible alt support in 39x (only G read is BQ 11 / MQ 13 / 11S48M noise), arguing against germline/sharing. The site sits in unique sequence, not a homopolymer/repeat. Verdict: real low-VAF somatic SNV; the low read count and one messy read keep confidence at medium.")
json.dump(d, open("adjudication.json", "w"), indent=2)
print("words:", len(d["verdict_object"]["justification"].split()))
