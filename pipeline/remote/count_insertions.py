import pysam, sys, csv
from collections import Counter

def count_one(bam_path, out_path):
    bam = pysam.AlignmentFile(bam_path, "rb")
    counts = Counter()  # (seqid, position, strand) -> read count
    for read in bam.fetch(until_eof=True):
        if read.is_unmapped: continue
        seqid = bam.get_reference_name(read.reference_id)
        if read.is_reverse:
            # 5' end of read on reverse strand = read.reference_end - 1
            pos = read.reference_end - 1
            strand = "-"
        else:
            pos = read.reference_start
            strand = "+"
        counts[(seqid, pos, strand)] += 1
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["seqid","position","strand","count"])
        for (seqid,pos,strand), cnt in sorted(counts.items()):
            w.writerow([seqid,pos,strand,cnt])
    bam.close()
    return len(counts)

if __name__ == "__main__":
    run = sys.argv[1]
    n = count_one(f"bam/{run}.sorted.bam", f"insertion_counts/{run}.insertions.csv")
    print(f"{run}: {n} unique insertion sites")
