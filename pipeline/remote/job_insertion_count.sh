PERSIST=/home/keunsoo/claude_scratch/crab_tnseq
JOBDIR="$(pwd)"
cd "$PERSIST"
mkdir -p insertion_counts
source /home/keunsoo/miniforge3/etc/profile.d/conda.sh
conda activate tnseq

cat > count_insertions.py <<'PYEOF'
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
PYEOF

ls bam/*.sorted.bam | sed 's#bam/##; s#.sorted.bam##' > run_list3.txt
wc -l run_list3.txt

cat run_list3.txt | xargs -P 20 -I RUN python3 count_insertions.py RUN > insertion_count_log.txt 2>&1

echo "=== insertion counting done ==="
echo "output files: $(ls insertion_counts/*.insertions.csv | wc -l)"
tail -5 insertion_count_log.txt
cp insertion_count_log.txt "$JOBDIR/insertion_count_log.txt"
