PERSIST=/home/keunsoo/claude_scratch/crab_tnseq
mkdir -p "$PERSIST/reference"
cp genome.fasta "$PERSIST/reference/ATCC17978_genome.fasta"
cp genome.gff3 "$PERSIST/reference/ATCC17978_genome.gff3"
cd "$PERSIST/reference"
source /home/keunsoo/miniforge3/etc/profile.d/conda.sh
conda activate tnseq
grep "^>" ATCC17978_genome.fasta
bowtie-build ATCC17978_genome.fasta ATCC17978_bt1idx > bowtie_build.log 2>&1
echo "bowtie1 index files:"; ls -la ATCC17978_bt1idx*
samtools faidx ATCC17978_genome.fasta
cat ATCC17978_genome.fasta.fai
echo "DONE"
