Assembles with Flye, polishes with Racon and Re-assembles with Pilon

```bash
conda create flye_env 
conda install bioconda:samtools:flye:racon
```

```bash
#!/bin/bash
#SBATCH --job-name=flye_racon_pilon
#SBATCH --account=ISAAC-UTK0377
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=48
#SBATCH --qos=campus
#SBATCH --time=0-24:00:00
#SBATCH --output=flye_racon_pilon.out
#SBATCH --error=flye_racon_pilon.err
#SBATCH --mail-type=BEGIN,END,FAILED
#SBATCH --mail-user=lcoope33@vols.utk.edu
#SBATCH --mem=250G

# Load environment
module load anaconda3
source $(conda info --base)/etc/profile.d/conda.sh
conda activate flye_env

# User-editable inputs
LONG_READS="SG_026_Long.hifi.fastq.gz"
SHORT_R1="SG_026_Short_1.fq.clean.gz"
SHORT_R2="SG_026_Short_2.fq.clean.gz"
OUTDIR="assembly_pipeline_out"
THREADS=46
PREFIX="SG_flye_assembly"
GENOME_SIZE="32.3m"
PILON_JAR=$CONDA_PREFIX/share/pilon-*/pilon.jar

# Ensure flye, minimap2, racon, bwa, samtools, java are in $PATH

mkdir -p "${OUTDIR}"
cd "${OUTDIR}"

echo "Starting pipeline: Flye -> 3x Racon -> 3x Pilon"
echo "Parameters: THREADS=${THREADS}, GENOME_SIZE=${GENOME_SIZE}"

# 1) Flye assembly
ASM_DIR="${PREFIX}_flye"
mkdir -p "${ASM_DIR}"
flye --pacbio-hifi "${LONG_READS}" \
     --genome-size "${GENOME_SIZE}" \
     --out-dir "${ASM_DIR}" \
     --threads "${THREADS}" \
     --debug

ASSEMBLY="${ASM_DIR}/assembly.fasta"
if [[ ! -s "${ASSEMBLY}" ]]; then
  echo "ERROR: Flye assembly not found at ${ASSEMBLY}" >&2
  exit 1
fi

# 2) Racon polishing (3 rounds with HiFi reads)
POLISHED="${ASSEMBLY}"
for ROUND in 1 2 3; do
  minimap2 -t "${THREADS}" -x map-hifi "${POLISHED}" "${LONG_READS}" > reads_vs_asm_round${ROUND}.sam
  racon -t "${THREADS}" "${LONG_READS}" reads_vs_asm_round${ROUND}.sam "${POLISHED}" > racon_round${ROUND}.fasta
  POLISHED="racon_round${ROUND}.fasta"
  rm -f reads_vs_asm_round${ROUND}.sam
done

# 3) Map Illumina reads for Pilon
bwa index "${POLISHED}"
bwa mem -t "${THREADS}" "${POLISHED}" "${SHORT_R1}" "${SHORT_R2}" \
  | samtools view -@ "${THREADS}" -bSu - \
  | samtools sort -@ "${THREADS}" -o shortreads_vs_polished.sorted.bam
samtools index shortreads_vs_polished.sorted.bam

# 4) Pilon polishing (3 rounds)
PILON_INPUT="${POLISHED}"
for ROUND in 1 2 3; do
  java -Xmx200G -jar "${PILON_JAR}" \
       --genome "${PILON_INPUT}" \
       --frags shortreads_vs_polished.sorted.bam \
       --output "pilon_round${ROUND}" \
       --threads "${THREADS}" \
       --changes --vcf --tracks
  PILON_INPUT="pilon_round${ROUND}.fasta"
  if [[ ${ROUND} -lt 3 ]]; then
    bwa index "${PILON_INPUT}"
    bwa mem -t "${THREADS}" "${PILON_INPUT}" "${SHORT_R1}" "${SHORT_R2}" \
      | samtools view -@ "${THREADS}" -bSu - \
      | samtools sort -@ "${THREADS}" -o shortreads_vs_polished.sorted.bam
    samtools index shortreads_vs_polished.sorted.bam
  fi
done

FINAL_ASSEMBLY="${PILON_INPUT}"
echo "Pipeline finished. Final polished assembly: ${FINAL_ASSEMBLY}"
ls -lh "${FINAL_ASSEMBLY}"p
