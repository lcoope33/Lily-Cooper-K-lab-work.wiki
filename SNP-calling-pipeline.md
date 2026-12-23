## FastQC, FastP, BWA-MEM, BCFtools
This should be able to go through all raw reads and process them into a .vcf.gz file and have txt files in a filtered folder.

Raw data files in working directory

Check step 3 to change reference genome, and check genome index line!

# 01_FastQC_and_FastP
```bash
#!/bin/bash
#SBATCH --job-name=FastQ_and_FastP
#SBATCH --account=ISAAC-UTK0377
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=48
#SBATCH --partition=short
#SBATCH --time=0-3:00:00
#SBATCH --error=FastQ_to_SNP.err
#SBATCH --output=FastQ_to_SNP.out
#SBATCH --qos=short
#SBATCH --mail-type=BEGIN,END,FAILED
#SBATCH --mail-user=lcoope33@vols.utk.edu

module load anaconda3
source $(conda info --base)/etc/profile.d/conda.sh
conda activate snps

mkdir -p fastqc_output
mkdir -p fastp_output
mkdir -p bwa_output
mkdir -p bcftools_output
mkdir -p bcftools_output/filtered
mkdir -p bcftools_output/stats

## 01 Run FastQC and MultiQC
for file in *fastq.gz
do
    fastqc -t 20 "$file" -o fastqc_output
done

multiqc fastqc_output -o fastqc_output

## 02 Run all files through fastp
for R1 in *_R1.fastq.gz
do
    basename="${R1%_R1.fastq.gz}"
    echo "$R1"
    echo "$basename"

    fastp   --in1 "${basename}_R1.fastq.gz" \
        --out1 "fastp_output/${basename}_R1.trimmed.fastq.gz" \
        --in2 "${basename}_R2.fastq.gz" \
        --out2 "fastp_output/${basename}_R2.trimmed.fastq.gz" \
        --detect_adapter_for_pe \
        --trim_poly_g \
        --thread 20 \
        --json "fastp_output/${basename}.fastp.json" \
        --html "fastp_output/${basename}.fastp.html"
done

multiqc fastp_output -o fastp_output

# 03a Index genome
GENOME="GA51_refernce_genome.fna"

# BWA-MEM2 index
bwa-mem2 index "$GENOME"
# Samtools FASTA index
if [ ! -f "${GENOME}.fai" ]; then
    samtools faidx "$GENOME"
fi
```

# 02_bwa_mem.sh
```bash

#!/bin/bash
#SBATCH --job-name=BWA
#SBATCH --account=ISAAC-UTK0377
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=48
#SBATCH --partition=campus
#SBATCH --time=0-24:00:00
#SBATCH --error=02_bwa.err
#SBATCH --output=02_bwa.out
#SBATCH --qos=campus
#SBATCH --mail-type=BEGIN,END,FAILED
#SBATCH --mail-user=lcoope33@vols.utk.edu
module load anaconda3
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate snps

mkdir -p bwa_output
mkdir -p bwa_output/temp

GENOME="GA51_refernce_genome.fna"

# Check reference genome
if [ ! -f "$GENOME" ]; then
    echo "ERROR: Reference genome not found: $GENOME"
    exit 1
fi

# Build BWA-MEM2 index if needed
if [ ! -f "${GENOME}.bwt.2bit.64" ]; then
    echo "Building BWA-MEM2 index..."
    bwa-mem2 index "$GENOME"
fi

# Process paired-end samples
for R1 in fastp_output/*_R1.trimmed.fastq.gz
do

    R1_FILENAME="${R1##*/}"
    SAMPLE="${R1_FILENAME%_R1.trimmed.fastq.gz}"
    R2="fastp_output/${SAMPLE}_R2.trimmed.fastq.gz"

    echo "===================================="
    echo "Processing sample: $SAMPLE"
    echo "===================================="

    if [ ! -f "$R2" ]; then
        echo "ERROR: R2 file not found: $R2"
        continue
    fi

    # Step 1: Alignment with sample-specific read groups
    bwa-mem2 mem \
        -t 8 \
        -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA" \
        "$GENOME" \
        "$R1" \
        "$R2" \
    | samtools sort -n \
        -@ 4 \
        -o "bwa_output/temp/${SAMPLE}.namesort.bam" -

    # Step 2: Fix mate information
    samtools fixmate -m \
        -@ 4 \
        "bwa_output/temp/${SAMPLE}.namesort.bam" \
        "bwa_output/temp/${SAMPLE}.fixmate.bam"

    # Step 3: Coordinate sorting
    samtools sort \
        -@ 4 \
        -o "bwa_output/temp/${SAMPLE}.coordsort.bam" \
        "bwa_output/temp/${SAMPLE}.fixmate.bam"

    # Step 4: Mark duplicates
    samtools markdup \
        -@ 4 \
        "bwa_output/temp/${SAMPLE}.coordsort.bam" \
        "bwa_output/${SAMPLE}.sorted.bam"

    # Step 5: Index BAM
    samtools index \
        -@ 4 \
        "bwa_output/${SAMPLE}.sorted.bam"

    # Step 6: Remove intermediate files
    rm "bwa_output/temp/${SAMPLE}.namesort.bam"
    rm "bwa_output/temp/${SAMPLE}.fixmate.bam"
    rm "bwa_output/temp/${SAMPLE}.coordsort.bam"

    echo "Finished: $SAMPLE"

done

echo "All samples completed."

#stats

mkdir -p bwa_output/stats
for bamfile in bwa_output/*.sorted.bam
do
    SAMPLE=$(basename "$bamfile" .sorted.bam)

    echo "Generating statistics for: $SAMPLE"

    samtools stats \
        -@ 6 \
        "$bamfile" \
        > "bwa_output/stats/${SAMPLE}.stats.txt"

    samtools flagstat \
        -@ 6 \
        "$bamfile" \
        > "bwa_output/stats/${SAMPLE}.flagstat.txt"

    samtools coverage \
        "$bamfile" \
        > "bwa_output/stats/${SAMPLE}.coverage.txt"

done


## MultiQC

multiqc bwa_output/stats -o bwa_output/stats

mv bwa_output/stats/multiqc_report.html bwa_output/stats/multiqc_report_bwamem.html

```

# 03_bcftools.sh
```bash


#!/bin/bash
#SBATCH --job-name=BCFtools
#SBATCH --account=ISAAC-UTK0377
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --partition=campus
#SBATCH --time=0-24:00:00
#SBATCH --error=bcftools.err
#SBATCH --output=bcftools.out
#SBATCH --qos=campus
#SBATCH --mail-type=BEGIN,END,FAILED
#SBATCH --mail-user=lcoope33@vols.utk.edu

set -euo pipefail

module load anaconda3
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate snps

mkdir -p bcftools_output
mkdir -p bcftools_output/filtered
mkdir -p bcftools_output/stats

# ==========================================
# Reference genome and output names
# ==========================================

GENOME="GA51_refernce_genome.fna"

VCF_PREFIX="Cs_GA51"

RAW_VCF="bcftools_output/${VCF_PREFIX}.raw.vcf.gz"

FILTERED_VCF="bcftools_output/filtered/${VCF_PREFIX}.filtered.vcf.gz"

# ==========================================
# Check reference genome
# ==========================================

if [ ! -f "$GENOME" ]; then
    echo "ERROR: Reference genome not found: $GENOME"
    exit 1
fi

# ==========================================
# Identify BAM files
# ==========================================

shopt -s nullglob

BAMS=(bwa_output/*.sorted.bam)

if [ ${#BAMS[@]} -eq 0 ]; then
    echo "ERROR: No BAM files found."
    exit 1
fi

echo "Number of BAM files: ${#BAMS[@]}"

ls -lh "${BAMS[@]}"

# ==========================================
# 1. Raw variant calling
# ==========================================

bcftools mpileup \
    -Ou \
    -f "$GENOME" \
    -q 20 \
    -Q 20 \
    -a FORMAT/DP,FORMAT/AD,FORMAT/SP \
    "${BAMS[@]}" \
| bcftools call \
    -m \
    -v \
    --ploidy 1 \
    -Oz \
    -o "$RAW_VCF"

bcftools index -f "$RAW_VCF"

# ==========================================
# 2. Filter biallelic SNPs
# ==========================================

bcftools view \
    -m2 -M2 -v snps \
    "$RAW_VCF" -Ou \
| bcftools filter \
    -e 'INFO/MQ<40 || QUAL<30' \
    -Ou \
| bcftools +setGT \
    -Ou -- \
    -t q -n . \
    -i 'FMT/DP<10 | FMT/DP>100' \
| bcftools +fill-tags \
    -Ou -- \
    -t F_MISSING,MAF \
| bcftools view \
    -i 'F_MISSING<0.1 && MAF>=0.05' \
    -Oz \
    -o "$FILTERED_VCF"

bcftools index -f "$FILTERED_VCF"

# ==========================================
# 3. Generate variant statistics
# ==========================================

bcftools stats \
    "$RAW_VCF" \
    > "bcftools_output/stats/${VCF_PREFIX}.raw.stats.txt"

bcftools stats \
    "$FILTERED_VCF" \
    > "bcftools_output/stats/${VCF_PREFIX}.filtered.stats.txt"

# ==========================================
# 4. Completion summary
# ==========================================

echo "===================================="
echo "Variant calling completed!"
echo "===================================="

echo "Raw VCF:"
echo "$RAW_VCF"

echo "Filtered VCF:"
echo "$FILTERED_VCF"

echo "Statistics:"
echo "bcftools_output/stats/"

echo "===================================="
```
> Keeps biallelic SNPs only.

> Drops sites with low mapping quality or QUAL.

> Sets genotypes with depth under 10 or over 100 to missing (| applies the test per sample).

> Recomputes missingness and MAF after that masking.

> Keeps sites genotyped in at least 90% of samples with MAF of at least 0.05.

> Samples with high missingness should be checked and removed separately (bcftools stats -s - or PLINK --missing).

## Running Tassel for vcf to hmp

```bash
## To generate hapmap for subpopulation - first subset vcf by sample group
#bcftools view -S phenotype_population.txt -Oz -o CS_phenotype_population.vcf CS.filtered.renamed.vcf.gz

# Running tassel
/lustre/isaac24/proj/UTK0377/Emily/tassel-5-standalone/run_pipeline.pl -Xmx3100m -SortGenotypeFilePlugin -inputFile CS_$

/lustre/isaac24/proj/UTK0377/Emily/tassel-5-standalone/run_pipeline.pl -Xmx3100m -importGuess CS_R15_sorted.vcf \
        -filterAlign -filterAlignMinfreq 0.01 -filterAlignMaxfreq 0.99 -export CS_R15.hmp.txt -exportType Hapmap
```