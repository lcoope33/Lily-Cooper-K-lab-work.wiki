## FastQC, FastP, BWA-MEM, BCFtools
This should be able to go through all raw reads and process them into a .vcf.gz file and have txt files in a filtered folder.

Raw data files in working directory

Check step 3 to change reference genome, and check genome index line!


```bash
#!/bin/bash
#SBATCH --job-name=FastQ_to_SNP_pipeline
#SBATCH --account=ISAAC-UTK0377
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=48
#SBATCH --partition=campus
#SBATCH --time=0-24:00:00
#SBATCH --error=FastQ_to_SNP.err
#SBATCH --output=FastQ_to_SNP.out
#SBATCH --qos=campus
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
    fastqc -t 10 "$file" -o fastqc_output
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
        --thread 10 \
        --json "fastp_output/${basename}.fastp.json" \
        --html "fastp_output/${basename}.fastp.html"
done

multiqc fastp_output -o fastp_output

# 03a Index genome
GENOME="Fraxinus_pennsylvanica_PE-57.fasta"

# BWA-MEM2 index
bwa-mem2 index "$GENOME"

# Samtools FASTA index
if [ ! -f "${GENOME}.fai" ]; then
    samtools faidx "$GENOME"
fi

## 03b BWA-mem2
for R1 in fastp_output/*_R1.trimmed.fastq.gz
do
    R1_FILENAME="${R1##*/}"
    SAMPLE="${R1_FILENAME%_R1.trimmed.fastq.gz}"
    R2="fastp_output/${SAMPLE}_R2.trimmed.fastq.gz"

    echo "Processing sample: $SAMPLE"
    echo "R1: $R1"
    echo "R2: $R2"

    if [ ! -f "$R2" ]; then
        echo "ERROR: R2 file not found: $R2"
        continue
    fi

    bwa-mem2 mem \
        -t 40 \
        "$GENOME" \
        "$R1" \
        "$R2" \
    | samtools sort \
        -@ 2 \
        -o "bwa_output/${SAMPLE}.sorted.bam" \
        -

    samtools index "bwa_output/${SAMPLE}.sorted.bam"
done

## 04 Variant calling
# Check ploidy!

VCF_PREFIX="FP"
RAW_VCF="bcftools_output/${VCF_PREFIX}.raw.vcf.gz"
FILTERED_VCF="bcftools_output/filtered/${VCF_PREFIX}.filtered.vcf.gz"

echo "BAM files:"
ls -lh bwa_output/*.sorted.bam

bcftools mpileup \
    -Ou \
    -f "$GENOME" \
    -q 20 \
    -Q 20 \
    -a FORMAT/DP,FORMAT/AD,FORMAT/SP \
    bwa_output/*.sorted.bam \
| bcftools call \
    -m \
    -v \
    --ploidy 1 \
    -Oz \
    -o "$RAW_VCF"

bcftools index "$RAW_VCF"

# Use if keeping indels (then point the filter input at the normalized file)
#mkdir -p bcftools_output/normalized
#bcftools norm \
#    -f "$GENOME" \
#    -m -any \
#    "$RAW_VCF" \
#    -Oz \
#    -o "bcftools_output/normalized/${VCF_PREFIX}.norm.vcf.gz"

# bcftools filter allows only one of -i / -e, so the conditions are combined
# into a single exclude expression. Sites meeting any condition get LOWQUAL.
bcftools filter \
    -e 'TYPE!="snp" || INFO/MQ<40 || QUAL<30 || FORMAT/DP<10 || FORMAT/DP>100' \
    -s LOWQUAL \
    -Oz \
    -o "$FILTERED_VCF" \
    "$RAW_VCF"

bcftools index "$FILTERED_VCF"

bcftools stats \
    "$FILTERED_VCF" \
    > "bcftools_output/stats/${VCF_PREFIX}.filtered.stats.txt"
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