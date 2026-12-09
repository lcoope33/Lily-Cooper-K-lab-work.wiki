```bash
#!/bin/bash
#SBATCH --job-name=funannotate_predict
#SBATCH --account=ISAAC-UTK0377
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=48
#SBATCH --time=0-24:00:00
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --output=funannotate_predict.out
#SBATCH --error=funannotate_predict.err
#SBATCH --mail-type=BEGIN,END,FAILED
#SBATCH --mail-user=lcoope33@vols.utk.edu

# ================================
# Environment setup
# ================================
module load Python/3.9.10-gcc
module load perl/5.34.0-gcc
module load singularity

# Define working directory and image
WORKDIR=/lustre/isaac24/scratch/lcoope33/SeptoriaGlycinesAssembly/funannotate
SIF=$WORKDIR/funannotate_latest.sif

# Funannotate database directory (downloaded once, then reused)
export FUNANNOTATE_DB=$WORKDIR

# ================================
# Input files (must exist in $WORKDIR)
# ================================
ASSEMBLY=Septoria_populicola_cleaned.fa
TRANSCRIPTS="Zymoseptoria_tritici_MS_45.fasta SM_transcripts.fasta Septoria_glycines_SG_026.cds-transcripts.fa SG_transcripts.fasta CB_transcripts.fa$
PROTEINS="Zymoseptoria_tritici_MS_45_protein.fasta Sn4_protein.fasta Sphaerulina_musiva_proein.fatsa Sn79v10.protein.fasta CS_R15.proteins.fa CB_prot$
OUTDIR=Septoria_populicola_annotation

# ================================
# Setup DB (only run once, comment afterwards)
# ================================
# singularity exec $SIF funannotate setup -d $WORKDIR -b ascomycota

# ================================
# Run prediction
# ================================
singularity exec -B $WORKDIR:/mnt $SIF \
bash -c "funannotate predict \
    -i /mnt/$ASSEMBLY \
    --repeat_filter none \
    --species 'Septoria populicola' \
    --isolate 'p02.02b' \
    --transcript_evidence /mnt/$TRANSCRIPTS \
    --protein_evidence /mnt/$PROTEINS \
    --augustus_species septoria_glycines \
    --busco_db /mnt/ascomycota \
    --evm-partition-interval 450000 \
    --weights transcripts:10 proteins:5 \
    --max_intronlen 5000 \
    --cpus 48 \
    --out /mnt/$OUTDIR"
```