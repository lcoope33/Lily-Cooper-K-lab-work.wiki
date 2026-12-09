## Database set-up

```bash
#!/bin/bash
#SBATCH --job-name=foldseekDB
#SBATCH --account=ISAAC-UTK0377
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=48
#SBATCH --partition=campus
#SBATCH --time=0-24:00:00
#SBATCH --output=foldseekDB.out
#SBATCH --error=foldseekDB.err
#SBATCH --qos=campus
#SBATCH --mail-type=BEGIN,END,FAILED
#SBATCH --mail-user=lcoope33@vols.utk.edu

# Load conda properly
module load anaconda3
source $(conda info --base)/etc/profile.d/conda.sh
conda activate foldseek_env

# ================================
# FoldSeek DB Builder
# ================================

# Input directory
EFFECTOR_DIR="/lustre/isaac24/scratch/lcoope33/SeptoriaGlycinesAssembly/Foldseek/CTB_reference_cifs"

# Output directories (use scratch!)
DB_DIR="/lustre/isaac24/scratch/lcoope33/SeptoriaGlycinesAssembly/Foldseek/CTB_Ref_DB"
TMP_DIR="/lustre/isaac24/scratch/lcoope33/SeptoriaGlycinesAssembly/Foldseek/tmp"

mkdir -p $DB_DIR
mkdir -p $TMP_DIR

# ================================
# Check input
# ================================
FILE_COUNT=$(ls $EFFECTOR_DIR/*.cif 2>/dev/null | wc -l)

if [ "$FILE_COUNT" -eq 0 ]; then
    exit 1
fi

# ================================
# Build DB
# ================================
foldseek createdb $EFFECTOR_DIR $DB_DIR/CTB_ref

# ================================
# Index DB
# ================================
foldseek createindex $DB_DIR/CTB_ref $TMP_DIR --threads 48
```

## Search
```bash

#!/bin/bash
#SBATCH --job-name=foldseekSearch
#SBATCH --account=ISAAC-UTK0377
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=48
#SBATCH --partition=campus
#SBATCH --time=1-00:00:00
#SBATCH --output=foldseekSearch.out
#SBATCH --error=foldseekSearch.err
#SBATCH --qos=campus
#SBATCH --mail-type=BEGIN,END,FAILED
#SBATCH --mail-user=lcoope33@vols.utk.edu

# Load conda
module load anaconda3
source $(conda info --base)/etc/profile.d/conda.sh
conda activate foldseek_env

# ================================
# Paths (EDIT if needed)
# ================================

QUERY_DB="/lustre/isaac24/scratch/lcoope33/SeptoriaGlycinesAssembly/Foldseek/cercosporin_DB/SG026_CTB"
TARGET_DB="/lustre/isaac24/scratch/lcoope33/SeptoriaGlycinesAssembly/Foldseek/CTB_Ref_DB/CTB_ref"

RESULT_DIR="/lustre/isaac24/scratch/lcoope33/SeptoriaGlycinesAssembly/Foldseek/CTB_results"
TMP_DIR="/lustre/isaac24/scratch/lcoope33/SeptoriaGlycinesAssembly/Foldseek/tmp"

mkdir -p $RESULT_DIR
mkdir -p $TMP_DIR

# ================================
# Run FoldSeek search
# ================================

foldseek search \
    $QUERY_DB \
    $TARGET_DB \
    $RESULT_DIR/SG026_CTB_v_Ref_CTB \
    $TMP_DIR \
    --threads 48 \
    -s 9 \
    -e 1e-3 \
    --max-seqs 3000 \
    -a
# ================================
# Convert to readable format
# ===============================

foldseek convertalis \
    $QUERY_DB \
    $TARGET_DB \
    $RESULT_DIR/SG026_CTB_v_Ref_CTB \
    $RESULT_DIR/SG026_CTB_v_Ref_CTB.tsv \
    --format-output "query,target,evalue,alntmscore,lddt,prob"
```
