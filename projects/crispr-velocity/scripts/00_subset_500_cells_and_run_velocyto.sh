#!/usr/bin/env bash
set -euo pipefail

# -----------------------------
# User settings
# -----------------------------
N_CELLS=500
SAMPLE_ID="A549_500_complete"

# Windows project root: where you run this script from
WIN_ROOT="$(pwd)"

# Linux-side working folder: faster than /mnt/c
LINUX_ROOT="$HOME/10xdatademo_work"

# Input paths on Windows side
WIN_BAM="$WIN_ROOT/10xdownload/sample_alignments.bam"
WIN_BAI="$WIN_ROOT/10xdownload/sample_alignments.bam.bai"
WIN_BC="$WIN_ROOT/10xdownload/barcodes.tsv"
WIN_GTF="$WIN_ROOT/infra/refdata-gex-GRCh38-2020-A/genes/genes.gtf"

# Linux-side paths
LINUX_DATA="$LINUX_ROOT/10xdownload"
LINUX_INFRA="$LINUX_ROOT/infra"
LINUX_SUBSET="$LINUX_ROOT/velocyto_500_complete"
LINUX_VELO_OUT="$LINUX_ROOT/velocyto_500_complete_out"

# Output paths back on Windows side
WIN_SUBSET_OUT="$WIN_ROOT/velocyto_500_complete"
WIN_VELO_OUT="$WIN_ROOT/velocyto_500_complete_out"

echo "WIN_ROOT=$WIN_ROOT"
echo "LINUX_ROOT=$LINUX_ROOT"

# -----------------------------
# Activate conda env
# -----------------------------
if command -v conda >/dev/null 2>&1; then
    eval "$(conda shell.bash hook)"
else
    echo "ERROR: conda not found in PATH"
    exit 1
fi

conda activate veloprep

echo "Using python: $(which python)"
echo "Using samtools: $(which samtools)"
echo "Using velocyto: $(which velocyto)"

# -----------------------------
# Check inputs
# -----------------------------
echo
echo "Checking input files..."
ls -lh "$WIN_BAM"
ls -lh "$WIN_BC"
ls -lh "$WIN_GTF"

# -----------------------------
# Create Linux work folders
# -----------------------------
mkdir -p "$LINUX_DATA" "$LINUX_INFRA" "$LINUX_SUBSET" "$LINUX_VELO_OUT"
mkdir -p "$WIN_SUBSET_OUT" "$WIN_VELO_OUT"

# -----------------------------
# Copy large files into Linux filesystem
# -----------------------------
echo
echo "Copying BAM and support files into Linux filesystem..."
echo "This copies the 25GB BAM once. It can take a while."

rsync -ah --info=progress2 "$WIN_BAM" "$LINUX_DATA/sample_alignments.bam"

if [[ -f "$WIN_BAI" ]]; then
    rsync -ah "$WIN_BAI" "$LINUX_DATA/sample_alignments.bam.bai"
fi

rsync -ah "$WIN_BC" "$LINUX_DATA/barcodes.tsv"

mkdir -p "$LINUX_INFRA/refdata-gex-GRCh38-2020-A/genes"
rsync -ah "$WIN_GTF" "$LINUX_INFRA/refdata-gex-GRCh38-2020-A/genes/genes.gtf"

# -----------------------------
# Make 500 barcode list and treatment map
# -----------------------------
echo
echo "Creating ${N_CELLS}-cell barcode list..."

head -n "$N_CELLS" "$LINUX_DATA/barcodes.tsv" > "$LINUX_SUBSET/barcodes_${N_CELLS}_complete.tsv"

python - <<PY
import pandas as pd
from pathlib import Path

subset = Path("$LINUX_SUBSET")
barcodes = [x.strip() for x in open(subset / "barcodes_${N_CELLS}_complete.tsv") if x.strip()]

pd.DataFrame({
    "barcode": barcodes,
    "treatment": ["No_Treatment"] * len(barcodes)
}).to_csv(subset / "selected_barcodes_with_treatment.csv", index=False)

print("Selected cells:", len(barcodes))
print("Wrote:", subset / "selected_barcodes_with_treatment.csv")
PY

# -----------------------------
# Make complete-cell BAM using samtools tag filter
# -----------------------------
echo
echo "Checking samtools tag-file support..."
if ! samtools view --help 2>&1 | grep -q "\-D"; then
    echo "ERROR: this samtools does not appear to support -D TAG:FILE."
    echo "Please update samtools in conda: conda install -c bioconda -c conda-forge samtools"
    exit 1
fi

echo
echo "Creating complete ${N_CELLS}-cell BAM using CB tag filter..."
echo "This still scans the full BAM once, but runs inside Linux filesystem."

time samtools view \
  -@ 16 \
  -b \
  -F 4 \
  -D CB:"$LINUX_SUBSET/barcodes_${N_CELLS}_complete.tsv" \
  -o "$LINUX_SUBSET/test_${N_CELLS}cells_complete.bam" \
  "$LINUX_DATA/sample_alignments.bam"

echo
echo "Checking subset BAM..."
ls -lh "$LINUX_SUBSET/test_${N_CELLS}cells_complete.bam"
samtools quickcheck -v "$LINUX_SUBSET/test_${N_CELLS}cells_complete.bam" && echo "Subset BAM quickcheck OK"
echo "Subset read count:"
samtools view -c "$LINUX_SUBSET/test_${N_CELLS}cells_complete.bam"

echo "Example barcode/UMI tags:"
samtools view "$LINUX_SUBSET/test_${N_CELLS}cells_complete.bam" | head -1 | tr '\t' '\n' | grep -E 'CB:Z:|UB:Z:' || true

# -----------------------------
# Run velocyto
# -----------------------------
echo
echo "Running velocyto on complete ${N_CELLS}-cell BAM..."

rm -rf "$LINUX_VELO_OUT"
mkdir -p "$LINUX_VELO_OUT"

GTF="$LINUX_INFRA/refdata-gex-GRCh38-2020-A/genes/genes.gtf"

time velocyto run \
  -b "$LINUX_SUBSET/barcodes_${N_CELLS}_complete.tsv" \
  -o "$LINUX_VELO_OUT" \
  -e "$SAMPLE_ID" \
  "$LINUX_SUBSET/test_${N_CELLS}cells_complete.bam" \
  "$GTF" \
  2>&1 | tee "$LINUX_VELO_OUT/velocyto_${N_CELLS}_complete.log"

echo
echo "Velocyto output:"
ls -lh "$LINUX_VELO_OUT"

# -----------------------------
# Copy useful outputs back to Windows project folder
# -----------------------------
echo
echo "Copying useful outputs back to the Windows project folder..."

mkdir -p "$WIN_SUBSET_OUT" "$WIN_VELO_OUT"

# Small metadata files needed by script 04
rsync -ah "$LINUX_SUBSET/barcodes_${N_CELLS}_complete.tsv" "$WIN_SUBSET_OUT/"
rsync -ah "$LINUX_SUBSET/selected_barcodes_with_treatment.csv" "$WIN_SUBSET_OUT/"

# Loom + logs
rsync -ah --info=progress2 "$LINUX_VELO_OUT/" "$WIN_VELO_OUT/"

echo
echo "DONE."
echo "Back in Windows project, check:"
echo "  ls -lh velocyto_500_complete"
echo "  ls -lh velocyto_500_complete_out"
echo
echo "Main loom should be:"
echo "  $WIN_VELO_OUT/${SAMPLE_ID}.loom"
echo
echo "Note: subset BAM remains in Linux only to save Windows disk space:"
echo "  $LINUX_SUBSET/test_${N_CELLS}cells_complete.bam"
