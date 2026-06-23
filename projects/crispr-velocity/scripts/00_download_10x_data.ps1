$ErrorActionPreference = "Stop"

$sample = "SC3_v3_NextGem_DI_CellPlex_CRISPR_A549_30K_A549_Small_Pool_v2_No_Treatment"
$baseCf = "https://cf.10xgenomics.com/samples/cell-exp/6.0.0/$sample"
$baseS3 = "https://s3-us-west-2.amazonaws.com/10x.files/samples/cell-exp/6.0.0/$sample"

New-Item -ItemType Directory -Force -Path "10xdownload" | Out-Null
Set-Location "10xdownload"

curl.exe -L -C - --retry 5 -o sample_alignments.bam "$baseS3/${sample}_count_sample_alignments.bam"
curl.exe -L -C - --retry 5 -o sample_alignments.bam.bai "$baseCf/${sample}_count_sample_alignments.bam.bai"
curl.exe -L -C - --retry 5 -o sample_feature_bc_matrix.h5 "$baseCf/${sample}_count_sample_feature_bc_matrix.h5"
curl.exe -L -C - --retry 5 -o sample_barcodes.csv "$baseCf/${sample}_count_sample_barcodes.csv"
curl.exe -L -C - --retry 5 -o feature_reference.csv "$baseCf/${sample}_count_feature_reference.csv"
curl.exe -L -C - --retry 5 -o metrics_summary.csv "$baseCf/${sample}_metrics_summary.csv"
curl.exe -L -C - --retry 5 -o web_summary.html "$baseCf/${sample}_web_summary.html"

Write-Host "Downloads complete. Create barcodes.tsv from the first column of sample_barcodes.csv if needed."
