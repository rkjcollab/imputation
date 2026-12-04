#!/bin/bash

# Filters the imputed results for one chr by imputation quality (R2) and MAF.
# The filtered VCF keeps all FORMAT fields output by the imputation server
# (e.g., GT, DS, HDS, GP) and the server variant IDs.

set -e
set -u
set -o pipefail

while getopts n:r:m:d:t: opt; do
   case "${opt}" in
      n) chr=${OPTARG};;
      r) rsq=${OPTARG};;
      m) maf=${OPTARG};;
      d) dir=${OPTARG};;
      t) threads=${OPTARG};;
      \?) echo "Invalid option -$OPTARG" >&2
      exit 1;;
   esac
done

# Make out dir
in_dir="${dir}/imputed"
out_dir="${dir}/imputed_clean_maf${maf}_rsq${rsq}"
mkdir -p "$out_dir"

# bcftools --threads sets threads in addition to the main thread, so use one
# less than the threads given to this job
bcf_threads=$((threads - 1))

# ((typed OR (imputed & R2)) & MAF)
to_filt="((INFO/TYPED = 1 | (INFO/IMPUTED = 1 & INFO/R2 >= ${rsq})) & INFO/MAF >= ${maf})"

# Filter VCF in one pass. Not using IDs since many are '.'
echo "$(date) Filtering VCF file"
bcftools view --threads "$bcf_threads" -i \
    "$to_filt" \
    "${in_dir}/chr${chr}.dose.vcf.gz" \
    -Oz -o "${out_dir}/chr${chr}_clean.vcf.gz"

echo "$(date) Indexing VCF file"
bcftools index --tbi --threads "$bcf_threads" "${out_dir}/chr${chr}_clean.vcf.gz"

echo "$(date) Done"
