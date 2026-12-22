#!/bin/bash

# Converts the filtered VCF for each chr to PLINK2 files with only the server's
# output GT, merges into PLINK2 for all chr, and writes a README.txt.

set -e
set -u
set -o pipefail

mem_mb=""
while getopts p:d:n:i:r:m:v:t:g: opt; do
   case "${opt}" in
      p) plink_prefix=${OPTARG};;
      d) dir=${OPTARG};;
      n) chr=${OPTARG};;
      i) imp=${OPTARG};;
      r) rsq=${OPTARG};;
      m) maf=${OPTARG};;
      v) version=${OPTARG};;
      t) threads=${OPTARG};;
      g) mem_mb=${OPTARG};;
      \?) echo "Invalid option -$OPTARG" >&2
      exit 1;;
   esac
done

# Convert to array
chr=($chr)

# Only set PLINK memory if given, otherwise PLINK chooses
mem_args=()
if [ -n "$mem_mb" ]; then
   mem_args=(--memory "$mem_mb")
fi

# VCF sample IDs are FID_IID as written by PLINK 1.9 --recode vcf. Make
# temp PSAM with correct IDs instead of using delim which errors when
# IDs have internal delim
awk 'BEGIN{OFS="\t"; print "#IID","SEX"} {print $1"_"$2, $5}' \
   "${plink_prefix}.fam" > "${dir}/tmp_concat.psam"
awk 'BEGIN{OFS="\t"} {print "0", $1"_"$2, $1, $2}' \
    "${plink_prefix}.fam" > "${dir}/tmp_concat_ids.txt"

# Set variant IDs to chr:pos:ref:alt, except for HLA panels, where only set
# missing ('.') IDs
if [[ "$imp" == *hla* ]]; then
   id_args=(--set-missing-var-ids @:#:\$r:\$a --new-id-max-allele-len 10000)
else
   id_args=(--set-all-var-ids @:#:\$r:\$a --new-id-max-allele-len 10000)
fi

# Convert each chr to PLINK2 with server GT only, adding sex info from pre_qc
# files
rm -f "${dir}/tmp_merge_list.txt"
for c in "${chr[@]}"; do
   echo "$(date) Converting chr${c} to PLINK2"
   plink2 --vcf "${dir}/chr${c}_clean.vcf.gz" \
      --threads "$threads" ${mem_args[@]+"${mem_args[@]}"} \
      --make-pgen "${id_args[@]}" \
      --psam "${dir}/tmp_concat.psam" \
      --update-ids "${dir}/tmp_concat_ids.txt" \
      --out "${dir}/tmp_chr${c}"
   echo "${dir}/tmp_chr${c}" >> "${dir}/tmp_merge_list.txt"
done

# Merge all chr, keeping samples in input order (default re-sorts)
echo "$(date) Merging all chr"
plink2 --pmerge-list "${dir}/tmp_merge_list.txt" pfile \
   --indiv-sort none \
   --threads "$threads" ${mem_args[@]+"${mem_args[@]}"} \
   --make-pgen \
   --out "${dir}/chr_all_concat"

# Write README.txt describing the output
echo "$(date) Writing README.txt"
cat > "${dir}/README.txt" << EOF
Imputed results filtered by the rkjcollab/imputation pipeline.

Created: $(date)
Pipeline version: ${version}
Imputation server and panel: ${imp}
Filter: typed variants, or imputed variants with R2 >= ${rsq}, and MAF >= ${maf}

chr*_clean.vcf.gz
    Filtered imputed results, one file per chr, with all FORMAT fields (GT,
    DS, HDS, GP) and variant IDs output by the imputation server.

chr_all_concat.pgen/.pvar/.psam
    PLINK2 files for all chr with the imputation server genotype calls (GT)
    only, and the same variants and samples as the VCF files. Variant IDs are
    set to chr:pos:ref:alt, except for HLA panels, which keep the server IDs
    unless missing.

To use dosages in PLINK2, import them from the VCF files with dosage=HDS).
Note that by default PLINK2 makes its own GT calls from the dosages, which
may be different from the server GT calls.
EOF

# Clean up
rm -f ${dir}/tmp_* "${dir}/chr_all_concat-merge."*

echo "$(date) Done"
