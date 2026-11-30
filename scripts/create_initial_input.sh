#!/bin/bash

set -e
set -u

while getopts i:o:c:n:b:t:l: opt; do
   case "${opt}" in
      i) qc_prefix=${OPTARG};;
      o) out_dir=${OPTARG};;
      c) code_dir=${OPTARG};;
      n) chr=${OPTARG};;
      b) orig_build=${OPTARG};;
      t) to_build=${OPTARG};;
      l) log_file=${OPTARG};;
      \?) echo "Invalid option -$OPTARG" >&2
      exit 1;;
   esac
done

# Prepares QC'd data from qc.sh (pre_qc_hwe) for a single imputation run:
# subsets to the requested chr, lifts over (if needed), removes strand
# ambiguous SNPs, and writes VCF files split by chr.

# Function to check file exists, use for awk and other commands that could
# fail silently
check_file_exists() {
   if [ ! -f "$1" ]; then
      echo "Error: Required file '$1' not found." >&2
      exit 1
   fi
}

# Convert to array
chr=($chr)

orig_build_num=$(echo "$orig_build" | grep -o '[0-9]\+')
to_build_num=$(echo "$to_build" | grep -o '[0-9]\+')

# Set up log file
echo -e "Category\tDescription\tSamples\tSNPs" > "$log_file"
check_file_exists "${qc_prefix}.bim"
ct_var_qc=$(awk 'END{print NR}' "${qc_prefix}.bim")
ct_samp_qc=$(awk 'END{print NR}' "${qc_prefix}.fam")
echo -e "Summary\tData counts after QC (see QC summary)\t${ct_samp_qc}\t${ct_var_qc}" >> "$log_file"
echo -e "Summary\tChr requested: ${chr[*]}\t()\t()" >> "$log_file"

# Subset to given chr list ----------------------------------------------------

plink2 --bfile "$qc_prefix" \
   --chr "${chr[@]}" \
   --make-bed \
   --out "${out_dir}/tmp_pre_qc_chr"
check_file_exists "${out_dir}/tmp_pre_qc_chr.bim"
ct_var_chr=$(awk 'END{print NR}' "${out_dir}/tmp_pre_qc_chr.bim")
ct_samp_chr=$(awk 'END{print NR}' "${out_dir}/tmp_pre_qc_chr.fam")
echo -e "Summary\tData counts after subset to given chr list\t${ct_samp_chr}\t${ct_var_chr}" >> "$log_file"

# Imputation prep -------------------------------------------------------------

# Check if liftover needed
if [ "$orig_build_num" != "$to_build_num" ]; then
   echo "Optional: Lifting over from ${orig_build} to ${to_build}."

   # Create bed file to crossover from hg19 to hg38
   cat "${out_dir}/tmp_pre_qc_chr.bim" | cut -f1 | sed 's/^/chr/' > "${out_dir}/tmp_c1.txt"
   cat "${out_dir}/tmp_pre_qc_chr.bim" | cut -f4 > "${out_dir}/tmp_c2.txt"
   cat "${out_dir}/tmp_pre_qc_chr.bim" | cut -f4 > "${out_dir}/tmp_c3.txt"
   cat "${out_dir}/tmp_pre_qc_chr.bim" | cut -f2 > "${out_dir}/tmp_c4.txt"
   paste "${out_dir}/tmp_c1.txt" \
         "${out_dir}/tmp_c2.txt" \
         "${out_dir}/tmp_c3.txt" \
         "${out_dir}/tmp_c4.txt" \
         >  "${out_dir}/tmp_in.bed"

   CrossMap bed "${code_dir}/refs/hg${orig_build_num}ToHg${to_build_num}.over.chain" \
      "${out_dir}/tmp_in.bed"  \
      "${out_dir}/tmp_out.bed"

   # Extract only those SNPs that were successfully cross-overed
   cut -f4 "${out_dir}/tmp_out.bed" > "${out_dir}/tmp_snp_keep.txt"
   plink --bfile "${out_dir}/tmp_pre_qc_chr" \
      --extract "${out_dir}/tmp_snp_keep.txt" \
      --keep-allele-order \
      --make-bed --out "${out_dir}/pre_qc_hg${to_build_num}"

   # Update bim file positions
   Rscript --vanilla ${code_dir}/scripts/update_pos.R \
      -c "${out_dir}/tmp_out.bed" -s "${out_dir}/pre_qc_hg${to_build_num}.bim"

   # Add liftover summary to log file
   check_file_exists "${out_dir}/pre_qc_hg${to_build_num}.bim"
   ct_var_liftover=$(awk 'END{print NR}' "${out_dir}/pre_qc_hg${to_build_num}.bim")
   ct_liftover_rm=$((ct_var_chr - ct_var_liftover))
   echo -e "Imputation-Prep\tRemove SNPs failing liftover to hg${to_build_num}\t()\t(${ct_liftover_rm})" >> "$log_file"

   # Make tmp files
   cp "${out_dir}/pre_qc_hg${to_build_num}.bim" "${out_dir}/tmp_liftover.bim"
   cp "${out_dir}/pre_qc_hg${to_build_num}.bed" "${out_dir}/tmp_liftover.bed"
   cp "${out_dir}/pre_qc_hg${to_build_num}.fam" "${out_dir}/tmp_liftover.fam"
else
   echo "Optional: Not lifting over."
   cp "${out_dir}/tmp_pre_qc_chr.bim" "${out_dir}/tmp_liftover.bim"
   cp "${out_dir}/tmp_pre_qc_chr.bed" "${out_dir}/tmp_liftover.bed"
   cp "${out_dir}/tmp_pre_qc_chr.fam" "${out_dir}/tmp_liftover.fam"
fi

# Remove strand ambiguous SNPs, set IDs to chr:pos:ref:alt
check_file_exists "${out_dir}/tmp_liftover.bim"
Rscript --vanilla ${code_dir}/scripts/get_strand_amb_SNPs.R \
   -b "${out_dir}/tmp_liftover.bim"
plink2 --bfile "${out_dir}/tmp_liftover" \
   --exclude "${out_dir}/tmp_strand_remove_snps.txt" \
   --make-bed --out "${out_dir}/tmp_pre_qc"
plink2 --bfile "${out_dir}/tmp_pre_qc" \
   --set-all-var-ids @:#:\$r:\$a --new-id-max-allele-len 1000 \
   --make-bed --out "${out_dir}/pre_qc"

# Write out VCF files split by chr for imputation.
for c in "${chr[@]}"; do
   plink --bfile "${out_dir}/pre_qc" \
      --chr $c --keep-allele-order \
      --recode vcf --out "${out_dir}/tmp_chr${c}_exp"
   if [ "$to_build_num" == "38" ]; then
      vcf-sort "${out_dir}/tmp_chr${c}_exp.vcf" | \
         sed -E 's/^([0-9XYM]+)/chr\1/' | \
         bgzip -c > "${out_dir}/chr${c}_pre_qc.vcf.gz"
   else
      vcf-sort "${out_dir}/tmp_chr${c}_exp.vcf" | \
         sed -E 's/^chr([0-9XYM]+)/\1/' | \
         bgzip -c > "${out_dir}/chr${c}_pre_qc.vcf.gz"
   fi
done

# Add ambiguous SNPs and final data counts
check_file_exists "${out_dir}/pre_qc.bim"
ct_var_final=$(awk 'END{print NR}' "${out_dir}/pre_qc.bim")
ct_samp_final=$(awk 'END{print NR}' "${out_dir}/pre_qc.fam")
ct_before_ambig=$(awk 'END{print NR}' "${out_dir}/tmp_liftover.bim")
ct_ambig_rm=$((ct_before_ambig - ct_var_final))
echo -e "Imputation-Prep\tRemove ambiguous A/T C/G SNPs\t()\t(${ct_ambig_rm})" >> "$log_file"
echo -e "Summary\tFinal data counts\t${ct_samp_final}\t${ct_var_final}" >> "$log_file"

# Cleanup
find "$out_dir" -maxdepth 1 -type f -name 'tmp_*' -delete
