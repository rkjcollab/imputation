#!/bin/bash

set -e
set -u

# Help message
usage() {
    echo "Usage: $0 -s <step> -f <config> [-d <dry-run>] [-c <cores>] [-u <unlock>] [-h]"
    echo "Options:"
    echo "  -s  Step to run (required): submit_initial_input, submit_fix_strands, or concat_convert_to_plink"
    echo "  -f  Path to imputation config file (points to the QC config file with qc_config)"
    echo "  -d  Run snakemake --dry-run"
    echo "  -c  Number of cores to use (default: 6)"
    echo "  -u  Unlock snakemake"
    echo "  -h  Show this help message"
    exit 1
}

# Run help message if no args given
if [ "$#" -eq 0 ]; then
    usage
fi

# Default args
dry_run=0
n_cores=6
unlock=0

# Parse args
while getopts "s:f:c:duh" opt; do
  case $opt in
    s) step="$OPTARG" ;;
    f) config="$OPTARG" ;;
    d) dry_run=1 ;;
    c) n_cores="$OPTARG" ;;
    u) unlock=1 ;;
    h) usage ;;
    \?) usage ;;
  esac
done

# Set dry-run flag
if [ "$dry_run" -eq 1 ]; then
    dry_flag="--dry-run"
else
    dry_flag=""
fi

# Set unlock flag
if [ "$unlock" -eq 1 ]; then
    unlock_flag="--unlock"
else
    unlock_flag=""
fi

# Get info about config file path passed in
config_name=$(basename "$config")
config_path=$(dirname "$config")

# Get values set in config files
    # Note that grep only works on simple, single-level .yml file. Using "yq"
    # would be better, but requires tool to be available outside of container
qc_config=$(sed 's/#.*//' "$config" | grep "^qc_config:" | cut -d':' -f2 | tr -d ' "')
if [ -z "$qc_config" ] || [ ! -f "$qc_config" ]; then
    echo "Config file must set qc_config to the path of an existing QC config file"
    exit 1
fi
qc_config_name=$(basename "$qc_config")
qc_config_path=$(dirname "$qc_config")

plink_prefix=$(sed 's/#.*//' "$qc_config" | grep "^plink_prefix:" | cut -d':' -f2 | tr -d ' "')
plink_dir=$(dirname "$plink_prefix")

id_list=$(sed 's/#.*//' "$qc_config" | grep "^id_list:" | cut -d':' -f2 | tr -d ' "')
id_list_dir=$(dirname "$id_list")

id_list_hwe=$(sed 's/#.*//' "$qc_config" | grep "^id_list_hwe:" | cut -d':' -f2 | tr -d ' "')
id_list_hwe_dir=$(dirname "$id_list_hwe")

# QC output dir is shared by all imputation runs, so create it if needed for
# the container mounts
qc_out_dir=$(sed 's/#.*//' "$qc_config" | grep "^qc_out_dir:" | cut -d':' -f2 | tr -d ' "')
qc_dir="${qc_out_dir}/qc"
mkdir -p "$qc_dir"

out_dir=$(sed 's/#.*//' "$config" | grep "^out_dir:" | cut -d':' -f2 | tr -d ' "')
# Create output dir if needed for the container mounts
mkdir -p "$out_dir"
repo=$(sed 's/#.*//' "$config" | grep "^repo:" | cut -d':' -f2 | tr -d ' "')
use_cont=$(sed 's/#.*//' "$config" | grep "^use_cont:" | cut -d':' -f2 | tr -d ' "')
cont_engine=$(sed 's/#.*//' "$config" | grep "^cont_engine:" | cut -d':' -f2 | tr -d ' "')
cont_engine=${cont_engine:-apptainer}
docker_image="ghcr.io/rkjcollab/imputation:1.2.0"  # image used by this release

# Pipeline version for README.txt written with the final output
pipeline_version=$(git -C "$repo" describe --tags --always --dirty 2>/dev/null || echo "unknown")

# Container paths - fixed here rather than in the config file, and passed to
# snakemake with --config since the Snakefile needs them inside the container
plink_dir_cont="/input_data"
id_list_dir_cont="/id_list"
id_list_hwe_dir_cont="/id_list_hwe"
out_dir_cont="/output_data"
qc_dir_cont="/qc_data"
imp_config_dir_cont="/imp_config"
qc_config_dir_cont="/qc_config"
repo_cont="/repo"
cont_config=(--config \
    "plink_dir_cont=${plink_dir_cont}" \
    "id_list_dir_cont=${id_list_dir_cont}" \
    "id_list_hwe_dir_cont=${id_list_hwe_dir_cont}" \
    "out_dir_cont=${out_dir_cont}" \
    "qc_dir_cont=${qc_dir_cont}" \
    "qc_config_cont=${qc_config_dir_cont}/${qc_config_name}" \
    "pipeline_version=${pipeline_version}")

if [ "$use_cont" = "false" ]; then
    # Run snakemake on local machine using provided conda environment
    snakemake --rerun-triggers mtime --rerun-incomplete --snakefile ${repo}/Snakefile \
        --configfile ${config_path}/${config_name} \
        --config "pipeline_version=${pipeline_version}" \
        --cores "$n_cores" "$step" $dry_flag $unlock_flag

elif [ "$use_cont" = "true" ] && [ "$cont_engine" = "docker" ]; then
    # Run snakemake in Docker container. Docker requires absolute host paths,
    # so resolve them first, and only mount optional ID lists if given.
    abs_path() { (cd "$1" && pwd); }
    repo_abs=$(abs_path "$repo")
    plink_dir_abs=$(abs_path "$plink_dir")
    config_path_abs=$(abs_path "$config_path")
    out_dir_abs=$(abs_path "$out_dir")
    qc_dir_abs=$(abs_path "$qc_dir")
    qc_config_path_abs=$(abs_path "$qc_config_path")

    id_list_mounts=()
    if [ -n "$id_list" ]; then
        id_list_mounts+=(-v "$(abs_path "$id_list_dir"):${id_list_dir_cont}")
    fi
    if [ -n "$id_list_hwe" ]; then
        id_list_mounts+=(-v "$(abs_path "$id_list_hwe_dir"):${id_list_hwe_dir_cont}")
    fi

    # Run as host user so output is not owned by root, and mount the working
    # dir as apptainer does so .snakemake is written to the same place
    docker run --rm \
        --platform linux/amd64 \
        --user "$(id -u):$(id -g)" \
        --env HOME=/tmp \
        --env USER="$(id -un)" \
        -v "${repo_abs}:${repo_cont}" \
        -v "${plink_dir_abs}:${plink_dir_cont}" \
        ${id_list_mounts[@]+"${id_list_mounts[@]}"} \
        -v "${config_path_abs}:${imp_config_dir_cont}" \
        -v "${out_dir_abs}:${out_dir_cont}" \
        -v "${qc_dir_abs}:${qc_dir_cont}" \
        -v "${qc_config_path_abs}:${qc_config_dir_cont}" \
        -v "${PWD}:${PWD}" \
        -w "${PWD}" \
        "$docker_image" \
        snakemake --rerun-triggers mtime --rerun-incomplete --snakefile ${repo_cont}/Snakefile \
            --configfile ${imp_config_dir_cont}/${config_name} "${cont_config[@]}" \
            --cores "$n_cores" "$step" $dry_flag $unlock_flag

elif [ "$use_cont" = "true" ] && [ "$cont_engine" = "apptainer" ]; then
    # Run snakemake in apptainer container (default)
    apptainer exec \
        --writable-tmpfs \
        --bind "${repo}:${repo_cont}" \
        --bind "${plink_dir}:${plink_dir_cont}" \
        --bind "${id_list_dir}:${id_list_dir_cont}" \
        --bind "${id_list_hwe_dir}:${id_list_hwe_dir_cont}" \
        --bind "${config_path}:${imp_config_dir_cont}" \
        --bind "${out_dir}:${out_dir_cont}" \
        --bind "${qc_dir}:${qc_dir_cont}" \
        --bind "${qc_config_path}:${qc_config_dir_cont}" \
        ${repo}/envs/env_imputation.sif \
        snakemake --rerun-triggers mtime --rerun-incomplete --snakefile ${repo_cont}/Snakefile \
            --configfile ${imp_config_dir_cont}/${config_name} "${cont_config[@]}" \
            --cores "$n_cores" "$step" $dry_flag $unlock_flag

else
    echo "Config file use_cont must be either true or false, and cont_engine must be either apptainer or docker"
    exit 1
fi
