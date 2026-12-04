## **imputation**

*PLEASE NOTE that this repo is still under active development and testing.*

Snakemake-run pipeline for imputing autosomal genetic array data with hg19 or
hg38 coordinates to the TOPMed r3 reference panel, the Michigian 1000 genomes
phase 3 version 5 reference panel, or the Michigan HLA four-digit multi-ethnic
v1 or v2 panels.

Adapted from Michelle Daya's topmed_imputation pipeline.

## Setup

### Apptainer

The apptainer image is built from the Docker image used by this release
(`ghcr.io/rkjcollab/imputation:1.2.0`). From the top level of this repository
run:

```
apptainer build envs/env_imputation.sif \
    docker://ghcr.io/rkjcollab/imputation:1.2.0
```

### Docker

To use Docker instead of apptainer, set `cont_engine: "docker"` in the config
file. The image used by this release (`ghcr.io/rkjcollab/imputation:1.2.0`) is
pulled from GHCR. The image is built for linux/amd64, so it runs under
emulation (slower) on Apple Silicon Macs. If needed, the image can instead be
built from the top level of this repository with:

```
docker buildx build --platform linux/amd64 \
    -t ghcr.io/rkjcollab/imputation:1.2.0 - < envs/Dockerfile
```

### Conda Environment

To run without a container (`use_cont: false`), or for development, build the
mamba environment on a linux-64, osx-64, or osx-arm64 operating system with:

```
mamba env create -f envs/env_imputation.yml
```

Tool versions match the container, and the environment also includes
development tools (lintr, styler, and pre-commit).

## Input Files

* Genetic array data in PLINK1.9 file format.
* If the input includes chrX or chrY, the SEX column must be filled out.
    Samples with missing sex are removed at the sex check.

## How to Run

### Step 1

Make one QC config file for each input file/study. Make a separate imputation
config file each different imputation of that input (a different panel, build,
or set of chromosomes):

1. Copy [config_qc.yml](config_qc.yml) once per input file/study and update the
   settings and paths under its "TODO" headings.
2. Copy [config_imp.yml](config_imp.yml) once per imputation and update the
   settings and paths under its "TODO" headings. Set `qc_config` to the
   path of the QC config file. Every imputation of the same input should point
   to the same QC config file, so that QC is only run once.

Comments in the files list the allowed values and defaults. QC settings are
only set in the QC config file, and the pipeline stops if one is also set in an
imputation config file.

QC output is written to `qc_out_dir/qc`, with `qc_out_dir` set in the QC
config file. The recommended layout puts the output of each imputation
(`out_dir`) in the same project directory:

```
/path/to/project/       # qc_out_dir in config_qc.yml
    qc/                 # shared QC output
    tm_r3_imp/          # out_dir in one config_imp.yml
    mich_hla_v1_imp/    # out_dir in another config_imp.yml
```

Note that some variables (imp_job_id & zip_pw) will need to be added to the
imputation config file as the pipeline is run.

Note that imp_rsq_filt refers to a filter based on imputation quality Rsq that
would be applied by the imputation server. To preserve information about all
variants the server attempted to impute, it is best to set this to 0. If
necessary, due to large file size, a filter can be applied on the server by
setting this option. However, although the server generally returns TYPED input
variants, it does almost attempt to impute them and applying the server-side
Rsq filter appears to removed TYPED variants that imputed with an Rsq less than
the filter as of 10/29/25.

Note that for TOPMed imputation, the 'population' option is set to 'all', which
means allele frequencies will be compared between the input data and the TOPMed
panel to generate a QC report. For Michigan imputation, the 'population' option
is set to 'off', since (at least for 1000G whole genome imputation) there is no
good option for allele frequency comparison for mixed populations. Either way,
imputation results should not be affected.

If `use_cont` is set to false, activate the conda environment before running
the pipeline with `mamba activate imputation`.

### Step 2

Use the "run_snakemake.sh" script to run the snakefile through initial data
preparation and submission to the imputation server for QC only. This will
create and upload the initial input files to the imputation server and panel
selected in the config file.

```
bash run_snakemake.sh \
    -s submit_initial_input \
    -f /path/to/project/config_imp.yml

```

Note that you can add "-d" to run a snakemake --dry-run or use "-h" to show
the run script help message.

This will create and upload the initial input files to the imputation server
and panel selected in the config file.

The first time this is run for an input file, QC is run and its output,
including the QC summary log (`summary_qc.txt`) and sex check plot, is written
to `qc_out_dir/qc`. The input is then prepared for the requested imputation in
`out_dir/pre_qc`, which has its own summary log (`summary_pre_qc.txt`). For any
later imputation of the same input, QC is already done, so the pipeline skips
it and starts at the imputation preparation step.

The pre-imputation QC includes liftover (if necessary), removal of strand
ambiguous SNPs, updating all variant IDs to chr:pos:ref:alt, filtering by
PLINK2 --maf (1e-6), --geno (0.05), and --hwe (1e-20 for chr6 MHC region, 1e-6
for all other regions/chromosomes). A summary of each step is included in the
log file. The --geno filter is run in all individuals, followed by the --hwe
filter, which is run in controls only if an input list is given. This may lead
to a warning since subsetting increases variant missingness, but it should be
okay to ignore given this
(discussion)[https://groups.google.com/g/plink2-users/c/xjmPNfN0Swc/m/79_CAtMRBwAJ].

If chrX or chrY were included in the input, a sex check is performed and a plot
(`qc_out_dir/qc/sexcheck_plot.png`) is output. This plot should be examined to
determine if the default thresholds for filtering out samples with discordant
sex are appropriate. If not, adjust the thresholds in the QC config file,
delete `qc_out_dir/qc`, and re-run the pipeline through the
"submit_initital_input" step. Editing the config file alone will not re-run
QC, since the pipeline only re-runs a step when its input files are newer than
its output files. Any imputation already prepared from the old QC output will
be prepared again the next time it is run through the "submit_initital_input"
step.

QC is done once per input file. It first subsets the input to chromosomes
1-22, X, and Y, since other chromosomes (e.g., 0, XY, MT) aren't automatically
handled by all pipeline tools. Pre-filtering, sex checks, SNP deduplication,
and HWE filtering are done for all remaining chromosomes. Imputation
preparation is done only for the chromosomes requested in each imputation
config file. ChrY can be prepared for imputation but currently can not be
imputed.


### Step 3

Once the QC automatically submitted has run, you will receive an email. The
pipeline here will download the results for you, modify the input based on the
server QC, and resubmit to the server for imputation. However, you must log
onto the imputation server, get the job ID, and add it to the project-specific
config_imp.yml first:

```
### TODO: Update pipeline settings
# ...
imp_job_id: "job-1234-56-789"  # should be "job-####-##-###"
zip_pw: ""  # add from email when imputed job finishes

```

Only add the imp_job_id for now. You will add the zip_pw later.

Use the "run_snakemake.sh" to run the pipeline through the "submit_fix_strands"
step:

```
bash run_snakemake.sh \
    -s submit_fix_strands \
    -f /path/to/project/config_imp.yml

```

This step flips strands of variants identified as such in the snps-exlcuded.txt
file - this will produce the final post QC VCF files for imputation.

*TO NOTE: if using Michigan imputation server, may need to move files out of*
*subfolders manually.*

### Step 4

Once the imputation has run, you will receive an email. The pipeline here will
download the results for you, filter them, and create PLINK files. However, you
must log onto the imputation server, get the updated job ID, and add it and the
zip password that was emailed to you to the project-specific config_imp.yml
first:

```
### TODO: Update pipeline settings
# ...
imp_job_id: "job-2345-67-891"  # should be "job-####-##-###"
zip_pw: "abc123zyx987"  # add from email when imputed job finishes

```

Use the "run_snakemake.sh" to run the pipeline through the final
"concat_convert_to_plink" step:

```
bash run_snakemake.sh \
    -s concat_convert_to_plink \
    -f /path/to/project/config_imp.yml

```

This step downloads, unzips, and filters each chromosome to a VCF file with all
fields output by imputation (GT, DS, HDS, GP) and the server variant IDs
(`chr*_clean.vcf.gz`). Then, the files are merged into one set of PLINK2 files
for all chromosomes (`chr_all_concat.pgen/.pvar/.psam`), with only the server
GT calls and variants set to chr:pos:ref:alt (except for non-missing variants
on HLA panels).  A `README.txt` describes the files and the pipeline version.
To use dosages in PLINK2, import them with `dosage=HDS` from the VCF files, but
note that by default PLINK2 also recalculates the GT calls so they may be
different than the server GT calls.

Note that you should use "-c" to set the number of cores used (the default is
6). For "-c", use the default 6 (or fewer than the number of cores) locally. On
an HPC, set "-c" to the number of CPUs requested for the job. Filtering in Step
4 runs one chromosome per 2 cores and uses little memory, so
`--cpus-per-task=32` with `-c 32` and `--mem=32G` filters 16 chromosomes at
a time. The final merge to PLINK2 files uses up to 16G of memory. Check
`mean_load` in `chr*_filter_info_and_vcf_files_benchmark.txt` after running as
a value well below 100% may mean jobs are waiting on the file system so fewer
chromosomes should be run in parallel.

After being processed, each `chr_*.zip` and `chr*.dose.vcf.gz` file is deleted.
The `chr*.info.gz` files are kept in the imputed folder as a reference of all
variants that were attempted to be imputed before filtering. Filtering again
with different settings requires downloading the results again while they are
still available on the imputation server.

### Moving a Project to Another Machine

The pipeline is intended to be run start to finish on one machine. To move a
project partway through (such as if imputed download/filtering requires an
HPC), copy the QC and imputation output (ideally under a single `project`
directory, but potentially separate) as well as the `input` data and ID lists
to the new machine. Use `rsync -a` so that file timestamps are kept for
snakemake:

```
rsync -a /path/to/input/ hpc:/path/to/input/
rsync -a /path/to/project/ hpc:/path/to/project/
```

Then make copies of the QC and imputation config files with the new paths
(and `cont_engine` if needed), and continue from the new machine.

## Development Notes

Development requires the conda environment (see
[Conda Environment](#conda-environment)). Activate it before running tests or
committing, since the tests and pre-commit hooks use its R packages:

```
mamba activate imputation
```

### Testing

Tests use `testthat`, which is included in the conda environment. From the top
level of this repository, run tests locally with:

```
Rscript -e 'testthat::test_dir("tests/testthat", reporter = "summary")'

```

The qc.sh and create_initial_input.sh tests run the full scripts, so they
need PLINK, PLINK2, vcf-sort, and bgzip from the conda environment. They only
run locally with the environment active, and are skipped on GitHub CI.

### CI/CD

CI/CD on GitHub will check styler and linter, but should use the pre-commit
hooks locally first.  The styler and lintr hooks run with the conda
environment's R, so commit with the environment active:

```
mamba activate imputation
pre-commit install

```

This only needs to be run once, then the hooks will run automatically on
commit.

### Releases and Image Versions

Code releases and Docker images are versioned separately, so a code release
(`v1.2.1`) only rebuilds the image when the image itself needs to change
(indicated with an image tag `image-v1.2.0`).

The image used by the code is named in `docker_image` in `run_snakemake.sh` and
in the Setup section of this README, and may have an older version number than
the code (e.g., code `v1.2.1` uses image `1.2.0`).

To make a code release:

1. In a PR, as the last commit before merging, make sure `docker_image` in
   `run_snakemake.sh` and the Setup section of this README name the image the
   code should use.
2. Merge the PR to main.
3. Tag the merge commit on main and push the tag:

```
git checkout main
git pull
git tag v1.2.1
git push origin v1.2.1
```

If `envs/` changed, also build a new image before tagging the code release.
Choose a new image version, update `docker_image` in `run_snakemake.sh` and the
Setup section of this README to it in the PR. After merging, tag with the image
tag. This runs [publish-docker.yml](.github/workflows/publish-docker.yml),
which builds the image from `envs/Dockerfile` and pushes it to GHCR:

```
git tag image-v1.2.1
git push origin image-v1.2.1
```

### Using a Release From Another Project

When running this repo's pipeline for a separate project, set `repo` in
`config_imp.yml` to a checkout of a release tag, not to the primary
`imputation` repo development clone. The release sets both the code and the
image version, since the image is named in `run_snakemake.sh`.:

```
git fetch --tags
git worktree add ../imputation_v1.2.1 v1.2.1
```

Then set `repo: "/path/to/imputation_v1.2.1"` and run that checkout's
`run_snakemake.sh`. Remove the worktree with
`git worktree remove ../imputation_v1.2.1` once no longer needed.

### TODOs

All ongoing development TODOs and notes are tracked in the
[GitHub issues](https://github.com/rkjcollab/imputation/issues).
