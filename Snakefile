from pathlib import Path

import yaml

# Setup -----------------------------------------------------------------------------------------

### Load QC config file
# QC settings are kept in a separate QC config file, shared by all imputations
# of the same input file, so that QC is run once per input file.
imp_config_path = workflow.configfiles[0]
qc_config_path: str = config["qc_config_cont"] if config.get("use_cont", True) else config["qc_config"]
with open(qc_config_path) as f:
    qc_config: dict = yaml.safe_load(f)
in_both = sorted(set(qc_config) & set(config))
if in_both:
    raise ValueError(f"{in_both} must be set in only one of the two config files.")
config.update(qc_config)

### Get variables from config files
# Required pipeline settings
chr: list[str] = config["chr"]
orig_build: str = config["orig_build"]
to_build: str = config["to_build"]
imp: str = config["imp"]
imp_name: str = config["imp_name"]
zip_pw: str = config["zip_pw"]
imp_job_id: str = config["imp_job_id"]

# Required pipeline settings with defaults
imp_rsq_filt: str = config.get("imp_rsq_filt", "0")
# Set by run_snakemake.sh from the git tag of the pipeline repo
pipeline_version: str = config.get("pipeline_version", "unknown")
use_cont: bool = config.get("use_cont", True)
sexcheck: list[str] = config.get("sexcheck", ["0.8", "0.2"])
maf: str = config.get("maf", "0")
rsq: str = config.get("rsq", "0.3")

# PLINK final merge - blank lets PLINK choose
plink_mem_mb: str = str(config.get("plink_mem_mb") or "")

# Required host paths outside container
plink_prefix: str = config["plink_prefix"]
plink_prefix_name = Path(plink_prefix).name

# Optional host paths outside container
id_list: str = config.get("id_list", None)
id_list_hwe: str = config.get("id_list_hwe", None)

if use_cont:
    # Container paths
    plink_dir: str = config["plink_dir_cont"]
    out_dir: str = config["out_dir_cont"]
    qc_dir: str = config["qc_dir_cont"]
else:
    plink_dir = Path(plink_prefix).parent
    out_dir: str = config["out_dir"]
    qc_dir: str = f"{config['qc_out_dir']}/qc"

# Modify arrays for bash script
chr_str = " ".join(map(str, chr))
chr_noY = [c for c in chr if c != "Y"]
chr_noY_str = " ".join(map(str, chr_noY))
sexcheck_str = " ".join(map(str, sexcheck))

### Other prep
# Get dir of pipeline
code_dir = workflow.current_basedir

# Rules -----------------------------------------------------------------------------------------

include: "workflow/rules/targets.smk"
include: "workflow/rules/preprocess.smk"
include: "workflow/rules/postprocess.smk"
