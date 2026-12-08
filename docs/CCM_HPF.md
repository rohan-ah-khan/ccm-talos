# CCM Talos on HPF

This document records changes made in the CCM Talos fork to support deployment
and validation on the SickKids HPF, along with basic setup instructions.

## CCM-specific changes

### External resource downloads

`large_files/gather_files.sh` replaces three unavailable upstream URLs:

- Ensembl release 116 uses the working `release-116/gff3` path.
- nAPOGEE v1.0.0 and MitImpact 3.1.3 use archived copies.

The original URLs remain as comments, and explicit filenames preserve
compatibility with the Talos configuration. These replacements were validated
successfully on HPF.

### PanelApp and OMIM integration

The preparation workflow modifies the PanelApp cache with OMIM disease
panels built from the closest non-future HPO release. It keeps the unmodified
PanelApp download as `panelapp_YYYY-MM.json.bk` and writes the combined PanelApp
and OMIM cache to the usual `panelapp_YYYY-MM.json` path, so downstream Talos
inputs do not change. When `--evidence_date` is supplied, the cache uses the
latest version on that date of each panel exposed by the PanelApp API, plus the
closest non-future HPO release, and is named for the evidence month, matching
the dated ClinVar resources.

OMIM gene-panel associations use confidence `4`. This is a report category and
source marker, not a confidence higher than PanelApp Green (`3`). The cohort
panel parser always admits OMIM associations alongside PanelApp associations
that meet `GeneratePanelData.confidence_level`; the default threshold of `3`
therefore includes PanelApp Green and OMIM. Talos retains a separate
PanelApp-only confidence for Green-history tracking, so OMIM support does not
trigger a "newly Green" event or persist after that support is removed.

The HTML confidence filter includes `🟣 OMIM` in addition to Green, Amber, Red,
and Unknown. A mixed result displays its highest PanelApp classification and
the OMIM marker side by side (for example, `🟢🟣`); a result supported by only
one source displays only that source's marker. Filtering is multi-label, so a
mixed PanelApp/OMIM result remains visible when either applicable filter is
selected. Expanded result details contain only panels relevant to that
candidate gene rather than every synthetic OMIM panel assigned to the
participant.

OMIM panels retain their own MOI and participate in Talos's participant-specific
MOI validation in the same way as phenotype-matched PanelApp panels.

### Optional SpliceAI2 and AlphaGenome evidence

The preparation workflow can build Echtvar archives from the site-provided
SpliceAI2 and AlphaGenome SNV resources. Their source paths are the
`spliceai2_tsv` and `alphagenome_tsv` params in `configs/hpf.config`. To skip
one, set it to `null` there.

Preparation retains every source variant rather than applying a score cutoff:

- SpliceAI2 retains the summary score, strand, four gain/loss scores, and their
  signed distances. Signed integer encoding preserves negative distances.
- AlphaGenome retains the AVI PHRED score for every source variant.

The archives are written as `resources/prepared/spliceai2.zip` and
`resources/prepared/alphagenome.zip`. Annotation uses each archive only when it
exists. Because annotation occurs before MatrixTable creation, enabling either
resource requires rerunning annotation from the cohort VCF.

Configure the predictors as AlphaMissense-like supporting evidence with:

```toml
[RunHailFiltering]
spliceai2 = 0.1
avi = 40.0

[ValidateMOI]
support_categories = ["alphamissense", "spliceai", "avi", "clinvar0star"]
phenotype_match = ["alphamissense", "spliceai", "avi"]
```

The thresholds determine whether a score supplies supporting evidence; they do
not control which scores are retained. Candidates selected through other
evidence therefore still show lower SpliceAI2 and AlphaGenome scores. The HTML
report identifies which donor/acceptor gain/loss component produced the
SpliceAI2 summary maximum and shows its signed distance and predicted genomic
position.

The SpliceAI2 category uses a strict `> 0.1` comparison; the AlphaGenome
category uses `>= 40`. SpliceAI2 has a separate configuration key so existing
deployments using Talos's legacy `spliceai` annotation retain their original
threshold and behaviour.

The unfiltered archives are expected to be substantially larger and slower to
prepare than threshold-filtered archives, especially for the 83 GB compressed
AlphaGenome source.

### Docker and Singularity compatibility

The Docker image includes `git` so `uv` can install the Git-based SVAFotate
dependency. Talos retains its original Python environment at `/talos/.venv/bin`,
which is included in the image's `PATH`. Singularity preserves this `PATH`, so
additional launcher scripts and executable symlinks are not required.

## Setup

Create the initial HPF directories and clone the CCM Talos repository beneath
`repo`:

```bash
export TALOS_BASE=/path/to/talos

mkdir -p \
  "$TALOS_BASE/repo" \
  "$TALOS_BASE/resources/container" \
  "$TALOS_BASE/resources/reference" \
  "$TALOS_BASE/resources/prepared" \
  "$TALOS_BASE/config" \
  "$TALOS_BASE/scripts"

git clone https://github.com/rohan-ah-khan/ccm-talos \
  "$TALOS_BASE/repo/ccm-talos"
cd "$TALOS_BASE/repo/ccm-talos"
```

Talos requires a Singularity image (`.sif`) on HPF. **If an existing `.sif` is available**, 
use that image and skip the container-building steps below. Otherwise,
build the Docker image on a machine with Docker, transfer it, and convert it on HPF.

### Optional: Build a new container

#### 1. Build and check Docker locally

On a machine with Docker, clone the repository:

```bash
git clone https://github.com/rohan-ah-khan/ccm-talos
cd ccm-talos
```

Build and check the Docker archive:

```bash
bash docker/scripts/build_docker.sh /path/to/output
```

#### 2. Transfer the Docker archive to HPF

Create the container directory on HPF:

```bash
mkdir -p /path/to/talos/resources/container
```

From the local machine, transfer the archive:

```bash
scp /path/to/output/talos_12.3.2_amd64.tar \
    YOUR_HPF_LOGIN:/path/to/talos/resources/container/
```

#### 3. Build and validate Singularity on HPF

From the cloned repository in an interactive HPF compute session, run:

```bash
bash docker/scripts/build_singularity.sh \
    /path/to/talos/resources/container
```

A successful build ends with:

```text
[SUCCESS] TALOS Singularity image passed validation.
```

After this validation succeeds, the transferred Docker archive and temporary
Singularity build cache can be removed from HPF:

```bash
rm $TALOS_BASE/resources/container/talos_12.3.2_amd64.tar
rm -r $TALOS_BASE/resources/container/singularity/cache
rm -r $TALOS_BASE/resources/container/singularity/tmp
rmdir $TALOS_BASE/resources/container/singularity
```

### Use an existing Singularity image

If the `.sif` has already been built, note its absolute HPF path. The Docker
build, archive transfer, and Singularity conversion steps do not need to be
repeated for each Talos run.

## Running Talos on HPF

### Reference resource preparation

Run the download script from `resources/reference`. The script writes its
outputs into the current directory, not the directory containing the script.

```bash
export TALOS_BASE=/path/to/talos
cd "$TALOS_BASE/resources/reference"
module load samtools
bash "$TALOS_BASE/repo/ccm-talos/large_files/gather_files.sh"
```

The script can be restarted after an interrupted or failed download. Completed
files are reused, and partial downloads are resumed from their `.part` files.
It creates the reference FASTA index with Samtools and reports any missing or
partial files after its tmux session closes. The script will likely need to be
run more than once because tmux may not be able to create enough panes for all
downloads in a single run. Each rerun skips completed files and continues the
remaining downloads.

The download stage is complete when the script prints:

```text
[SUCCESS] All required Talos resources are present.
```

### Nextflow configuration

`configs/hpf.config` is layered on top of the repository's generic
`nextflow.config`. It selects SLURM and Singularity, points processes to the HPF
`.sif`, and uses writable temporary directories below the Talos working
directory.

All paths in the HPF configuration are derived from the `TALOS_BASE`
environment variable. Set it to the Talos working directory before launching
Nextflow:

```bash
export TALOS_BASE=/path/to/talos
```

### Run annotation preparation

Submit the preparation workflow through Slurm. With no date argument, it uses
current evidence resources:

```bash
export TALOS_BASE=/path/to/talos
cd "$TALOS_BASE/repo/ccm-talos"
mkdir -p "$TALOS_BASE/logs/preparation"

sbatch --export=ALL,TALOS_BASE="$TALOS_BASE" scripts/prepare_hpf.slurm
```

The launcher writes prepared resources in `resources/prepared`. If
`resources/container/gatk_4.6.2.0.sif` is missing, the workflow also pulls it
for the optional SV pathway (`PullGatkImage`). To prepare
retrospective ClinVar, PanelApp, and OMIM/HPO resources, pass an evidence date
in `YYYY-MM-DD` format. For example:

```bash
sbatch --export=ALL,TALOS_BASE="$TALOS_BASE" \
  scripts/prepare_hpf.slurm 2023-10-01
```

The date selects the ClinVar snapshot, historical PanelApp versions, and the
closest non-future HPO release used for OMIM panels. Supply the same date to the
later Talos analysis so it consumes the dated resources and uses retrospective
evidence timestamps.


### Run Talos analysis

Talos uses one tab-separated input TSV. For a small-variant run, a
row using a joint VCF looks like:

```text
cohort	path	type	pedigree	config	history
short_read_2026_11	/path/to/talos/cohorts/short_read/2026-11/joint.vcf.bgz	vcf	/path/to/talos/cohorts/short_read/2026-11/cohort.ped	/path/to/talos/config/talos.toml	/path/to/talos/results/short_read/previous/full_results.json
```

The `history` column is optional and can be omitted for the first analysis.
For later analyses, it points to the previous full-results JSON. Additional
cohorts can be provided as additional rows.

The pedigree is also tab-separated, has no header, and contains six required
columns plus an optional seventh HPO column. It can contain multiple families:

```text
FAM001	child_1	father_1	mother_1	1	2	HP:0001250,HP:0001263
FAM001	father_1	0	0	1	1
FAM001	mother_1	0	0	2	1
FAM002	child_2	0	0	2	2	HP:0004322
```

Sample IDs must match the VCF.

To build the cohort small-variant and SV/CNV VCFs from per-family VCFs (DRAGEN, pbsv, HiFiCNV, Sawfish), use the
normalization and merging scripts in
[`scripts/normalization_merging`](https://github.com/rohan-ah-khan/ccm-talos/tree/main/scripts/normalization_merging).
Their README describes how to run each script and what it does.

The HPF launcher takes the input TSV, output directory, and a run name. It
therefore does not hard-code a production cohort layout:

```bash
export TALOS_BASE=/path/to/talos
mkdir -p "$TALOS_BASE/logs/talos"
cd "$TALOS_BASE/repo/ccm-talos"

sbatch --export=ALL,TALOS_BASE="$TALOS_BASE" scripts/run_hpf.slurm \
  /path/to/talos/cohorts/short_read/2026-11/talos_input.tsv \
  /path/to/talos/results/short_read/2026-11 \
  short_read_2026_11
```
