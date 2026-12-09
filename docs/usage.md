# Install and run viSUM

[Documentation](README.md) · [Database setup](database-setup.md) · [Resources](resources.md) · [Results](interpretation.md)

This guide takes you from a new installation to your first result. Commands
below are run in a Linux terminal. Replace example paths such as
/data/assembly.fasta with your own paths; do not type them unchanged.

## 1. Check the prerequisites

You need Linux, Git, Bash, Java 17 or later supported by your Nextflow version,
Nextflow, and one environment backend from the table below. You do not need to
install every analysis program yourself: Nextflow creates its environments.
Current Linux backend checks used Nextflow 26.10.5.

Check the basic commands:

```bash
git --version
java -version
nextflow -version
```

If a command is missing, install it or load your cluster's software module first.
See the [Nextflow installation guide](https://www.nextflow.io/docs/stable/install.html).
Internet access and substantial free disk space are needed for first-time setup.
Use an installation location you can write to and keep it in place afterward.

## Conda, Mamba and Micromamba

Choose the profile matching the package manager already installed on your
machine. **Choose one backend; do not combine these three profiles.**

| You have | Add to setup and analysis commands | Check it works |
| --- | --- | --- |
| Conda | `-profile conda` | `bash -c 'conda --version'` |
| Mamba with Conda | `-profile mamba` | `bash -c 'mamba --version && conda --version'` |
| Micromamba | `-profile micromamba` | `bash -c 'micromamba --version'` |

All examples below use `-profile conda`. Replace `conda` with `mamba` or
`micromamba` if that is your backend. viSUM does not automatically detect
which manager you have. Without a backend profile or equivalent explicit
Nextflow configuration, managed environments are not enabled.

Nextflow handles environment creation, activation and reuse. Environments live
in `<viSUM installation>/.conda/`, regardless of where an analysis is launched.
Environment creation messages on a new installation are expected. Some tools
share a recipe between setup and analysis; others have different build/runtime
requirements and use separate environments. Do not delete an environment in use.

VirSorter2's environment supplies its internal Snakemake dependencies, including
its internal Conda/Mamba tools. A user selecting the Micromamba backend does not
also need to install those internal managers manually.

## 2. Get viSUM

```bash
git clone --branch dev/beta.2-release https://github.com/ViDaB-Lab/viSUM.git
cd viSUM
nextflow run visum_nextflow.nf --help
```

This is the beta.2 development branch, not a fixed release tag. Record the code
version for your analysis with `git rev-parse HEAD`. Do not update the
installation while a setup or analysis is running.

## 3. Prepare databases once

```bash
nextflow run visum_nextflow.nf -profile conda --setup
```

Setup downloads/prepares the enabled default tools, including DNA- and
RNA-specific assets. It does not analyze sequences. Independent setup tasks
can run concurrently when resources allow. The two viCAT builds stay sequential.

| What is stored | Default directory |
| --- | --- |
| Databases | `databases/` inside the viSUM installation |
| Other software bundles (for example DeepMicroClass2) | `tools/` inside the installation |
| Nextflow-managed environments | `.conda/` inside the installation |
| Setup metadata | `results/database_setup/` |

Deep6 and VirBot bundles live under database subfolders. Keep the generated
layout; you do not need to supply these paths for a normal installation.

**viCAT is optional and off by default.** To include its viral and nonviral
references, use this setup command instead:

```bash
nextflow run visum_nextflow.nf -profile conda --setup --run_vicat true
```

Building viCAT references needs substantially more RAM and disk than ordinary
setup. Its default viral build requests 160 GB RAM within a 192-GB local
scheduling budget. Read [viCAT preparation](vicat-database-preparation.md)
before starting it. No additional source files are required for automatic setup.

Wait for successful setup before starting analysis. Repeating the same setup
command reuses valid completed databases; it is not a request to download or
rebuild everything. See [setup and reuse](database-setup.md) for shared or
previously installed databases.

## 4. Run one sample

Input must be an **assembled nucleotide FASTA**, not raw sequencing reads or a
protein FASTA. Each record needs a unique ID (the first word after `>`).
Start the sample prefix with a letter or number; subsequent characters may
also include periods, underscores or hyphens. Do not use spaces in the prefix.
Quote file paths that contain spaces.

For an assembled metagenome or other DNA assembly:

```bash
nextflow run visum_nextflow.nf -profile conda \
  --input /data/assembly.fasta --prefix sample01 --type dna \
  --outdir results
```

For assembled RNA/transcript sequences:

```bash
nextflow run visum_nextflow.nf -profile conda \
  --input /data/transcripts.fasta --prefix rna01 --type rna \
  --outdir results_rna
```

The type describes your assembly: use `rna` for transcripts even when they
might represent DNA viruses. viSUM selects the appropriate tools for that route.

If viCAT was prepared and you want its evidence, add `--run_vicat true` to
the analysis command too. Database setup and sample analysis are separate;
analysis does not build or download missing databases.

Nextflow automatically reads `nextflow.config`, which includes `visum.config`.
The defaults schedule up to 8 CPUs and 64 GB locally. See [resources](resources.md)
to choose a budget and per-program CPU requests appropriate for your machine.

## 5. Run several samples together

Create `samples.csv` with exactly these column names. An editable example is
included as [example-samples.csv](example-samples.csv).

```csv
prefix,type,fasta
dna_sample,dna,dna_contigs.fasta
rna_sample,rna,rna_contigs.fasta
```

For this example, put both FASTAs in `/data/assemblies/`, then run:

```bash
nextflow run visum_nextflow.nf -profile conda \
  --prefix_many samples.csv --indir /data/assemblies \
  --outdir results_batch
```

Each row is one sample. Relative FASTA paths are resolved against `--indir`.
Use a unique prefix for every row. You can mix DNA and RNA samples. Do not add
`--input`, `--prefix` or `--type` when using the CSV batch interface.
Nextflow schedules samples/tools as their inputs and resources become available.

## 6. Find your results

For the DNA single-sample example, start here:

```text
results/sample01_results/viharmony/
  sample01.viral_candidates.summary.tsv
  sample01.viral_candidates.fasta
  sample01.taxonomy.tsv
```

The viral FASTA contains both `confident` and `supported` candidate sequences.
Use `candidate_status` in the summary to distinguish the two groups. Multiple
contigs or fragments can come from the same virus.

TE candidates have separate FASTA/summary files in `TE_candidates/`.
CheckV details are in `quality/`, vCONTACT3 context in `groups/`, and
review tables in `review/`. Detailed evidence stays in `audit/`.
Per-program outputs are alongside `viharmony/` in the sample directory.

Nextflow automatically writes the trace, HTML report and timeline to
`<outdir>/reports/`. No extra report-path options are needed.
See [interpretation](interpretation.md) and the [file reference](reporting-bundle.md).

## 7. Resume an interrupted analysis

Return to the **original launch directory** and repeat the same command with
`-resume` added:

```bash
nextflow run visum_nextflow.nf -profile conda \
  --input /data/assembly.fasta --prefix sample01 --type dna \
  --outdir results -resume
```

For a batch, repeat the original CSV command with `-resume`. Keep the same
backend, database paths and resource overrides. Preserve the launch directory's
`.nextflow/` and the task `work/` directory (or your chosen `-work-dir`).
Results alone are not a resumable cache. Do not delete work files to fix a failure.

If you launched several runs from that directory, use `nextflow log` to find
the intended run, then use `-resume RUN_NAME` instead of plain `-resume`.
Nextflow reuses eligible completed tasks; changing inputs, references or settings
can cause affected tasks to run again.

## Options you will use most often

| Option | Meaning |
| --- | --- |
| `-profile conda` | Choose the environment backend; alternatives are `mamba` and `micromamba`. |
| `--input`, `--prefix`, `--type` | One sample's FASTA, output ID and DNA/RNA route. |
| `--prefix_many`, `--indir` | CSV batch and its FASTA directory. |
| `--outdir` | Result directory; default `results`. |
| `--run_vicat true` | Include prepared viCAT references and evidence. |
| `--virsorter2_provirus true` | Also search for viral regions within contigs and refine VirSorter2 boundaries. |
| `--max_cpus`, `--max_memory` | Local scheduling budget; per-tool settings are separate. |
| `--harmonizer_cpus` | viHARMONY candidate workers; default 1. |
| `--harmonizer_max_rank` | Deepest reported taxonomy rank; default `family`. |
| `--harmonizer_audit full` | Keep additional detailed audits; needs more disk. |
| `-resume` | Reuse eligible work from a previous run. |
| `--help` | Print the option reference without starting an analysis. |

A single hyphen identifies a Nextflow option (`-profile`, `-resume`,
`-work-dir`, `-params-file`); two identify a viSUM parameter
(`--input`, `--type`, `--max_cpus`).

VirSorter2 runs in whole-contig mode by default. Add
`--virsorter2_provirus true` to your analysis command to search for embedded
viral regions and refine VirSorter2 boundaries. This adds runtime and can
change candidate scores and coordinates.

## Advanced: separate run folders and saved parameters

You may launch viSUM by its absolute path from a new analysis directory:

```bash
mkdir -p /data/visum_runs/run01
cd /data/visum_runs/run01
nextflow run /opt/viSUM/visum_nextflow.nf -profile conda \
  --input /data/assembly.fasta --prefix sample01 --type dna \
  --outdir results
```

Databases, software bundles and environments still default to the installation;
history, task work and the example results are local to the launch directory.

For many parameters, copy/edit [example-analysis.json](example-analysis.json):

```bash
nextflow run visum_nextflow.nf -profile conda \
  -params-file /data/sample01.json
```

A parameter JSON does not select an environment backend: keep `-profile`.
For SLURM, shared assets, or config-file overrides, see [resources](resources.md).

## If something fails

Start with [troubleshooting](troubleshooting.md). Preserve the error message,
`.nextflow.log` (or your explicit `-log` file), the trace, and the failed
task's `.command.*` files. Do not change a running installation or rebuild
databases just because a task failed.
