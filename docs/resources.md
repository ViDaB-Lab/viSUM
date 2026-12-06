# CPUs, memory and SLURM

[First run](usage.md) · [Database setup](database-setup.md)

## Local CPU and memory budgets

The default local budget is **8 CPUs and 64 GB RAM**. viCAT setup automatically
uses a 192-GB memory budget unless you override it. A budget tells Nextflow how
many task requests it can schedule together; it does not allocate those
resources from the operating system or protect against other users' jobs.

Set a budget your workstation or allocated node can actually provide:

```text
--max_cpus 16 --max_memory '128 GB'
```

`max_cpus` is also a ceiling on each tool's CPU request. It does **not** give
every tool that many threads. Tool memory requests are separate and are not
automatically reduced to fit a smaller `max_memory` budget.

## Set CPUs for individual programs

For example:

```bash
nextflow run visum_nextflow.nf -profile conda \
  --input /data/assembly.fasta --prefix sample01 --type dna \
  --outdir results \
  --max_cpus 16 --max_memory '128 GB' \
  --genomad_cpus 8 --virsorter2_cpus 8 --checkv_cpus 4 \
  --harmonizer_cpus 4 --harmonizer_memory '48 GB'
```

Replace `conda` with your backend. Programs run when their dependencies and
resources are ready; all tools do not need to run at the same time.

| Program/stage | CPU option |
| --- | --- |
| geNomad | `--genomad_cpus` |
| VirSorter2 | `--virsorter2_cpus` |
| Cenote-Taker3 | `--ct3_cpus` |
| Deep6 | `--deep6_cpus` (one CPU per worker, default 1) |
| DeepMicroClass2 | `--deepmicroclass2_cpus` |
| VirBot | `--virbot_cpus` |
| GiantHunter | `--gianthunter_cpus` |
| viCAT ORF prediction | `--vicat_orf_cpus` |
| viCAT searches | `--vicat_cpus` |
| viCAT standardization | `--vicat_standardizer_cpus` |
| CheckV | `--checkv_cpus` |
| TEsorter | `--tesorter_cpus` |
| VITAP | `--vitap_cpus` |
| vCONTACT3 | `--vcontact3_cpus` |
| viHARMONY | `--harmonizer_cpus` |

Tool memory/time options use the corresponding prefix, such as
`--genomad_memory '24 GB'` or `--harmonizer_time '48h'`.
See [visum.config](../visum.config) for defaults. CPU scaling is tool-dependent;
a larger CPU request does not guarantee proportionally faster execution.

## viHARMONY workers and large samples

viHARMONY defaults to one candidate worker and a 32-GB memory request.
`--harmonizer_cpus 8` selects eight workers. Worker count does not change
decision rules, and memory is not multiplied automatically when you add workers.

Memory demand grows with the number of sequences and evidence records. For a
large dataset, increase both the task request and the local budget if your
machine has enough RAM, for example:

```text
--harmonizer_cpus 8 --harmonizer_memory '128 GB' --max_memory '160 GB'
```

This is an example allocation, not a guarantee every dataset fits. Monitor
memory and leave room for workers, other tasks and the operating system.

## Resource profiles

Always include your backend profile. Execution/resource profiles are optional:

| Additional profile | Local budget | Use |
| --- | --- | --- |
| `local` | 8 CPUs / 64 GB for analysis | Default local executor |
| `local_safe` | 8 CPUs / 64 GB | Explicit conservative preset |
| `local_full` | 32 CPUs / 128 GB | Larger local preset |
| `vicat_build_high_power` | 32 CPUs / 400 GB | Larger viCAT setup allocation |
| `slurm` | Per-task cluster allocation | Submit tasks through SLURM |

For example, use `-profile micromamba,local_full`. Put combined names in
one comma-separated `-profile` argument. Resource presets do not select
an environment backend. `local_safe`/`local_full` can override the
larger default viCAT setup budget; choose setup resources deliberately.

## viCAT build resources

The default viral reference build requests 8 CPUs and 160 GB RAM, with a 96-GB
DuckDB buffer setting. Setup's local budget becomes 192 GB. The optional
`vicat_build_high_power` profile requests 32 CPUs and 350 GB RAM within a
400-GB local budget.

These requests describe source BUILDING, not per-sample analysis or the
resources needed simply to reuse an existing database. The DuckDB buffer is
not a cap on all process memory; MMseqs and other stages have their own needs.
Allow substantial source and scratch disk. See [viCAT preparation](vicat-database-preparation.md#resources).

## Wall-time limits

viSUM does not set task wall-time limits by default. A cluster queue may require
one. Add an appropriate per-tool `--*_time` or site process time setting
when required by your allocation; it is not needed for normal local execution.

## SLURM

Use the `slurm` execution profile together with your backend, for example
`-profile conda,slurm`. The shipped partition name `standard` is a
placeholder: use your cluster's actual partition/account.

For a cluster that needs both, create `site.config`:

```groovy
process {
  queue = 'YOUR_PARTITION'
  clusterOptions = '--account=YOUR_ACCOUNT'
}
```

Remove the account line if your cluster does not require one. Add a time request
only if appropriate for your queue. Then run:

```bash
nextflow run /shared/viSUM/visum_nextflow.nf -profile conda,slurm \
  -c /shared/site.config \
  --input /shared/assembly.fasta --prefix sample01 --type dna \
  --outdir /shared/visum_runs/sample01/results \
  -work-dir /shared/visum_runs/sample01/work
```

Use the cluster's approved method to keep the Nextflow controller running,
such as an allowed workflow node or a suitable launcher allocation. Nextflow
submits individual process jobs; a local `max_memory` budget is not a
cluster-wide reservation. Tool requests must fit the selected partition.
The `max_cpus` ceiling still applies to tool requests.

Code, inputs, databases, software bundles, environments, work and results must
be reachable from the relevant execution nodes. A symlink directory alone is
not sufficient if its targets are unavailable on those nodes. Verify paths and
try a small sample before a large run.

## Optional config-file overrides

For repeated site-specific settings, use `-c site.config` rather than editing
workflow source. For example, a shared environment cache can be set as:

```groovy
conda.cacheDir = '/shared/visum/conda'
```

Use the same backend and overrides for setup, analysis and resume. A site config
is optional for ordinary local runs; command-line resource options are sufficient.
