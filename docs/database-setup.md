# Prepare and reuse databases

[Start here](usage.md) · [viCAT preparation](vicat-database-preparation.md) · [Resources](resources.md)

## First setup

Run from the viSUM installation directory:

```bash
nextflow run visum_nextflow.nf -profile conda --setup
```

Replace `conda` with `mamba` or `micromamba` to match your installed
backend. Use the same profile for later analyses. A backend profile is required
unless equivalent Nextflow environment settings are supplied separately.

Setup prepares the enabled default tools for both DNA and RNA inputs. Do not
supply a FASTA, sample prefix or input type to `--setup`. It downloads the
required references/model bundles and creates the preparation environments.
Analysis uses prepared assets; it does not download or build missing databases.

Independent setup tasks can run concurrently within the available CPU/memory
budget. A task may wait for resources even when it has no dependency on another
tool. The viCAT viral and nonviral builds remain sequential.

| Contents | Default location |
| --- | --- |
| Databases | `<installation>/databases/` |
| Other software bundles | `<installation>/tools/` |
| Tool environments | `<installation>/.conda/` |
| Setup metadata | `results/database_setup/` |

No directory overrides or separate report options are needed for a normal install.

## Include optional viCAT

viCAT is off by default. To prepare its references with the default tools:

```bash
nextflow run visum_nextflow.nf -profile conda --setup --run_vicat true
```

Sources are acquired automatically. A viral build requests 8 CPUs and 160 GB RAM
within a 192-GB local scheduling budget, plus substantial disk for sources and
scratch data. The optional high-power profile requests larger resources:

```bash
nextflow run visum_nextflow.nf -profile conda,vicat_build_high_power \
  --setup --run_vicat true
```

That profile requests 32 build CPUs and 350 GB RAM within a 400-GB local budget.
Use it only when those resources are available. These are allocation settings,
not measured minimum requirements. Read [viCAT preparation](vicat-database-preparation.md)
before building. Add `--run_vicat true` during analysis to use the references.

## Reuse completed assets

Repeat the same setup command if setup was interrupted. Valid completed
databases are checked and reused. Matching partial downloads/build checkpoints
may be reused; keep their files until the failure is understood. `-resume`
can be used for Nextflow task caching, but is not needed just to reuse a valid
completed database. Preparation checks deliberately run again.

A new viSUM installation may need to create environments or obtain software
bundles even when all large databases already exist. Environment creation is
not the same as rebuilding a database.

For a shared database root with the managed layout:

```bash
nextflow run visum_nextflow.nf -profile conda --setup \
  --dbdir /shared/visum/databases
```

Supply the same `--dbdir` to analysis. If sharing software/model bundles too,
set `--tooldir /shared/visum/tools`. Per-tool paths such as `--genomad_db`
or `--vicat_db` allow reuse of other layouts; viCAT also needs
`--vicat_nonviral_db`. These paths must be readable on every execution node.
Shared environments use Nextflow's optional `conda.cacheDir` setting;
see [resource/configuration guidance](resources.md#optional-config-file-overrides).

Do not delete environments, change source pins, remove installation locks, or
edit database receipts to force an incomplete setup to pass.

## Tool selection and updates

Use `--run_<tool> false` to omit a tool from setup. Prepare its assets before
enabling it in a later analysis. Check the command-line help for the exact names.

Ordinary setup reuses valid installed references; it does not automatically
replace them with the newest release. VITAP and vCONTACT3 have explicit setup
update flags, `--vitap_update_database true` and
`--vcontact3_update_database true`. See [VITAP selection](vitap-database-lifecycle.md).
Keep the reference identities used for each analysis and never update assets
under an active run. ICTV reconciliation is pinned separately.

TEsorter has no separate database setup task. Its packaged references are checked
when its analysis environment runs; the setup warning about this is expected.

After successful setup, start with a small assembly before a large production
dataset. Setup success verifies the implemented asset checks, not biological
accuracy on your samples.
