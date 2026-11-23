# Troubleshooting

[First run](usage.md) · [Setup](database-setup.md) · [Resources](resources.md)

## Start with the first meaningful error

Find the failed process and its work directory in the Nextflow error message.
That task directory usually contains `.command.sh` (what ran),
`.command.out` (standard output), `.command.err` (errors), and
`.command.log`. The launch directory contains `.nextflow.log`, unless
you selected another filename with `-log`. The run trace is
`<outdir>/reports/trace.txt`.

Preserve these files and the exact command. Do not start by deleting databases,
environments or work directories. Once the underlying error is fixed, repeat
the original analysis with `-resume`.

## Conda, Mamba or Micromamba is not found

Select the profile matching your installed backend in BOTH setup and analysis:

| Backend | Profile | Check from the launch terminal |
| --- | --- | --- |
| Conda | `-profile conda` | `bash -c 'conda --version'` |
| Mamba | `-profile mamba` | `bash -c 'mamba --version && conda --version'` |
| Micromamba | `-profile micromamba` | `bash -c 'micromamba --version'` |

A shell alias/function alone may not be available to Nextflow's noninteractive
task shell. Make the real executable available on `PATH` or load the
appropriate software module. No backend is automatically selected by viSUM.

Environments default to `<installation>/.conda/`; this location must be
writable and visible to execution nodes. Creation of a new environment may be
expected when its recipe or installation changes. Do not modify/delete an
environment while another run is using it.

## Assets are missing or incomplete

Run setup with the same backend, tool selection and database paths intended
for analysis. Analysis does not install missing databases. Confirm external
paths are accessible on the execution node, not just the login machine.

A shared database does not replace required software/model bundles or tool
environments. Setup can prepare these while reusing valid databases.
Do not remove installation locks/markers or edit receipts/checksums to make
incomplete assets appear ready. See [database reuse](database-setup.md).

## A task waits, or the display says "Plus ... more processes"

Nextflow schedules tasks when dependencies and requested resources are ready.
The live display can shorten its process list to fit the terminal; this does
not mean those tools were disabled. Check the enabled-program message and trace.

For a plain-text log instead of the live display, add the native Nextflow option
`-ansi-log false` to your launch command.

## Task memory exceeds available resources

Check the task's `--*_memory` request, the local `--max_memory` budget
and the physical/allocated RAM. Increasing `max_memory` does not create RAM
or reduce an oversized tool request.

Viral viCAT source building requests 160 GB by default; its high-power profile
requests 350 GB. These are build requests, not ordinary analysis requirements.
See [resources](resources.md).

An exit code such as 137 means the process was killed, but does not by itself
prove why. Check scheduler accounting or system/task logs for memory exhaustion,
queue limits, cancellation or another termination before choosing a fix.

## Resume reruns a completed task

Keep the original launch directory's `.nextflow/` and original task work
directory. Use `nextflow log` to identify the intended run if several were
launched there, and use `-resume RUN_NAME` when needed. A changed input,
reference, script or task parameter can legitimately invalidate a cached task.
Results alone are not a complete cache. Do not edit cached files.

## Output files seem stale

Use the current harmonizer manifest in `viharmony/audit/` as the inventory.
Current outputs overwrite same-named published files, but obsolete files from
older layouts are not automatically removed. Use a new output directory when
changing versions or preserving an earlier report.

## Expected warnings versus failures

- TEsorter has no standalone database setup task; that setup warning is expected.
- A missing Graphviz/`dot` warning concerns the DAG image. Install Graphviz
  if you want that image; inspect task failures separately.
- Empty FASTAs/header-only tables can be valid zero-call results. Confirm that
  the run completed before interpreting them.

A completed run with no exported candidates is not proof that the sample
contains no viruses. Read [interpretation](interpretation.md).

## Tool-specific failures

TEsorter uses a short `/tmp` root to avoid long UNIX-socket paths. Ensure it
is writable on the execution node. If a vCONTACT3 import/Parquet error or a
VirSorter2 internal environment error occurs, preserve the task log and recipe
identity first. Check that the intended beta.2 installation and environment are
being used before repairing or replacing anything.

Update code only between runs. Do not install packages into an environment
shared with an active analysis just to silence an error.

## Report an issue

Include the viSUM commit (`git rev-parse HEAD`), Nextflow/Java versions,
DNA/RNA input type, command, failed process name and relevant logs. Describe
what you expected and what happened. A small non-sensitive example is helpful;
do not include credentials or confidential sequence data.
