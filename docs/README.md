# viSUM documentation

**New user? Start with [Install and run viSUM](usage.md).** It covers prerequisites,
choosing Conda/Mamba/Micromamba, setup, a first DNA/RNA run, CSV batches, results
and resume. The examples use Conda; substitute your installed backend.

| I want to... | Read |
| --- | --- |
| Install and run my first sample | [Step-by-step guide](usage.md) |
| Run DNA and RNA samples from one CSV | [Batch inputs](usage.md#5-run-several-samples-together) · [example CSV](example-samples.csv) |
| Download databases or reuse an installation | [Database setup](database-setup.md) |
| Include viCAT's optional references | [viCAT preparation](vicat-database-preparation.md) |
| Set CPUs/RAM for each program | [Resources](resources.md) |
| Run on a SLURM cluster | [SLURM](resources.md#slurm) |
| Continue a failed/interrupted analysis | [Resume](usage.md#7-resume-an-interrupted-analysis) |
| Understand retained, provisional and TE candidates | [Interpretation](interpretation.md) |
| Find an output file or column | [Reporting reference](reporting-bundle.md) |
| Understand TEsorter flags | [TE interpretation](te-candidate-routing.md) |
| Interpret CheckV results | [CheckV context](checkv-evidence-context.md) |
| Understand extracted proviral regions | [Provirus boundaries](provirus-boundary-policy.md) |
| Select or update VITAP references | [VITAP databases](vitap-database-lifecycle.md) |
| Diagnose an error | [Troubleshooting](troubleshooting.md) |

Display the option reference without starting setup or analysis:

```bash
nextflow run visum_nextflow.nf --help
```

The repository [README](../README.md) explains viSUM's purpose, programs and
changes since beta.1. Advanced parameter defaults and comments live in
[visum.config](../visum.config); workflow source edits are not needed for normal use.
This branch contains runtime code and user guides, not development benchmarks
or test datasets.
