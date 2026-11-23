# Prepare viCAT databases

[Database setup](database-setup.md) · [Resources](resources.md)

viCAT compares predicted proteins with both viral and class-aware nonviral
references. It is optional and off by default. Use `--run_vicat true` during
both setup and analysis when you want its evidence.

## Automatic preparation

From the installation directory:

```bash
nextflow run visum_nextflow.nf -profile conda --setup --run_vicat true
```

Replace `conda` with your installed backend. You do not need to locate or
supply MetaVR/NCBI input files for this automatic route.

| Reference | Default destination |
| --- | --- |
| Viral | `databases/vicat/metavr5/` |
| Nonviral | `databases/vicat/nonviral_classaware_v1/` |

viCAT's viral and nonviral builds run sequentially. Valid completed databases
are validated and reused. No public prebuilt viCAT download is configured in
this version.

### Viral sources

Setup downloads the checksum-pinned `METAVR.faa.bgz` proteins and
`METAVR_main_table.parquet` metadata from the authors' portal. Allow space
for approximately 50 GB of compressed proteins, 1.09 GB of metadata, converted
metadata, build scratch and the final database. Source sizes are not final
database size estimates.

The source-preparation code applies the shipped compatibility patch to preserve
the chosen frozen vOTU grouping. Download/source identities are recorded in
receipts and completed database provenance. Matching interrupted transfers can
resume; changed upstream bytes are rejected rather than silently substituted.

### Nonviral sources

Setup acquires proteins and feature tables for the packaged list of
**480 versioned RefSeq assemblies**; a separate NCBI Datasets installation is
not required. It validates upstream checksums and records the exact inputs.
Unavailable assemblies cause an error instead of being silently skipped.

Reference groups distinguish cellular chromosome, unplaced cellular, plasmid,
plastid, mitochondrial and shared-nonviral proteins. Sources and receipts are
retained under the nonviral destination's build directory. Record the completed
database identity when reporting results.

## Resources

The default viral build requests 8 CPUs and 160 GB RAM within a 192-GB local
budget. DuckDB's buffer setting is 96 GB; that is not a cap on total process RAM.
Other build stages also need memory, and sources/scratch require ample disk.

For a larger machine, this optional profile increases the allocation:

```bash
nextflow run visum_nextflow.nf -profile conda,vicat_build_high_power \
  --setup --run_vicat true
```

It requests 32 build CPUs and 350 GB RAM within a 400-GB local budget. Select it
only when those resources are available. Overrides are
`--vicat_build_cpus`, `--vicat_build_memory` and
`--vicat_taxonomy_memory`. The nonviral build requests 16 CPUs/64 GB;
the ordinary default CPU ceiling caps it at 8.

These are configured allocations, not established minimum machine requirements.
Reusing a prepared reference does not require its full build resources.
For HPC, combine your backend with `slurm` and appropriate site settings;
see [resources](resources.md#slurm).

## Use existing references

To select completed references elsewhere, add these options to setup and analysis:

```text
--run_vicat true
--vicat_db /shared/vicat/viral
--vicat_nonviral_db /shared/vicat/nonviral
```

The viral reference must have the expected DIAMOND and taxonomy lookup files.
Both the current flat database layout and the earlier layout with
`diamond/`/`taxonomy/` subdirectories are accepted when valid.
External references are checked, not modified. Do not rename files or replace
provenance to make an incompatible reference pass.

## Advanced: provide local source files

The normal automatic route is recommended. To use the ORIGINAL frozen source
pair instead of downloading, add:

```text
--vicat_metavr_proteins /inputs/IMGVR5_UViG.faa.gz
--vicat_metavr_metadata /inputs/IMGVR5_UViG.tsv.gz
```

These options take the original compact metadata format, not the portal's
Parquet file. Do not also supply `--vicat_db`. Set `--vicat_managed_db`
only if you want a different build destination.

For local nonviral NCBI sources, use:

```text
--vicat_nonviral_manifest /inputs/assemblies.tsv
--vicat_nonviral_package_root /inputs/protein_package
--vicat_nonviral_metadata_root /inputs/feature_tables
```

The TSV manifest requires `assembly_accession` and `cellular_group`.
Proteins must be at
`<package_root>/ncbi_dataset/data/<assembly_accession>/protein.faa`, with
feature tables at
`<metadata_root>/<cellular_group>/<assembly_accession>/<assembly_accession>.feature_table.txt.gz`.

Alternatively, `--vicat_nonviral_classified_dir` accepts the classifier's
six class-named `.faa.gz` files plus
`vicat_nonviral_reference_metadata.tsv.gz` and
`vicat_nonviral_classification_summary.tsv`. Do not combine raw-source
and preclassified inputs.

`--vicat_metavr_auto_download false` and
`--vicat_nonviral_auto_download false` disable their automatic source
routes. They do not invalidate compatible completed databases.

## Interrupted builds, updates and attribution

Rerun matching setup with the same sources, destination and settings. Keep
downloads, build files, receipts and locks until a failure is understood.
Build-code/resource changes can invalidate incomplete checkpoints; do not edit
their fingerprints to force reuse.

For a changed reference release, use a new destination and retain the old
database for reproducibility. Do not replace assets used by an active run.
See [troubleshooting](troubleshooting.md).

Cite MetaVR, the selected nonviral source resources and the tools used. Source
access does not establish permission to redistribute derived databases; check
their terms before publishing a prebuilt bundle.
