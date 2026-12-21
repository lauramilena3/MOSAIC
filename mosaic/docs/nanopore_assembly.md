# Nanopore bacterial assembly

This guide covers the `nanopore_bacteria` wrapper mode for assembling individual bacterial isolates from basecalled Oxford Nanopore FASTQ reads. It is the wrapper for the Snakemake target `assembly_nanopore_only_bacteria`, not the viral metagenome mode `nanopore_assembly` or the Illumina–Nanopore hybrid workflow.

The standard workflow saves read QC reports, cleaned reads, a draft Flye assembly and a Medaka-polished assembly. Bacterial genome quality, taxonomy, annotation and summary reports are an optional second stage on the polished assembly. A completed assembly is not, on its own, evidence that the isolate is pure or the genome is complete.

## Quick start

For a new installation, follow the [installation instructions](../README.md#installation). Activate the workflow environment and run from `mosaic/`:

```bash
conda activate Mosaic_workflow
python mosaic.py run nanopore_bacteria \
  --raw /path/to/project/00_RAW_DATA \
  -j 32 --dry-run
```

Remove `--dry-run` to execute. The wrapper prints the complete Snakemake command, selects the bacterial-isolate preset and enables Conda environments, keeping going on independent jobs and rerunning incomplete jobs by default. Choose a job/core allowance appropriate to your machine or Snakemake profile. Use `--print-only` to inspect the command without constructing the DAG.

Before executing, review the shared `genome_size` configuration and set it to an appropriate estimate for the material under study if necessary. The wrapper accepts repeated `--config KEY=VALUE` overrides. The dry run verifies the requested workflow structure, not the actual outcome of the assembly.

For optional bacterial analyses, use the same command with:

```bash
python mosaic.py run nanopore_bacteria \
  --raw /path/to/project/00_RAW_DATA \
  --config run_bacterial_analysis=True \
  -j 32 --dry-run
```

Review the DAG and remove `--dry-run` when ready.

If invoking Snakemake directly instead of the wrapper, select the bacterial-isolate settings explicitly:

```bash
snakemake --use-conda -p assembly_nanopore_only_bacteria \
  --config input_dir=/path/to/project/00_RAW_DATA \
    metagenome=False isolates=True microbial=True \
    medaka_bacteria=True remove_euk=False sourmash_clean_reads=False \
  -j 32 -k --rerun-incomplete -n
```

Remove `-n` to execute. The wrapper is recommended because its preset is applied automatically. Direct commands inherit other settings from `config.yaml`. To request optional bacterial analysis, add `run_bacterial_analysis=True` within `--config`.

## Inputs and project layout

```text
project/
├── 00_RAW_DATA/
│   ├── IsolateA_nanopore.fastq.gz
│   ├── IsolateB_nanopore.fastq.gz
│   └── IsolateC_nanopore.fastq.gz
├── 01_QC/                  # generated
├── 02_CLEAN_DATA/          # generated
└── 03_CONTIGS/             # generated
```

| Input | Requirement |
| --- | --- |
| Nanopore FASTQs | Required; one gzip-compressed, basecalled and demultiplexed FASTQ per sample, named `{sample}_nanopore.fastq.gz`. Files should be directly in the raw directory, not nested in barcode folders. |
| Sample IDs | The prefix before `_nanopore.fastq.gz` becomes the sample ID. Keep IDs unique and consistent across files and reports. |
| Raw signal | POD5, FAST5 and instrument output folders are not direct inputs to this target. Basecalling and demultiplexing happen upstream of MOSAIC. |
| Illumina reads | Not required. Keep paired-end FASTQs out of the Nanopore-only input directory: the Snakefile detects read types from filenames, and the presence of Illumina reverse reads changes the Nanopore-only logic. |
| Configuration | The wrapper applies the `bacteria_isolate` preset and passes additional `--config KEY=VALUE` overrides to Snakemake. |

Use the standard Nanopore filename suffix: although the wrapper exposes `nanopore_tag` for discovery, the current QC rules refer to `_nanopore.fastq.gz` explicitly.

Results default to the parent of the raw-read folder. Supply `--results /path/to/results` to write to a different project directory. Keep source FASTQs and project outputs separate when comparing independent analyses. Use the same input directory and results directory when resuming an existing run.

### Databases and tools

The assembly-only run needs the workflow Conda environments for nanoQC/NanoStat, Porechop/NanoFilt, Flye and Medaka. Configured contaminant references are used only when `contaminants_list` is nonempty. The full bacterial analysis additionally uses tools and databases for CheckM, GTDB-Tk, Bakta, Sourmash and geNomad. The default database locations are defined in [`config.yaml`](../config.yaml).

Database paths are relative to the workflow directory unless specified as absolute paths. A first run may need network access and substantial disk space to create environments or obtain databases; inspect the dry run for the scheduled dependencies. Do not assume that a custom missing database path will be populated automatically.

## Workflow overview

The diagram shows the computational workflow rather than every individual Snakemake job. The status checkpoint applies when the Flye status-handling branch is active.

```mermaid
flowchart TD
    A["Basecalled Nanopore FASTQ"] --> B["1. Pre-QC: nanoQC and NanoStat"]
    B --> C["2. Adapter removal and read filtering"]
    C --> D["Post-QC and cleaned reads"]
    D --> E["3. Flye draft assembly"]
    E --> F{"4. Assembly outcome"}
    F -->|SUCCESS| G["5. Medaka polishing"]
    F -->|NO_ASSEMBLY| H["Record outcome; no polished FASTA"]
    G --> I["Polished assembly FASTA"]
    I --> J{"Bacterial analysis enabled?"}
    J -->|Yes| K["6. Quality, taxonomy and annotation"]
    J -->|No| L["7. Review assembly outputs"]
    K --> L
    H --> L
    classDef reads fill:#dbeafe,stroke:#2563eb,color:#172554
    classDef contigs fill:#ccfbf1,stroke:#0f766e,color:#134e4a
    classDef optional fill:#fef3c7,stroke:#b45309,color:#78350f
    classDef annotations fill:#ede9fe,stroke:#7c3aed,color:#4c1d95
    classDef reports fill:#f3f4f6,stroke:#6b7280,color:#111827
    class A,B,C,D reads
    class E,G,I contigs
    class F,J optional
    class K annotations
    class H,L reports
```

| Step | Purpose |
| --- | --- |
| [1. Read QC](#1-read-qc) | Review incoming read characteristics for each isolate. |
| [2. Adapter removal and read filtering](#2-adapter-removal-and-read-filtering) | Save cleaned reads and post-QC summaries. |
| [3. Draft assembly](#3-draft-assembly) | Assemble each sample independently with Flye. |
| [4. Assembly status](#4-assembly-status) | Record outcomes and distinguish no assembly from successful assembly when status handling is active. |
| [5. Medaka polishing](#5-medaka-polishing) | Save the polished sequence plus polishing-round FASTAs and logs. |
| [6. Optional bacterial analysis](#6-optional-bacterial-analysis) | Assess genome quality, assign taxonomy, annotate and report. |
| [7. Reports and interpretation](#7-reports-and-interpretation) | Review final assembly files and evidence together. |

## 1. Read QC

MOSAIC runs nanoQC and NanoStat on each raw FASTQ and again after read cleaning. Pre- and post-QC reports are saved separately in `01_QC/`. Compare read counts, length distributions and quality summaries between these stages. The outputs named `nanostats_*.html` contain the NanoStat command output; the nanoQC reports are HTML.

## 2. Adapter removal and read filtering

The Nanopore QC rules run Porechop before NanoFilt. The additional fixed head and tail cropping settings (`nanopore_headcrop`, `nanopore_tailcrop`) default to zero. They then either remove configured contaminants using a reference mapping step or pass the filtered reads through unchanged if the contaminant reference list is empty. The bacterial-isolate preset does not enable eukaryotic read removal or the shared clean-read Sourmash report by default.

The retained full-depth read library is `02_CLEAN_DATA/{sample}_nanopore_clean.tot.fastq.gz`. The cleaned read count is saved in `02_CLEAN_DATA/{sample}_nanopore_clean_read_count.tot.txt`. Porechop and NanoFilt intermediary FASTQs are marked temporary by Snakemake.

The `tot` suffix denotes the full read set (rather than an experimental subsample). The standard bacterial-isolate run uses `tot` only.

## 3. Draft assembly

The default long-read assembler in `config.yaml` is Flye (`long_assembler: "flye"`). The workflow assembles each sample's cleaned reads independently in isolate mode, without the metagenomic flag.

The original Flye assembly is stored under `03_CONTIGS/flye_{sample}_tot/`. MOSAIC creates a project-level draft FASTA named `03_CONTIGS/{sample}_contigs_flye.tot.fasta`. For the default Flye workflow, contig identifiers preserve the Flye contig number and include the sample ID and sequence length. The draft's `.ids.tsv` sidecar documents original identifiers and lengths; see [Contig identifiers](contig_identifiers.md).

The shared YAML includes a general `genome_size` setting. It is an input estimate for Flye, not a measured result or a universal value for bacterial genomes. Review this setting before running an assembly. The Flye rule uses the Nanopore high-quality read mode (`--nano-hq`).

## 4. Assembly status

Nanopore-only bacterial Flye runs automatically enable an assembly-status checkpoint that records an outcome for every sample before selecting downstream inputs. Set `skip_failed_assemblies=False` to restore strict assembly failure; this disables generation of the aggregate status table. Other assemblers and hybrid workflows retain their existing failure behavior.

- `SUCCESS`: Flye completed and produced a non-empty assembly. The existing
  renaming and Medaka rules process that sample. Additional analyses and reports process it when requested.
- `NO_ASSEMBLY`: Flye explicitly reported that no contigs or disjointigs could
  be assembled. Its reads and log remain available; polishing and downstream
  tools are skipped for that sample. No empty placeholder FASTA is created.

Results are saved in:

```text
03_CONTIGS/assembly_status.tot.tsv
03_CONTIGS/STATUS/{sample}.tot.json
03_CONTIGS/LOGS/{sample}_flye.tot.log
```

The status table includes the outcome, reason, exit code, contig/base totals,
genome-size setting and log path. The assembly and bacterial summary reports
include unsuccessful samples with their reason and unavailable downstream
measurements. Plots use successfully assembled samples. If no samples assemble,
the reports show the failures and explanatory text without running annotation
tools or downloading their databases.

Only Flye's recognised no-assembly errors with exit code 1 are tolerated.
Missing executables, permission errors, killed processes, memory errors and
unexpected failures still fail the job. Keep `-k` to let independent jobs finish
after those errors. An explicit target requesting a FASTA from a failed sample
also fails rather than supplying an empty sequence file.

The [Flye Conda environment](../envs/env1_longread.yaml) pins a compatible Python version because the status script runs through Snakemake within that environment. The workflow's Snakemake version has a dependency on `distutils`, which is not included in newer Python versions. Keep the environment pins consistent; editing the environment definition can create a new Conda environment on rerun.

Ordinary reruns reuse recorded outcomes. To revisit an unsuccessful sample with the same settings, use Snakemake's targeted rerun mechanism while preserving the original run configuration. For example, force the sample's status JSON output with `--forcerun`, using your existing launch command and the appropriate sample path.

Changing reads or Flye parameters triggers a new attempt through Snakemake's
normal rerun checks. Enabling status tracking on an older run also requires
Flye jobs to create the new status outputs; existing polished FASTAs alone do
not establish which outcome belongs to the current settings.

## 5. Medaka polishing

Nanopore-only runs use the same Medaka rule and final-assembly selector. The default is one round. The last configured pass supplies the final polished assembly; Nanopore-only targets do not request Racon or Pilon, including through report dependencies.

### Medaka options

| Setting | Default | Behaviour |
| --- | --- | --- |
| `medaka_rounds` | `null`: automatic | One pass for Nanopore-only, two for Nanopore–Illumina hybrid. Set an integer to override; at least one. |
| `medaka_threads` | `8` | Passed to `medaka_consensus -t` through Snakemake's thread allocation. |
| `medaka_model` | `auto` | Infer the consensus model from the basecaller recorded in the FASTQ headers. An explicit model name is also accepted. |
| `medaka_bacteria` | `False`; bacterial preset: `True` | Pass `--bacteria` to select the compatible bacterial methylation model. Takes precedence over `medaka_model`. |

`-m` specifies the trained neural-network model used for consensus polishing.
It is unrelated to memory or thread allocation. When bacterial mode is enabled,
MOSAIC omits `-m`, allowing Medaka to select the compatible bacterial model.
Medaka reports the selected model in the saved log. Inspect it: Medaka can fall
back to a standard model if the bacterial model is incompatible with the
basecaller. QC must preserve basecaller metadata in the read headers.

Medaka's inference step has limited scaling beyond two inference threads and
also starts helper threads. Increasing `medaka_threads` is therefore not
expected to produce a proportional speedup. Independent samples can run in
parallel under the run-wide `-j` budget.

### Saved polishing results

```text
03_CONTIGS/{sample}_contigs_flye.tot.fasta
03_CONTIGS/medaka_polished_{sample}_contigs_flye.tot.fasta
03_CONTIGS/POLISHING/{sample}_tot/medaka_round_1.fasta
03_CONTIGS/POLISHING/{sample}_tot/medaka_round_1.log
```

There is one Medaka FASTA and log per configured round. Flye-derived identifiers
follow `{sample}_contig00001_len_{length_bp}`. The original Flye contig number remains
the same across polishing stages; the length suffix is updated when polishing
changes the length. Stage names remain in the filenames. The main assembly
FASTAs use `rename_flye_contigs` and neighboring `.ids.tsv` provenance tables.
Saved Medaka FASTAs have one sequence line per
record. Temporary alignment, index and inference files are removed on success
and failure. Each pass indexes its own draft, so an index from the preceding
assembly cannot be reused accidentally.

This final Medaka FASTA, rather than the unpolished Flye draft or an old Racon output, is used for downstream bacterial analyses.

### Comparing polishing rounds

Compare each assembly with the preceding stage using the same assessment
settings. A useful table contains sequence count, total length, substitutions,
insertions and deletions, read support at changed positions, and gene-completeness
or frameshift evidence. Confirm that expected chromosome and plasmid sequences
remain present. Changes in contig names are not biological changes.

Identical round-1 and round-2 sequences mean the second round made no further
changes. Different sequences identify positions to review; the number of
changes alone does not establish which assembly is more accurate. N50 and
CheckM completeness are coarse checks and may remain unchanged after correcting
many base-level errors.

Independent high-quality Illumina reads, if available, provide stronger evidence
for comparing base accuracy. With only the same Nanopore reads used for assembly
and polishing, inspect support on both strands and across the changed region,
but retain uncertainty about systematic sequencing errors. Higher mapping
identity to the same reads alone cannot establish improved accuracy.

## 6. Optional bacterial analysis

Set `run_bacterial_analysis=True` to request the bacterial reports and their analysis dependencies in addition to the QC and polished assembly. The default is `False`.

| Tool | Purpose |
| --- | --- |
| CheckM | Genome completeness and contamination estimates based on marker genes. |
| GTDB-Tk | Genome-based taxonomic classification. |
| Sourmash | Genome sketch and reference-based taxonomic evidence. |
| QUAST | Assembly statistics and contiguity assessment. |
| Bakta | Predicted bacterial genome features and annotation outputs. |
| geNomad | Viral/proviral sequence evidence; not a gate that discards other bacterial assembly sequence. |

All assembly-dependent analyses use the same final Medaka assembly; optional CheckV and viral clustering, when requested by relevant targets, use geNomad-positive sequences derived from it rather than an earlier polishing stage. Sample identifiers in reports omit polishing prefixes so tool results can be joined consistently.

Sourmash uses the configured, matching GTDB reference database and lineage file. Genome classification applies Sourmash's default query-containment criterion, reporting the finest supported taxonomic rank and falling back to higher ranks when appropriate. Reference-genome matches in the gather table are not strain identifications; lineage reporting stops at species. Rows marked `below_threshold` or `nomatch` are not treated as accepted taxonomy in the bacterial summary.

The additional target requests bacterial QC, long-read assembly and bacterial results notebooks plus their HTML summaries. With the status checkpoint active, assembly-dependent analyses are scheduled for successfully assembled samples. Check read QC and assembly outcomes even for samples without a polished FASTA.

## 7. Reports and interpretation

### Main outputs

Paths below are relative to the results directory and assume default Flye, full-depth reads (`tot`) and default directory names.

| File or directory | What to use it for |
| --- | --- |
| `01_QC/{sample}_nanopore_report_preQC.html` | Raw-read quality report |
| `01_QC/{sample}_nanopore_report_postQC.html` | Cleaned-read quality report |
| `01_QC/{sample}_nanostats_preQC.html` / `{sample}_nanostats_postQC.html` | Raw and cleaned read statistics |
| `02_CLEAN_DATA/{sample}_nanopore_clean.tot.fastq.gz` | Retained cleaned reads |
| `03_CONTIGS/assembly_status.tot.tsv` | Per-sample outcomes; only when status checkpoint is active |
| `03_CONTIGS/flye_{sample}_tot/` | Original Flye assembly and assembler outputs |
| `03_CONTIGS/{sample}_contigs_flye.tot.fasta` | Named draft assembly |
| `03_CONTIGS/medaka_polished_{sample}_contigs_flye.tot.fasta` | Final Nanopore-only assembly |
| `03_CONTIGS/POLISHING/{sample}_tot/` | Individual Medaka-round FASTAs and logs |
| `BENCHMARK/` | Rule-level execution benchmarks |

With bacterial analysis enabled:

| File or directory | What to use it for |
| --- | --- |
| `03_CONTIGS/assembly_quast_report.tot.txt` | Assembly quality report |
| `03_CONTIGS/assembly_bacteria_GTDB-Tk_tot/` | Genome taxonomy |
| `03_CONTIGS/{sample}_tot_nanopore.classifications.csv` | Sourmash genome classifications, when scheduled |
| `05_vOTUs/{sample}_checkM_tot/` | CheckM output (the shared workflow directory is reused even for bacterial isolates) |
| `07_ANNOTATION/bakta_{sample}_tot/` | Bakta GFF3, protein FASTA, nucleotide feature FASTA and TSV |
| `04_VIRAL_ID/{sample}_long_positive_viral_contigs.tot.fasta` | geNomad-derived viral sequence evidence |
| `NOTEBOOKS/01_QC_long_only.tot.html` | Executed long-read QC notebook |
| `NOTEBOOKS/03_assembly_long_only.tot.html` | Executed long-read assembly notebook |
| `NOTEBOOKS/06_bacterial_results.tot.html` | Executed bacterial results notebook |
| `FIGURES_AND_TABLES/01_QC_long_only_summary.tot.html` | Read QC summary |
| `FIGURES_AND_TABLES/03_assembly_long_only_summary.tot.html` | Assembly summary |
| `FIGURES_AND_TABLES/06_bacterial_results_summary.tot.html` | Bacterial results summary |

### Which outputs to open first

1. Inspect pre- and post-QC reports to understand the reads that entered assembly.
2. If present, open the status catalogue to identify samples with no assembly.
3. Examine the final Medaka FASTA, its assembly statistics and the polishing log.
4. If bacterial analysis is enabled, review completeness, contamination, classification and annotation together.

A long contig or high N50 alone does not demonstrate a complete, uncontaminated genome. CheckM estimates do not establish culture purity, and the absence of an assembly does not establish that the sample contained no bacterial DNA. Automated classification and annotation may be incomplete or uncertain.

## Configuration reference

The [configuration file](../config.yaml), [wrapper](../mosaic.py) and [Snakefile](../Snakefile) determine the actual run. Values below describe the current source checkout.

| Configuration key | Default / behaviour |
| --- | --- |
| `long_assembler` | `flye` |
| `genome_size` | Shared configuration value; review the estimate for the material under study. |
| `metagenome`, `isolates`, `microbial` | `False`, `True`, `True` in bacterial-isolate preset |
| `nanopore_tag` | `nanopore`; use the standard suffix as described above |
| `nanopore_pooled` | `False` |
| `medaka_bacteria` | `True` in bacterial-isolate preset, overriding the shared YAML default |
| `medaka_rounds` | Automatic: 1 for Nanopore-only reads, 2 for Nanopore + Illumina |
| `run_bacterial_analysis` | `False` |
| `skip_failed_assemblies` | Automatic for Nanopore-only bacterial Flye; strict mode with `False` |
| `subsampling` | `False` |
| `contaminants_list` | Empty by default |

For the full set of underlying read-filter and tool settings, refer directly to `config.yaml`. The wrapper accepts repeated `--config KEY=VALUE` overrides.

## Nanopore plus Illumina

If the study has both read types for the same bacterial isolates, use `hybrid_nanopore_bacteria` instead. It maps to `assembly_nanopore_hybrid_bacteria`. The expected Illumina filenames are `{sample}_R1.fastq.gz` and `{sample}_R2.fastq.gz`, matching the Nanopore sample's ID. This is a different target with its own QC, polishing and report dependencies; its final assembly filename is `03_CONTIGS/{sample}_flye_corrected_scaffolds_pilon.tot.fasta` for the default long assembler.

The hybrid target requests bacterial analyses directly and retains the Flye → Medaka (two rounds by default) → Racon (two rounds) → Pilon chain. Do not mix the hybrid output with the Nanopore-only final FASTA.

## Storage and reruns

Rerun the same command to continue an interrupted project; the wrapper enables `--rerun-incomplete` by default. Use a separate results directory when changing core analysis choices for a comparison. Keep the final assemblies, QC reports, relevant logs, configuration and source revision for reproducibility.

If the workflow is locked, first verify that no other MOSAIC/Snakemake process is using the workflow directory. Only then use `python mosaic.py unlock` for a stale lock, as documented in the [README](../README.md#running-mosaic).

### Updating an existing run

Remove an old `medaka_rounds=2` override from the launch command, or change it
to `medaka_rounds=1`. Nanopore-only targets no longer request Racon outputs.
Existing Racon FASTAs, saved comparison results and extra Medaka-round files
are left in place.

QC and Flye outputs can be reused when their inputs and settings match. A
change in the number of Medaka rounds can rerun polishing. Downstream results
previously calculated from Racon must be regenerated from Medaka; keep
Snakemake's normal input, parameter and code rerun checks enabled. geNomad
already uses the same Medaka output path, but must also be refreshed if that
FASTA changes. Output report filenames are retained for compatibility.

## Rule and report references

- [Workflow mode and presets](../mosaic.py)
- [Target, polishing selection and checkpoint handling](../Snakefile)
- [Nanopore quality-control rules](../rules/01_quality_control_nanopore.smk)
- [Nanopore assembly and polishing rules](../rules/02_assembly_nanopore.smk)
- [Flye assembly outcome script](../scripts/flye_assembly_status.py)
- [Bacterial analysis rules](../rules/11_bacterial_analysis.smk)
- [Shared configuration](../config.yaml)
- [Contig identifiers](contig_identifiers.md)
- [Medaka model and threading documentation](https://github.com/nanoporetech/medaka#models)

This manual describes the checked-in implementation; it is not an end-to-end validation on a sequencing dataset.
