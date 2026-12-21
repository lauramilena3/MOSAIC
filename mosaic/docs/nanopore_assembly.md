# Nanopore bacterial assembly

Assemble bacterial isolates from Nanopore FASTQ files using the `nanopore_bacteria` mode (Snakemake target: `assembly_nanopore_only_bacteria`).

## Quick start

Activate the environment and run from `mosaic/`:

```bash
conda activate Mosaic_workflow

python mosaic.py run nanopore_bacteria \
  --raw /path/to/project/00_RAW_DATA \
  -j 32
```

Add `--dry-run` to list the planned jobs or `--print-only` to display the Snakemake command. Set `genome_size` in [config.yaml](../config.yaml) or override it with `--config genome_size=VALUE`.

The default run includes QC, Flye assembly and Medaka polishing. To include bacterial genome quality assessment, taxonomy, annotation and summary reports:

```bash
python mosaic.py run nanopore_bacteria \
  --raw /path/to/project/00_RAW_DATA \
  --config run_bacterial_analysis=True \
  -j 32
```

The equivalent direct Snakemake command is:

```bash
snakemake --use-conda -p assembly_nanopore_only_bacteria \
  --config input_dir=/path/to/project/00_RAW_DATA \
    metagenome=False isolates=True microbial=True \
    medaka_bacteria=True remove_euk=False sourmash_clean_reads=False \
  -j 32 -k --rerun-incomplete
```

Add `run_bacterial_analysis=True` to the Snakemake config for the full bacterial analysis. See the [installation instructions](../README.md#installation) for setting up the workflow environment.

## Inputs and project layout

Place one gzip-compressed, basecalled and demultiplexed FASTQ per sample in `00_RAW_DATA/`.

```text
project/
├── 00_RAW_DATA/
│   ├── Sample01_nanopore.fastq.gz
│   ├── Sample02_nanopore.fastq.gz
│   └── Sample03_nanopore.fastq.gz
├── 01_QC/
├── 02_CLEAN_DATA/
└── 03_CONTIGS/
```

MOSAIC detects samples from the `_nanopore.fastq.gz` suffix. The prefix becomes the sample ID. If sequencing produced multiple FASTQ files per barcode, concatenate them into one FASTQ per barcode first. Use a directory containing only Nanopore reads for this mode.

Results are written to the parent directory of the raw-read folder by default. Use `--results /path/to/results` to change this location.

### Tools and databases

| Stage | Tools |
| --- | --- |
| Read QC | nanoQC, NanoStat |
| Read cleaning | Porechop, NanoFilt |
| Assembly | Flye |
| Polishing | Medaka |
| Optional bacterial analysis | QUAST, CheckM, GTDB-Tk, Sourmash, Bakta, geNomad |

Conda environments are created as needed. The bacterial annotation and classification databases are configured in [config.yaml](../config.yaml) and used when `run_bacterial_analysis=True`. Relative database paths are resolved from the workflow directory.

## Workflow overview

![Nanopore bacterial isolate workflow: QC, read cleaning, Flye, assembly status, Medaka and optional analyses](figures/nanopore_bacteria_overview.png)

[Zoomable diagram (SVG)](figures/nanopore_bacteria_overview.svg)

Blue: reads · teal: assemblies · purple: annotations · amber: status and optional steps · grey: reports.

Regenerate the overview and step diagrams from the repository root:

```bash
python mosaic/docs/generate_nanopore_diagrams.py
```

## 1. Read QC

![Raw-read QC and sample discovery](figures/nanopore_bacteria_01_read_qc.png)

[Zoomable diagram (SVG)](figures/nanopore_bacteria_01_read_qc.svg)

nanoQC and NanoStat generate reports before and after read cleaning in `01_QC/`. The reports include read length and quality statistics.

## 2. Read cleaning

![Nanopore adapter removal, read filtering and post-QC](figures/nanopore_bacteria_02_read_cleaning.png)

[Zoomable diagram (SVG)](figures/nanopore_bacteria_02_read_cleaning.svg)

Porechop removes adapters, followed by NanoFilt quality and length filtering. MOSAIC removes configured contaminants by reference mapping when `contaminants_list` is set.

The cleaned reads and read counts are saved in:

```text
02_CLEAN_DATA/{sample}_nanopore_clean.tot.fastq.gz
02_CLEAN_DATA/{sample}_nanopore_clean_read_count.tot.txt
```

The `tot` suffix identifies the full read set. Intermediate trimmed FASTQ files are temporary Snakemake outputs.

## 3. Flye assembly

![Per-sample Flye assembly and draft FASTA](figures/nanopore_bacteria_03_flye.png)

[Zoomable diagram (SVG)](figures/nanopore_bacteria_03_flye.svg)

Flye assembles each sample separately using `--nano-hq`. MOSAIC saves the original Flye output and a renamed draft FASTA:

```text
03_CONTIGS/flye_{sample}_tot/
03_CONTIGS/{sample}_contigs_flye.tot.fasta
```

Contig IDs follow the format `{sample}_contig00001_len_{length_bp}`. The accompanying `.ids.tsv` file records the original Flye identifiers and sequence lengths. See [Contig identifiers](contig_identifiers.md).

## 4. Assembly status

![Flye assembly outcome and downstream job selection](figures/nanopore_bacteria_04_assembly_status.png)

[Zoomable diagram (SVG)](figures/nanopore_bacteria_04_assembly_status.svg)

By default, Nanopore-only bacterial Flye runs record an assembly outcome for each sample.

| Status | Behaviour |
| --- | --- |
| `SUCCESS` | Flye produces an assembly. The sample continues to Medaka and any requested bacterial analyses. |
| `NO_ASSEMBLY` | Flye reports that no contigs or disjointigs could be assembled. MOSAIC retains the reads, log and status record and skips downstream assembly-dependent jobs for that sample. |

```text
03_CONTIGS/assembly_status.tot.tsv
03_CONTIGS/STATUS/{sample}.tot.json
03_CONTIGS/LOGS/{sample}_flye.tot.log
```

The status table contains the sample ID, status, reason, exit code, number of contigs, total assembled bases, FASTA and log paths, and genome-size setting. Bacterial reports include failed samples; assembly plots use the successful samples.

The status script accepts recognised Flye no-assembly messages with exit code 1. Other tool failures fail the job normally. Set `skip_failed_assemblies=False` for standard Snakemake failure handling without the status checkpoint.

The [Flye Conda environment](../envs/env1_longread.yaml) pins a Python version compatible with the Snakemake version used by the status script.

## 5. Medaka polishing

![Medaka polishing and saved round outputs](figures/nanopore_bacteria_05_medaka.png)

[Zoomable diagram (SVG)](figures/nanopore_bacteria_05_medaka.svg)

The default is one Medaka round. Additional rounds can be requested with `medaka_rounds`. The last round supplies the final polished assembly used for downstream analyses.

### Medaka settings

| Setting | Default | Description |
| --- | --- | --- |
| `medaka_rounds` | Automatic (1 for Nanopore-only) | Number of polishing rounds |
| `medaka_threads` | `8` | Threads requested by the Medaka rule |
| `medaka_model` | `auto` | Consensus model inferred from basecaller metadata |
| `medaka_bacteria` | `True` in the bacterial preset | Use Medaka bacterial model selection via `--bacteria` |

The bacterial model option takes precedence over `medaka_model`. Medaka records the selected model in the polishing log. The inference stage has limited thread scaling; independent samples can run in parallel within the job budget set by `-j`.

### Saved polishing results

```text
03_CONTIGS/medaka_polished_{sample}_contigs_flye.tot.fasta
03_CONTIGS/POLISHING/{sample}_tot/medaka_round_1.fasta
03_CONTIGS/POLISHING/{sample}_tot/medaka_round_1.log
```

MOSAIC saves a FASTA and log for every polishing round. Flye contig numbers are preserved, and sequence lengths in the contig IDs are updated after polishing. Temporary Medaka files are removed by the rule.

See the [Medaka documentation](https://github.com/nanoporetech/medaka#models) for model selection and threading.

### Comparing polishing rounds

Compare the draft assembly and successive polished FASTAs using the same assessment settings. Useful comparison metrics include:

- Number of contigs, total assembly length and N50.
- Substitutions, insertions and deletions between polishing rounds.
- Read support at changed positions.
- Genome and gene completeness.

Independent Illumina reads can also be used for evaluating base accuracy when available.

## 6. Optional bacterial analysis

![Bacterial quality assessment, taxonomy and annotation](figures/nanopore_bacteria_06_bacterial_analysis.png)

[Zoomable diagram (SVG)](figures/nanopore_bacteria_06_bacterial_analysis.svg)

Set `run_bacterial_analysis=True` to generate the bacterial analyses and reports from the final polished FASTA.

| Tool | Output |
| --- | --- |
| QUAST | Assembly statistics |
| CheckM | Genome completeness and contamination estimates |
| GTDB-Tk | Genome taxonomy |
| Sourmash | Genome classification against the configured GTDB database |
| Bakta | Genome and gene annotation |
| geNomad | Viral and proviral sequence identification |

All assembly-dependent analyses use the final Medaka assembly. GeNomad-positive sequences are used by CheckV and viral clustering in workflows that request those analyses.

Sourmash reports taxonomy at the finest supported rank, up to species. Reports omit `below_threshold` and `nomatch` classifications from accepted taxonomy. Report sample IDs omit the polishing prefixes, so results from the different tools can be joined by sample.

## 7. Outputs and reports

![Assembly files, bacterial outputs and reports](figures/nanopore_bacteria_07_reports.png)

[Zoomable diagram (SVG)](figures/nanopore_bacteria_07_reports.svg)

### Assembly-only outputs

| Path | Description |
| --- | --- |
| `01_QC/{sample}_nanopore_report_preQC.html` | Raw-read quality report |
| `01_QC/{sample}_nanopore_report_postQC.html` | Cleaned-read quality report |
| `01_QC/{sample}_nanostats_preQC.html` | Raw-read statistics |
| `01_QC/{sample}_nanostats_postQC.html` | Cleaned-read statistics |
| `02_CLEAN_DATA/{sample}_nanopore_clean.tot.fastq.gz` | Cleaned reads |
| `03_CONTIGS/assembly_status.tot.tsv` | Assembly outcome per sample |
| `03_CONTIGS/flye_{sample}_tot/` | Flye outputs |
| `03_CONTIGS/{sample}_contigs_flye.tot.fasta` | Draft assembly |
| `03_CONTIGS/medaka_polished_{sample}_contigs_flye.tot.fasta` | **Final assembly** |
| `03_CONTIGS/POLISHING/{sample}_tot/` | Medaka-round FASTAs and logs |
| `BENCHMARK/` | Rule benchmarks |

### Bacterial analysis outputs

Generated with `run_bacterial_analysis=True`:

| Path | Description |
| --- | --- |
| `03_CONTIGS/assembly_quast_report.tot.txt` | Assembly statistics |
| `03_CONTIGS/assembly_bacteria_GTDB-Tk_tot/` | GTDB-Tk taxonomy |
| `03_CONTIGS/{sample}_tot_nanopore.classifications.csv` | Sourmash classifications |
| `05_vOTUs/{sample}_checkM_tot/` | CheckM results |
| `04_VIRAL_ID/{sample}_long_positive_viral_contigs.tot.fasta` | geNomad-positive sequences |
| `07_ANNOTATION/bakta_{sample}_tot/` | Bakta annotation files |

### Reports

With bacterial analysis enabled:

| Path | Content |
| --- | --- |
| `NOTEBOOKS/01_QC_long_only.tot.html` | Read QC notebook |
| `NOTEBOOKS/03_assembly_long_only.tot.html` | Assembly notebook |
| `NOTEBOOKS/06_bacterial_results.tot.html` | Bacterial results notebook |
| `FIGURES_AND_TABLES/01_QC_long_only_summary.tot.html` | QC summary |
| `FIGURES_AND_TABLES/03_assembly_long_only_summary.tot.html` | Assembly summary |
| `FIGURES_AND_TABLES/06_bacterial_results_summary.tot.html` | Bacterial results summary |

The bacterial results summary combines assembly statistics, CheckM quality estimates, GTDB-Tk and Sourmash classifications and annotation results.

## Configuration reference

Settings are defined in [config.yaml](../config.yaml). Pass overrides to the wrapper using `--config KEY=VALUE`.

| Setting | Default / behaviour |
| --- | --- |
| `genome_size` | Set the estimated genome size for the samples |
| `long_assembler` | `flye` |
| `metagenome` | `False` in the bacterial-isolate preset |
| `isolates` | `True` in the bacterial-isolate preset |
| `microbial` | `True` in the bacterial-isolate preset |
| `nanopore_tag` | `nanopore` |
| `nanopore_pooled` | `False` |
| `nanopore_headcrop` | `0` |
| `nanopore_tailcrop` | `0` |
| `contaminants_list` | Empty |
| `subsampling` | `False` |
| `medaka_rounds` | Automatic |
| `medaka_threads` | `8` |
| `medaka_bacteria` | `True` in the bacterial-isolate preset |
| `medaka_model` | `auto` |
| `skip_failed_assemblies` | Automatic for Nanopore-only bacterial Flye |
| `run_bacterial_analysis` | `False` |

## Nanopore and Illumina hybrid assembly

Use `hybrid_nanopore_bacteria` for samples with both Nanopore and paired-end Illumina reads. Each sample has matching `{sample}_nanopore.fastq.gz`, `{sample}_R1.fastq.gz` and `{sample}_R2.fastq.gz` files.

The hybrid workflow runs Flye, Medaka (two rounds by default), Racon and Pilon. The final assembly is:

```text
03_CONTIGS/{sample}_flye_corrected_scaffolds_pilon.tot.fasta
```

## Rerunning and updating an existing project

Run the same command again to resume an interrupted analysis. MOSAIC enables `--rerun-incomplete` by default.

To retry one failed sample, pass the corresponding status JSON path to Snakemake with `--forcerun`, using the original input and configuration settings.

To update an older Nanopore-only run using Racon, run `nanopore_bacteria` with the current configuration. Remove an old Medaka-round override to use the current default. Existing Racon files and extra Medaka-round files remain in the project directory. Snakemake reuses matching QC and Flye outputs and updates the downstream jobs according to the final Medaka FASTA and settings.

For a stale Snakemake lock, use `python mosaic.py unlock` after confirming no workflow is running.

## Source files

- [Workflow modes and presets](../mosaic.py)
- [Snakefile](../Snakefile)
- [Configuration](../config.yaml)
- [Nanopore diagram generator](generate_nanopore_diagrams.py)
- [Nanopore quality control](../rules/01_quality_control_nanopore.smk)
- [Nanopore assembly and polishing](../rules/02_assembly_nanopore.smk)
- [Flye assembly status script](../scripts/flye_assembly_status.py)
- [Bacterial analysis](../rules/11_bacterial_analysis.smk)
