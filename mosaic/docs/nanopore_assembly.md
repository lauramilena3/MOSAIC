# Nanopore bacterial assembly

`assembly_nanopore_only_bacteria` assembles each barcode separately and retains
the Flye assembly and the Medaka-polished assembly. The default sequence is:

```text
QC-passed reads -> Flye -> Medaka round 1 -> final assembly
```

All Nanopore-only modes use the same Medaka rule and final-assembly selector.
They do not request Racon or Pilon, including through report dependencies.
`medaka_rounds` can be set explicitly to retain additional Medaka passes; the
last configured pass supplies the final assembly.

Nanopore–Illumina hybrid workflows retain their existing chain: Flye, two
Medaka rounds, two Racon rounds and Pilon. The Racon rule remains available for
hybrid workflows and explicit comparisons.

## Assembly and optional analyses

`run_bacterial_analysis` defaults to `False`. The bacterial target requests
read QC and polishing outputs, without downloading annotation databases or
running CheckM, GTDB-Tk, Bakta, geNomad, Sourmash or the bacterial notebooks.
Setting it to `True` adds those downstream analyses and reports, including
QUAST. They consistently use the final Medaka assembly:

| Analysis | Nanopore-only input |
| --- | --- |
| geNomad | Medaka-polished FASTA, as before. |
| CheckV and viral clustering, when requested | geNomad-positive sequences derived from the Medaka assembly. |
| CheckM and Bakta | Medaka-polished FASTA instead of Racon round 2. |
| GTDB-Tk and Sourmash | Medaka-polished FASTA instead of Racon round 2. |
| Read coverage and QUAST | Medaka-polished FASTA instead of Racon round 2. |
| Assembly and bacterial reports | Results from the analyses above. |

All these analyses use the same final assembly. Sample identifiers in report tables omit polishing prefixes
so results from different tools join to the same sample.

Sourmash uses the configured, matching GTDB RS226 database and lineage file.
GTDB lineages end at species and do not supply strain taxonomy. Genome
classification uses Sourmash's default 10% query-containment threshold,
reporting the finest supported rank up to species and falling back to higher
ranks when appropriate. Reference-genome matches in the gather table are not
strain identifications. Rows marked `below_threshold` or `nomatch` are not
treated as accepted taxonomy in the bacterial summary.

The `nanopore_bacteria` wrapper mode uses the bacterial preset, which enables
`medaka_bacteria=True`. For a direct Snakemake invocation, supply that setting
explicitly:

```bash
snakemake --use-conda -p assembly_nanopore_only_bacteria \
  --config input_dir=/path/to/project/00_RAW_DATA \
    metagenome=False microbial=True medaka_bacteria=True genome_size=5000000 \
  -j 32 -k --rerun-incomplete -n
```

Remove `-n` to execute. Add `run_bacterial_analysis=True` under `--config` to
include the downstream bacterial analyses. Alternatively, from `mosaic/`:

```bash
python mosaic.py run nanopore_bacteria \
  --raw /path/to/project/00_RAW_DATA \
  --config genome_size=5000000 \
  -j 32 -k -p -n
```

The 5 Mb estimate is suitable as a starting point for a Salmonella chromosome;
set `genome_size` for the organism being assembled. Flye uses `--nano-hq`.
Review the configured read filters and contaminant references before execution,
particularly when plasmid recovery is important.

Porechop removes adapters before NanoFilt quality and length filtering.
`nanopore_headcrop` and `nanopore_tailcrop` both default to `0`, preserving
sequence beyond the adapter trimming. Set them explicitly to apply additional
fixed trimming to the start or end of each read when supported by the QC results.

## Samples that do not assemble

Nanopore-only bacterial runs (`microbial=True`, Flye) record an outcome for every
sample before choosing the inputs for downstream analysis. This applies to all
projects using this mode. Set `skip_failed_assemblies=False` to restore strict
assembly failure; other assemblers and hybrid workflows retain their existing
failure behavior.

- `SUCCESS`: Flye completed and produced a non-empty assembly. The existing
  renaming, Medaka, annotation, mapping and report rules process that sample.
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

The Flye environment pins Python 3.11.13. The status script loads Snakemake
inside that environment; Snakemake 7.18.2 requires `distutils`, which was removed
from the Python standard library in 3.12. Changing the environment file makes Snakemake
create a new Conda environment on the next run; existing assemblies remain
available.

Ordinary reruns reuse recorded outcomes. To retry one unsuccessful sample with
the same settings, force its status output, for example:

```bash
snakemake --use-conda -p assembly_nanopore_only_bacteria \
  --forcerun /path/to/project/03_CONTIGS/STATUS/Sample01.tot.json \
  --config input_dir=/path/to/project/00_RAW_DATA microbial=True \
    metagenome=False medaka_bacteria=True genome_size=5000000 \
  -j 32 -k --rerun-incomplete
```

Changing reads or Flye parameters triggers a new attempt through Snakemake's
normal rerun checks. Enabling status tracking on an older run also requires
Flye jobs to create the new status outputs; existing polished FASTAs alone do
not establish which outcome belongs to the current settings.

## Medaka options

| Setting | Default | Behavior |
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

## Saved polishing results

```text
03_CONTIGS/{sample}_contigs_flye.tot.fasta
03_CONTIGS/medaka_polished_{sample}_contigs_flye.tot.fasta
03_CONTIGS/POLISHING/{sample}_tot/medaka_round_1.fasta
03_CONTIGS/POLISHING/{sample}_tot/medaka_round_1.log
```

There is one Medaka FASTA and log per configured round. Flye-derived identifiers
follow `{sample}_contig00001_len_4683326`. The original Flye contig number remains
the same across polishing stages; the length suffix is updated when polishing
changes the length. Stage names remain in the filenames. The main assembly
FASTAs use `rename_flye_contigs` and neighboring `.ids.tsv` provenance tables.
Saved Medaka FASTAs have one sequence line per
record. Temporary alignment, index and inference files are removed on success
and failure. Each pass indexes its own draft, so an index from the preceding
assembly cannot be reused accidentally.

## Updating an existing run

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

## Comparing polishing rounds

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

Medaka model selection and threading guidance:
[Medaka documentation](https://github.com/nanoporetech/medaka#models).
