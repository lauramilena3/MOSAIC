"""Run Flye, tolerating only its recognised no-assembly outcomes."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess


NO_ASSEMBLY = re.compile(
    r"(?:^|\n)[^\n]*ERROR:\s*(No contigs were assembled - pipeline stopped|"
    r"No disjointigs were assembled - please check if the read type and genome size parameters are correct)\s*(?:\n|$)"
)


def fasta_stats(path):
    """Reject missing, empty or malformed successful outputs."""
    count = bases = current_length = 0
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if len(line) == 1 or (count and current_length == 0):
                    raise ValueError("Flye wrote an empty FASTA record")
                count += 1
                current_length = 0
            else:
                if not count:
                    raise ValueError("Flye wrote sequence before the first FASTA header")
                current_length += len(line)
                bases += len(line)
    if not count or not current_length:
        raise ValueError("Flye reported success without a non-empty assembly")
    return count, bases


def run_flye(reads, assembly_dir, status_path, log_path, sample, sampling,
             genome_size, threads, metagenomic=False, executable="flye"):
    assembly_dir = Path(assembly_dir)
    status_path, log_path = Path(status_path), Path(log_path)
    status_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    # A failed retry must not leave a previous SUCCESS status available.
    status_path.unlink(missing_ok=True)
    if assembly_dir.exists():
        shutil.rmtree(assembly_dir)
    command = [str(executable), "--nano-hq", str(reads), "--out-dir", str(assembly_dir),
               "--genome-size", str(genome_size), "--threads", str(threads)]
    if metagenomic:
        command.append("--meta")
    with log_path.open("w") as handle:
        result = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT)
    assembly = assembly_dir / "assembly.fasta"
    if result.returncode == 0:
        count, bases = fasta_stats(assembly)
        status, reason = "SUCCESS", ""
    else:
        text = log_path.read_text(errors="replace")
        # Exit codes for killed processes or missing executables are never accepted.
        match = NO_ASSEMBLY.search(text) if result.returncode == 1 else None
        if not match:
            raise subprocess.CalledProcessError(result.returncode, command)
        status, reason, count, bases = "NO_ASSEMBLY", match.group(1), 0, 0
    assembly_dir.mkdir(parents=True, exist_ok=True)
    record = dict(sample=str(sample), sampling=str(sampling), assembly_status=status,
                  assembly_reason=reason, assembly_exit_code=result.returncode,
                  assembly_contigs=count, assembly_bases=bases,
                  assembly_fasta=str(assembly.resolve()) if status == "SUCCESS" else "",
                  assembly_log=str(log_path.resolve()), genome_size=str(genome_size))
    pending = status_path.with_suffix(".pending")
    pending.write_text(json.dumps(record, indent=2) + "\n")
    os.replace(pending, status_path)
    print("{}: {}{}".format(sample, status, ": " + reason if reason else ""), flush=True)
    return record


if "snakemake" in globals():
    run_flye(snakemake.input.nanopore, snakemake.params.assembly_dir,
             snakemake.output.status, snakemake.log[0], snakemake.wildcards.sample,
             snakemake.wildcards.sampling, snakemake.params.genome_size,
             snakemake.threads, snakemake.params.metagenomic)
