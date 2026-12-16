#ruleorder: asemblyCanuPOOLED > asemblyCanu
ruleorder: hybridAsemblySpades > shortReadAsemblySpadesPE
#ruleorder: errorCorrectPE > errorCorrectSE
# ruleorder: assemblyStatsHYBRID > assemblyStatsILLUMINA
#ruleorder: mergeAssembliesHYBRID > mergeAssembliesSHORT


if POOLED==True:
	#ruleorder: symlinkPooled>subsampleReadsNanopore
	#ruleorder: symlinkPooled>remove_adapters_quality_nanopore
	ruleorder: hybridAsemblySpadesPooled>hybridAsemblySpades>shortReadAsemblySpadesPE
	rule hybridAsemblySpadesPooled:
		benchmark:
			dirs_dict["BENCHMARKS"] + "/hybridAsemblySpadesPooled/sample={sample}__sampling={sampling}.tsv"
		input:
			forward_paired=(dirs_dict["CLEAN_DATA_DIR"] + "/{sample}_forward_paired_norm.{sampling}.fastq.gz"),
			reverse_paired=(dirs_dict["CLEAN_DATA_DIR"] + "/{sample}_reverse_paired_norm.{sampling}.fastq.gz"),
			unpaired=dirs_dict["CLEAN_DATA_DIR"] + "/{sample}_unpaired_norm.{sampling}.fastq.gz",
			nanopore=dirs_dict["CLEAN_DATA_DIR"] + "/"+ NANOPORE_SAMPLES +"_nanopore_clean.{sampling}.fastq.gz"
		output:
			scaffolds=temp(dirs_dict["ASSEMBLY_DIR"] + "/{sample}_spades_filtered_scaffolds.{sampling}.unrenamed.fasta"),
			filtered_list=(dirs_dict["ASSEMBLY_DIR"] + "/{sample}_spades_{sampling}/filtered_list.txt")
		params:
			raw_scaffolds=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_spades_{sampling}/scaffolds.fasta",
			assembly_dir=directory(dirs_dict["ASSEMBLY_DIR"] + "/{sample}_spades_{sampling}"),
			metagenomic_flag=METAGENOME_FLAG,
			mem_gb=HYBRID_MEM_GB,
		message:
			"Assembling hybrid reads with metaSpades"
		conda:
			dirs_dict["ENVS_DIR"] + "/env3.yaml"
		threads: 16
		resources:
			mem_mb=HYBRID_MEM_MB
		shell:
			"""
			spades.py  --pe1-1 {input.forward_paired} --pe1-2 {input.reverse_paired}  --pe1-s {input.unpaired} -o {params.assembly_dir} \
			{params.metagenomic_flag}  -t {threads} --nanopore {input.nanopore} --memory {params.mem_gb}
			grep "^>" {params.raw_scaffolds} | sed s"/_/ /"g | awk '{{ if ($4 >= {config[min_len]} && $6 >= {config[min_cov]}) print $0 }}' \
			| sort -k 4 -n | sed s"/ /_/"g | sed 's/>//' > {output.filtered_list}
			seqtk subseq {params.raw_scaffolds} {output.filtered_list} > {output.scaffolds}
			"""

rule hybridAsemblySpades:
	input:
		forward_paired=(dirs_dict["CLEAN_DATA_DIR"] + "/{sample}_forward_paired_norm.{sampling}.fastq.gz"),
		reverse_paired=(dirs_dict["CLEAN_DATA_DIR"] + "/{sample}_reverse_paired_norm.{sampling}.fastq.gz"),
		unpaired=dirs_dict["CLEAN_DATA_DIR"] + "/{sample}_unpaired_norm.{sampling}.fastq.gz",
		nanopore=dirs_dict["CLEAN_DATA_DIR"] + "/{sample}_nanopore_clean.{sampling}.fastq.gz"
	output:
		scaffolds=temp(dirs_dict["ASSEMBLY_DIR"] + "/{sample}_spades_filtered_scaffolds.{sampling}.unrenamed.fasta"),
		filtered_list=(dirs_dict["ASSEMBLY_DIR"] + "/{sample}_spades_{sampling}/filtered_list.txt")
	params:
		raw_scaffolds=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_spades_{sampling}/scaffolds.fasta",
		assembly_dir=directory(dirs_dict["ASSEMBLY_DIR"] + "/{sample}_spades_{sampling}"),
		metagenomic_flag=METAGENOME_FLAG,
		mem_gb=HYBRID_MEM_GB,
	message:
		"Assembling hybrid reads with metaSpades"
	conda:
		dirs_dict["ENVS_DIR"] + "/env3.yaml"
	benchmark:
		dirs_dict["BENCHMARKS"] + "/hybridAsemblySpades/sample={sample}__sampling={sampling}.tsv"
	threads: 16
	resources:
		mem_mb=HYBRID_MEM_MB
	shell:
		"""
		spades.py  --pe1-1 {input.forward_paired} --pe1-2 {input.reverse_paired}  --pe1-s {input.unpaired} -o {params.assembly_dir} \
		{params.metagenomic_flag}  -t {threads} --nanopore {input.nanopore} --memory {params.mem_gb}
		grep "^>" {params.raw_scaffolds} | sed s"/_/ /"g | awk '{{ if ($4 >= {config[min_len]} && $6 >= {config[min_cov]}) print $0 }}' \
		| sort -k 4 -n | sed s"/ /_/"g | sed 's/>//' > {output.filtered_list}
		seqtk subseq {params.raw_scaffolds} {output.filtered_list} > {output.scaffolds}
		sed "s/>/>{wildcards.sample}_/g" -i {output.scaffolds}
		"""

rule asemblyCanu:
	input:
		nanopore=dirs_dict["CLEAN_DATA_DIR"] + "/{sample}_nanopore_clean.{sampling}.fastq.gz",
		#canu_dir=config['canu_dir'],
	output:
		assembly_dir=directory(dirs_dict["ASSEMBLY_DIR"] + "/canu_{sample}_{sampling}"),
		scaffolds_final=temp(dirs_dict["ASSEMBLY_DIR"] + "/{sample}_contigs_canu.{sampling}.unrenamed.fasta"),
	message:
		"Assembling Nanopore reads with Canu"
	params:
		scaffolds=dirs_dict["ASSEMBLY_DIR"] + "/canu_{sample}_{sampling}/{sample}.contigs.fasta",
	conda:
		dirs_dict["ENVS_DIR"] + "/env1_longread.yaml"
	benchmark:
		dirs_dict["BENCHMARKS"] + "/asemblyCanu/sample={sample}__sampling={sampling}.tsv"
	threads: 4
	shell:
		"""
		# ./{config[canu_dir]}/canu genomeSize=100k minReadLength=1000 -p \
		# contigFilter="{config[min_cov]} {config[min_len]} 1.0 1.0 2" \
		# corOutCoverage=all corMhapSensitivity=high correctedErrorRate=0.105 corMinCoverage=0 \
		# corMaxEvidenceCoverageLocal=10 corMaxEvidenceCoverageGlobal=10 \
		# redMemory=32 oeaMemory=32 batMemory=200 -nanopore {input.nanopore} \
		# -d {output.assembly_dir} -p {wildcards.sample} useGrid=false maxThreads={threads}

		canu genomeSize=5m minReadLength=1000 -fast\
		contigFilter="{config[min_cov]} {config[min_len]} 1.0 1.0 2" \
		corOutCoverage=10000 corMhapSensitivity=high corMinCoverage=0 \
		redMemory=32 oeaMemory=32 batMemory=200 -nanopore {input.nanopore} \
		-d {output.assembly_dir} -p {wildcards.sample} useGrid=false maxThreads={threads}
		cp {params.scaffolds} {output.scaffolds_final}
		sed -i s"/ /_/"g {output.scaffolds_final}
		"""

ruleorder: rename_flye_contigs > rename_assembled_contigs

rule rename_flye_contigs:
	input:
		fasta=RESULTS_DIR + "/{assembly_path}.unrenamed.fasta",
	output:
		fasta=RESULTS_DIR + "/{assembly_path}.fasta",
		ids=RESULTS_DIR + "/{assembly_path}.ids.tsv",
	message:
		"Preserving Flye contig numbers and recording current sequence lengths"
	benchmark:
		dirs_dict["BENCHMARKS"] + "/rename_flye_contigs/assembly_path={assembly_path}.tsv"
	threads: 1
	wildcard_constraints:
		assembly_path=r"03_CONTIGS/(?:[^/]+_contigs_flye\.(?:tot|sub)|racon_[^/]+_contigs_[12]_flye\.(?:tot|sub)|[^/]+_flye_corrected_scaffolds_pilon\.(?:tot|sub))"
	run:
		import csv
		import re
		from Bio import SeqIO

		stem, sampling=os.path.basename(wildcards.assembly_path).rsplit(".", 1)
		if stem.endswith("_flye_corrected_scaffolds_pilon"):
			sample=stem.removesuffix("_flye_corrected_scaffolds_pilon")
		elif re.match(r"^racon_(.+)_contigs_[12]_flye$", stem):
			sample=re.match(r"^racon_(.+)_contigs_[12]_flye$", stem).group(1)
		else:
			sample=stem.removesuffix("_contigs_flye")
			sample=re.sub(r"^(?:medaka_polished|polypolish|pilon_[1-4]_polished)_", "", sample)
		prefix=sample + ("_sub" if sampling == "sub" else "")
		pattern=re.compile(re.escape(sample) + r"(?:_sub)?(?:_contig_?|_(?:(?:medaka_polished|racon[12]|pilon|polypolish|pilon_[1-4]_polished)_)?flye_)([0-9]+)(?:_len_[0-9]+)?(?:_pilon)*$")
		width=5
		with open(input.fasta) as source:
			for line in source:
				if line.startswith(">"):
					match=pattern.search(line[1:].split()[0])
					if match:
						width=max(width, len(match.group(1)))
		with open(input.fasta) as source, open(output.fasta, "w") as fasta, open(output.ids, "w") as handle:
			writer=csv.writer(handle, delimiter="\t", lineterminator="\n")
			writer.writerow(["contig_id", "sample", "assembler", "original_id", "length_bp", "original_description"])
			for record in SeqIO.parse(source, "fasta"):
				original_id, description=record.id, record.description
				match=pattern.search(original_id)
				if not match:
					raise ValueError("Cannot recover the Flye contig number from " + original_id)
				contig_id=f"{prefix}_contig{int(match.group(1)):0{width}d}_len_{len(record.seq)}"
				writer.writerow([contig_id, sample, "flye", original_id, len(record.seq), description])
				record.id=record.name=contig_id
				record.description=""
				SeqIO.write(record, fasta, "fasta-2line")

if SKIP_FAILED_ASSEMBLIES:
	rule assemble_nanopore_with_status:
		input:
			nanopore=dirs_dict["CLEAN_DATA_DIR"] + "/{sample}_nanopore_clean.{sampling}.fastq.gz",
		output:
			status=dirs_dict["ASSEMBLY_DIR"] + "/STATUS/{sample}.{sampling}.json",
			assembly_dir=directory(dirs_dict["ASSEMBLY_DIR"] + "/flye_{sample}_{sampling}"),
		params:
			assembly_dir=dirs_dict["ASSEMBLY_DIR"] + "/flye_{sample}_{sampling}",
			genome_size=config["genome_size"],
			metagenomic=bool(METAGENOME_FLAG),
		log:
			dirs_dict["ASSEMBLY_DIR"] + "/LOGS/{sample}_flye.{sampling}.log",
		conda:
			dirs_dict["ENVS_DIR"] + "/env1_longread.yaml"
		benchmark:
			dirs_dict["BENCHMARKS"] + "/asemblyFlye/sample={sample}__sampling={sampling}.tsv"
		threads: 32
		message:
			"Assembling Nanopore reads with Flye and recording the assembly outcome"
		script:
			"../scripts/flye_assembly_status.py"

	checkpoint nanopore_assembly_catalogue:
		input:
			statuses=expand(dirs_dict["ASSEMBLY_DIR"] + "/STATUS/{sample}.{{sampling}}.json", sample=NANOPORE_SAMPLES),
		output:
			status=dirs_dict["ASSEMBLY_DIR"] + "/assembly_status.{sampling}.tsv",
		message:
			"Recording successful and failed assemblies before downstream analysis"
		run:
			fields=["sample", "sampling", "assembly_status", "assembly_reason", "assembly_exit_code",
				"assembly_contigs", "assembly_bases", "assembly_fasta", "assembly_log", "genome_size"]
			with open(output.status, "w") as handle:
				writer=csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
				writer.writeheader()
				for sample, path in zip(NANOPORE_SAMPLES, input.statuses):
					with open(path) as source:
						record=json.load(source)
					if record["sample"] != sample or record["sampling"] != wildcards.sampling or record["assembly_status"] not in ["SUCCESS", "NO_ASSEMBLY"]:
						raise ValueError("Invalid assembly status: " + path)
					writer.writerow(record)

rule asemblyFlye:
	input:
		nanopore=dirs_dict["CLEAN_DATA_DIR"] + "/{sample}_nanopore_clean.{sampling}.fastq.gz",
		status=lambda wc: [dirs_dict["ASSEMBLY_DIR"] + "/STATUS/" + wc.sample + "." + wc.sampling + ".json"] if SKIP_FAILED_ASSEMBLIES else [],
		assembly_dir=lambda wc: [dirs_dict["ASSEMBLY_DIR"] + "/flye_" + wc.sample + "_" + wc.sampling] if SKIP_FAILED_ASSEMBLIES else [],
	output:
		scaffolds=[] if SKIP_FAILED_ASSEMBLIES else dirs_dict["ASSEMBLY_DIR"] + "/flye_{sample}_{sampling}/assembly.fasta",
		scaffolds_final=temp(dirs_dict["ASSEMBLY_DIR"] + "/{sample}_contigs_flye.{sampling}.unrenamed.fasta")
	message:
		"Preparing successful Flye assembly for renaming" if SKIP_FAILED_ASSEMBLIES else "Assembling Nanopore reads with Flye"
	params:
		assembly_dir=dirs_dict["ASSEMBLY_DIR"] + "/flye_{sample}_{sampling}",
		genome_size=config["genome_size"],
		metagenomic_flag=METAGENOME_FLAG,
		assemble=not SKIP_FAILED_ASSEMBLIES,
		raw_assembly=dirs_dict["ASSEMBLY_DIR"] + "/flye_{sample}_{sampling}/assembly.fasta",
	conda:
		dirs_dict["ENVS_DIR"] + "/env1_longread.yaml"
	benchmark:
		dirs_dict["BENCHMARKS"] + ("/materializeFlye/" if SKIP_FAILED_ASSEMBLIES else "/asemblyFlye/") + "sample={sample}__sampling={sampling}.tsv"
	threads: 1 if SKIP_FAILED_ASSEMBLIES else 32
	shell:
		"""
		if [ "{params.assemble}" = "True" ]; then
			rm -rf {params.assembly_dir:q}
			flye --nano-hq {input.nanopore:q} --out-dir {params.assembly_dir:q} --genome-size {params.genome_size:q} --threads {threads} {params.metagenomic_flag}
		else
			python - {input.status:q} <<-'PYTHON'
		import json
		import sys
		with open(sys.argv[1]) as handle:
		    record = json.load(handle)
		if record["assembly_status"] != "SUCCESS":
		    raise ValueError("No assembly is available for " + record["sample"] + ": " + record["assembly_reason"])
		PYTHON
		fi
		cp {params.raw_assembly:q} {output.scaffolds_final:q}
		sed "s/>/>{wildcards.sample}_/g" -i {output.scaffolds_final}
		"""

rule errorCorrectMedaka:
	input:
		scaffolds=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_contigs_"+ LONG_ASSEMBLER + ".{sampling}.fasta",
		nanopore=dirs_dict["CLEAN_DATA_DIR"] + "/{sample}_nanopore_clean.{sampling}.fastq.gz",
	output:
		corrected_medaka=temp(dirs_dict["ASSEMBLY_DIR"] + "/medaka_polished_{sample}_contigs_"+ LONG_ASSEMBLER + ".{sampling}.unrenamed.fasta"),
		rounds=expand(dirs_dict["ASSEMBLY_DIR"] + "/POLISHING/{{sample}}_{{sampling}}/medaka_round_{round}.fasta", round=range(1, MEDAKA_ROUNDS + 1)),
	params:
		medaka_model=str(config.get("medaka_model", "auto")),
		bacteria=config_bool("medaka_bacteria", False),
		rounds=MEDAKA_ROUNDS,
		polishing_dir=dirs_dict["ASSEMBLY_DIR"] + "/POLISHING/{sample}_{sampling}",
		preserve_flye_names=LONG_ASSEMBLER == "flye",
	message:
		"Correcting nanopore assembly with {params.rounds} rounds of Medaka"
	conda:
		dirs_dict["ENVS_DIR"] + "/vir.yaml"
	benchmark:
		dirs_dict["BENCHMARKS"] + "/errorCorrectMedaka/sample={sample}__sampling={sampling}.tsv"
	log:
		rounds=expand(dirs_dict["ASSEMBLY_DIR"] + "/POLISHING/{{sample}}_{{sampling}}/medaka_round_{round}.log", round=range(1, MEDAKA_ROUNDS + 1)),
	threads: int(config.get("medaka_threads", 8))
	shell:
		"""
		mkdir -p {params.polishing_dir:q}
		medaka_work_dir=$(mktemp -d {params.polishing_dir:q}/.medaka_work.XXXXXX)
		trap 'rm -rf -- "$medaka_work_dir"' EXIT
		cp {input.scaffolds:q} "$medaka_work_dir/draft_0.fasta"
		medaka_draft="$medaka_work_dir/draft_0.fasta"
		medaka_options=()
		if [ "{params.bacteria}" = "True" ]; then
			medaka_options=(--bacteria)
		elif [ {params.medaka_model:q} != "auto" ]; then
			medaka_options=(-m {params.medaka_model:q})
		fi
		for medaka_round in $(seq 1 {params.rounds}); do
			medaka_consensus -i {input.nanopore:q} -d "$medaka_draft" \\
				-o "$medaka_work_dir/round_$medaka_round" -t {threads} "${{medaka_options[@]}}" -f \\
				> {params.polishing_dir:q}/medaka_round_$medaka_round.log 2>&1
			python - "$medaka_work_dir/round_$medaka_round/consensus.fasta" \\
				{params.polishing_dir:q}/medaka_round_$medaka_round.fasta {wildcards.sample:q} <<-'PYTHON'
		import re
		import sys
		source_path, output_path, sample = sys.argv[1:]
		pattern = re.compile(re.escape(sample) + r"(_sub)?_contig([0-9]+)_len_[0-9]+$")
		def write_record(handle, name, parts):
		    if name is None:
		        return
		    sequence = "".join(parts)
		    match = pattern.fullmatch(name)
		    if match:
		        name = sample + (match.group(1) or "") + "_contig" + match.group(2) + "_len_" + str(len(sequence))
		    handle.write(">" + name + "\\n" + sequence + "\\n")
		with open(source_path) as source, open(output_path, "w") as destination:
		    name, parts = None, []
		    for line in source:
		        if line.startswith(">"):
		            write_record(destination, name, parts)
		            name, parts = line[1:].split()[0], []
		        else:
		            parts.append(line.strip())
		    write_record(destination, name, parts)
		PYTHON
			cp {params.polishing_dir:q}/medaka_round_$medaka_round.fasta "$medaka_work_dir/draft_$medaka_round.fasta"
			medaka_draft="$medaka_work_dir/draft_$medaka_round.fasta"
		done
		cp "$medaka_draft" {output.corrected_medaka:q}
		if [ "{params.preserve_flye_names}" != "True" ]; then
			sed "s/>/>medaka_/g" -i {output.corrected_medaka:q}
		fi
		"""
		
rule errorCorrectRacon_2rounds:
	input:
		nanopore=dirs_dict["CLEAN_DATA_DIR"] + "/{sample}_nanopore_clean.{sampling}.fastq.gz",
		corrected_medaka=dirs_dict["ASSEMBLY_DIR"] + "/medaka_polished_{sample}_contigs_"+ LONG_ASSEMBLER + ".{sampling}.fasta",
	output:
		overlap1=dirs_dict["ASSEMBLY_DIR"] + "/minimap2_{sample}_contigs_1_"+ LONG_ASSEMBLER + ".{sampling}.paf",
		corrected1=temp(dirs_dict["ASSEMBLY_DIR"] + "/racon_{sample}_contigs_1_"+ LONG_ASSEMBLER + ".{sampling}.unrenamed.fasta"),
		overlap2=dirs_dict["ASSEMBLY_DIR"] + "/minimap2_{sample}_contigs_2_"+ LONG_ASSEMBLER + ".{sampling}.paf",
		corrected2=temp(dirs_dict["ASSEMBLY_DIR"] + "/racon_{sample}_contigs_2_"+ LONG_ASSEMBLER + ".{sampling}.unrenamed.fasta"),
	params:
		preserve_flye_names=LONG_ASSEMBLER == "flye",
	message:
		"Correcting nanopore assembly with long reads using two rounds of Racon"
	conda:
		dirs_dict["ENVS_DIR"] + "/env1_longread.yaml"
	benchmark:
		dirs_dict["BENCHMARKS"] + "/errorCorrectRacon_2rounds/sample={sample}__sampling={sampling}.tsv"
	log:
		round1=dirs_dict["ASSEMBLY_DIR"] + "/POLISHING/{sample}_{sampling}/racon_round_1.log",
		round2=dirs_dict["ASSEMBLY_DIR"] + "/POLISHING/{sample}_{sampling}/racon_round_2.log",
	threads: 8
	shell:
		"""
		#Racon round 1
		minimap2 -t {threads} {input.corrected_medaka} {input.nanopore} > {output.overlap1} 2> {log.round1:q}
		racon -m 8 -x -6 -g -8 -w 500 -t {threads}  {input.nanopore} {output.overlap1} {input.corrected_medaka} > {output.corrected1} 2>> {log.round1:q}
		if [ "{params.preserve_flye_names}" != "True" ]; then
			sed "s/>/>racon_1_/g" -i {output.corrected1}
		fi

		#Racon round 2
		minimap2 -t {threads} {output.corrected1} {input.nanopore} > {output.overlap2} 2> {log.round2:q}
		racon -m 8 -x -6 -g -8 -w 500 -t {threads}  {input.nanopore} {output.overlap2} {output.corrected1} > {output.corrected2} 2>> {log.round2:q}
		if [ "{params.preserve_flye_names}" != "True" ]; then
			sed "s/>/>racon_2_/g" -i {output.corrected2}
		fi
		"""


rule errorCorrectPilonPE:
	input:
		forward_paired=(dirs_dict["CLEAN_DATA_DIR"] + "/{sample}_forward_paired_clean.{sampling}.fastq.gz"),
		reverse_paired=(dirs_dict["CLEAN_DATA_DIR"] + "/{sample}_reverse_paired_clean.{sampling}.fastq.gz"),
		unpaired=dirs_dict["CLEAN_DATA_DIR"] + "/{sample}_unpaired_clean.{sampling}.fastq.gz",
		corrected2_racon=dirs_dict["ASSEMBLY_DIR"] + "/racon_{sample}_contigs_2_"+ LONG_ASSEMBLER + ".{sampling}.fasta",
	output:
		bowtie_index=temp(expand(dirs_dict["ASSEMBLY_DIR"] + "/{{sample}}_bowtieDB_{round}_{{sampling}}.{part}.bt2", round=[1, 2, 3, 4], part=["1", "2", "3", "4", "rev.1", "rev.2"])),
		#round1
		sam_paired1=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_1.{sampling}.sam",
		bam_paired1=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_1.{sampling}.bam",
		sorted_bam_paired1=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_sorted_1.{sampling}.bam",
		sorted_bam_paired_ix1=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_sorted_1.{sampling}.bam.bai",
		sam_unpaired1=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_1.{sampling}.sam",
		bam_unpaired1=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_1.{sampling}.bam",
		sorted_bam_unpaired1=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_sorted_1.{sampling}.bam",
		sorted_bam_unpaired_ix1=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_sorted_1.{sampling}.bam.bai",
		scaffolds_pilon1=(dirs_dict["ASSEMBLY_DIR"] + "/{sample}_pilon_1_{sampling}/pilon.fasta"),
		scaffolds_pilon1_final=temp(dirs_dict["ASSEMBLY_DIR"] + "/pilon_1_polished_{sample}_contigs_"+ LONG_ASSEMBLER + ".{sampling}.unrenamed.fasta"),
		#round2
		sam_paired2=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_2.{sampling}.sam",
		bam_paired2=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_2.{sampling}.bam",
		sorted_bam_paired2=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_sorted_2.{sampling}.bam",
		sorted_bam_paired_ix2=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_sorted_2.{sampling}.bam.bai",
		sam_unpaired2=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_2.{sampling}.sam",
		bam_unpaired2=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_2.{sampling}.bam",
		sorted_bam_unpaired2=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_sorted_2.{sampling}.bam",
		sorted_bam_unpaired_ix2=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_sorted_2.{sampling}.bam.bai",
		scaffolds_pilon2=(dirs_dict["ASSEMBLY_DIR"] + "/{sample}_pilon_2_{sampling}/pilon.fasta"),
		scaffolds_pilon2_final=temp(dirs_dict["ASSEMBLY_DIR"] + "/pilon_2_polished_{sample}_contigs_"+ LONG_ASSEMBLER + ".{sampling}.unrenamed.fasta"),
		#round3
		sam_paired3=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_3.{sampling}.sam",
		bam_paired3=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_3.{sampling}.bam",
		sorted_bam_paired3=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_sorted_3.{sampling}.bam",
		sorted_bam_paired_ix3=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_sorted_3.{sampling}.bam.bai",
		sam_unpaired3=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_3.{sampling}.sam",
		bam_unpaired3=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_3.{sampling}.bam",
		sorted_bam_unpaired3=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_sorted_3.{sampling}.bam",
		sorted_bam_unpaired_ix3=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_sorted_3.{sampling}.bam.bai",
		scaffolds_pilon3=(dirs_dict["ASSEMBLY_DIR"] + "/{sample}_pilon_3_{sampling}/pilon.fasta"),
		scaffolds_pilon3_final=temp(dirs_dict["ASSEMBLY_DIR"] + "/pilon_3_polished_{sample}_contigs_"+ LONG_ASSEMBLER + ".{sampling}.unrenamed.fasta"),
		#round4
		sam_paired4=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_4.{sampling}.sam",
		bam_paired4=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_4.{sampling}.bam",
		sorted_bam_paired4=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_sorted_4.{sampling}.bam",
		sorted_bam_paired_ix4=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_paired_sorted_4.{sampling}.bam.bai",
		sam_unpaired4=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_4.{sampling}.sam",
		bam_unpaired4=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_4.{sampling}.bam",
		sorted_bam_unpaired4=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_sorted_4.{sampling}.bam",
		sorted_bam_unpaired_ix4=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_unpaired_sorted_4.{sampling}.bam.bai",
		scaffolds_pilon4=(dirs_dict["ASSEMBLY_DIR"] + "/{sample}_pilon_4_{sampling}/pilon.fasta"),
		scaffolds_pilon4_final=temp(dirs_dict["ASSEMBLY_DIR"] + "/pilon_4_polished_{sample}_contigs_"+ LONG_ASSEMBLER + ".{sampling}.unrenamed.fasta"),
		#final
		scaffolds=temp(dirs_dict["ASSEMBLY_DIR"] + "/{sample}_"+ LONG_ASSEMBLER + "_corrected_scaffolds_pilon.{sampling}.unrenamed.fasta"),
	params:
		max_insert_bp=MAPPING_MAX_INSERT_BP,
		#round1
		pilon_dir1=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_pilon_1_{sampling}",
		db_name1=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_bowtieDB_1_{sampling}",
		#round2
		pilon_dir2=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_pilon_2_{sampling}",
		db_name2=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_bowtieDB_2_{sampling}",
		#round3
		pilon_dir3=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_pilon_3_{sampling}",
		db_name3=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_bowtieDB_3_{sampling}",
		#round4
		pilon_dir4=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_pilon_4_{sampling}",
		db_name4=dirs_dict["ASSEMBLY_DIR"] + "/{sample}_bowtieDB_4_{sampling}",
	message:
		"Correcting nanopore assembly using four rounds of Pilon"
	conda:
		dirs_dict["ENVS_DIR"] + "/env1_mapping.yaml"
	benchmark:
		dirs_dict["BENCHMARKS"] + "/errorCorrectPilonPE/sample={sample}__sampling={sampling}.tsv"
	threads: 8
	resources:
		mem_mb=16384
	shell:
		"""
		## ROUND 1
		# Index 1
		bowtie2-build -f {input.corrected2_racon} {params.db_name1} --threads {threads}
		# paired 1
		bowtie2 -X {params.max_insert_bp} -x {params.db_name1} -1 {input.forward_paired} -2 {input.reverse_paired} -S {output.sam_paired1} --threads {threads}
		samtools view -b -S {output.sam_paired1} > {output.bam_paired1}
		samtools sort {output.bam_paired1} -o {output.sorted_bam_paired1} -@ {threads}
		samtools index {output.sorted_bam_paired1}
		# unpaired 1
		bowtie2 -x {params.db_name1} -U {input.unpaired} -S {output.sam_unpaired1} --threads {threads}
		samtools view -b -S {output.sam_unpaired1} > {output.bam_unpaired1}
		samtools sort {output.bam_unpaired1} -o {output.sorted_bam_unpaired1}
		samtools index {output.sorted_bam_unpaired1}
		# PILON 1
		pilon -Xmx{resources.mem_mb}m --genome {input.corrected2_racon} --frags {output.sorted_bam_paired1} \
		--unpaired {output.sorted_bam_unpaired1} --outdir {params.pilon_dir1}

		## ROUND 2
		# Index 2
		bowtie2-build -f {output.scaffolds_pilon1} {params.db_name2} --threads {threads}
		# paired 2
		bowtie2 -X {params.max_insert_bp} -x {params.db_name2} -1 {input.forward_paired} -2 {input.reverse_paired} -S {output.sam_paired2} --threads {threads}
		samtools view -b -S {output.sam_paired2} > {output.bam_paired2}
		samtools sort {output.bam_paired2} -o {output.sorted_bam_paired2} -@ {threads}
		samtools index {output.sorted_bam_paired2}
		# unpaired 2
		bowtie2 -x {params.db_name2} -U {input.unpaired} -S {output.sam_unpaired2} --threads {threads}
		samtools view -b -S {output.sam_unpaired2} > {output.bam_unpaired2}
		samtools sort {output.bam_unpaired2} -o {output.sorted_bam_unpaired2}
		samtools index {output.sorted_bam_unpaired2}
		# PILON 2
		pilon -Xmx{resources.mem_mb}m --genome {output.scaffolds_pilon1} --frags {output.sorted_bam_paired2} \
		--unpaired {output.sorted_bam_unpaired2} --outdir {params.pilon_dir2}

		## ROUND 3
		# Index 3
		bowtie2-build -f {output.scaffolds_pilon2} {params.db_name3} --threads {threads}
		# paired 3
		bowtie2 -X {params.max_insert_bp} -x {params.db_name3} -1 {input.forward_paired} -2 {input.reverse_paired} -S {output.sam_paired3} --threads {threads}
		samtools view -b -S {output.sam_paired3} > {output.bam_paired3}
		samtools sort {output.bam_paired3} -o {output.sorted_bam_paired3} -@ {threads}
		samtools index {output.sorted_bam_paired3}
		# unpaired 3
		bowtie2 -x {params.db_name3} -U {input.unpaired} -S {output.sam_unpaired3} --threads {threads}
		samtools view -b -S {output.sam_unpaired3} > {output.bam_unpaired3}
		samtools sort {output.bam_unpaired3} -o {output.sorted_bam_unpaired3}
		samtools index {output.sorted_bam_unpaired3}
		# PILON 3
		pilon -Xmx{resources.mem_mb}m --genome {output.scaffolds_pilon2} --frags {output.sorted_bam_paired3} \
		--unpaired {output.sorted_bam_unpaired3} --outdir {params.pilon_dir3}

		## ROUND 4
		# Index 4
		bowtie2-build -f {output.scaffolds_pilon3} {params.db_name4} --threads {threads}
		# paired 4
		bowtie2 -X {params.max_insert_bp} -x {params.db_name4} -1 {input.forward_paired} -2 {input.reverse_paired} -S {output.sam_paired4} --threads {threads}
		samtools view -b -S {output.sam_paired4} > {output.bam_paired4}
		samtools sort {output.bam_paired4} -o {output.sorted_bam_paired4} -@ {threads}
		samtools index {output.sorted_bam_paired4}
		# unpaired 4
		bowtie2 -x {params.db_name4} -U {input.unpaired} -S {output.sam_unpaired4} --threads {threads}
		samtools view -b -S {output.sam_unpaired4} > {output.bam_unpaired4}
		samtools sort {output.bam_unpaired4} -o {output.sorted_bam_unpaired4}
		samtools index {output.sorted_bam_unpaired4}
		# PILON 4
		pilon -Xmx{resources.mem_mb}m --genome {output.scaffolds_pilon3} --frags {output.sorted_bam_paired4} \
		--unpaired {output.sorted_bam_unpaired4} --outdir {params.pilon_dir4}

		# Format scaffold names
		sed "s/>/>{wildcards.sample}_/g" {output.scaffolds_pilon4} > {output.scaffolds}
		cp {output.scaffolds_pilon1} {output.scaffolds_pilon1_final}
		cp {output.scaffolds_pilon2} {output.scaffolds_pilon2_final}
		cp {output.scaffolds_pilon3} {output.scaffolds_pilon3_final}
		cp {output.scaffolds_pilon4} {output.scaffolds_pilon4_final}
		"""

rule mergeAssembliesHYBRID:
	input:
		corrected_scaffolds=expand(dirs_dict["ASSEMBLY_DIR"] + "/{sample_nanopore}_"+ LONG_ASSEMBLER + "_corrected_scaffolds_pilon.{{sampling}}.fasta", sample_nanopore=NANOPORE_SAMPLES),
		hybrid_contigs=expand(dirs_dict["ASSEMBLY_DIR"] + "/{sample}_spades_filtered_scaffolds.{{sampling}}.fasta", sample=SAMPLES),
	output:
		corrected_scaffolds=temp(dirs_dict["ASSEMBLY_DIR"] + "/merged_"+ LONG_ASSEMBLER + "_corrected_scaffolds.{{sampling}}.fasta"),
		merged_assembly=(dirs_dict["VIRAL_DIR"] + "/merged_scaffolds.{sampling}.fasta"),
		merged_assembly_len=dirs_dict["VIRAL_DIR"] + "/merged_scaffolds_lengths.{sampling}.txt",
	message:
		"Merging assembled contigs"
	conda:
		dirs_dict["ENVS_DIR"] + "/env1_mapping.yaml"
	benchmark:
		dirs_dict["BENCHMARKS"] + "/mergeAssembliesHYBRID/sampling={sampling}.tsv"
	threads: 1
	shell:
		"""
		cat {input.corrected_scaffolds} > {output.corrected_scaffolds}
		sed -i "s/=/_/g" {output.corrected_scaffolds}
		cat {input.hybrid_contigs} {output.corrected_scaffolds} > {output.merged_assembly}
		cat {output.merged_assembly} | awk '$0 ~ ">" {{print c; c=0;printf substr($0,2,100) "\t"; }} \
		$0 !~ ">" {{c+=length($0);}} END {{ print c; }}' > {output.merged_assembly_len}
		"""
