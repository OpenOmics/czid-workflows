version 1.0

# switch 0

task RunValidateInput {
    input {
        File input_fastq
        String docker_image_id
    }

    command <<<
        set -euxo pipefail

        filter_count "~{input_fastq}" original "No reads provided"

        export FASTQ_PATH="~{input_fastq}"
        if [[ $FASTQ_PATH == *.gz ]]; then
            pigz -dc "~{input_fastq}" > sample_validated.fastq
        else
            cp "~{input_fastq}" sample_validated.fastq
        fi

        python3 <<CODE
        from Bio import SeqIO
        import json

        try:
            for record in SeqIO.parse("sample_validated.fastq", "fastq"):
                pass
        except ValueError as e:
            exit(json.dumps(dict(wdl_error_message=True, error="InvalidInputFileError", cause=str(e))))
        CODE

        filter_count sample_validated.fastq validated "No reads remaining after input validation"
    >>>

    output {
        File validated_output = "sample_validated.fastq"
        File raw_reads = "original_reads.count"
        File raw_bases = "original_bases.count"
        File validated_reads = "validated_reads.count"
        File validated_bases = "validated_bases.count"
    }

    runtime {
        docker: docker_image_id
    }
}

task RunQualityFilter {
    input {
        File input_fastq
        String docker_image_id
    }

    String fastp_invocation = "fastp"
            + " --html fastp.html"
            + " --disable_adapter_trimming"
            + " -i ${input_fastq}"
            + " --qualified_quality_phred 9"
            + " --length_required 100"
            + " --low_complexity_filter --complexity_threshold 30"
            + " --dont_eval_duplication"
            + " -o sample_quality_filtered.fastq"

    command <<<
        set -euxo pipefail
        ~{fastp_invocation}
        filter_count sample_quality_filtered.fastq quality_filtered "No reads remaining after quality filtering"

        python3 - << 'EOF'
        import textwrap
        with open("fastp.description.md", "w") as outfile:
            print(textwrap.dedent("""
            **fastp read trimming & filtering**

            Processes the reads using [fastp](https://github.com/OpenGene/fastp):

            1. Trim adapters
            2. Quality score filter
            3. Non-called base (N) filter
            4. Length filter
            5. Complexity filter ([custom feature](https://github.com/mlin/fastp/tree/mlin/sdust)
                using the [SDUST algorithm](https://pubmed.ncbi.nlm.nih.gov/16796549/))

            fastp is run on the FASTQ file(s) from input validation:
            ```
            ~{fastp_invocation}
            ```

            fastp documentation can be found [here](https://github.com/OpenGene/fastp)
            """).strip(), file=outfile)
        EOF
    >>>

    output {
        String step_description_md = read_string("fastp.description.md")
        File fastp_output = "sample_quality_filtered.fastq"
        File quality_filtered_reads = "quality_filtered_reads.count"
        File quality_filtered_bases = "quality_filtered_bases.count"
        File fastp_html = "fastp.html"
    }

    runtime {
        docker: docker_image_id
    }
}

task RunHostFilter {
    input {
        File input_fastq
        String library_type
        File minimap_host_db
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        # run minimap2 against host genome
        if [[ "~{library_type}" == "RNA" ]]
        then
            minimap2 -t $(nproc) -ax splice "~{minimap_host_db}" "~{input_fastq}" -o sample.hostfiltered.sam --split-prefix temp_name
        else # assuming DNA
            minimap2 -t $(nproc) -ax map-ont "~{minimap_host_db}" "~{input_fastq}" -o sample.hostfiltered.sam --split-prefix temp_name
        fi
        samtools fastq -n -f 4 sample.hostfiltered.sam > sample.hostfiltered.fastq
        samtools view -S -b sample.hostfiltered.sam > sample.hostfiltered.bam

        filter_count sample.hostfiltered.fastq host_filtered "No reads remaining after host filtering"

        python3 - << 'EOF'
        import textwrap

        with open("host_filter.description.md", "w") as outfile:
            print(textwrap.dedent("""
            Implements the step for running minimap2 host filtering.

            The minimap2 aligner is used for host filtration. Unmapped reads are passed to the subsequent step. Different parameters are required for alignment of RNA vs DNA reads using minimap2. Therefore, based on the initial input validation, the appropriate parameters are selected.

            If the sample is of type RNA, minimap2 uses splice-aware configuration:
            ```
            minimap2 -t {threads} -ax splice {minimap_host_db} {input_fastq} -o sample.hostfiltered.sam --split-prefix temp_name
            ```

            If the sample is of type DNA, minimap2 uses standard map-ont configuration:
            ```
            minimap2 -t {threads} -ax map-ont {minimap_host_db} {input_fastq} -o sample.hostfiltered.sam --split-prefix temp_name
            ```

            Minimap2 documentation can be found [here](https://lh3.github.io/minimap2/minimap2.html).
            """).strip(), file=outfile)
        EOF
    >>>

    output {
        String step_description_md = read_string("host_filter.description.md")
        File host_filter_sam = "sample.hostfiltered.bam"
        File host_filter_fastq = "sample.hostfiltered.fastq"
        File host_filtered_reads = "host_filtered_reads.count"
        File host_filtered_bases = "host_filtered_bases.count"
    }

    runtime {
        docker: docker_image_id
    }
}

task ReadLengthMetrics {
    input {
        File input_fastq
        String docker_image_id
    }

    command <<<
        python3 /usr/local/bin/read_length_metrics.py \
            --fastq-path "~{input_fastq}" \
            --json-output-path read_length_metrics.json

        python3 - << 'EOF'
        import textwrap
        with open("read_length_metrics.description.md", "w") as outfile:
            print(textwrap.dedent("""
            Generates read length summary metrics to describe the total read length distribution
            """).strip(), file=outfile)
        EOF
    >>>

    output {
        String step_description_md = read_string("read_length_metrics.description.md")
        File metrics_json = "read_length_metrics.json"
    }

    runtime {
        docker: docker_image_id
    }
}

task RunHumanFilter {
    input {
        File input_fastq
        String library_type
        File minimap_human_db
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        # run minimap2 against human genome
        if [[ "~{library_type}" == "RNA" ]]
        then
            echo "DEBUG: inside library_type == RNA, running minimap2 -ax splice" >> output.txt
            minimap2 -t $(nproc) -ax splice "~{minimap_human_db}" "~{input_fastq}" -o sample.humanfiltered.sam -t 63 --split-prefix temp_name
        else # assuming DNA
            echo "DEBUG: inside library_type == DNA, running minimap2 -ax map-ont" >> output.txt
            minimap2 -t $(nproc) -ax map-ont "~{minimap_human_db}" "~{input_fastq}" -o sample.humanfiltered.sam -t 63 --split-prefix temp_name
        fi
        # extract the unmapped reads for downstream processing
        echo "about to run samtools fastq" >> output.txt
        samtools fastq -n -f 4 sample.humanfiltered.sam > sample.humanfiltered.fastq
        samtools view -S -b sample.humanfiltered.sam > sample.humanfiltered.bam

        filter_count sample.humanfiltered.fastq human_filtered "No reads remaining after human read filtering"

        python3 - << 'EOF'
        import textwrap
        with open("human_filter.description.md", "w") as outfile:
            print(textwrap.dedent("""
                Implements the step for running minimap2 human filtering, regardless of the selected host.

                The minimap2 aligner is used for human filtration. Unmapped reads are passed to the subsequent step. Different parameters are required for alignment of RNA vs DNA reads using minimap2. Therefore, based on the initial input validation, the appropriate parameters are selected.


                If the sample is of type RNA, minimap2 uses splice-aware configuration:
                ```
                minimap2 -t {threads} -ax splice {minimap_human_db} {input_fastq} -o sample.humanfiltered.sam --split-prefix temp_name
                ```

                If the sample is of type DNA, minimap2 uses standard map-ont configuration:
                ```
                minimap2 -t {threads} -ax map-ont {minimap_human_db} {input_fastq} -o sample.humanfiltered.sam --split-prefix temp_name
                ```

                Minimap2 documentation can be found [here](https://lh3.github.io/minimap2/minimap2.html).
            """).strip(), file=outfile)
        EOF
    >>>

    output {
        String step_description_md = read_string("human_filter.description.md")
        File human_filter_sam = "sample.humanfiltered.bam"
        File human_filter_fastq = "sample.humanfiltered.fastq"
        File human_filtered_reads = "human_filtered_reads.count"
        File human_filtered_bases = "human_filtered_bases.count"
    }

    runtime {
        docker: docker_image_id
    }
}


task RunSubsampling {
    input {
        File input_fastq
        Int subsample_depth
        String docker_image_id
    }

    command <<<
        set -euxo pipefail

        # set seed to 42 for reproducibility
        seqtk sample -s42 "~{input_fastq}" "~{subsample_depth}" > sample.subsampled.fastq

        # We should always have reads after subsampling, but adding for consistency with other steps
        filter_count sample.subsampled.fastq subsampled "No reads remaining after subsampling"

        python3 - << 'EOF'
        import textwrap
        with open("subsampling.description.md", "w") as outfile:
            print(textwrap.dedent("""
            Subsamples to 1 million reads.

            For samples with a high fraction of non-host reads (i.e., stool samples), the FASTA outputs following host and quality filtration steps may contain large numbers of sequences. Alignment to NT and NR databases is a resource-intensive step. To reduce computational time, the reads are sub-sampled to 1 million reads.
            """).strip(), file=outfile)
        EOF
    >>>

    output {
        String step_description_md = read_string("subsampling.description.md")
        File subsampled_fastq = "sample.subsampled.fastq"
        File subsampled_reads = "subsampled_reads.count"
        File subsampled_bases = "subsampled_bases.count"
    }

    runtime {
        docker: docker_image_id
    }
}

task PreAssemblyFasta {
    input {
        File input_fastq
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        seqkit fq2fa ~{input_fastq} -o pre_assembly.fa

        python3 - << 'EOF'
        import textwrap
        with open("pre_assembly.description.md", "w") as outfile:
            print(textwrap.dedent("""
            Converts subsampled FASTQ to FASTA (the necessary intermediate file format ahead of assembly).
            """).strip(), file=outfile)
        EOF
    >>>

    output {
        String step_description_md = read_string("pre_assembly.description.md")
        File fasta = "pre_assembly.fa"
    }

    runtime {
        docker: docker_image_id
    }
}

task RunAssembly {
    input {
        File input_fastq
        String guppy_basecaller_setting
        Int polishing_iterations
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        flye_setting="--nano-raw"
        if [[ "~{guppy_basecaller_setting}" == "super" ]]
        then
            flye_setting="--nano-hq"
        fi

        # run flye to assembly contigs
        flye --threads $(nproc) --meta $flye_setting "~{input_fastq}" --out-dir temp_flye_out --iterations "~{polishing_iterations}" || true

        # ERROR HANDLING - assembly somethings fails (due to low coverage) and is then missing...
        #                  ... the temp_flye_out/assembly.fasta file
        if [ -f temp_flye_out/assembly.fasta ]
        then
            cat temp_flye_out/assembly.fasta > sample.assembled_reads.fasta
        else
            # create empty contig file
            touch sample.assembled_reads.fasta
        fi

        zip -r temp_flye_out.zip temp_flye_out
        mv sample.assembled_reads.fasta contigs.fasta # rename output file for webapp

        python3 - << 'EOF'
        import textwrap
        with open("assembly.description.md", "w") as outfile:
            print(textwrap.dedent("""
            To obtain longer contigs for improved sensitivity during mapping, long reads are de novo assembled using metaFlye.

            metaFlye is the Flye software option optimised for low-coverage samples, and run with one iteration of polishing, as follows:
            ```
            flye --threads $(nproc) --meta $flye_setting {input_fastq} --out-dir temp_flye_out --iterations 1
            ```

            Flye documentation can be found [here](https://github.com/fenderglass/Flye).
            """).strip(), file=outfile)
        EOF
    >>>

    output {
        String step_description_md = read_string("assembly.description.md")
        File assembled_fasta = "contigs.fasta"
        File temp_assembly_dir = "temp_flye_out.zip"
    }

    runtime {
        docker: docker_image_id
        cpu: 32
        memory: "768 GiB"
        time_minutes: 8640
    }
}

task GenerateContigStats {
    input {
        File reads_to_contigs_sam
        File reads_to_contig_tsv
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        python3 <<CODE
        import csv, json
        from idseq_dag.steps.run_assembly import generate_info_from_sam

        with open("~{reads_to_contig_tsv}") as f:
            read2contig = {row[0]: row[1] for row in csv.reader(f, delimiter="\t")}
        with open("~{reads_to_contig_tsv}") as f:
            read2base_count = {row[0]: int(row[2]) for row in csv.reader(f, delimiter="\t")}

        contig_stats, base_counts = generate_info_from_sam("~{reads_to_contigs_sam}", read2contig, read2base_count=read2base_count, use_min_contig_size=False)
        with open("contig_stats.json", 'w') as f:
            json.dump(contig_stats, f)

        with open("contig_base_counts.json", 'w') as f:
            json.dump(base_counts, f)
        CODE
    >>>

    output {
        File contig_stats_json = "contig_stats.json"
        File contig_base_counts = "contig_base_counts.json"
    }

    runtime {
        docker: docker_image_id
    }
}

task RunReadsToContigs {
    input {
        File input_fastq
        File assembled_reads
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        # use minimap2 to align reads back to contigs
        minimap2 -ax map-ont "~{assembled_reads}" "~{input_fastq}" -o sample.reads_to_contigs_all.sam -t 15 --secondary=no
        # filter only primary contigs
        samtools view -h -F 0x900 sample.reads_to_contigs_all.sam > sample.reads_to_contigs_primary.sam

        # filter out contigs with too much clipping
        python3 /usr/local/bin/filter_clipped_alignments.py sample.reads_to_contigs_primary.sam sample.reads_to_contigs.sam -m 20
        grep -v "^@" sample.reads_to_contigs.sam | awk '{ print $1 "\t" $3 "\t" length($10)}'  > reads_to_contigs.tsv
        samtools view -b sample.reads_to_contigs.sam | samtools sort > sample.reads_to_contigs.bam
        samtools index sample.reads_to_contigs.bam sample.reads_to_contigs.bam.bai

        # extract reads that didn't map to contigs as non-contig reads
        samtools fastq -n -f 4 sample.reads_to_contigs.sam > sample.non_contigs.fastq

        # convert non-contigs.fastq file to .fasta file
        seqtk seq -a sample.non_contigs.fastq > sample.non_contigs.fasta

        python3 - << 'EOF'
        import textwrap
        with open("reads_to_contigs.description.md", "w") as outfile:
            print(textwrap.dedent("""
            Aligns reads back to contigs to identify reads associated with each contig.

            During assembly, the metaFlye output loses the information about which contig each individual read belongs to. Therefore, we use minimap2 to map the original reads onto their assembled contigs and samtools to extract non-contig reads.

            Reads are mapped to the contigs as follows:
            ```
            minimap2 -ax map-ont {assembled_reads} {input_fastq} -o sample.reads_to_contigs.sam -t 15 --secondary=no
            ```
            """).strip(), file=outfile)
        EOF
    >>>

    output {
        String step_description_md = read_string("reads_to_contigs.description.md")
        File reads_to_contigs_sam = "sample.reads_to_contigs.sam"
        File reads_to_contigs_bam = "sample.reads_to_contigs.bam"
        File reads_to_contigs_bai = "sample.reads_to_contigs.bam.bai"
        File reads_to_contigs_tsv = "reads_to_contigs.tsv"
        File non_contigs_fastq = "sample.non_contigs.fastq"
        File non_contigs_fasta = "sample.non_contigs.fasta"
    }

    runtime {
        docker: docker_image_id
    }
}

task RemoveUnmappedContigs {
    input {
        File assembled_reads
        File reads_to_contig_tsv
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        python3 <<CODE
        import csv
        from collections import Counter
        from Bio import SeqIO

        with open("~{reads_to_contig_tsv}") as f:
            contigs_with_reads = set(row[1] for row in csv.reader(f, delimiter="\t"))

        contigs = SeqIO.parse("~{assembled_reads}", "fasta")
        SeqIO.write((contig for contig in contigs if contig.id in contigs_with_reads), "mapped_contigs.fasta", "fasta")
        CODE
    >>>

    output {
        File mapped_contigs_fasta = "mapped_contigs.fasta"
    }

    runtime {
        docker: docker_image_id
    }
}

task PrepareNTAlignmentInputs {
    input {
        File non_contig_reads_fa
        File assembled_reads_fa
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        # combine contigs and non-contig reads into a single file
        cat "~{assembled_reads_fa}" "~{non_contig_reads_fa}" > sample.all_sequences_to_align_full.fasta

        # remove duplicates from full .fasta (important when assembly failed)
        seqkit rmdup -s < sample.all_sequences_to_align_full.fasta > sample.all_sequences_to_align.fasta

        python3 - << 'EOF'
        import textwrap
        with open("prepare_nt_alignnment_inputs.description.md", "w") as outfile:
            print(textwrap.dedent("""
            Merges contigs and non-contig reads ahead of NT alignment.

            During the NT alignment step, both contigs and non-contig reads are aligned to the NCBI database. Prior to the alignment, this step merges the contigs and non-contig reads into a single input file.
            """).strip(), file=outfile)
        EOF
    >>>

    output {
        String step_description_md = read_string("prepare_nt_alignnment_inputs.description.md")
        File all_sequences_to_align = "sample.all_sequences_to_align.fasta"
    }

    runtime {
        docker: docker_image_id
    }
}

task RunNTAlignment {
    input {
        File all_sequences_to_align
        String? db_path
        String minimap2_args
        Array[File] local_minimap2_indices = []
        Int minimap2_threads = 7
        String prefix
        # only required for remote alignment
        String minimap2_wdl_version
        String? s3_wd_uri
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        if [[ "~{length(local_minimap2_indices)}" -gt 0 ]]; then
          python3 <<CODE
        import os
        import shlex
        import subprocess
        indices = [path for path in ["~{sep='", "' local_minimap2_indices}"] if path]
        queries = ["~{all_sequences_to_align}"]
        args = shlex.split("~{minimap2_args}")

        indices.sort(key=lambda path: os.path.basename(path))
        names = [os.path.basename(path) for path in indices]
        expected = [f"nt.part_{i:03d}.fa.idx" for i in range(1, len(indices) + 1)]
        if not indices or names != expected:
            raise ValueError("Minimap2 indexes must be consecutive nt.part_NNN.fa.idx files starting at 001")

        intermediates = []
        for part, index in enumerate(indices, start=1):
            intermediate = f"part_{part:03d}.intermediate"
            subprocess.run(
                [
                    "minimap2-scatter", *args,
                    "-t", str(~{minimap2_threads}),
                    "--split-map", intermediate,
                    index, *queries,
                ],
                check=True,
            )
            intermediates.append(intermediate)

        subprocess.run(
            [
                "minimap2-scatter",
                "--split-merge", "-o", "gsnap.paf",
                *queries, ".", *intermediates, *args,
            ],
            check=True,
        )
        CODE
        else
          python3 <<CODE
        import os
        from idseq_utils.batch_run_helpers import run_alignment

        run_alignment(
            input_dir="~{s3_wd_uri}",
            db_path="~{db_path}",
            result_path="gsnap.paf",
            aligner="minimap2",
            aligner_args="~{minimap2_args}",
            aligner_wdl_version="~{minimap2_wdl_version}",
            queries=["~{all_sequences_to_align}"],
        )
        CODE
        fi
        python3 /usr/local/lib/python3.10/dist-packages/idseq_utils/paf2blast6.py gsnap.paf
        mv *frompaf.m8 "gsnap.unsorted.m8" # TODO: rewrite paf2blast6.py to output in this format
        sort -k1,1 -k2,2 -k12,12nr gsnap.unsorted.m8 > "gsnap.m8"
    >>>

    output {
        File nt_paf = "gsnap.paf"
        File nt_m8 = "gsnap.m8"
    }

    runtime {
        docker: docker_image_id
        cpu: 32
        memory: "768 GiB"
        time_minutes: 8640
    }
}

task RunNRAlignment {
    input {
        File assembled_reads_fa
        String? db_path
        String diamond_args
        Array[File] local_diamond_indices = []
        # only required for remote alignment
        String diamond_wdl_version
        String? s3_wd_uri
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        if ! [[ -s "~{assembled_reads_fa}" ]]; then
            touch diamond.m8
            exit 0
        fi

        if [[ "~{length(local_diamond_indices)}" -gt 0 ]]; then
          python3 <<CODE
        import re
        from pathlib import Path

        from idseq_utils.diamond_scatter import blastx_chunk, blastx_join

        indices = [path for path in ["~{sep='", "' local_diamond_indices}"] if path]
        queries = ["~{assembled_reads_fa}"]
        diamond_args = "~{diamond_args}"

        parts = {}
        for index in indices:
            name = Path(index).name
            match = re.fullmatch(r"(\d{6})-(\d+)-(\d+)\.dmnd", name)
            if match is None:
                raise ValueError(f"Unexpected DIAMOND chunk filename: {name}")
            number, sequences, letters = map(int, match.groups())
            if number in parts or sequences <= 0 or letters <= 0:
                raise ValueError(f"Duplicate or invalid DIAMOND chunk: {name}")
            parts[number] = index

        if not parts or set(parts) != set(range(len(parts))):
            raise ValueError("DIAMOND chunks must be consecutively numbered from 000000")

        chunk_dir = "diamond_chunks"
        for number in sorted(parts):
            print(f"Aligning NR chunk {number:06d}", flush=True)
            blastx_chunk(parts[number], chunk_dir, diamond_args, *queries)

        expected = {
            f"ref_{kind}_000000_{number:06d}"
            for number in range(len(parts))
            for kind in ("block", "dict")
        }
        actual = {path.name for path in Path(chunk_dir).iterdir()}
        if actual != expected:
            raise ValueError(
                f"DIAMOND intermediate files differ: "
                f"missing={sorted(expected - actual)}, "
                f"unexpected={sorted(actual - expected)}"
            )

        blastx_join(chunk_dir, "diamond.m8", diamond_args, *queries)
        CODE
        else
          python3 <<CODE
        import os
        from idseq_utils.batch_run_helpers import run_alignment

        run_alignment(
            input_dir="~{s3_wd_uri}",
            db_path="~{db_path}",
            result_path="diamond.m8",
            aligner="diamond",
            aligner_args="~{diamond_args}",
            aligner_wdl_version="~{diamond_wdl_version}",
            queries=["~{assembled_reads_fa}"],
        )
        CODE
        fi
        diamond --version > diamond_version.txt
    >>>

    output {
        File nr_m8 = "diamond.m8"
    }

    runtime {
        docker: docker_image_id
        cpu: 32
        memory: "768 GiB"
        time_minutes: 8640
    }
}

# TODO: (tmorse) fuse me
task FindTopHitsNT {
    input {
        File nt_m8
        File lineage_db
        File accession2taxid_db
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        python3 <<CODE
        from idseq_dag.steps.blast_contigs import get_top_m8_nt

        get_top_m8_nt(
            "~{nt_m8}",
            "~{lineage_db}",
            "~{accession2taxid_db}",
            "gsnap.blast.top.m8",
        )
        CODE

        python3 - << 'EOF'
        import textwrap
        with open("find_top_hits_nt.description.md", "w") as outfile:
            print(textwrap.dedent("""
            Gets the top hit for each read and contig alignment for NT.

            Amongst all equally good hits, the top hit is assigned based on the accession with the most total read count. Otherwise, the hit is assigned randomly.
            """).strip(), file=outfile)
        EOF
    >>>

    output {
        String step_description_md = read_string("find_top_hits_nt.description.md")
        File nt_top_m8 = "gsnap.blast.top.m8"
    }

    runtime {
        docker: docker_image_id
    }
}

# TODO: (tmorse) fuse me
task FindTopHitsNR {
    input {
        File nr_m8
        File lineage_db
        File accession2taxid_db
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        python3 <<CODE
        from idseq_dag.steps.blast_contigs import get_top_m8_nr

        get_top_m8_nr(
            "~{nr_m8}",
            "~{lineage_db}",
            "~{accession2taxid_db}",
            "rapsearch2.blast.top.m8"
        )
        CODE

        python3 - << 'EOF'
        import textwrap
        with open("find_top_hits_nr.description.md", "w") as outfile:
            print(textwrap.dedent("""
            Gets the top hit for each contig alignment for NR

            Amongst all equally good hits, the top hit is assigned based on the accession with the most total read count. Otherwise, the hit is assigned randomly.
            """).strip(), file=outfile)
        EOF
    >>>

    output {
        String step_description_md = read_string("find_top_hits_nr.description.md")
        File nr_top_m8 = "rapsearch2.blast.top.m8"
    }

    runtime {
        docker: docker_image_id
    }
}

# TODO: (tmorse) fuse me
task SummarizeHitsNT {
    input {
        File nt_top_m8
        File read_to_contig_tsv
        File deuterostome_db
        File? taxon_whitelist
        File taxon_blacklist
        Boolean use_deuterostome_filter
        Boolean use_taxon_whitelist
        File lineage_db
        File accession2taxid_db
        Int min_alignment_length
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        python3 <<CODE
        from idseq_dag.util.contig_hitsummary import summarize_hits

        summarize_hits(
            "~{nt_top_m8}",
            "nt",
            "~{read_to_contig_tsv}",
            ~{if use_deuterostome_filter then '"~{deuterostome_db}"' else 'None'},
            ~{if use_taxon_whitelist then '"~{select_first([taxon_whitelist])}"' else 'None'},
            "~{taxon_blacklist}",
            "~{lineage_db}",
            "~{accession2taxid_db}",
            ~{min_alignment_length},
            "m8_reassigned_nt.tab",
            "gsnap.hitsummary2.tab",
        )
        CODE
    >>>

    output {
        File nt_m8_reassigned = "m8_reassigned_nt.tab"
        File nt_hit_summary = "gsnap.hitsummary2.tab"
    }

    runtime {
        docker: docker_image_id
    }
}

# TODO: (tmorse) fuse me
task SummarizeHitsNR {
    input {
        File nr_top_m8
        File read_to_contig_tsv
        File deuterostome_db
        File? taxon_whitelist
        File taxon_blacklist
        Boolean use_deuterostome_filter
        Boolean use_taxon_whitelist
        File lineage_db
        File accession2taxid_db
        Int min_alignment_length
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        python3 <<CODE
        from idseq_dag.util.contig_hitsummary import summarize_hits

        summarize_hits(
            "~{nr_top_m8}",
            "nr",
            "~{read_to_contig_tsv}",
            ~{if use_deuterostome_filter then '"~{deuterostome_db}"' else 'None'},
            ~{if use_taxon_whitelist then '"~{select_first([taxon_whitelist])}"' else 'None'},
            "~{taxon_blacklist}",
            "~{lineage_db}",
            "~{accession2taxid_db}",
            ~{min_alignment_length},
            "m8_reassigned_nr.tab",
            "rapsearch2.hitsummary2.tab",
        )
        CODE
    >>>

    output {
        File nr_m8_reassigned = "m8_reassigned_nr.tab"
        File nr_hit_summary = "rapsearch2.hitsummary2.tab"
    }

    runtime {
        docker: docker_image_id
    }
}

task UnmappedReads {
    input {
        File input_file
        File nt_hit_summary
        File nr_hit_summary
        File reads_to_contigs_tsv
        String docker_image_id
    }
    command <<<
        set -euxo pipefail
        cut -f1 "~{nt_hit_summary}" "~{nr_hit_summary}" | sort | uniq > mapped.txt
        cut -f1,2 "~{reads_to_contigs_tsv}" > all_reads.txt
        python3 << CODE
        with open("mapped.txt", "r") as m:
            mapped_hits = set(m.read().splitlines())

        unmapped_reads = set()
        with open("all_reads.txt", "r") as ar:
            for line in ar:
                read, contig = line.strip().split("\t")
                if read not in mapped_hits and contig not in mapped_hits:
                    unmapped_reads.add(read)

        with open("unmapped_reads.txt", "w") as ur:
            for read in unmapped_reads:
                ur.write(read)
                ur.write("\n")
        CODE
        seqkit grep -f "unmapped_reads.txt" "~{input_file}" > unmapped_reads.fastq

        filter_count unmapped_reads.fastq unmapped
    >>>

    output {
        File unmapped_fq = "unmapped_reads.fastq"
        File unmapped_reads = "unmapped_reads.count"
        File unmapped_bases = "unmapped_bases.count"
    }


    runtime {
        docker: docker_image_id
    }
}

task GenerateAnnotatedFasta {
    input {
        File pre_alignment_fasta
        File nt_m8_reassigned
        File nr_m8_reassigned
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        python3 <<CODE
        from idseq_dag.steps.generate_annotated_fasta import generate_annotated_fasta

        generate_annotated_fasta(
            pre_alignment_fa_path = "~{pre_alignment_fasta}",
            nt_m8_path = "~{nt_m8_reassigned}",
            nr_m8_path = "~{nr_m8_reassigned}",
            annotated_fasta_path = "refined_annotated_merged.fa",
            unidentified_fasta_path = "refined_unidentified.fa",
        )
        CODE
    >>>

    output {
        File assembly_refined_annotated_merged_fa = "refined_annotated_merged.fa"
        File assembly_refined_unidentified_fa = "refined_unidentified.fa"
    }

  runtime {
    docker: docker_image_id
  }
}

task GenerateTaxidFasta {
    input {
        File annotated_merged_fa
        File nt_hit_summary
        File nr_hit_summary
        File lineage_db
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        python3 <<CODE
        from idseq_dag.steps.generate_taxid_fasta import generate_taxid_fasta

        generate_taxid_fasta(
            "~{annotated_merged_fa}",
            "~{nt_hit_summary}",
            "~{nr_hit_summary}",
            "~{lineage_db}",
            "refined_taxid_annot.fasta",
        )
        CODE
    >>>

    output {
        # String step_description_md = read_string("refined_taxid_fasta_out.description.md")
        File refined_taxid_annot_fasta = "refined_taxid_annot.fasta"
        File? output_read_count = "refined_taxid_fasta_out.count"
    }

    runtime {
        docker: docker_image_id
    }
}

task GenerateTaxidLocator {
    input {
        File assembly_refined_taxid_annot_fasta
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        idseq-dag-run-step --workflow-name postprocess \
            --step-module idseq_dag.steps.generate_taxid_locator \
            --step-class PipelineStepGenerateTaxidLocator \
            --step-name refined_taxid_locator_out \
            --input-files '[["~{assembly_refined_taxid_annot_fasta}"]]' \
            --output-files '["assembly/refined_taxid_annot_sorted_nt.fasta", "assembly/refined_taxid_locations_nt.json", "assembly/refined_taxid_annot_sorted_nr.fasta", "assembly/refined_taxid_locations_nr.json", "assembly/refined_taxid_annot_sorted_genus_nt.fasta", "assembly/refined_taxid_locations_genus_nt.json", "assembly/refined_taxid_annot_sorted_genus_nr.fasta", "assembly/refined_taxid_locations_genus_nr.json", "assembly/refined_taxid_annot_sorted_family_nt.fasta", "assembly/refined_taxid_locations_family_nt.json", "assembly/refined_taxid_annot_sorted_family_nr.fasta", "assembly/refined_taxid_locations_family_nr.json", "assembly/refined_taxid_locations_combined.json"]' \
            --output-dir-s3 '' \
            --additional-files '{}' \
            --additional-attributes '{}'
    >>>

    output {
        File assembly_refined_taxid_annot_sorted_nt_fasta = "assembly/refined_taxid_annot_sorted_nt.fasta"
        File assembly_refined_taxid_locations_nt_json = "assembly/refined_taxid_locations_nt.json"
        File assembly_refined_taxid_annot_sorted_nr_fasta = "assembly/refined_taxid_annot_sorted_nr.fasta"
        File assembly_refined_taxid_locations_nr_json = "assembly/refined_taxid_locations_nr.json"
        File assembly_refined_taxid_annot_sorted_genus_nt_fasta = "assembly/refined_taxid_annot_sorted_genus_nt.fasta"
        File assembly_refined_taxid_locations_genus_nt_json = "assembly/refined_taxid_locations_genus_nt.json"
        File assembly_refined_taxid_annot_sorted_genus_nr_fasta = "assembly/refined_taxid_annot_sorted_genus_nr.fasta"
        File assembly_refined_taxid_locations_genus_nr_json = "assembly/refined_taxid_locations_genus_nr.json"
        File assembly_refined_taxid_annot_sorted_family_nt_fasta = "assembly/refined_taxid_annot_sorted_family_nt.fasta"
        File assembly_refined_taxid_locations_family_nt_json = "assembly/refined_taxid_locations_family_nt.json"
        File assembly_refined_taxid_annot_sorted_family_nr_fasta = "assembly/refined_taxid_annot_sorted_family_nr.fasta"
        File assembly_refined_taxid_locations_family_nr_json = "assembly/refined_taxid_locations_family_nr.json"
        File assembly_refined_taxid_locations_combined_json = "assembly/refined_taxid_locations_combined.json"
        File? output_read_count = "refined_taxid_locator_out.count"
    }

    runtime {
        docker: docker_image_id
    }
}

# TODO: (tmorse) merge me
task SummarizeContigsNT {
    input {
        File read_to_contig_tsv
        File nt_m8_reassigned
        File nt_hit_summary
        File lineage_db
        File deuterostome_db
        File? taxon_whitelist
        File taxon_blacklist
        Boolean use_deuterostome_filter
        Boolean use_taxon_whitelist
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        python3 <<CODE
        from idseq_dag.util.taxon_summary import generate_taxon_summary_from_hit_summary

        generate_taxon_summary_from_hit_summary(
            "~{read_to_contig_tsv}",
            "~{nt_m8_reassigned}",
            "~{nt_hit_summary}",
            "~{lineage_db}",
            ~{if use_deuterostome_filter then '"~{deuterostome_db}"' else 'None'},
            ~{if use_taxon_whitelist then '"~{select_first([taxon_whitelist])}"' else 'None'},
            "~{taxon_blacklist}",
            "nt",
            "refined_gsnap_counts_with_dcr.json",
            "gsnap_contig_summary.json",
        )
        CODE
    >>>

    output {
        File nt_refined_counts_with_dcr_json = "refined_gsnap_counts_with_dcr.json"
        File nt_contig_summary_json = "gsnap_contig_summary.json"
    }

    runtime {
        docker: docker_image_id
    }
}

# TODO: (tmorse) merge me
task SummarizeContigsNR {
    input {
        File read_to_contig_tsv
        File nr_m8_reassigned
        File nr_hit_summary
        File lineage_db
        File deuterostome_db
        File? taxon_whitelist
        File taxon_blacklist
        Boolean use_deuterostome_filter
        Boolean use_taxon_whitelist
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        python3 <<CODE
        from idseq_dag.util.taxon_summary import generate_taxon_summary_from_hit_summary

        generate_taxon_summary_from_hit_summary(
            "~{read_to_contig_tsv}",
            "~{nr_m8_reassigned}",
            "~{nr_hit_summary}",
            "~{lineage_db}",
            ~{if use_deuterostome_filter then '"~{deuterostome_db}"' else 'None'},
            ~{if use_taxon_whitelist then '"~{select_first([taxon_whitelist])}"' else 'None'},
            "~{taxon_blacklist}",
            "nr",
            "refined_rapsearch2_counts_with_dcr.json",
            "rapsearch2_contig_summary.json",
        )
        CODE
    >>>


    output {
        File nr_refined_counts_with_dcr_json = "refined_rapsearch2_counts_with_dcr.json"
        File nr_contig_summary_json = "rapsearch2_contig_summary.json"
    }

    runtime {
        docker: docker_image_id
    }
}

task GenerateCoverageStats {
    input {
        File contigs_fasta
        File read_contig_sam
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        python3 <<CODE
        from idseq_dag.steps.generate_coverage_stats import generate_coverage_stats
        generate_coverage_stats(
            contigs_fasta="~{contigs_fasta}",
            read_contig_sam="~{read_contig_sam}",
            coverage_json_output="contig_coverage.json",
            coverage_summary_csv_output="contig_coverage_summary.csv",
        )
        CODE
    >>>

    output {
       File contig_coverage_json = "contig_coverage.json"
       File contig_coverage_summary_csv = "contig_coverage_summary.csv"
    }

    runtime {
        docker: docker_image_id
    }
}

task ComputeMergedTaxonCounts {
    input {
        File nt_m8_reassigned
        File nt_hit_summary
        File nt_contig_summary_json

        File nr_m8_reassigned
        File nr_hit_summary
        File nr_contig_summary_json

        File lineage_db
        File deuterostome_db
        File? taxon_whitelist
        File taxon_blacklist

        Boolean use_deuterostome_filter
        Boolean use_taxon_whitelist

        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        python3 <<CODE
        from idseq_dag.steps.compute_merged_taxon_counts import compute_merged_taxon_counts
        compute_merged_taxon_counts(
            "~{nt_m8_reassigned}",
            "~{nt_hit_summary}",
            "~{nt_contig_summary_json}",
            "~{nr_m8_reassigned}",
            "~{nr_hit_summary}",
            "~{nr_contig_summary_json}",
            "~{lineage_db}",
            ~{if use_deuterostome_filter then '"~{deuterostome_db}"' else 'None'},
            ~{if use_taxon_whitelist then '"~{select_first([taxon_whitelist])}"' else 'None'},
            "~{taxon_blacklist}",
            "merged.m8",
            "merged.hitsummary2.tab",
            "merged_taxon_counts_with_dcr.json",
            "merged_contig_summary.json",
        )
        CODE
    >>>

    output {
        File merged_m8 = "merged.m8"
        File merged_hitsummary2_tab = "merged.hitsummary2.tab"
        File merged_taxon_counts_with_dcr_json = "merged_taxon_counts_with_dcr.json"
        File merged_contig_summary_json = "merged_contig_summary.json"
    }

    runtime {
        docker: docker_image_id
    }
}

task CombineTaxonCounts {
    input {
        Array[File] counts_json_files
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        idseq-dag-run-step --workflow-name postprocess \
            --step-module idseq_dag.steps.combine_taxon_counts \
            --step-class PipelineStepCombineTaxonCounts \
            --step-name refined_taxon_count_out \
            --input-files '["~{sep='", "' counts_json_files}"]' \
            --output-files '["assembly/refined_taxon_counts_with_dcr.json"]' \
            --output-dir-s3 '' \
            --additional-files '{}' \
            --additional-attributes '{}'

        python3 - << 'EOF'
        import textwrap
        with open("refined_taxon_count_out.description.md", "w") as outfile:
            print(textwrap.dedent("""
            Combines taxon count files from NT and NR
            """).strip(), file=outfile)
        EOF
    >>>

    output {
        String step_description_md = read_string("refined_taxon_count_out.description.md")
        File refined_taxon_counts_with_dcr_json = "assembly/refined_taxon_counts_with_dcr.json"
        File? output_read_count = "refined_taxon_count_out.count"
    }

    runtime {
        docker: docker_image_id
    }
}

task CombineJson {
    input {
        Array[File] json_files
        String docker_image_id
    }

    command <<<
        set -euxo pipefail
        idseq-dag-run-step --workflow-name postprocess \
            --step-module idseq_dag.steps.combine_json \
            --step-class PipelineStepCombineJson \
            --step-name contig_summary_out \
            --input-files '["~{sep='", "' json_files}"]' \
            --output-files '["assembly/combined_contig_summary.json"]' \
            --output-dir-s3 '' \
            --additional-files '{}' \
            --additional-attributes '{}'

        python3 - << 'EOF'
        import textwrap
        with open("contig_summary_out.description.md", "w") as outfile:
            print(textwrap.dedent("""
            Records statistics on the assembled contigs
            """).strip(), file=outfile)
        EOF
    >>>

    output {
        String step_description_md = read_string("contig_summary_out.description.md")
        File combined_contig_summary_json = "assembly/combined_contig_summary.json"
        File? output_read_count = "contig_summary_out.count"
    }

    runtime {
        docker: docker_image_id
    }
}

task GenerateCoverageViz {
    input {
        File nt_m8_reassigned
        File nt_hit_summary
        File nt_top_m8
        File contig_in_contig_coverage_json
        File contig_in_contig_stats_json
        File contig_in_contigs_fasta
        File nt_info_db
        String docker_image_id
    }

    command <<<
    set -euxo pipefail
    idseq-dag-run-step --workflow-name experimental \
        --step-module idseq_dag.steps.generate_coverage_viz \
        --step-class PipelineStepGenerateCoverageViz \
        --step-name coverage_viz_out \
        --input-files '[["~{nt_m8_reassigned}", "~{nt_hit_summary}", "~{nt_top_m8}"], ["~{contig_in_contig_coverage_json}", "~{contig_in_contig_stats_json}", "~{contig_in_contigs_fasta}"], ["~{nt_top_m8}"]]' \
        --output-files '["coverage_viz_summary.json"]' \
        --output-dir-s3 '' \
        --additional-files '{"info_db": "~{nt_info_db}"}' \
        --additional-attributes '{"min_contig_size": 1, "keep_taxons_with_no_contigs": true}'
    >>>

    output {
        File coverage_viz_summary_json = "coverage_viz_summary.json"
        File? output_read_count = "coverage_viz_out.count"
        Array[File] coverage_viz = glob("coverage_viz/*_coverage_viz.json")
    }

    runtime {
        docker: docker_image_id
    }
}

task GenerateLongReadReport {
    input {
        String docker_image_id
        File refined_taxon_counts_json
        File combined_contig_summary_json
        File contig_stats_json
        File contig_base_counts_json
        File contigs_fasta
        File nt_top_m8
        File nr_top_m8
        File report_script
        File report_utils
        File contig_report_script
        File report_total_bases_count
        File report_before_subsampling_count
        File report_after_subsampling_count
        File report_taxonomy_nodes_dmp
        File report_taxonomy_names_dmp
        File report_taxonomy_merged_dmp
        File report_taxonomy_delnodes_dmp
        String sample_name = ""
        String ncbi_index_date
        String report_taxonomy_date
    }
    String report_prefix = if sample_name == "" then "" else sample_name + "_"
    command <<<
        set -euxo pipefail
        IFS= read -r prefix < "~{write_lines([report_prefix])}"
        mkdir -p reporting
        cp '~{report_script}' reporting/long_read_report.py
        cp '~{report_utils}' reporting/mngs_report_utils.py
        cp '~{contig_report_script}' reporting/contig_summary.py
        python3 reporting/long_read_report.py \
            '~{refined_taxon_counts_json}' "./${prefix}taxon_report.csv" \
            --total-count '~{report_total_bases_count}' \
            --before-subsampling '~{report_before_subsampling_count}' \
            --after-subsampling '~{report_after_subsampling_count}' \
            --contig-summary '~{combined_contig_summary_json}' \
            --contig-stats '~{contig_stats_json}' \
            --contig-base-counts '~{contig_base_counts_json}' \
            --contigs-fasta '~{contigs_fasta}' \
            --taxonomy-nodes '~{report_taxonomy_nodes_dmp}' \
            --taxonomy-names '~{report_taxonomy_names_dmp}' \
            --taxonomy-merged '~{report_taxonomy_merged_dmp}' \
            --taxonomy-delnodes '~{report_taxonomy_delnodes_dmp}' \
            --ncbi-index-date '~{ncbi_index_date}' \
            --taxonomy-date '~{report_taxonomy_date}'
        python3 reporting/contig_summary.py "./${prefix}contig_summary.csv" \
            --technology long-read \
            --contigs-fasta '~{contigs_fasta}' \
            --contig-stats '~{contig_stats_json}' \
            --contig-summary '~{combined_contig_summary_json}' \
            --nt-m8 '~{nt_top_m8}' \
            --nr-m8 '~{nr_top_m8}' \
            --contig-base-counts '~{contig_base_counts_json}' \
            --taxonomy-nodes '~{report_taxonomy_nodes_dmp}' \
            --taxonomy-names '~{report_taxonomy_names_dmp}' \
            --taxonomy-merged '~{report_taxonomy_merged_dmp}' \
            --taxonomy-delnodes '~{report_taxonomy_delnodes_dmp}' \
            --taxonomy-date '~{report_taxonomy_date}'
    >>>
    output {
        File contig_summary_csv = report_prefix + "contig_summary.csv"
        File contig_taxonomy_audit_csv = report_prefix + "contig_taxonomy_audit.csv"
        File taxon_report_csv = report_prefix + "taxon_report.csv"
        File taxon_taxonomy_audit_csv = report_prefix + "taxon_taxonomy_audit.csv"
        File report_metadata_json = report_prefix + "report_metadata.json"
    }
    runtime {
        docker: docker_image_id
        cpu: 4
        memory: "4 GiB"
    }
}

workflow czid_long_read_mngs {
    input {
        String docker_image_id
        # this is required for remote alignment
        String? s3_wd_uri

        File input_fastq

        String library_type
        String guppy_basecaller_setting = "hac" # fast, hac, super

        # The subsample_depth used to be 4000000 because to get 1 million reads we need to get 
        # 4 * 1000000 lines. But since we switched to using seqtk, we only need to provide the total number of reads.
        Int subsample_depth = 1000000 

        File minimap_host_db
        File minimap_human_db

        Int polishing_iterations = 1

        Array[File] minimap2_local_indices = []
        Array[File] diamond_local_indices = []

        File lineage_db
        File accession2taxid_db
        File taxon_blacklist
        File? taxon_whitelist
        Int min_read_length = 36
        File deuterostome_db
        File nt_info_db

        String? minimap2_db
        String minimap2_args = "-cx map-ont --secondary=yes"
        String minimap2_prefix = "gsnap"

        String? diamond_db
        String diamond_args = "--long-reads --sensitive"

        String diamond_wdl_version = "v1.1.0"
        String minimap2_wdl_version = "v1.0.0"

        Boolean use_deuterostome_filter = true
        Boolean use_taxon_whitelist = false

        File report_script
        File report_utils
        File contig_report_script
        File report_taxonomy_nodes_dmp
        File report_taxonomy_names_dmp
        File report_taxonomy_merged_dmp
        File report_taxonomy_delnodes_dmp
        String sample_name = ""
        String ncbi_index_date
        String report_taxonomy_date
    }

    call RunValidateInput {
        input:
            input_fastq = input_fastq,
            docker_image_id = docker_image_id,
    }

    call RunQualityFilter {
        input:
            input_fastq = RunValidateInput.validated_output,
            docker_image_id = docker_image_id,
    }

    call RunHostFilter {
        input:
            input_fastq = RunQualityFilter.fastp_output,
            library_type = library_type,
            minimap_host_db = minimap_host_db,
            docker_image_id = docker_image_id,
    }

    call RunHumanFilter {
        input:
            input_fastq = RunHostFilter.host_filter_fastq,
            library_type = library_type,
            minimap_human_db = minimap_human_db,
            docker_image_id = docker_image_id,
    }

    call ReadLengthMetrics {
        input:
            input_fastq = RunHumanFilter.human_filter_fastq,
            docker_image_id = docker_image_id,
    }

    call RunSubsampling {
        input:
            input_fastq = RunHumanFilter.human_filter_fastq,
            subsample_depth = subsample_depth,
            docker_image_id = docker_image_id,
    }

    call PreAssemblyFasta {
        input:
            input_fastq = RunSubsampling.subsampled_fastq,
            docker_image_id = docker_image_id,
    }

    call RunAssembly {
        input:
            input_fastq = RunSubsampling.subsampled_fastq,
            guppy_basecaller_setting = guppy_basecaller_setting,
            polishing_iterations = polishing_iterations,
            docker_image_id = docker_image_id,
    }

    call RunReadsToContigs {
        input:
            input_fastq = RunSubsampling.subsampled_fastq,
            assembled_reads = RunAssembly.assembled_fasta,
            docker_image_id = docker_image_id,
    }

    call RemoveUnmappedContigs {
        input:
            assembled_reads = RunAssembly.assembled_fasta,
            reads_to_contig_tsv = RunReadsToContigs.reads_to_contigs_tsv,
            docker_image_id = docker_image_id,
    }

    call GenerateContigStats {
        input:
            reads_to_contigs_sam = RunReadsToContigs.reads_to_contigs_sam,
            reads_to_contig_tsv = RunReadsToContigs.reads_to_contigs_tsv,
            docker_image_id = docker_image_id,
    }


    call PrepareNTAlignmentInputs {
        input:
            non_contig_reads_fa = RunReadsToContigs.non_contigs_fasta,
            assembled_reads_fa = RemoveUnmappedContigs.mapped_contigs_fasta,
            docker_image_id = docker_image_id,
    }

    call RunNTAlignment {
        input:
            all_sequences_to_align = PrepareNTAlignmentInputs.all_sequences_to_align,
            s3_wd_uri = s3_wd_uri,
            db_path = minimap2_db,
            minimap2_args = minimap2_args,
            local_minimap2_indices = minimap2_local_indices,
            prefix= minimap2_prefix,
            minimap2_wdl_version=minimap2_wdl_version,
            docker_image_id = docker_image_id,
    }

    call RunNRAlignment {
        input:
            assembled_reads_fa=RemoveUnmappedContigs.mapped_contigs_fasta,
            db_path=diamond_db,
            diamond_args=diamond_args,
            local_diamond_indices=diamond_local_indices,
            diamond_wdl_version=diamond_wdl_version,
            s3_wd_uri=s3_wd_uri,
            docker_image_id=docker_image_id,
    }

    call FindTopHitsNT {
        input:
            nt_m8 = RunNTAlignment.nt_m8,
            lineage_db = lineage_db,
            accession2taxid_db = accession2taxid_db,
            docker_image_id = docker_image_id,
    }

    call FindTopHitsNR {
        input:
            nr_m8 = RunNRAlignment.nr_m8,
            lineage_db = lineage_db,
            accession2taxid_db = accession2taxid_db,
            docker_image_id = docker_image_id,
    }

    call SummarizeHitsNT {
        input:
            nt_top_m8 = FindTopHitsNT.nt_top_m8,
            read_to_contig_tsv = RunReadsToContigs.reads_to_contigs_tsv,
            deuterostome_db = deuterostome_db,
            taxon_whitelist = taxon_whitelist,
            taxon_blacklist = taxon_blacklist,
            lineage_db = lineage_db,
            accession2taxid_db = accession2taxid_db,
            min_alignment_length = min_read_length,
            use_deuterostome_filter = use_deuterostome_filter,
            use_taxon_whitelist = use_taxon_whitelist,
            docker_image_id = docker_image_id,
    }

    call SummarizeHitsNR {
        input:
            nr_top_m8 = FindTopHitsNR.nr_top_m8,
            read_to_contig_tsv = RunReadsToContigs.reads_to_contigs_tsv,
            deuterostome_db = deuterostome_db,
            taxon_whitelist = taxon_whitelist,
            taxon_blacklist = taxon_blacklist,
            lineage_db = lineage_db,
            accession2taxid_db = accession2taxid_db,
            min_alignment_length = min_read_length,
            use_deuterostome_filter = use_deuterostome_filter,
            use_taxon_whitelist = use_taxon_whitelist,
            docker_image_id = docker_image_id,
    }

    call GenerateCoverageStats {
        input:
            contigs_fasta = RemoveUnmappedContigs.mapped_contigs_fasta,
            read_contig_sam = RunReadsToContigs.reads_to_contigs_sam,
            docker_image_id = docker_image_id,
    }

    call UnmappedReads {
        input:
            input_file = RunSubsampling.subsampled_fastq,
            nt_hit_summary = SummarizeHitsNT.nt_hit_summary,
            nr_hit_summary = SummarizeHitsNR.nr_hit_summary,
            reads_to_contigs_tsv = RunReadsToContigs.reads_to_contigs_tsv,
            docker_image_id = docker_image_id,
    }

    call SummarizeContigsNT {
        input:
            read_to_contig_tsv = RunReadsToContigs.reads_to_contigs_tsv,
            nt_m8_reassigned = SummarizeHitsNT.nt_m8_reassigned,
            nt_hit_summary = SummarizeHitsNT.nt_hit_summary,
            lineage_db = lineage_db,
            deuterostome_db = deuterostome_db,
            taxon_whitelist = taxon_whitelist,
            taxon_blacklist = taxon_blacklist,
            use_deuterostome_filter = use_deuterostome_filter,
            use_taxon_whitelist = use_taxon_whitelist,
            docker_image_id = docker_image_id,
    }

    call SummarizeContigsNR {
        input:
            read_to_contig_tsv = RunReadsToContigs.reads_to_contigs_tsv,
            nr_m8_reassigned = SummarizeHitsNR.nr_m8_reassigned,
            nr_hit_summary = SummarizeHitsNR.nr_hit_summary,
            lineage_db = lineage_db,
            deuterostome_db = deuterostome_db,
            taxon_whitelist = taxon_whitelist,
            taxon_blacklist = taxon_blacklist,
            use_deuterostome_filter = use_deuterostome_filter,
            use_taxon_whitelist = use_taxon_whitelist,
            docker_image_id = docker_image_id,
    }

    call ComputeMergedTaxonCounts {
        input:
            nt_m8_reassigned = SummarizeHitsNT.nt_m8_reassigned,
            nt_hit_summary = SummarizeHitsNT.nt_hit_summary,
            nt_contig_summary_json = SummarizeContigsNT.nt_contig_summary_json,

            nr_m8_reassigned = SummarizeHitsNR.nr_m8_reassigned,
            nr_hit_summary = SummarizeHitsNR.nr_hit_summary,
            nr_contig_summary_json = SummarizeContigsNR.nr_contig_summary_json,

            lineage_db = lineage_db,
            deuterostome_db = deuterostome_db,
            taxon_whitelist = taxon_whitelist,
            taxon_blacklist = taxon_blacklist,

            use_deuterostome_filter = use_deuterostome_filter,
            use_taxon_whitelist = use_taxon_whitelist,
            docker_image_id = docker_image_id,
    }

    call CombineTaxonCounts {
        input:
            counts_json_files = [
                SummarizeContigsNT.nt_refined_counts_with_dcr_json,
                SummarizeContigsNR.nr_refined_counts_with_dcr_json,
                ComputeMergedTaxonCounts.merged_taxon_counts_with_dcr_json
            ],
            docker_image_id = docker_image_id,
    }

    call CombineJson {
        input:
            json_files = [
                SummarizeContigsNT.nt_contig_summary_json,
                SummarizeContigsNR.nr_contig_summary_json,
                ComputeMergedTaxonCounts.merged_contig_summary_json
            ],
            docker_image_id = docker_image_id,
    }


    call GenerateAnnotatedFasta {
        input:
            pre_alignment_fasta = PreAssemblyFasta.fasta,
            nt_m8_reassigned = SummarizeHitsNT.nt_m8_reassigned,
            nr_m8_reassigned = SummarizeHitsNR.nr_m8_reassigned,
            docker_image_id = docker_image_id,
    }

    call GenerateTaxidFasta {
        input:
            annotated_merged_fa = GenerateAnnotatedFasta.assembly_refined_annotated_merged_fa,
            nt_hit_summary = SummarizeHitsNT.nt_hit_summary,
            nr_hit_summary = SummarizeHitsNR.nr_hit_summary,
            lineage_db = lineage_db,
            docker_image_id = docker_image_id,
    }

    call GenerateTaxidLocator {
        input:
            assembly_refined_taxid_annot_fasta = GenerateTaxidFasta.refined_taxid_annot_fasta,
            docker_image_id = docker_image_id,
    }

    call GenerateCoverageViz {
        input:
            nt_m8_reassigned = SummarizeHitsNT.nt_m8_reassigned,
            nt_hit_summary = SummarizeHitsNT.nt_hit_summary,
            nt_top_m8 = FindTopHitsNT.nt_top_m8,
            contig_in_contig_coverage_json = GenerateCoverageStats.contig_coverage_json,
            contig_in_contig_stats_json = GenerateContigStats.contig_stats_json,
            contig_in_contigs_fasta = RunAssembly.assembled_fasta,
            nt_info_db = nt_info_db,
            docker_image_id = docker_image_id,
    }

    call GenerateLongReadReport {
        input:
            docker_image_id = docker_image_id,
            report_script = report_script,
            report_utils = report_utils,
            contig_report_script = contig_report_script,
            report_total_bases_count = RunValidateInput.raw_bases,
            report_before_subsampling_count = RunHumanFilter.human_filtered_bases,
            report_after_subsampling_count = RunSubsampling.subsampled_bases,
            refined_taxon_counts_json = CombineTaxonCounts.refined_taxon_counts_with_dcr_json,
            combined_contig_summary_json = CombineJson.combined_contig_summary_json,
            contig_stats_json = GenerateContigStats.contig_stats_json,
            contig_base_counts_json = GenerateContigStats.contig_base_counts,
            contigs_fasta = RunAssembly.assembled_fasta,
            report_taxonomy_nodes_dmp = report_taxonomy_nodes_dmp,
            report_taxonomy_names_dmp = report_taxonomy_names_dmp,
            report_taxonomy_merged_dmp = report_taxonomy_merged_dmp,
            report_taxonomy_delnodes_dmp = report_taxonomy_delnodes_dmp,
            nt_top_m8 = FindTopHitsNT.nt_top_m8,
            nr_top_m8 = FindTopHitsNR.nr_top_m8,
            sample_name = sample_name,
            ncbi_index_date = ncbi_index_date,
            report_taxonomy_date = report_taxonomy_date
    }

    output {
        # RunValidateInput
        File raw_reads = RunValidateInput.raw_reads
        File raw_bases = RunValidateInput.raw_bases
        File validated_reads = RunValidateInput.validated_reads
        File validated_bases = RunValidateInput.validated_bases
        # RunQualityFilter
        File fastp_html = RunQualityFilter.fastp_html
        File quality_filtered_reads = RunQualityFilter.quality_filtered_reads
        File quality_filtered_bases = RunQualityFilter.quality_filtered_bases
        # RunHostFilter
        File host_filtered_reads = RunHostFilter.host_filtered_reads
        File host_filtered_bases = RunHostFilter.host_filtered_bases
        # ReadLengthMetrics
        File read_length_metrics = ReadLengthMetrics.metrics_json
        # RunHumanFilter
        File human_filter_fastq = RunHumanFilter.human_filter_fastq
        File human_filtered_reads = RunHumanFilter.human_filtered_reads
        File human_filtered_bases = RunHumanFilter.human_filtered_bases
        # RunSubsampling
        File subsampled_fastq = RunSubsampling.subsampled_fastq
        File subsampled_reads = RunSubsampling.subsampled_reads
        File subsampled_bases = RunSubsampling.subsampled_bases
        # PreAssemblyFasta
        # RunAssembly
        File contigs_fasta = RunAssembly.assembled_fasta
        # GenerateContigStats
        File contig_stats = GenerateContigStats.contig_stats_json
        File contig_base_counts = GenerateContigStats.contig_base_counts
        # RunReadsToContigs
        # RemoveUnmappedContigs
        # PrepareNTAlignmentInputs
        # RunNTAlignment
        File nt_alignment = RunNTAlignment.nt_m8
        # RunNRAlignment
        File nr_alignment = RunNRAlignment.nr_m8
        # FindTopHitsNT
        File nt_top_m8 = FindTopHitsNT.nt_top_m8
        # FindTopHitsNR
        File nr_top_m8 = FindTopHitsNR.nr_top_m8
        # SummarizeHitsNT
        File nt_hit_summary = SummarizeHitsNT.nt_hit_summary
        # SummarizeHitsNR
        File nr_hit_summary = SummarizeHitsNR.nr_hit_summary
        # UnmappedReads
        File unmapped_fq = UnmappedReads.unmapped_fq
        File unmapped_reads = UnmappedReads.unmapped_reads
        File unmapped_bases = UnmappedReads.unmapped_bases
        # GenerateAnnotatedFasta
        File assembly_refined_annotated_merged_fa = GenerateAnnotatedFasta.assembly_refined_annotated_merged_fa
        File assembly_refined_unidentified_fa = GenerateAnnotatedFasta.assembly_refined_unidentified_fa
        # GenerateTaxidFasta
        File refined_taxid_fasta_out_assembly_refined_taxid_annot_fasta = GenerateTaxidFasta.refined_taxid_annot_fasta
        File? refined_taxid_fasta_out_count = GenerateTaxidFasta.output_read_count
        # GenerateTaxidLocator
        File refined_taxid_locator_out_assembly_refined_taxid_annot_sorted_nt_fasta = GenerateTaxidLocator.assembly_refined_taxid_annot_sorted_nt_fasta
        File refined_taxid_locator_out_assembly_refined_taxid_locations_nt_json = GenerateTaxidLocator.assembly_refined_taxid_locations_nt_json
        File refined_taxid_locator_out_assembly_refined_taxid_annot_sorted_nr_fasta = GenerateTaxidLocator.assembly_refined_taxid_annot_sorted_nr_fasta
        File refined_taxid_locator_out_assembly_refined_taxid_locations_nr_json = GenerateTaxidLocator.assembly_refined_taxid_locations_nr_json
        File refined_taxid_locator_out_assembly_refined_taxid_annot_sorted_genus_nt_fasta = GenerateTaxidLocator.assembly_refined_taxid_annot_sorted_genus_nt_fasta
        File refined_taxid_locator_out_assembly_refined_taxid_locations_genus_nt_json = GenerateTaxidLocator.assembly_refined_taxid_locations_genus_nt_json
        File refined_taxid_locator_out_assembly_refined_taxid_annot_sorted_genus_nr_fasta = GenerateTaxidLocator.assembly_refined_taxid_annot_sorted_genus_nr_fasta
        File refined_taxid_locator_out_assembly_refined_taxid_locations_genus_nr_json = GenerateTaxidLocator.assembly_refined_taxid_locations_genus_nr_json
        File refined_taxid_locator_out_assembly_refined_taxid_annot_sorted_family_nt_fasta = GenerateTaxidLocator.assembly_refined_taxid_annot_sorted_family_nt_fasta
        File refined_taxid_locator_out_assembly_refined_taxid_locations_family_nt_json = GenerateTaxidLocator.assembly_refined_taxid_locations_family_nt_json
        File refined_taxid_locator_out_assembly_refined_taxid_annot_sorted_family_nr_fasta = GenerateTaxidLocator.assembly_refined_taxid_annot_sorted_family_nr_fasta
        File refined_taxid_locator_out_assembly_refined_taxid_locations_family_nr_json = GenerateTaxidLocator.assembly_refined_taxid_locations_family_nr_json
        File refined_taxid_locator_out_assembly_refined_taxid_locations_combined_json = GenerateTaxidLocator.assembly_refined_taxid_locations_combined_json
        File? refined_taxid_locator_out_count = GenerateTaxidLocator.output_read_count
        # SummarizeContigsNT
        # SummarizeContigsNR
        # GenerateCoverageStats
        File coverage_out_assembly_contig_coverage_json = GenerateCoverageStats.contig_coverage_json
        File coverage_out_assembly_contig_coverage_summary_csv = GenerateCoverageStats.contig_coverage_summary_csv
        # ComputeMergedTaxonCounts
        # CombineTaxonCounts
        File refined_taxon_count_out_assembly_refined_taxon_counts_with_dcr_json = CombineTaxonCounts.refined_taxon_counts_with_dcr_json
        File? refined_taxon_count_out_count = CombineTaxonCounts.output_read_count
        # CombineJson
        File contig_summary_out_assembly_combined_contig_summary_json = CombineJson.combined_contig_summary_json
        File? contig_summary_out_count = CombineJson.output_read_count
        # GenerateCoverageViz
        File coverage_viz_out_coverage_viz_summary_json = GenerateCoverageViz.coverage_viz_summary_json
        File? coverage_viz_out_count = GenerateCoverageViz.output_read_count
        Array[File] coverage_viz = GenerateCoverageViz.coverage_viz
        File contig_summary_csv = GenerateLongReadReport.contig_summary_csv
        File contig_taxonomy_audit_csv = GenerateLongReadReport.contig_taxonomy_audit_csv
        File taxon_report_csv = GenerateLongReadReport.taxon_report_csv
        File taxon_taxonomy_audit_csv = GenerateLongReadReport.taxon_taxonomy_audit_csv
        File report_metadata_json = GenerateLongReadReport.report_metadata_json
    }
}
