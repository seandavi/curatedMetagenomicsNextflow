/*
 * Input preprocessing processes
 *
 * These processes normalize either remote SRA accessions or local FASTQ files
 * into the same output contract: a single gzipped FASTQ plus lightweight QC
 * artifacts used downstream.
 */

process fasterq_dump {
    label 'qc'
    label 'io_heavy'
    label 'download_retry'

    publishDir "${params.publish_dir ?: "${params.publish_base_dir}/${workflow.manifest.name}/${workflow.manifest.version}"}/${meta.sample}/fasterq_dump", pattern: "{fastq_line_count.txt,*_fastqc/fastqc_data.txt,sampleinfo.txt,.command*}", mode: "${params.publish_mode}"

    cpus 8
    memory "16g"

    tag "${meta.sample}"

    input:
    val meta

    output:
    val(meta), emit: meta
    path "out.fastq.gz", emit: fastq
    path "*_fastqc/fastqc_data.txt", emit: fastqc_data
    path "fastq_line_count.txt"
    path ".command*"
    path "sampleinfo.txt"
    path "versions.yml", emit: versions

    stub:
    """
    touch out.fastq.gz
    touch fastq_line_count.txt
    touch sampleinfo.txt
    touch versions.yml
    touch .command.run
    mkdir -p ${meta.sample}_fastqc
    touch ${meta.sample}_fastqc/fastqc_data.txt
    """

    script:
    """

    echo "accessions: ${meta.accessions}" > sampleinfo.txt
    # Read acquisition: SRA first (.sra from AWS Open Data + fasterq-dump), ENA's FASTQ for a run
    # SRA can't deliver. Some SRA objects lack a QUALITY column and make fasterq-dump exit 3;
    # ENA has FASTQ for those. See ADR-0021. Others are incomplete, which only shows against ENA's
    # base count (#158); those come from ENA too.
    fetch_sra() {
        acc=\$1
        echo "  SRA \$acc"
        curl_resume https://sra-pub-run-odp.s3.amazonaws.com/sra/\$acc/\$acc \$acc.sra &&
            fasterq-dump --threads ${task.cpus} --skip-technical --force --split-files \$acc.sra && rc=0 || rc=1
        # The .sra is dead once converted (#126); a failed dump must not leave partial reads.
        rm -f \$acc.sra
        [ \$rc -eq 0 ] || rm -f \$acc.fastq \${acc}_*.fastq
        return \$rc
    }

    echo "starting read acquisition (SRA first, ENA fallback)"
    read_source=
    for accession in ${meta.accessions.join(" ")}; do
        echo "acquiring \$accession"
        source=SRA
        if ! fetch_sra \$accession; then
            echo "  SRA failed for \$accession; falling back to ENA"
            fetch_ena \$accession || { echo "ERROR: SRA and ENA both failed for \$accession"; exit 3; }
            source=ENA
        elif check=\$(check_sra_bases \$accession); then
            [ "\$check" = checked ] || source=SRA-unchecked
        else
            echo "  SRA's copy of \$accession is incomplete; using ENA"
            rm -f \$accession.fastq \${accession}_*.fastq
            fetch_ena \$accession || { echo "ERROR: SRA is incomplete and ENA failed for \$accession"; exit 3; }
            source=ENA
        fi
        echo "\$accession: \$source" | tee -a sampleinfo.txt
        read_source="\${read_source:+\$read_source,}\$accession=\$source"
    done

    # ENA delivers *.fastq.gz; fasterq-dump delivers *.fastq. Unify to *.fastq.
    for f in *.fastq.gz; do [ -e "\$f" ] && gunzip -f "\$f"; done

    ls -ld
    echo "read acquisition done"
    wc -l *.fastq > fastq_line_count.txt

    echo "combining fastq files and gzipping"
    cat *.fastq | pv | pigz -p ${task.cpus} > out.fastq.gz
    # Uncompressed reads are dead once compressed and line-counted (#126).
    rm -f *.fastq

    echo "running fastqc"
    fastqc --extract out.fastq.gz


    echo "collecting version info"
    cat <<-END_VERSIONS > versions.yml
    versions:
        read_source: \$read_source
        awscli: \$(aws --version)
        fastqc: \$( echo \$(fastqc --version 2>&1 ) | sed 's/^.*FastQC //' )
        fasterq-dump: \$( echo \$(fasterq-dump --version 2>&1 ) | head -2 | tail -1 | awk '{print \$3}')
    END_VERSIONS

    echo "finalizing fasterqc-dump"

    """
}

process local_fastqc {
    label 'qc'
    label 'io_heavy'

    publishDir "${params.publish_dir ?: "${params.publish_base_dir}/${workflow.manifest.name}/${workflow.manifest.version}"}/${meta.sample}/local_fastqc", pattern: "{fastq_line_count.txt,*_fastqc/fastqc_data.txt,sampleinfo.txt,.command*}", mode: "${params.publish_mode}"

    cpus 8
    memory "16g"

    tag "${meta.sample}"

    input:
    val meta

    output:
    val(meta), emit: meta
    path "out.fastq.gz", emit: fastq
    path "*_fastqc/fastqc_data.txt", emit: fastqc_data
    path "fastq_line_count.txt"
    path ".command*"
    path "sampleinfo.txt"
    path "versions.yml", emit: versions

    stub:
    """
    touch out.fastq.gz
    touch fastq_line_count.txt
    touch sampleinfo.txt
    touch versions.yml
    touch .command.run
    mkdir -p ${meta.sample}_fastqc
    touch ${meta.sample}_fastqc/fastqc_data.txt
    """

    script:
    """

    echo "file_paths: ${meta.fpaths}" > sampleinfo.txt
    echo "copying fastq files"
    for fpath in ${meta.fpaths.join(" ")}; do
        echo "copying \$fpath"
        ls -l \$fpath
        cp \$fpath .
    done
    ls -ld
    echo "copying done"
    gunzip *.gz
    wc -l *.fastq > fastq_line_count.txt

    echo "combining fastq files and gzipping"
    cat *.fastq | pv | pigz -p ${task.cpus} > out.fastq.gz
    # Uncompressed reads are dead once compressed and line-counted (#126).
    rm -f *.fastq

    echo "running fastqc"
    fastqc --extract out.fastq.gz


    echo "collecting version info"
    cat <<-END_VERSIONS > versions.yml
    versions:
        fastqc: \$( echo \$(fastqc --version 2>&1 ) | sed 's/^.*FastQC //' )
    END_VERSIONS
    """
}
