/*
 * Taxonomic and strain-level profiling processes
 */

process kneaddata {
    label 'host_filter'

    publishDir "${params.publish_dir ?: "${params.publish_base_dir}/${workflow.manifest.name}/${workflow.manifest.version}"}/${meta.sample}/kneaddata", pattern: "{kneaddata_output/kneaddata_fastq_linecounts.txt,kneaddata_output/out_kneaddata.log,.command*}", mode: "${params.publish_mode}"

    tag "${meta.sample}"

    cpus 8
    memory "30g"

    input:
    val meta
    path fastq
    path kd_genome
    path kd_mouse

    output:
    val(meta), emit: meta
    path "kneaddata_output/out.fastq", emit: fastq
    path "kneaddata_output/kneaddata_fastq_linecounts.txt"
    path "kneaddata_output/out_kneaddata.log"
    path "versions.yml", emit: versions
    path ".command*"

    stub:
    """
    mkdir -p kneaddata_output
    touch kneaddata_output/out.fastq
    touch kneaddata_output/kneaddata_fastq_linecounts.txt
    touch kneaddata_output/out_kneaddata.log
    touch versions.yml
    """

    script:
    """
    # Test of adapter clipping (lwaldron/humann-accel#45): TruSeq (read 1, read 2) and Nextera.
    # The reads are unpaired here, so only simple clipping applies; a score of 7 is about 12 bases.
    printf '>TruSeq_R1\\nAGATCGGAAGAGCACACGTCTGAACTCCAGTCA\\n>TruSeq_R2\\nAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT\\n>Nextera\\nCTGTCTCTTATACACATCT\\n' > adapters.fa
    kneaddata --unpaired ${fastq} \
        --reference-db ${params.organism_database} \
        --output kneaddata_output  \
        --trimmomatic /installed/Trimmomatic-0.39 \
        --trimmomatic-options "ILLUMINACLIP:\$PWD/adapters.fa:2:30:7 SLIDINGWINDOW:4:20 MINLEN:30" \
        --bypass-trf \
	--bowtie2-options='--very-fast' \
	-t ${task.cpus} -p ${task.cpus}

    cd kneaddata_output
    cat out_kneaddata.fastq | sed 's/^+.RR.*/+/g' > out.fastq
    rm out_kneaddata.fastq
    wc -l * | grep fastq > kneaddata_fastq_linecounts.txt
    # KneadData's intermediates (decompressed input, reformatted reads, trimmed
    # and contaminant reads) are dead once counted; keep only the outputs (#126).
    find . -maxdepth 1 -type f ! -name out.fastq ! -name kneaddata_fastq_linecounts.txt ! -name out_kneaddata.log -delete
    cd ..

    cat <<-END_VERSIONS > versions.yml
    versions:
        kneaddata: \$( echo \$(kneaddata --version 2>&1 ) | awk '{print \$NF}')
        trimmomatic: 0.39
    END_VERSIONS
    """
}

process metaphlan_unknown_viruses_lists {
    container { params.metaphlan_profiles[params.metaphlan_profile].container }

    label 'profiling'

    publishDir "${params.publish_dir ?: "${params.publish_base_dir}/${workflow.manifest.name}/${workflow.manifest.version}"}/${meta.sample}/${meta.branch ? meta.branch + '/' : ''}metaphlan_lists", pattern: "{*tsv.gz,.command*}", mode: "${params.publish_mode}"

    tag "${meta.sample}"

    cpus 16
    memory "47g"

    input:
    val meta
    path fastq
    path metaphlan_db


    output:
    val(meta), emit: meta
    path 'bowtie2.out.gz', emit: metaphlan_bt2
    path 'metaphlan_unknown_list.tsv', emit: metaphlan_unknown_list
    path 'metaphlan_unknown_list.tsv.gz', emit: metaphlan_unknown_list_gz
    path 'metaphlan_viruses_list.tsv', emit: metaphlan_viruses_list
    path 'metaphlan_viruses_list.tsv.gz', emit: metaphlan_viruses_list_gz
    path 'metaphlan.sam', emit: metaphlan_sam
    path ".command*"
    path "versions.yml", emit: versions

    stub:
    """
    touch bowtie2.out.gz
    touch metaphlan.sam
    touch metaphlan_unknown_list.tsv
    touch metaphlan_unknown_list.tsv.gz
    touch metaphlan_viruses_list.tsv
    touch metaphlan_viruses_list.tsv.gz
    touch .command.run
    touch versions.yml
    """


    script:
    def profile = params.metaphlan_profiles[params.metaphlan_profile]
    """
    find .
    # bowtie2 runs inside MetaPhlAn; an OOM kill of bowtie2 exits 1 unless
    # mapped to 137, so the OOM retry applies (bin/bowtie2_oom_to_137, #107).
    bowtie2_oom_to_137 metaphlan --input_type fastq \
        --index ${profile.index} \
        ${profile.db_option} ${metaphlan_db} \
        ${profile.map_option} bowtie2.out \
        --nproc ${task.cpus} \
        --profile_vsc \
        -s metaphlan.sam \
        --vsc_breadth 0.75 \
        --vsc_out metaphlan_viruses_list.tsv \
        -o metaphlan_unknown_list.tsv \
        ${fastq}

    gzip -c metaphlan_unknown_list.tsv > metaphlan_unknown_list.tsv.gz
    gzip -c metaphlan_viruses_list.tsv > metaphlan_viruses_list.tsv.gz
    gzip bowtie2.out

    cat <<-END_VERSIONS > versions.yml
    versions:
        metaphlan: \$( echo \$(metaphlan --version 2>&1 ) | awk '{print \$3}')
        bowtie2: \$( echo \$(bowtie2 --version 2>&1 ) | awk '{print \$3}')
    END_VERSIONS
    """
}

process metaphlan_unknown_list {
    container { params.metaphlan_profiles[params.metaphlan_profile].container }

    label 'profiling'

    publishDir "${params.publish_dir ?: "${params.publish_base_dir}/${workflow.manifest.name}/${workflow.manifest.version}"}/${meta.sample}/${meta.branch ? meta.branch + '/' : ''}metaphlan_lists", pattern: "{*tsv.gz,.command*}", mode: "${params.publish_mode}"

    tag "${meta.sample}"

    cpus 16
    memory "30g"

    input:
    val meta
    path metaphlan_bt2
    path metaphlan_db


    output:
    val(meta), emit: meta
    path 'metaphlan_unknown_list.tsv', emit: metaphlan_unknown_list
    path 'metaphlan_unknown_list.tsv.gz', emit: metaphlan_unknown_list_gz
    path ".command*"
    path "versions.yml"

    stub:
    """
    touch metaphlan_unknown_list.tsv
    touch metaphlan_unknown_list.tsv.gz
    touch .command.run
    touch versions.yml
    """


    script:
    def profile = params.metaphlan_profiles[params.metaphlan_profile]
    """
    metaphlan \
        --input_type ${profile.map_input_type} \
        --index ${profile.index} \
        ${profile.db_option} ${metaphlan_db} \
        --nproc ${task.cpus} \
        -o metaphlan_unknown_list.tsv \
        <( gunzip -c ${metaphlan_bt2} )

    gzip -c metaphlan_unknown_list.tsv > metaphlan_unknown_list.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    versions:
        metaphlan: \$( echo \$(metaphlan --version 2>&1 ) | awk '{print \$3}')
        bowtie2: \$( echo \$(bowtie2 --version 2>&1 ) | awk '{print \$3}')
    END_VERSIONS
    """
}

process metaphlan_markers {
    container { params.metaphlan_profiles[params.metaphlan_profile].container }

    label 'profiling'

    publishDir "${params.publish_dir ?: "${params.publish_base_dir}/${workflow.manifest.name}/${workflow.manifest.version}"}/${meta.sample}/${meta.branch ? meta.branch + '/' : ''}metaphlan_markers/", pattern: "{*tsv.gz,.command*}", mode: "${params.publish_mode}"

    tag "${meta.sample}"

    cpus 16
    memory "30g"

    input:
    val meta
    path metaphlan_bt2
    path metaphlan_db

    output:
    val meta, emit: meta
    path "marker_abundance.tsv.gz", emit: marker_abundance
    path "marker_presence.tsv.gz", emit: marker_presence
    path "marker_rel_ab_w_read_stats.tsv.gz", emit: marker_rel_ab_w_read_stats_gz
    path "marker_rel_ab_w_read_stats.tsv", emit: marker_rel_ab_w_read_stats
    path ".command*"
    path "versions.yml"

    stub:
    """
    touch marker_abundance.tsv.gz
    touch marker_presence.tsv.gz
    touch marker_rel_ab_w_read_stats.tsv.gz
    touch marker_rel_ab_w_read_stats.tsv
    touch .command.run
    touch versions.yml
    """

    script:
    def profile = params.metaphlan_profiles[params.metaphlan_profile]
    """
    metaphlan --input_type ${profile.map_input_type} \
        --index ${profile.index} \
        ${profile.db_option} ${metaphlan_db} \
        -t marker_pres_table \
        --nproc ${task.cpus} \
        -o marker_presence.tsv \
        <( gunzip -c ${metaphlan_bt2} )
    metaphlan --input_type ${profile.map_input_type} \
        --index ${profile.index} \
        ${profile.db_option} ${metaphlan_db} \
        --nproc ${task.cpus} \
        -t marker_ab_table \
        -o marker_abundance.tsv \
        <( gunzip -c ${metaphlan_bt2} )
    metaphlan --input_type ${profile.map_input_type} \
        --index ${profile.index} \
        ${profile.db_option} ${metaphlan_db} \
        -t rel_ab_w_read_stats \
        --nproc ${task.cpus} \
        -o marker_rel_ab_w_read_stats.tsv \
        <( gunzip -c ${metaphlan_bt2} )
    gzip *.tsv
    gunzip -c marker_rel_ab_w_read_stats.tsv.gz > marker_rel_ab_w_read_stats.tsv

    cat <<-END_VERSIONS > versions.yml
    versions:
        metaphlan: \$( echo \$(metaphlan --version 2>&1 ) | awk '{print \$3}')
        bowtie2: \$( echo \$(bowtie2 --version 2>&1 ) | awk '{print \$3}')
    END_VERSIONS
    """
}

process sample_to_markers {
    container { params.metaphlan_profiles[params.metaphlan_profile].container }

    label 'profiling'

    publishDir "${params.publish_dir ?: "${params.publish_base_dir}/${workflow.manifest.name}/${workflow.manifest.version}"}/${meta.sample}/${meta.branch ? meta.branch + '/' : ''}strainphlan_markers/", mode: "${params.publish_mode}"

    tag "${meta.sample}"

    cpus 16
    memory "32g"

    input:
    val meta
    path metaphlan_sam
    path metaphlan_db

    output:
    val meta, emit: meta
    path "metaphlan.json.bz2", emit: sample_to_markers_json_bz2
    path ".command*"
    path "versions.yml"

    stub:
    """
    touch metaphlan.json.bz2
    touch .command.run
    touch versions.yml
    """

    script:
    def profile = params.metaphlan_profiles[params.metaphlan_profile]
    """
    sample2markers.py \
        --input ${metaphlan_sam} \
        --input_format sam \
        --database ${metaphlan_db}/${profile.index}.pkl \
        --nprocs ${task.cpus} \
        --output_dir .

    cat <<-END_VERSIONS > versions.yml
    versions:
        sample2markers.py: \$( echo \$(sample2markers.py --version 2>&1 ) | awk '{print \$3}')
    END_VERSIONS
    """
}
