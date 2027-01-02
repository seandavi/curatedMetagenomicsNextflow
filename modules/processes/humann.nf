/*
 * HUMAnN functional profiling (ADR-0016, amended by ADR-0018)
 *
 * Per-sample processes, run on the full-depth host-decontaminated reads only,
 * driven by the selected bundle in conf/humann_bundles.config
 * (params.humann_bundle):
 *
 *   metaphlan_for_humann  the bundle's own MetaPhlAn pass, in the container and
 *                         with the CLI options of the bundle's MetaPhlAn profile
 *                         (conf/metaphlan_profiles.config); independent of the
 *                         main taxonomy pass; produces the --taxonomic-profile.
 *                         Runs only when that profile differs from
 *                         params.metaphlan_profile.
 *   humann_reuse_metaphlan
 *                         when the bundle's profile equals the main profile,
 *                         the main pass's full-depth profile is the
 *                         --taxonomic-profile; this publishes a copy under the
 *                         same humann/<bundle>/metaphlan/ path so the
 *                         provenance layout is the same either way
 *   humann                HUMAnN in the bundle's container, consuming it.
 *                         Also emits (unpublished) the reads its nucleotide
 *                         search left unaligned, which `baqlava` profiles
 *                         (ADR-0020).
 *
 * Containers, resources and maxForks are set in the process bodies (as in
 * kraken.nf): the container is bundle-dependent, so it is a closure resolved
 * when a task launches. Output declarations use globs and HUMAnN's native
 * filenames so bundles with a different file set (e.g. HUMAnN 4's
 * `_2_genefamilies` / `_3_reactions` / `_4_pathabundance`) need no change.
 *
 * HUMAnN 4 fixes the path of its gene-to-reaction file when it is imported, from
 * `utility_mapping` in the humann.cfg inside its package; --utility-database
 * changes the folder afterwards but not that path (#141). The image's config
 * names the demo database, so for bundles with a utility database `humann` runs
 * from a task-local copy of the package whose config names the staged one.
 * --utility-database stays, for HUMAnN's own demo-database check.
 *
 * HUMAnN identifies a read by its name, and both mates of a pair arrive here
 * with the same one, so it would share one read's weight between them (#142).
 * `humann` therefore numbers the reads first: a pair counts as two reads, as in
 * HUMAnN's readme. This happens here so that MetaPhlAn's input doesn't change;
 * BAQLaVa gets the numbered names, from HUMAnN's unaligned file.
 *
 * Published under <sample>/humann/<bundle>/ with the profile that drove the
 * stratification under <sample>/humann/<bundle>/metaphlan/.
 */

process humann_reuse_metaphlan {
    publishDir "${params.publish_dir ?: "${params.publish_base_dir}/${workflow.manifest.name}/${workflow.manifest.version}"}/${meta.sample}/humann/${params.humann_bundle}/metaphlan", pattern: "{*.tsv,.command*}", mode: "${params.publish_mode}"

    tag "${meta.sample}"

    cpus 1
    memory { 1.GB * task.attempt }

    input:
    tuple val(meta), path(main_profile)

    output:
    tuple val(meta), path("metaphlan_rel_ab_w_read_stats.tsv"), emit: profile
    path ".command*"

    script:
    """
    cp -L ${main_profile} metaphlan_rel_ab_w_read_stats.tsv
    """

    stub:
    """
    touch metaphlan_rel_ab_w_read_stats.tsv
    touch .command.run
    """
}

process metaphlan_for_humann {
    container { params.metaphlan_profiles[params.humann_bundles[params.humann_bundle].metaphlan_profile].container }

    label 'profiling'

    publishDir "${params.publish_dir ?: "${params.publish_base_dir}/${workflow.manifest.name}/${workflow.manifest.version}"}/${meta.sample}/humann/${params.humann_bundle}/metaphlan", pattern: "{*.tsv,.command*}", mode: "${params.publish_mode}"

    tag "${meta.sample}"

    cpus 16
    memory { 32.GB * task.attempt }

    input:
    val meta
    path fastq
    path metaphlan_db

    output:
    val(meta), emit: meta
    tuple val(meta), path("metaphlan_rel_ab_w_read_stats.tsv"), emit: profile
    path ".command*"
    path "versions.yml", emit: versions

    stub:
    """
    touch metaphlan_rel_ab_w_read_stats.tsv
    touch .command.run
    cat <<-END_VERSIONS > versions.yml
    versions:
        metaphlan_humann: stub
        bowtie2_humann: stub
    END_VERSIONS
    """

    script:
    def profile = params.metaphlan_profiles[params.humann_bundles[params.humann_bundle].metaphlan_profile]
    """
    # OOM kills of bowtie2 exit 137, not 1 (bin/bowtie2_oom_to_137, #107).
    bowtie2_oom_to_137 metaphlan --input_type fastq \\
        --index ${profile.index} \\
        ${profile.db_option} ${metaphlan_db} \\
        --nproc ${task.cpus} \\
        -t rel_ab_w_read_stats \\
        -o metaphlan_rel_ab_w_read_stats.tsv \\
        ${fastq}

    cat <<-END_VERSIONS > versions.yml
    versions:
        metaphlan_humann: \$( echo \$(metaphlan --version 2>&1 ) | awk '{print \$3}')
        bowtie2_humann: \$( echo \$(bowtie2 --version 2>&1 ) | awk '{print \$3}')
    END_VERSIONS
    """
}

process humann {
    container { params.humann_bundles[params.humann_bundle].humann_container }

    label 'functional_profile'

    publishDir "${params.publish_dir ?: "${params.publish_base_dir}/${workflow.manifest.name}/${workflow.manifest.version}"}/${meta.sample}/humann/${params.humann_bundle}", pattern: "{out_*.tsv.gz,.command*}", mode: "${params.publish_mode}"

    tag "${meta.sample}"

    cpus 16
    memory { 48.GB * task.attempt }
    maxForks params.humann_maxforks

    input:
    tuple val(meta), path(fastq), path(taxonomic_profile)
    path chocophlan_db
    path uniref_db
    path utility_mapping_db

    output:
    val(meta), emit: meta
    path "out_*.tsv.gz", emit: tables
    tuple val(meta), path("out_humann_temp/out_bowtie2_unaligned.fa"), emit: unaligned
    path ".command*"
    path "versions.yml", emit: versions

    stub:
    """
    mkdir -p out_humann_temp
    touch out_humann_temp/out_bowtie2_unaligned.fa
    touch out_genefamilies.tsv.gz
    touch out_pathabundance.tsv.gz
    touch out_pathcoverage.tsv.gz
    touch .command.run
    cat <<-END_VERSIONS > versions.yml
    versions:
        humann: stub
    END_VERSIONS
    """

    script:
    def bundle = params.humann_bundles[params.humann_bundle]
    def utility_db = bundle.humann_utility_db_option ? "${bundle.humann_utility_db_option} ${utility_mapping_db}" : ''
    def diamond = bundle.humann_diamond_options ? "--diamond-options '${bundle.humann_diamond_options}'" : ''
    def use_utility_db = bundle.humann_utility_db_option ? """
    # Point HUMAnN's config at the staged utility database (see the header), and
    # stop before the search if its gene-to-reaction file is any other.
    mkdir humann_pkg
    cp -r "\$(python -c 'import humann, os; print(os.path.dirname(humann.__file__))')" humann_pkg/humann
    export PYTHONPATH="\$PWD/humann_pkg"
    humann_config --update database_folders utility_mapping "\$PWD/${utility_mapping_db}"
    python -c 'import os, sys; from humann import config; p = config.pathways_database_part1; print("gene-to-reaction file:", p); ok = os.path.dirname(p) == sys.argv[1] and os.path.isfile(p); sys.exit(None if ok else "not in the staged utility database, or missing (#141)")' "\$PWD/${utility_mapping_db}"
    """ : ''
    """
    ${use_utility_db}
    # Give every read its own name (see the header).
    awk 'NR % 4 == 1 { if (!/^@/) { print "not a 4-line FASTQ at line " NR > "/dev/stderr"; exit 1 }; \$0 = \$1 ":" ++n } 1' ${fastq} > numbered.fastq

    humann -i numbered.fastq \\
        -o '.' \\
        --output-basename out \\
        --verbose \\
        --nucleotide-database ${chocophlan_db} \\
        --taxonomic-profile ${taxonomic_profile} \\
        --protein-database ${uniref_db} \\
        ${utility_db} \\
        ${diamond} \\
        --threads ${task.cpus} || {
        # HUMAnN exits 1 when DIAMOND or Bowtie2 is killed for memory. Exit 137
        # instead, so that the retries with more memory in base.config apply.
        status=\$?
        if grep -rqE --include='*.log' 'died with (<Signals.SIGKILL|signal 9)' .; then exit 137; fi
        exit \$status
    }

    # With no species selected from the taxonomic profile HUMAnN skips the
    # nucleotide search and writes no unaligned file; nothing was depleted, so
    # the reads themselves stand in (FASTA, with the '|<length>' header field
    # BAQLaVa strips from HUMAnN's own file).
    unaligned=out_humann_temp/out_bowtie2_unaligned.fa
    if [ ! -e \$unaligned ]; then
        mkdir -p out_humann_temp
        awk 'NR % 4 == 1 { print ">" substr(\$0, 2) "|0" } NR % 4 == 2' numbered.fastq > \$unaligned
    fi
    rm numbered.fastq

    # Renormalize the gene-family and pathway-abundance tables whatever the
    # HUMAnN release named them (out_genefamilies, out_2_genefamilies, ...).
    for table in out_*genefamilies.tsv out_*pathabundance.tsv; do
        base=\${table%.tsv}
        humann_renorm_table --input \$table --output \${base}_cpm.tsv --units cpm
        humann_renorm_table --input \$table --output \${base}_relab.tsv --units relab
    done

    # Split every table (including pathcoverage/reactions, where present) into
    # stratified and unstratified halves.
    for table in out_*.tsv; do
        humann_split_stratified_table -i \$table -o .
    done

    gzip out_*.tsv

    # The temp folder (SAM, alignments, per-sample index, DIAMOND files) is
    # dead once the tables are written; keep only the unaligned reads the
    # baqlava task reads, and HUMAnN's log (#126).
    find out_humann_temp -type f ! -name out_bowtie2_unaligned.fa ! -name '*.log' -delete
    find out_humann_temp -mindepth 1 -type d -empty -delete
    rm -rf humann_pkg

    cat <<-END_VERSIONS > versions.yml
    versions:
        humann: \$( humann --version 2>&1 | awk '\$1 == "humann" {print \$2; exit}' )
    END_VERSIONS
    """
}
