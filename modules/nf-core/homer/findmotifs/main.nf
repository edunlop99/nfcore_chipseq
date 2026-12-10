process HOMER_FINDMOTIFS {
    tag "${meta.id}"
    label 'process_medium'

    // WARN: Version information not provided by tool on CLI. Please update version string below when bumping container versions.
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/homer:4.11--pl526hc9558a2_3' :
        'biocontainers/homer:4.11--pl526hc9558a2_3' }"

    input:
    tuple val(meta), path(peaks), path(bg)
    path fasta

    output:
    tuple val(meta), path("${prefix}"),                   emit: motifs
    tuple val(meta), path("${prefix}/knownResults.txt"),  emit: known
    path "versions.yml",                                  emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "motifs_${meta.direction}"
    def VERSION = '4.11'
    def bg_arg = bg ? "-bg ${bg}" : ''
    """
    mkdir -p preparsed

    findMotifsGenome.pl \\
        ${peaks} \\
        ${fasta} \\
        ${prefix} \\
        -p ${task.cpus} \\
        -preparsedDir preparsed \\
        ${bg_arg} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        homer: $VERSION
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_motifs"
    """
    mkdir -p ${prefix}
    touch ${prefix}/knownResults.txt
    """
}