process CENTER_ON_SUMMITS {
    tag "${meta.id}"
    label 'process_single'

    conda "bioconda::bedtools=2.31.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bedtools:2.31.1--hf5e1c6e_1':
        'biocontainers/bedtools:2.31.1--hf5e1c6e_1' }"

    input:
    tuple val(meta), path(regions), path(summits)

    output:
    tuple val(meta), path("*_centered.bed"), emit: bed
    path "versions.yml"                    , emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    { grep -v '^track' ${regions} || true; } | cut -f1-3 > regions.bed

    # strongest summit inside each region (summits.bed score is column 5, so column 8 after -wa -wb)
    bedtools intersect -a regions.bed -b ${summits} -wa -wb \\
        | sort -k1,1 -k2,2n -k3,3n -k8,8gr \\
        | awk 'BEGIN{OFS="\\t"} !seen[\$1":"\$2":"\$3]++ {print \$4,\$5,\$6,\$1":"\$2"-"\$3,\$8}' > hit.bed

    # regions with no summit fall back to their midpoint
    bedtools intersect -a regions.bed -b ${summits} -v \\
        | awk 'BEGIN{OFS="\\t"} {m=int((\$2+\$3)/2); print \$1,m,m+1,\$1":"\$2"-"\$3,0}' > miss.bed

    cat hit.bed miss.bed | sort -k1,1 -k2,2n > ${prefix}_centered.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$(bedtools --version | sed 's/bedtools v//')
    END_VERSIONS
    """
}