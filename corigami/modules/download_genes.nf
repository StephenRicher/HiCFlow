process DOWNLOAD_GENES {
    tag 'GENCODE v50'

    cpus 1
    memory '1 GB'
    time '2h'

    publishDir "${params.outdir}/reference",
        mode: 'copy',
        pattern: 'gencode.v50.annotation.gff3.gz'

    input:
    val url

    output:
    path 'gencode.v50.annotation.gff3.gz',
        emit: annotation

    script:
    """
    set -euo pipefail

    curl \
        --fail \
        --location \
        --retry 5 \
        --output gencode.v50.annotation.gff3.gz \
        '${url}'

    gzip -t gencode.v50.annotation.gff3.gz
    """
}
