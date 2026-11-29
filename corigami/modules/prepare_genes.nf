process PREPARE_GENES {
    tag 'GENCODE v50'

    cpus 1
    memory '2 GB'
    time '2h'

    publishDir "${params.outdir}/reference",
        mode: 'copy',
        pattern: 'gencode.v50.genes.bed12'

    input:
    path annotation

    output:
    path 'gencode.v50.genes.bed12',
        emit: genes

    script:
    """
    set -euo pipefail

    python /workflow/scripts/prepare_genes.py \
        ${annotation} \
        gencode.v50.genes.bed12
    """
}
