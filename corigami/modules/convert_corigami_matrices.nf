process CONVERT_CORIGAMI_MATRICES {
    tag "${cellLine}:${clone}:allele${allele}:${chromosome}:${windowStart}"

    cpus 1
    memory '4 GB'
    time '2h'

    publishDir "${params.outdir}/corigami/matrices/${cellLine}/${clone}/allele${allele}",
        mode: 'copy',
        pattern: '*.h5'

    input:
    tuple val(cellLine),
        val(clone),
        val(allele),
        val(chromosome),
        val(windowStart),
        val(deletionStart),
        val(deletionEnd),
        path(wildTypePrediction),
        path(deletionPrediction),
        path(differencePrediction),
        path(metadata)

    val settings

    output:
    tuple val(cellLine),
        val(clone),
        val(allele),
        val(chromosome),
        val(windowStart),
        val(deletionStart),
        val(deletionEnd),
        path("${cellLine}-${clone}-allele${allele}-wild-type.h5"),
        path("${cellLine}-${clone}-allele${allele}-deletion.h5"),
        path("${cellLine}-${clone}-allele${allele}-deletion-minus-WT.h5"),
        path(metadata),
        emit: matrices

    script:
    def prefix = "${cellLine}-${clone}-allele${allele}"

    """
    set -euo pipefail

    python /workflow/scripts/npy_to_hic.py \
        ${wildTypePrediction} \
        ${prefix}-wild-type.h5 \
        --chromosome '${chromosome}' \
        --window-start ${windowStart} \
        --window-size ${settings.windowSize}

    python /workflow/scripts/npy_to_hic.py \
        ${deletionPrediction} \
        ${prefix}-deletion.h5 \
        --chromosome '${chromosome}' \
        --window-start ${windowStart} \
        --window-size ${settings.windowSize}

    python /workflow/scripts/npy_to_hic.py \
        ${differencePrediction} \
        ${prefix}-deletion-minus-WT.h5 \
        --chromosome '${chromosome}' \
        --window-start ${windowStart} \
        --window-size ${settings.windowSize}
    """
}
