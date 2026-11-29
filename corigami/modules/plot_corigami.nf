process PLOT_CORIGAMI {
    tag "${cellLine}:${clone}:allele${allele}"

    cpus 1
    memory '4 GB'
    time '2h'

    publishDir "${params.outdir}/corigami/plots/${cellLine}/${clone}/allele${allele}",
        mode: 'copy',
        pattern: '*.svg'

    publishDir "${params.outdir}/corigami/plots/${cellLine}/${clone}/allele${allele}/configs",
        mode: 'copy',
        pattern: '*.ini'

    publishDir "${params.outdir}/corigami/plots/${cellLine}/${clone}/allele${allele}/logs",
        mode: 'copy',
        pattern: '*.log'

    input:
    tuple val(cellLine),
        val(clone),
        val(allele),
        val(chromosome),
        val(windowStart),
        val(deletionStart),
        val(deletionEnd),
        path(wildTypeMatrix),
        path(deletionMatrix),
        path(differenceMatrix),
        path(metadata),
        path(ctcf),
        path(atac)

    path genes
    val settings

    output:
    tuple val(cellLine),
        val(clone),
        val(allele),
        path("${cellLine}-${clone}-allele${allele}-wild-type.svg"),
        path("${cellLine}-${clone}-allele${allele}-deletion.svg"),
        path("${cellLine}-${clone}-allele${allele}-deletion-minus-WT.svg"),
        emit: plots

    path '*.ini', emit: configs
    path '*.plot_corigami.log', emit: logs

    script:
    def prefix = "${cellLine}-${clone}-allele${allele}"
    def windowEnd = windowStart + settings.windowSize

    """
    set -euo pipefail

    exec > ${prefix}.plot_corigami.log 2>&1

    read -r prediction_vmin prediction_vmax difference_limit < <(
        python -c "
import json
with open('${metadata}', encoding='utf-8') as handle:
    metadata = json.load(handle)
print(
    metadata['prediction_vmin'],
    metadata['prediction_vmax'],
    metadata['difference_colour_limit'],
)
"
    )

    printf '%s\\t%s\\t%s\\n' \
        '${chromosome}' \
        '${deletionStart}' \
        '${deletionEnd}' \
        > ${prefix}-deletion.bed

    python /workflow/scripts/generate_config.py \
        --matrix ${wildTypeMatrix} \
        --colourmap '${settings.predictionColourmap}' \
        --vMin "\${prediction_vmin}" \
        --vMax "\${prediction_vmax}" \
        --depth ${settings.windowSize} \
        --track 'bigwig,CTCF,${ctcf},3' \
        --track 'bigwig,ATAC,${atac},3' \
        --genes 'Genes,${genes},3' \
        --vLines ${prefix}-deletion.bed \
        > ${prefix}-wild-type.ini

    pyGenomeTracks \
        --tracks ${prefix}-wild-type.ini \
        --region '${chromosome}:${windowStart + 1}-${windowEnd}' \
        --outFileName ${prefix}-wild-type.svg \
        --title '${cellLine} predicted wild type' \
        --dpi ${settings.dpi}

    python /workflow/scripts/generate_config.py \
        --matrix ${deletionMatrix} \
        --colourmap '${settings.predictionColourmap}' \
        --vMin "\${prediction_vmin}" \
        --vMax "\${prediction_vmax}" \
        --depth ${settings.windowSize} \
        --track 'bigwig,CTCF,${ctcf},3' \
        --track 'bigwig,ATAC,${atac},3' \
        --genes 'Genes,${genes},3' \
        --vLines ${prefix}-deletion.bed \
        > ${prefix}-deletion.ini

    pyGenomeTracks \
        --tracks ${prefix}-deletion.ini \
        --region '${chromosome}:${windowStart + 1}-${windowEnd}' \
        --outFileName ${prefix}-deletion.svg \
        --title '${cellLine} ${clone} allele ${allele} predicted deletion' \
        --dpi ${settings.dpi}

    python /workflow/scripts/generate_config.py \
        --compare \
        --matrix ${differenceMatrix} \
        --colourmap '${settings.differenceColourmap}' \
        --vMin "-\${difference_limit}" \
        --vMax "\${difference_limit}" \
        --depth ${settings.windowSize} \
        --track 'bigwig,CTCF,${ctcf},3' \
        --track 'bigwig,ATAC,${atac},3' \
        --genes 'Genes,${genes},3' \
        --vLines ${prefix}-deletion.bed \
        > ${prefix}-deletion-minus-WT.ini

    pyGenomeTracks \
        --tracks ${prefix}-deletion-minus-WT.ini \
        --region '${chromosome}:${windowStart + 1}-${windowEnd}' \
        --outFileName ${prefix}-deletion-minus-WT.svg \
        --title '${cellLine} ${clone} allele ${allele}: deletion - WT; positive = stronger after deletion, negative = weaker after deletion' \
        --dpi ${settings.dpi}
    """
}
