process SCORE_LOOP_DIFF {
    tag "${group2.id}-minus-${group1.id}:${region.name}:${resolution}"

    label 'process_medium'

    publishDir "${params.outdir}/differential_loops/${region.name}/${resolution}",
        mode: 'copy',
        pattern: '*.links'

    publishDir "${params.outdir}/logs/score_loop_diff",
        mode: 'copy',
        pattern: '*.log'

    input:
    tuple val(group1),
        val(group2),
        val(region),
        val(resolution),
        path(subtractionMatrix),
        path(group1Loops),
        path(group2Loops)

    output:
    tuple val(group1),
        val(group2),
        val(region),
        val(resolution),
        path("${group2.id}-minus-${group1.id}-${region.name}-${resolution}.links"),
        emit: scored

    path "${group2.id}-minus-${group1.id}-${region.name}-${resolution}.score_loop_diff.log",
        emit: logs

    script:
    def prefix = "${group2.id}-minus-${group1.id}-${region.name}-${resolution}"

    """
    set -euo pipefail

    export NUMEXPR_MAX_THREADS=1

    python /opt/hicflow/workflow/scripts/score_loop_diff.py \
        ${group1Loops} \
        ${group2Loops} \
        --matrix ${subtractionMatrix} \
        --output ${prefix}.links \
        > ${prefix}.score_loop_diff.log \
        2>&1
    """
}
