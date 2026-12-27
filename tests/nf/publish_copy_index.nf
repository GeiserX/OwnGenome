/*
    One task that writes data files with their indexes and publishes them as every
    module does, for tests/test_publish_copy_index.sh. The test runs it with the
    pipeline's own nextflow.config. The data files are large and the indexes small,
    so a copy in parallel finishes the indexes first. Each index is a minute newer
    than its data, and both times are years ago, so a time set by the copy shows.
*/
nextflow.enable.dsl = 2

process WRITE_PAIRS {
    tag "$meta.id"

    publishDir { "${params.outdir}/${meta.id}/pairs" }, mode: params.publish_dir_mode, overwrite: true

    input:
    val(meta)

    output:
    tuple val(meta), path("*.bam"), path("*.vcf.gz"), path("*.cram"), path("*.{bai,tbi,crai}"), emit: pairs

    script:
    """
    for f in ${meta.id}_sorted.bam ${meta.id}.vcf.gz ${meta.id}.cram; do
        { echo "data of \$f"; head -c 60000000 /dev/zero; } > "\$f"
        case "\$f" in *.bam) i="\$f.bai" ;; *.cram) i="\$f.crai" ;; *) i="\$f.tbi" ;; esac
        echo "index of \$f" > "\$i"
        TZ=UTC0 touch -t 202001020304.05 "\$f"
        TZ=UTC0 touch -t 202001020305.05 "\$i"
    done
    """
}

workflow {
    WRITE_PAIRS(Channel.of([id: 'made_up']))
}
