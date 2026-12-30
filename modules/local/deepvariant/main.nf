/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    DEEPVARIANT — Small variants from the BAM: a VCF and a gVCF
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    run_deepvariant with the flags of scripts/03-deepvariant.sh: the model
    of --model_type (WGS, or WES for an exome, as the script's MODEL_TYPE),
    the sample name from the samplesheet, one shard per CPU, and a gVCF
    beside the VCF. The gVCF also records where the sample matches the
    reference; PRS and PharmCAT read their hom-ref genotypes from it.

    Sex: for a male sample chrX and chrY are called haploid outside the
    pseudoautosomal regions (assets/par_grch38.bed), so no impossible
    heterozygous call is made there. A female sample is diploid everywhere.
    main.nf requires the sex on every row this process calls. INDEXCOV has
    checked it against the BAM before this runs; an exome's check is
    somalier's (SAMPLE_QC), which runs beside this.

    --intervals (the script's INTERVALS) limits calling to space-separated
    regions, passed to --regions. An exome is called on the regions of
    --capture_bed instead (main.nf refuses both): reads outside the capture
    are off-target strays, and DeepVariant's exome model is trained on the
    targets.

    --deepvariant_gpu (conf/deepvariant_gpu.config) runs the -gpu image of
    the same release with the GPU; call_variants is the stage that uses it.
    The task first checks that the container sees an NVIDIA GPU and stops
    with a clear message when it does not: without one the -gpu image would
    quietly run call_variants on the CPU.

    Equivalent to: scripts/03-deepvariant.sh
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// The model and the regions, written once: the script passes them and the
// stub prints them, so tests/e2e/nf-exome-1-stub.sh checks what runs.
def deepvariant_model() {
    return "--model_type=${params.model_type}"
}

// The regions of --intervals on one line with single spaces, '' for none. Each
// is a contig or contig:start-end, 1-based and inclusive, and anything else
// stops the run before its first task. region_list of scripts/lib/common.sh is
// the same rule for the scripts, and tests/test_region_list.sh holds the two
// together. Nextflow gives an --intervals without a value as the text 'true',
// which could be a contig's name. The line goes into a task's script between double quotes: no
// character that a shell reads there gets through.
def region_list(value) {
    def regions = value == null || value == false ? [] : value.toString().tokenize()
    regions.each { r ->
        if ((r =~ /\.[Bb][Ee][Dd](\.[Bb]?[Gg][Zz])?(:|$)/).find()) {
            error "--intervals: '${r}' is a BED, and DeepVariant's regions are contigs or contig:start-end. The BED " +
                  "of a capture kit goes in --capture_bed."
        }
        def range = (r =~ /^.+:([0-9]+|[0-9]{1,3}(,[0-9]{3})+)-([0-9]+|[0-9]{1,3}(,[0-9]{3})+)$/)
        def ends = range.matches() ? [range.group(1), range.group(3)].collect { n -> n.replace(',', '').toBigInteger() } : [1, 1]
        if (r ==~ /^(true|false)$/ || !(r ==~ /^(HLA-[A-Z0-9]+\*[0-9A-Z:]+|[A-Za-z0-9_.][A-Za-z0-9_.-]*)(:([0-9]+|[0-9]{1,3}(,[0-9]{3})+)-([0-9]+|[0-9]{1,3}(,[0-9]{3})+))?$/) || ends[0] < 1 || ends[1] < ends[0]) {
            error "--intervals: '${r}' is not a region. Give contigs or contig:start-end (1-based, the start not " +
                  "after the end), with spaces between them: \"chr20:10000001-10500000 chr22\"."
        }
    }
    return regions.join(' ')
}

// An exome's capture BED, else --intervals, else the whole genome ('')
def deepvariant_regions(capture_bed) {
    def regions = region_list(params.intervals)
    return capture_bed ? "--regions ${capture_bed}" : (regions ? "--regions \"${regions}\"" : '')
}

// With --deepvariant_gpu, the lines that run before run_deepvariant: the
// GPUs the container sees, or a stop when TensorFlow, which call_variants
// runs on, sees none (nvidia-smi lists every GPU of --gpus all, TensorFlow
// only those CUDA_VISIBLE_DEVICES names). Without the switch, nothing, so
// the CPU task's script (and its -resume hash) stays as it was. gpu is
// task.ext.gpu, which conf/deepvariant_gpu.config sets: when the param is
// true but that file was not read (the param came from a -c config, read
// after nextflow.config chose its includes), the task has the CPU image, so
// it stops and says where to set the param.
def deepvariant_gpu_check(gpu) {
    if (params.deepvariant_gpu.toString() != 'true') {
        return ''
    }
    if (!gpu) {
        return '''echo "ERROR: --deepvariant_gpu is true, but conf/deepvariant_gpu.config was not read, so this task has the CPU image." >&2
    echo "  Set it on the command line (--deepvariant_gpu) or in -params-file; a -c config is read too late to switch the image." >&2
    exit 1
    '''
    }
    return '''if ! nvidia-smi -L > gpus.txt 2>&1; then
        cat gpus.txt >&2
        echo "ERROR: --deepvariant_gpu: the DeepVariant container sees no NVIDIA GPU (nvidia-smi -L failed)." >&2
        echo "  It needs an NVIDIA driver for CUDA 12.3 or newer and the NVIDIA Container Toolkit set up for Docker;" >&2
        echo "  docker run --rm --gpus all ubuntu nvidia-smi must list the GPU. Or run without --deepvariant_gpu." >&2
        exit 1
    fi
    cat gpus.txt
    tf_gpus=$( { python3 -c 'import tensorflow as tf; print(len(tf.config.list_physical_devices("GPU")))' 2> tf.txt || true; } | tail -n 1)
    if [ "${tf_gpus:-0}" = 0 ]; then
        tail -n 5 tf.txt >&2
        echo "ERROR: --deepvariant_gpu: TensorFlow sees no GPU (CUDA_VISIBLE_DEVICES='${CUDA_VISIBLE_DEVICES-}'), so call_variants would run on the CPU." >&2
        echo "  CUDA_VISIBLE_DEVICES must name GPUs nvidia-smi lists above (0, or 0,1)." >&2
        exit 1
    fi
    rm -f gpus.txt tf.txt
    '''
}

// With --deepvariant_gpu, call_variants starts one writer process per host CPU
// (up to 16) and ignores the task's cpus; this caps them at task.cpus. Without
// it, nothing, as above.
def deepvariant_gpu_flags(gpu, cpus) {
    return params.deepvariant_gpu.toString() == 'true' && gpu ? " --call_variants_extra_args=writer_threads=${cpus}" : ''
}

process DEEPVARIANT {
    tag "$meta.id"
    label 'process_high'

    publishDir { "${params.outdir}/${meta.id}/vcf" }, mode: params.publish_dir_mode, overwrite: true, saveAs: { fn -> meta.realigned ? null : fn }
    publishDir { "${params.outdir}/${meta.id}/vcf" }, mode: (params.publish_dir_mode in ['symlink', 'rellink'] ? 'copy' : params.publish_dir_mode), overwrite: true, saveAs: { fn -> meta.realigned ? fn : null }

    input:
    tuple val(meta), path(bam), path(bai)
    path(reference)
    path(reference_fai)  // staged beside the FASTA
    path(par_bed)
    path(capture_bed)    // --capture_bed with --model_type WES, or []
    path validator

    output:
    tuple val(meta), path("${meta.id}.vcf.gz"), path("${meta.id}.vcf.gz.tbi"),     emit: vcf
    tuple val(meta), path("${meta.id}.g.vcf.gz"), path("${meta.id}.g.vcf.gz.tbi"), emit: gvcf
    path "${meta.id}.g.vcf.gz.pair.tsv",                                         emit: provenance
    path "versions.yml",                                                          emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def haploid = meta.sex == 'male' ? "--haploid_contigs=chrX,chrY --par_regions_bed=${par_bed}" : ''
    def regions = deepvariant_regions(capture_bed)
    """
    ${deepvariant_gpu_check(task.ext.gpu)}/opt/deepvariant/bin/run_deepvariant \\
        ${deepvariant_model()} \\
        --ref=${reference} \\
        --reads=${bam} \\
        --output_vcf=${meta.id}.vcf.gz \\
        --output_gvcf=${meta.id}.g.vcf.gz \\
        --intermediate_results_dir=deepvariant_tmp \\
        --sample_name=${meta.id} \\
        --num_shards=${task.cpus} \\
        ${haploid} \\
        ${regions}${deepvariant_gpu_flags(task.ext.gpu, task.cpus)}
    bash "${validator}" record-pair DeepVariant "\${PWD##*/}" \\
        "Both outputs from this Nextflow DEEPVARIANT task (${params.model_type})" \\
        ${meta.id}.vcf.gz ${meta.id}.vcf.gz.tbi ${meta.id}.g.vcf.gz ${meta.id}.g.vcf.gz.tbi \\
        > ${meta.id}.g.vcf.gz.pair.tsv
    rm -rf deepvariant_tmp

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        deepvariant: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    // The stub prints the options the script passes (tests/e2e/nf-exome-1-stub.sh reads them).
    """
    echo "run_deepvariant options: ${deepvariant_model()} ${deepvariant_regions(capture_bed)}"
    echo | gzip > ${meta.id}.vcf.gz
    echo | gzip > ${meta.id}.g.vcf.gz
    touch ${meta.id}.vcf.gz.tbi ${meta.id}.g.vcf.gz.tbi ${meta.id}.g.vcf.gz.pair.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        deepvariant: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
