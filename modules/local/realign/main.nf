// Only this task needs a private copy of an unindexed matching BAM.
process PRIVATE_BAI {
    tag "$meta.id"
    label 'process_medium'

    input:
    tuple val(meta), path(bam, stageAs: 'source/input.bam')

    output:
    tuple val(meta), path("private/${meta.id}_sorted.bam"), path("private/${meta.id}_sorted.bam.bai"), path('handoff.sha256'), emit: bam
    path 'versions.yml', emit: versions

    script:
    """
    mkdir private
    cp source/input.bam private/${meta.id}_sorted.bam
    chmod a-w private/${meta.id}_sorted.bam
    samtools index -@ ${task.cpus} private/${meta.id}_sorted.bam
    sha256sum private/${meta.id}_sorted.bam private/${meta.id}_sorted.bam.bai | cut -d' ' -f1 > handoff.sha256
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    mkdir private
    touch private/${meta.id}_sorted.bam{,.bai}
    sha256sum private/${meta.id}_sorted.bam private/${meta.id}_sorted.bam.bai | cut -d' ' -f1 > handoff.sha256
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

// Remove local UR fallback before any slice is read. Never forward inherited
// htslib search paths. The fetcher has no access to these task inputs.
def cram_decoder() {
    '''
    mkdir private
    export REF_PATH="$PWD/private/%s" REF_CACHE="$PWD/private/%s"
    samtools view -H --no-PG source/* |
      awk -F '\\t' -v OFS='\\t' '$1=="@SQ" {
        line=$1; for(i=2;i<=NF;i++) if($i !~ /^UR:/) line=line OFS $i
        print line; next
      } {print}' > clean.header
    test -s clean.header
    opts=()
    if awk '/^@PG/ {last=$0} END {exit !(last~/store_md=1/ && last~/store_nm=1/)}' clean.header; then
        opts+=(--input-fmt-option decode_md=0)
    fi
    : > local.dict
    if [ -d decode ]; then
        refs=(decode/*)
        samtools faidx --fai-idx local.fai "${refs[0]}"
        cmp local.fai "${refs[0]}.fai"
        samtools dict "${refs[0]}" > local.dict
        opts+=(--reference "${refs[0]}")
    fi
    awk -F '\\t' '$1=="@SQ" {
        sn=md=""; for(i=2;i<=NF;i++) {
            if($i~/^SN:/) sn=substr($i,4)
            if($i~/^M5:/) md=tolower(substr($i,4))
        }
        if(FILENAME=="local.dict") {known[sn]=md; next}
        if(sn in known) {
            if(md!="" && known[sn]!=md) {
                print "Wrong CRAM FASTA for " sn ", required " md ". Supply --cram_ref or paired FASTQs." > "/dev/stderr"
                exit 1
            }
        } else if(!seen[md]++) print sn "\\t" md
    }' local.dict clean.header > required
    decode_cram() {
        samtools reheader -P clean.header source/* | samtools view -u "${opts[@]}" -
    }
    '''
}

process PROBE_CRAM_REF {
    tag "$meta.id"
    label 'process_medium'

    input:
    tuple val(meta), val(key), path(source, stageAs: 'source/input.cram'), path(decode, stageAs: 'decode/*')

    output:
    tuple val(meta), val(key), path('missing'), emit: missing
    path 'versions.yml', emit: versions

    script:
    """
    ${cram_decoder()}
    : > missing
    if ! decode_cram >/dev/null 2>probe; then
        if ! grep -Eiq 'failed to (populate|get|load|fetch) (the )?ref|unable to (get|find|fetch) (the )?ref|no reference found|reference .*not found' probe ||
            grep -Eiq 'mismatch|truncat|CRC|corrupt' probe || [ ! -s required ]; then
            echo 'CRAM decoding failed. Check --cram_ref or supply paired FASTQs.' >&2
            exit 1
        fi
        while IFS=\$'\\t' read -r sn md; do
            [[ \$md =~ ^[0-9a-f]{32}\$ ]] || { echo "Invalid M5 for \$sn. Supply --cram_ref or paired FASTQs." >&2; exit 1; }
            echo "\$md" >> missing
        done < required
    fi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    echo 00000000000000000000000000000000 > missing
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process FETCH_CRAM_REF {
    label 'process_single'

    input:
    val digests

    output:
    tuple val(digests), path('md5'), emit: bases
    path 'versions.yml', emit: versions

    script:
    """
    mkdir md5
    for md in ${digests.join(' ')}; do
        [[ \$md =~ ^[0-9a-f]{32}\$ ]]
        htsfile --copy "https://www.ebi.ac.uk/ena/cram/md5/\$md" part
        test -s part
        test "\$(LC_ALL=C tr -d '[:upper:]' < part | wc -c)" -eq 0
        echo "\$md  part" | md5sum -c -
        mv part "md5/\$md"
    done
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools_https: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    mkdir md5
    touch md5/fixture
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools_https: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process RECOVER_READS {
    tag "$meta.id"
    label 'process_high'

    input:
    tuple val(meta), val(key), val(policy), path(source, stageAs: 'source/*'), path(decode, stageAs: 'decode/*'), path(bases)

    output:
    tuple val(meta), val(key), val(policy), path('reads'), path('extract.tsv'), emit: reads
    path 'versions.yml', emit: versions

    script:
    def cram = policy.kind == 'cram'
    """
    mkdir reads
    ${cram ? cram_decoder() : ''}
    if [ -d md5 ]; then
        while IFS=\$'\\t' read -r sn md; do
            [[ \$md =~ ^[0-9a-f]{32}\$ ]]
            echo "\$md  md5/\$md" | md5sum -c -
            ln -s "\$PWD/md5/\$md" "private/\$md"
        done < required
    fi
    ${cram ? 'decode_cram' : 'samtools view -u source/*'} |
        samtools collate -u -O -T reads/spill - |
        samtools view -h - |
        og setup realign route reads ${meta.id} > extract.tsv || {
            echo 'Check the CRAM FASTA and the paired reads. Supply --cram_ref or complete paired FASTQs.' >&2
            if [ -s required ]; then head -1 required >&2; fi
            exit 1
        }
    test -s extract.tsv
    while IFS= read -r row; do
        g=\${row%%\$'\\t'*}
        [[ \$g =~ ^g[0-9]+\$ ]]
        printf '%s\\n' "\$row" > "reads/\$g/group.tsv"
    done < extract.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    for g in ${meta.id == 'stub_realign' ? 'g00 g01' : 'g00'}; do
        mkdir -p reads/\$g
        touch reads/\$g/{R1,R2}.fq.gz reads/\$g/group.tsv
        echo "\$g" >> extract.tsv
    done
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

// The receipt follows the same field order as standalone step 03.
def build_index(aligner, prefix, image, cpus) {
    def bwa = aligner == 'bwamem2'
    def cmd = bwa ? 'bwa-mem2 index -p "$prefix" "$ref"' : 'minimap2 -x sr -t ' + cpus + ' -d "$prefix" "$ref"'
    """
    mkdir idx
    refs=(target/*)
    ref="\${refs[0]}"
    prefix=idx/${prefix}
    ${cmd}
    if ${bwa}; then md5sum "\$ref" | cut -d' ' -f1 > "\$prefix.bwa-mem2.md5"; fi
    {
        printf '%s\\n' '${image}' '${bwa ? 'mem-K100000000' : 'sr'}'
        sha256sum "\$ref" "\$ref.fai" | cut -d' ' -f1
        for x in ${bwa ? '.0123 .amb .ann .pac .bwt.2bit.64' : "''"}; do
            test -s "\$prefix\$x"
            sha256sum "\$prefix\$x" | cut -d' ' -f1
        done
    } > "\$prefix.realign.sha256"
    """
}

process REALIGN_INDEX {
    label 'process_high'

    input:
    tuple val(preset), val(prefix), path(reference, stageAs: 'target/*'), path(fai, stageAs: 'target/*'), val(target_sha)

    output:
    tuple val(preset), path('idx/*'), emit: index
    path 'versions.yml', emit: versions

    script:
    """
    test "\$(sha256sum target/* | cut -d' ' -f1 | sha256sum | cut -d' ' -f1)" = "${target_sha}"
    ${build_index(preset, prefix, task.container, task.cpus)}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    mkdir idx
    touch idx/${prefix}{,.realign.sha256}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process BWA_REALIGN_INDEX {
    label 'process_high'

    input:
    tuple val(preset), val(prefix), path(reference, stageAs: 'target/*'), path(fai, stageAs: 'target/*'), val(target_sha)

    output:
    tuple val(preset), path('idx/*'), emit: index
    path 'versions.yml', emit: versions

    script:
    """
    test "\$(sha256sum target/* | cut -d' ' -f1 | sha256sum | cut -d' ' -f1)" = "${target_sha}"
    ${build_index(preset, prefix, task.container, task.cpus)}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwamem2: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    mkdir idx
    touch idx/${prefix}{.0123,.realign.sha256}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwamem2: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process REALIGN_FASTP {
    tag "${meta.id}:${g}"
    label 'process_medium'

    input:
    tuple val(meta), val(key), val(g), val(policy), path(raw, stageAs: 'raw')

    output:
    tuple val(meta), val(key), val(g), val(policy), path('trimmed'), path('trimmed/fastp.json'), emit: reads
    path 'versions.yml', emit: versions

    script:
    """
    mkdir trimmed
    cp raw/group.tsv trimmed/
    awk -F '\\t' '{print \$11 "  raw/R1.fq.gz"; print \$13 "  raw/R2.fq.gz"}' raw/group.tsv | sha256sum -c -
    fastp -i raw/R1.fq.gz -I raw/R2.fq.gz -o trimmed/R1.fq.gz -O trimmed/R2.fq.gz \\
        --detect_adapter_for_pe --qualified_quality_phred 20 --cut_tail --cut_mean_quality 20 \\
        --length_required 36 -g -R ${meta.id} -j trimmed/fastp.json -h fastp.html -w ${task.cpus}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    mkdir trimmed
    touch trimmed/{R1.fq.gz,R2.fq.gz,group.tsv,fastp.json}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

def check_index(bwa) {
    """
    proof=(idx/*.realign.sha256)
    test "\${#proof[@]}" = 1
    prefix=\${proof[0]%.realign.sha256}
    {
        head -4 "\${proof[0]}"
        for x in ${bwa ? '.0123 .amb .ann .pac .bwt.2bit.64' : "''"}; do
            test -s "\$prefix\$x"
            sha256sum "\$prefix\$x" | cut -d' ' -f1
        done
    } | cmp - "\${proof[0]}"
    """
}

// BWA-MEM2 has its own image. The offline samtools task below consumes
// its compressed stream and applies the same checks as for minimap2.
process BWA_REALIGN_SAM {
    tag "${meta.id}:${g}"
    label 'process_high'

    input:
    tuple val(meta), val(key), val(g), path(reads, stageAs: 'pairs'), path(index, stageAs: 'idx/*')

    output:
    tuple val(meta), val(key), val(g), path('bwa.gz'), emit: sam
    path 'versions.yml', emit: versions

    script:
    """
    ${check_index(true)}
    rg=\$(cut -f3 pairs/group.tsv)
    bwa-mem2 mem -t ${task.cpus} -K 100000000 -Y -R "\$rg" "\$prefix" pairs/R1.fq.gz pairs/R2.fq.gz | gzip -1 > bwa.gz
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwamem2: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch bwa.gz
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwamem2: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process REALIGN_RG {
    tag "${meta.id}:${g}"
    label 'process_high'

    input:
    tuple val(meta), val(key), val(g), val(policy), path(reads, stageAs: 'pairs'), path(json, stageAs: 'report.json'),
          path(index, stageAs: 'idx/*'), path(bwa_stream)

    output:
    tuple val(meta), val(key), val(g), path("${g}.shard"), emit: shard
    path 'versions.yml', emit: versions

    script:
    def bwa = policy.aligner == 'bwamem2'
    def align = bwa ? 'gzip -dc bwa.gz' : 'minimap2 -t ' + task.cpus + ' -a -x sr -Y -R "$rg" "$prefix" pairs/R1.fq.gz pairs/R2.fq.gz'
    """
    ${check_index(bwa)}
    if [ '${policy.index_proof}' != '-' ]; then
        test "\$(sha256sum "\${proof[0]}" | cut -d' ' -f1)" = '${policy.index_proof}'
    fi
    dir=${g}.shard
    mkdir "\$dir"
    IFS=\$'\\t' read -r id token rg original p q n single other left lh right rh < pairs/group.tsv
    [[ \$id == ${g} && \$token =~ ^[0-9]+\$ && \$single == 0 && \$other == 0 ]]
    (( p - q == 2 * n && n > 0 ))
    kept=\$n
    if ${policy.trim}; then
        cmp pairs/fastp.json report.json
        kept=\$(og setup realign trimmed pairs "\$n")
        cp report.json "\$dir/${g}.fastp.json"
    else
        printf '%s  pairs/R1.fq.gz\\n%s  pairs/R2.fq.gz\\n' "\$lh" "\$rh" | sha256sum -c -
    fi
    (( kept > 0 && kept <= n ))
    bam="\$dir/${g}.sorted.bam"
    ${align} |
        awk -v lib="\$token" '/^@/ {print; next} {print \$0 "\\tZL:Z:" lib}' |
        samtools fixmate -@ ${task.cpus} -u -m - - |
        samtools sort -@ ${task.cpus} -m 1G -T spill -o "\$bam" -
    test "\$(samtools view -c -F 0x900 "\$bam")" -eq "\$((2*kept))"
    test "\$(samtools view -c -f 1 -F 0x900 "\$bam")" -eq "\$((2*kept))"
    printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "\$id" "\$token" "\$p" "\$q" "\$n" "\$kept" "\$single" "\$other" > "\$dir/${g}.counts.tsv"
    sha256sum "\${proof[0]}" | cut -d' ' -f1 > "\$dir/index.sha256"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2_samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    mkdir ${g}.shard
    touch ${g}.shard/${g}.{sorted.bam,counts.tsv}
    if ${policy.trim}; then touch ${g}.shard/${g}.fastp.json; fi
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2_samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

def bundle_manifest() {
    '''
    digest() { sha256sum "$1" | cut -d' ' -f1; }
    manifest() {
        b=$(digest "$bam")
        i=$(digest "$bam.bai")
        t=$(digest "$counts")
        printf '{"version":1,"key":"%s","sample":"%s","aligner":"%s","index":"%s","bam":"%s","bai":"%s","counts":"%s"}\\n' \\
            "$key" "$sample" "$aligner" "$index" "$b" "$i" "$t"
    }
    '''
}

process FINALIZE_REALIGN {
    tag "$meta.id"
    label 'process_high'

    input:
    tuple val(meta), val(key), val(aligner), val(ordinals), path(shards)

    output:
    tuple val(meta), val(key), path("${meta.id}_sorted.bam"), path("${meta.id}_sorted.bam.bai"),
          path("${meta.id}_read_count.tsv"), path('manifest.json'), emit: bundle
    path 'versions.yml', emit: versions

    script:
    """
    ${bundle_manifest()}
    sample=${meta.id} key=${key} aligner=${aligner}
    bam=${meta.id}_sorted.bam counts=${meta.id}_read_count.tsv
    parts=()
    : > groups
    index=\$(cat g00.shard/index.sha256)
    for g in ${ordinals.join(' ')}; do
        test "\$(cat "\$g.shard/index.sha256")" = "\$index"
        parts+=("\$g.shard/\$g.sorted.bam")
        cat "\$g.shard/\$g.counts.tsv" >> groups
    done
    if (( \${#parts[@]} == 1 )); then cat "\${parts[0]}"
    else samtools merge -u -O BAM -o - "\${parts[@]}"; fi |
        samtools markdup -@ ${task.cpus} --barcode-tag ZL -S --write-index -T mark - "\$bam##idx##\$bam.bai"
    # markdup can close the index before it finishes flushing the BAM.
    test -s "\$bam.bai"
    touch -c "\$bam.bai"
    observed=\$(samtools view -c -F 0x900 "\$bam")
    awk -F '\\t' -v n="\$observed" -v OFS='\\t' '
        {p+=\$3; q+=\$4; lost+=\$5-\$6}
        END {
            if(n<=0 || n!=p-q-2*lost) exit 1
            print "key","value"; print "input_reads",n; print "input_source","recovery"
            print "primary_records",n; print "missing_reads",0; print "read_count_check","ok"
            print "source_primaries",p; print "qc_failed",q; print "discarded_pairs",lost
            print "singletons",0; print "other",0
        }' groups > "\$counts"
    awk -F '\\t' '{print \$1 "_library\\t" \$2 "\\n" \$1 "_primaries\\t" \$3 "\\n" \$1 "_qc_failed\\t" \$4 "\\n" \$1 "_pairs\\t" \$5 "\\n" \$1 "_retained\\t" \$6 "\\n" \$1 "_singletons\\t" \$7 "\\n" \$1 "_other\\t" \$8}' groups >> "\$counts"
    manifest > manifest.json
    chmod a-w "\$bam"
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_sorted.bam{,.bai} ${meta.id}_read_count.tsv
    echo '{}' > manifest.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process VERIFY_REALIGN {
    tag "${identity[0]}"
    label 'process_high'
    cache 'deep'

    input:
    tuple val(identity), path(manifest, stageAs: 'manifest.json'), path(bam, stageAs: 'bundle/sorted.bam'),
          path(bai, stageAs: 'bundle/sorted.bam.bai'), path(counts, stageAs: 'bundle/read_count.tsv'),
          val(source_sha), path(source, stageAs: 'source/input'), val(aligner), val(target_sha)
    path(reference, stageAs: 'target/*')
    path(fai, stageAs: 'target/*')
    path(dict, stageAs: 'dict/*')
    path validator

    output:
    tuple val(identity), path('verified.tsv'), path("${identity[0]}_sorted.bam"),
          path("${identity[0]}_sorted.bam.bai"), path("${identity[0]}_read_count.tsv"), emit: verified
    path 'versions.yml', emit: versions

    script:
    """
    ${bundle_manifest()}
    sample=${identity[0]} key=${identity[1]} aligner=${aligner}
    bam=${identity[0]}_sorted.bam counts=${identity[0]}_read_count.tsv
    # Use the same sample names for fresh work and a stored generation.
    for name in sorted.bam sorted.bam.bai read_count.tsv; do
        src="bundle/\$name" dest="\${sample}_\$name"
        if ! ln -L "\$src" "\$dest" 2>/dev/null; then
            need=\$(( (\$(wc -c < "\$src") * 6 / 5 + 1023) / 1024 ))
            free=\$(df -Pk . | awk 'END {print \$4}')
            (( free >= need )) || { echo "Need \$need KiB, have \$free KiB" >&2; exit 1; }
            cp -p "\$src" "\$dest"
        fi
    done
    test "\$(sha256sum target/* | cut -d' ' -f1 | sha256sum | cut -d' ' -f1)" = "${target_sha}"
    test "\$(digest manifest.json)" = "${identity[2]}"
    test "\$(digest source/input)" = "${source_sha}"
    index=\$(sed -n 's/.*"index":"\\([0-9a-f]*\\)".*/\\1/p' manifest.json)
    [[ \$index =~ ^[0-9a-f]{64}\$ ]]
    manifest > verified.json
    cmp verified.json manifest.json
    refs=(target/*)
    bash input-validation.sh alignment "\$bam" "\${refs[0]}" "\${refs[0]}.fai" "" WGS
    samtools view -c "\$bam" "\$(awk 'NR==1 {print \$1 ":1-1"}' "\${refs[0]}.fai")" >/dev/null
    samtools view -h "\$bam" | awk -F '\\t' -v sm="\$sample" '
      FILENAME == ARGV[1] {
        split(\$1,k,"_")
        if(k[2]=="library") lib[k[1]]=\$2
        if(k[2]=="retained") pairs[k[1]]=\$2
        if(\$1=="primary_records") expect=\$2
        next
      }
      /^@RG\\t/ {
        id=sample=""
        for(i=2;i<=NF;i++) {
          if(\$i~/^ID:/) id=substr(\$i,4)
          if(\$i~/^SM:/) sample=substr(\$i,4)
        }
        if(sample!=sm || !(id in lib) || seen[id]++) bad=1
        next
      }
      /^@/ {next}
      {
        id=token=""
        for(i=12;i<=NF;i++) {
          if(\$i~/^RG:Z:/) id=substr(\$i,6)
          if(\$i~/^ZL:Z:/) token=substr(\$i,6)
        }
        if(!(id in seen) || "x" token != "x" lib[id]) bad=1
        if(int(\$2/256)%2 || int(\$2/2048)%2) next
        if(!(\$2%2) || int(\$2/512)%2 || (int(\$2/64)%2 == int(\$2/128)%2)) bad=1
        if(int(\$2/64)%2) r1[id]++; else r2[id]++
        n++
      }
      END {
        for(id in lib) if(pairs[id]<=0 || r1[id]!=pairs[id] || r2[id]!=pairs[id]) bad=1
        if(bad || !n || n!=expect) exit 1
      }' "\$counts" -
    printf '%s\\t%s\\t%s\\n' "\$index" "\$b" "\$i" > verified.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${identity[0]}_sorted.bam{,.bai} ${identity[0]}_read_count.tsv
    echo '${identity[1]}\t${identity[1]}\t${identity[1]}' > verified.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}

process PUBLISH_REALIGN {
    tag "$meta.id"
    label 'process_low'
    publishDir { "${params.outdir}/${meta.id}/aligned/realigned" }, mode: 'link', pattern: '*.bam', overwrite: 'standard', enabled: { meta.bam_mode == 'link' }, saveAs: { n -> "${meta.realign_key}/${meta.realign_gen}/${n}" }
    publishDir { "${params.outdir}/${meta.id}/aligned/realigned" }, mode: 'copy', pattern: '*.bam', overwrite: 'standard', enabled: { meta.bam_mode != 'link' }, saveAs: { n -> "${meta.realign_key}/${meta.realign_gen}/${n}" }
    publishDir { "${params.outdir}/${meta.id}/aligned/realigned" }, mode: 'copy', pattern: '*.{bai,tsv,json}', overwrite: true, saveAs: { n -> "${meta.realign_key}/${meta.realign_gen}/${n}" }

    input:
    tuple val(meta), path(bam, stageAs: 'verified/*'), path(bai, stageAs: 'verified/*'),
          path(counts, stageAs: 'verified/*'), path(manifest, stageAs: 'verified/*')

    output:
    tuple val(meta), path("${meta.id}_sorted.bam"), path("${meta.id}_sorted.bam.bai"), path("${meta.id}_read_count.tsv"), path("manifest.json"), emit: bundle
    path 'versions.yml', emit: versions

    script:
    """
    for f in verified/*; do
        if ! ln -L "\$f" . 2>/dev/null; then
            need=\$(( (\$(wc -c < "\$f") * 6 / 5 + 1023) / 1024 ))
            free=\$(df -Pk . | awk 'END {print \$4}')
            (( free >= need )) || { echo "Need \$need KiB, have \$free KiB" >&2; exit 1; }
            cp "\$f" .
        fi
    done
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_sorted.bam{,.bai} ${meta.id}_read_count.tsv manifest.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: ${task.container.replaceFirst(/^[^:@]+[:@]/, '')}
    END_VERSIONS
    """
}
