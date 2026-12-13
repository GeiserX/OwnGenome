#!/usr/bin/env bash
# Run the intake modules with synthetic data in an isolated Nextflow project.
# No analysis tools, containers, or downloads are needed.
set -euo pipefail
repo=$(cd "$(dirname "$0")/../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"
mkdir -p bin lib workflows modules/local
cp "$repo/bin/og-intake-receipt" bin/
cp "$repo/workflows/intake.nf" workflows/
for m in vcf_precheck input_validation identity cram_archive deepvariant; do
    cp -R "$repo/modules/local/$m" modules/local/
done
cat > nextflow.config <<'CONFIG'
process.container = 'local:test'
params.input = 'sheet.csv'
params.outdir = 'out'
params.allow_unfiltered = false
params.allow_unverified_identity = false
params.model_type = 'WGS'
CONFIG
# Reinstate the removed helper only in this copy. The old import must
# reach a task and fail there, even if someone adds the helper back.
cat >> workflows/intake.nf <<'NF'

def intake_sheet() {
    return file(params.input).splitCsv(header: true)
}
NF
cat > lib/RawSheet.groovy <<'GROOVY'
class RawSheet {
    static String pathOf(params) {
        return new File(params.input).readLines()[1].split(',')[1]
    }
}
GROOVY
printf 'sample,vcf,vcf_index\nQZDECL7,QZFILE8.vcf.gz,QZFILE8.tbi\n' > sheet.csv
printf 'data\n' > QZFILE8.vcf.gz
touch QZFILE8.tbi ref fai validator dict roster sites identity.sh QZFILE8.proof
mkdir QZDECL7
touch QZDECL7.identity.tsv
run() {
    nextflow run main.nf -ansi-log false -work-dir "$1" "${@:2}" > run.log 2>&1
}
fail() { echo "FAIL: $*" >&2; exit 1; }
private() {
    local rc=0
    grep -Eq 'QZDECL7|QZFILE8' "$@" || rc=$?
    [ "$rc" = 1 ]
}

# Each raw route supplies a real path, but no receipt. Use an empty
# placeholder so a tuple or staging error cannot count as a refusal.
: > ticket
for route in import indexed getAt comment library digest index row column role malformed valid; do
    cat > main.nf <<'NF'
include { intake_sheet } from './workflows/intake'
include { VCF_PRECHECK } from './modules/local/vcf_precheck/main'
workflow {
NF
    case "$route" in
        import) echo "    def raw = intake_sheet()[0].get('vcf')" ;;
        indexed) echo "    def raw = file(params[ 'input' ]).readLines()[1].split(',')[1]" ;;
        getAt) echo "    def raw = file(params.getAt(\"input\")).readLines()[1].split(',')[1]" ;;
        comment) echo "    /* note */ def raw = file(params.input).readLines()[1].split(',')[1]" ;;
        library) echo "    def raw = RawSheet.pathOf(params)" ;;
        *)
            echo "    def raw = 'QZFILE8.vcf.gz'"
            case "$route" in
                digest) bin/og-intake-receipt write 1 vcf ref QZFILE8.tbi ticket ;;
                row) bin/og-intake-receipt write 2 vcf QZFILE8.vcf.gz QZFILE8.tbi ticket ;;
                index) bin/og-intake-receipt write 1 vcf QZFILE8.vcf.gz QZFILE8.vcf.gz ticket ;;
                column) bin/og-intake-receipt write 1 called QZFILE8.vcf.gz QZFILE8.tbi ticket ;;
                role|malformed)
                    bin/og-intake-receipt write 1 vcf QZFILE8.vcf.gz QZFILE8.tbi ticket
                    if [ "$route" = role ]; then
                        sed 's/^role.*/role	bam/' ticket > changed
                        mv changed ticket
                    else
                        echo extra >> ticket
                    fi ;;
                valid) bin/og-intake-receipt write 1 vcf QZFILE8.vcf.gz QZFILE8.tbi ticket ;;
            esac ;;
    esac >> main.nf
    cat >> main.nf <<'NF'
    def f = file(raw)
    def meta = [id:'QZDECL7']
    VCF_PRECHECK(channel.of(tuple(meta, 'samplesheet row 1, column vcf', 1, 'vcf',
        [f.name, 'tbi'], meta.id, f.name, f, file('QZFILE8.tbi'), file('ticket'))),
        file('ref'), file('fai'), file('validator'))
}
NF
    if run "$route" -stub; then
        [ "$route" = valid ] || fail "$route accepted an unchecked input"
        grep -qx 0 "$route"/*/*/.exitcode || fail 'no positive control task'
        echo 'ok: VCF_PRECHECK accepted the matching receipt'
    else
        case "$route" in
            valid) fail 'matching receipt failed' ;;
            digest|index|row|column|role|malformed) want='receipt or sha256 mismatch' ;;
            *) want="without the intake gate's receipt" ;;
        esac
        grep -q 'Error executing process.*VCF_PRECHECK' run.log || fail "$route did not run VCF_PRECHECK"
        grep -qF "$want" run.log || fail "$route did not reach the receipt refusal"
        private run.log || fail "$route printed a name"
        echo "ok: $route refused at run time ($want)"
    fi
done

# Row two has no supplied VCF. Use the actual caller stub to create
# its receipt, then substitute only the VCF of row one. The caller's
# output must pass and the supplied file must fail inside CALLED_RECEIPT.
printf 'sample,bam,vcf\nQZDECL7,,QZFILE8.vcf.gz\nB,in.bam,\n' > calls.csv
touch in.bam in.bai par
for route in called swapped; do
    cat > main.nf <<'NF'
include { DEEPVARIANT } from './modules/local/deepvariant/main'
include { CALLED_RECEIPT } from './modules/local/input_validation/main'
include { VCF_PRECHECK } from './modules/local/vcf_precheck/main'
params.swap = false
workflow {
    def sheet = file('calls.csv').splitCsv(header:true)
    def meta = [id:sheet[1].sample,sex:'male']
    DEEPVARIANT(channel.of(tuple(meta,2,file(sheet[1].bam),file('in.bai'))),
        file('ref'),file('fai'),file('par'),[],file('validator'),file('bin/og-intake-receipt'))
    def inputs = DEEPVARIANT.out.vcf.map { m, v, x, rc ->
        [m,2,params.swap ? file(sheet[0].vcf) : v,x,rc]
    }
    CALLED_RECEIPT(inputs)
    VCF_PRECHECK(inputs.join(CALLED_RECEIPT.out.receipt).map { m, row, v, x, original, rc ->
        [m,'samplesheet row 2',row,'called',[v.name,'tbi'],m.id,v.name,v,x,rc]
    },file('ref'),file('fai'),file('validator'))
}
NF
    opts=(-stub)
    if [ "$route" = swapped ]; then opts+=(--swap); fi
    if run "$route" "${opts[@]}"; then
        [ "$route" = called ] || fail 'raw VCF accepted as a called VCF'
        grep -l 'og-intake-receipt check 2 called' "$route"/*/*/.command.sh > /dev/null ||
            fail 'VCF_PRECHECK did not verify the caller receipt'
        echo 'ok: caller output and receipt accepted through VCF_PRECHECK'
    else
        [ "$route" = swapped ] || fail 'caller output refused'
        grep -q 'Error executing process.*CALLED_RECEIPT' run.log || fail 'wrong process refused substituted caller output'
        grep -q 'receipt or sha256 mismatch' run.log || fail 'raw substitution missed the caller receipt check'
        private run.log || fail 'called refusal printed a name'
        echo 'ok: raw VCF on a row without one refused by CALLED_RECEIPT'
    fi
done

# Exercise the actual staging expressions with two companions. Wrong
# cardinality or one misplaced receipt must fail before the stub binds.
cp QZFILE8.vcf.gz companion.gz
touch companion.idx
bin/og-intake-receipt write 1 vcf QZFILE8.vcf.gz QZFILE8.tbi ticket
bin/og-intake-receipt write 1 gvcf companion.gz companion.idx companion
for route in matching swapped companion missing extra; do
    case "$route" in
        matching) receipts="[r,r2]" ;;
        swapped) receipts="[r2,r]" ;;
        companion) receipts="[r,r2]" ; bin/og-intake-receipt write 2 gvcf companion.gz companion.idx companion ;;
        missing) receipts="[r]" ;;
        extra) receipts="[r,r2,file('extra')]"; cp ticket extra
               bin/og-intake-receipt write 1 gvcf companion.gz companion.idx companion ;;
    esac
    cat > main.nf <<NF
include { IDENTITY_BIND } from './modules/local/identity/main'
workflow {
    def m = [id:'QZDECL7']
    def r = file('ticket')
    def r2 = file('companion')
    IDENTITY_BIND(channel.of(tuple(m,1,m.id,['vcf','gvcf'],[['vcf.gz','tbi'],['vcf.gz','tbi']],
        [file('QZFILE8.vcf.gz'),file('companion.gz')],[file('QZFILE8.tbi'),file('companion.idx')],$receipts)),
        file('roster'),[],file('sites'),file('ref'),file('fai'),file('identity.sh'))
}
NF
    if run "bind-$route" -stub; then
        [ "$route" = matching ] || fail "accepted $route receipts"
        grep -qx 0 "bind-$route"/*/*/.exitcode || fail 'no positive binding task'
        echo 'ok: matching companion receipts accepted by IDENTITY_BIND'
        continue
    fi
    [ "$route" != matching ] || fail 'matching companion receipts refused'
    grep -q 'Error executing process.*IDENTITY_BIND' run.log || fail "$route did not reach binding"
    grep -Eq 'receipt or sha256 mismatch|wrong number of intake' run.log || fail "$route missed receipt refusal"
    private run.log || fail "$route printed a name"
    echo "ok: $route receipts refused by IDENTITY_BIND"
done

# Use the same tuples for digest refusals and rendered-command checks.
render_task() {
    local task=$1 module args
    case "$task" in
        IDENTITY_*) module=identity ;;
        CRAM_TO_BAM) module=cram_archive ;;
        VCF_PRECHECK) module=vcf_precheck ;;
        *) module=input_validation ;;
    esac
    echo "include { $task } from './modules/local/$module/main'" > main.nf
    cat >> main.nf <<'NF'
workflow {
    def m = [id:'QZDECL7']
    def f = file('QZFILE8.vcf.gz')
    def x = file('QZFILE8.tbi')
    def r = file('ticket')
NF
    case "$task" in
        INTAKE_FORMAT) args="channel.of(tuple(m,1,'vcf',[f,x],f,x))" ;;
        CALLED_RECEIPT) args="channel.of(tuple(m,1,f,x,r))" ;;
        ALIGNMENT_PRECHECK) args="channel.of(tuple(m,1,'bam',[f,x],f,x,r)), file('ref'), file('fai'), file('dict'), file('validator')" ;;
        GVCF_PRECHECK)
            touch QZFILE8.g.vcf.gz QZFILE8.g.tbi companion
            args="channel.of(tuple(m,1,[f.name,'QZFILE8.g.vcf.gz','tbi','tbi'],f.name,'QZFILE8.g.vcf.gz',f,x,r,file('QZFILE8.g.vcf.gz'),file('QZFILE8.g.tbi'),file('companion'),file('QZFILE8.proof'))), file('fai'), file('validator')" ;;
        CRAM_TO_BAM) args="channel.of(tuple(m,1,m.id,f,x,r)), file('ref'), file('fai')" ;;
        IDENTITY_ROSTER) args="channel.value(m.id)" ;;
        IDENTITY_BIND) args="channel.of(tuple(m,1,m.id,['vcf'],[['vcf.gz','tbi']],[f],[x],[r])), file('roster'), [], file('sites'), file('ref'), file('fai'), file('identity.sh')" ;;
        IDENTITY_COHORT) args="[file(m.id)], [file(m.id+'.identity.tsv')], file('roster'), file('sites'), file('identity.sh')" ;;
        VCF_PRECHECK) args="channel.of(tuple(m,'samplesheet row 1, column vcf',1,'vcf',[f.name,'tbi'],m.id,f.name,f,x,r)), file('ref'), file('fai'), file('validator')" ;;
    esac
    printf '    %s(%s)\n}\n' "$task" "$args" >> main.nf
}

# Change only the data digest. In the paired check the VCF must pass
# first, so require the refusal to identify the gVCF column.
for task in ALIGNMENT_PRECHECK GVCF_PRECHECK CRAM_TO_BAM; do
    render_task "$task"
    case "$task" in
        ALIGNMENT_PRECHECK) column=bam ;;
        CRAM_TO_BAM) column=cram ;;
        GVCF_PRECHECK) column=gvcf ;;
    esac
    if [ "$column" = gvcf ]; then
        bin/og-intake-receipt write 1 vcf QZFILE8.vcf.gz QZFILE8.tbi ticket
        bin/og-intake-receipt write 1 gvcf QZFILE8.vcf.gz QZFILE8.g.tbi companion
    else
        bin/og-intake-receipt write 1 "$column" ref QZFILE8.tbi ticket
    fi
    if run "digest-$task" -stub; then fail "$task accepted a wrong digest"; fi
    grep -q "Error executing process.*$task" run.log || fail "$task did not run"
    grep -q "samplesheet row 1, column $column: .*receipt or sha256 mismatch" run.log ||
        fail "$task missed the digest refusal"
    private run.log || fail "$task printed a name"
    echo "ok: $task refused a wrong digest"
done

# Change the file between attempts on the same output directory. A
# leading dot must be refused both times before an anchor can be hidden.
cat > main.nf <<'NF'
include { intake_rows } from './workflows/intake'
workflow {
    def facts = intake_rows([])
    println facts.size()
}
NF
sed 's/^QZDECL7/\.QZDECL7/' sheet.csv > dot.csv
for attempt in 1 2; do
    echo "$attempt" > QZFILE8.vcf.gz
    if run "dot$attempt" -stub --input dot.csv; then fail 'leading dot accepted'; fi
    grep -qF "samplesheet row 1: the sample name starts with '.'" run.log ||
        fail "dot attempt $attempt did not name the row"
    private run.log || fail "dot attempt $attempt printed a name"
    echo "ok: leading dot refused on attempt $attempt"
done

# Stop at the first line of each real script. Nextflow renders the
# entire command, including branches the task never executed, in the
# failure report. Check the on-disk script and the report separately.
for f in modules/local/*/main.nf; do
    awk '/^    script:/ { body=1 } { print }
         body && /^    """/ { print "    exit 91"; body=0 }' "$f" > injected
    mv injected "$f"
done
for task in INTAKE_FORMAT CALLED_RECEIPT ALIGNMENT_PRECHECK GVCF_PRECHECK CRAM_TO_BAM \
            IDENTITY_ROSTER IDENTITY_BIND IDENTITY_COHORT VCF_PRECHECK; do
    render_task "$task"
    if run "$task"; then fail "$task did not fail"; fi
    grep -q "Error executing process.*$task" run.log || fail "$task did not run"
    grep -q 'Command executed:' run.log || fail "$task report had no command"
    grep -q 'exit 91' run.log || fail "$task report omitted the rendered script"
    grep -qx 91 "$task"/*/*/.exitcode || fail "$task did not reach the planted failure"
    private "$task"/*/*/.command.sh || fail "$task script exposed a name"
    private run.log || fail "$task report exposed a name"
    echo "ok: $task script and failed-task report contain neither sentinel"
done

# Prove both checks see an identifier interpolated into the command,
# even after the line which terminates the task. Reuse the last call.
module=modules/local/vcf_precheck/main.nf
# shellcheck disable=SC2016  # Interpolated by Nextflow.
sed 's/exit 91/exit 91\
    echo "${meta.id}" "${names[0]}"/' "$module" > injected
mv injected "$module"
if run planted; then fail 'planted leak did not stop'; fi
for surface in planted/*/*/.command.sh run.log; do
    if private "$surface"; then fail 'missed a planted command leak'; fi
    grep -q 'echo "QZDECL7" "QZFILE8.vcf.gz"' "$surface" || fail 'incomplete leak control'
done
echo 'ok: the planted ID and basename were caught in the command and report'
