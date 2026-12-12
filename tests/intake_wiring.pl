# Structural check for trusted pipeline code. Keep string contents in the
# scan: Nextflow interpolates task scripts and external templates too.
use strict;
use warnings;
use JSON::PP qw(decode_json);

sub read_file {
    my ($path) = @_;
    open my $fh, '<', $path or die "Cannot read $path\n";
    local $/;
    return <$fh> // '';
}

# Mirror the schema groups main.nf uses for option validation. A method
# name, a new spelling or an unrecognised field is not a parameter read.
my $schema = decode_json(read_file(shift));
my %fields = map { $_ => 1 } map { keys %{$_->{properties}} } values %{$schema->{definitions}};
delete $fields{input};

# Permit each exceptional statement once, in its own file, in full.
my %exceptions = (
    './main.nf' => [
        q!include { INTAKE; intake_rows } from './workflows/intake'!,
        q!def sheet_facts = intake_rows(tools_list)!,
        q!INTAKE(sheet_facts, tools_list)!,
        q|def unknown_params = params.keySet().findAll { k -> !known_params.contains(k) }.sort()|,
        q@if (!task_time || (task_time == 'true' && workflow.commandLine =~ /(?:^| )--max_time (?: |$)/)) {@,
        q!def run_info    = workflow!,
    ],
    './scripts/ci/hg002-chr20.nf' => [
        q!def bam = file(params.benchmark_bam, checkIfExists: true)!,
    ],
);

sub check_file {
    my ($path) = @_;
    # Do not follow an alias outside the tree or silently skip its target.
    die "Unscanned wiring symlink: $path\n" if -l $path;
    my $text = read_file($path);
    my $template = $path =~ m{/templates/};
    my $config = !$template && $path =~ /\.config$/;
    my %allowed = map { $_ => 1 } @{$exceptions{$path} // []};
    $allowed{'params {'} = 1 if $path =~ m{^\./(?:nextflow|conf/(?:test|test_all|test_full|everything))\.config$};
    my $gate = $path eq './workflows/intake.nf';
    my $line_number = 0;
    my $in_header = 0;
    my $bad = 0;
    # Look past line breaks and comments for calls on an otherwise valid
    # field. Do not join a split receiver and member into a valid read.
    $text =~ s{\bparams\.(?!keySet\(\))\w+(?=(?:\s|/\*.*?\*/|//[^\n]*)*[(\{])}{params()}gs;
    for my $line (split /\n/, $text) {
        ++$line_number;
        $line =~ s/^\s+|\s+$//g;
        next if delete $allowed{$line};
        next if !$template && $line =~ m{^//} && $line !~ /\$/;
        $in_header = 1 if !$template && $line eq '/*';
        $in_header = 0 if $line eq '*/';
        $line =~ s/^workflow (?=(?:\w+ )?\{$)// unless $template;

        # A template directive must point inside a scanned templates tree.
        next if !$template && $line =~ m{^template (['"])(?:[\w-]+/)*[\w-]+(?:\.[\w-]+)*\1$};
        my $unsafe = !$template && $line =~ /\btemplate\b/;
        if (!$gate) {
            $unsafe ||= $line =~ m{splitCsv|samplesheetToList|fromSamplesheet|intake_sheet|intake_rows|/intake\b};
            $line =~ s/\bINTAKE\.out\.(checked|fastq|proof|versions)\b//g;
            $unsafe ||= $line =~ /\bINTAKE\b/;
        }
        if ($config) {
            # Inside a params block, input can also be read unqualified.
            $line =~ s{\s+//[^\$]*$}{};
            my $default = $path eq './nextflow.config' && $line =~ /^input\s*=\s*null$/;
            my $fixture = $path eq './conf/test.config' &&
                $line =~ m{^input\s*=\s*"\$\{projectDir\}/assets/test_samplesheet\.csv"$};
            $unsafe ||= $line =~ /(?<!--)\binput\b/ && !$default && !$fixture;
        }

        # The gate API test pins the three literal input reads. Do not
        # exempt the rest of that file from the parameter rules.
        $line =~ s/\bparams\.(\w+)\b/
            ($fields{$1} || ($gate && $1 eq 'input')) ? 'FIELD' : 'params'/ge;
        $unsafe ||= $line =~ /\b(?:params|commandLine|getParams|getCommandLine|getBinding|getVariable|getProperty)\b/;
        $line =~ s/\bIDENTITY_BIND\.out\.binding\b//g;
        $line =~ s/, emit: binding$// if $path eq './modules/local/identity/main.nf';
        $unsafe ||= $line =~ /\bbinding\b/;
        $line =~ s/nextflow\.Global\.session\?\.config\?\.docker\b//g;
        $unsafe ||= $line =~ /\b(?:session|getSession|getWorkflow|getVariables)\b/;
        $unsafe ||= $line =~ /\b(?:this|delegate|owner)\s*(?:[?\[]|\.\w)/;
        $unsafe ||= $line =~ /[=({\$]\s*(?:this|delegate|owner)\b(?=\s*[,;)}\]]|\s*$)/;
        $line =~ s/\bworkflow\.(?:stubRun|preview|launchDir|workDir|containerEngine|runName|manifest)\b//g;
        $line =~ s/\brun_info\.(?:onComplete|start|stats|success)\b//g if $path eq './main.nf';
        # The word workflow occurs in prose in file headers and shell
        # comments. Still scan interpolations and all member accesses.
        $unsafe ||= $line =~ /\brun_info\b|\bworkflow\s*[?.\[]/;
        my $prose = !$template && ($in_header || $line =~ /^#/) && $line !~ /\$/;
        $unsafe ||= $line =~ /\bworkflow\b/ unless $prose;
        if ($unsafe) {
            print "$path:$line_number: samplesheet access outside the intake gate\n";
            $bad = 1;
        }
    }
    return $bad;
}

my $bad = 0;
for my $path (@ARGV) {
    $bad |= check_file($path);
}
exit $bad;
