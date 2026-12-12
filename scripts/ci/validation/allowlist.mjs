// One line in, one line out. Keep keys, separators, field order and all other bytes.
// Dates use YYYY-MM-DD. Timestamps require seconds and a UTC or offset suffix.
const date = /^\d{4}-(?:0[1-9]|1[012])-(?:0[1-9]|[12]\d|3[01])$/;
const stamp = /^(\d{4}-\d\d-\d\d)T(?:[01]\d|2[0-3]):[0-5]\d:[0-5]\d(?:\.\d+)?(?:Z|[+-](?:[01]\d|2[0-3]):[0-5]\d)$/;

function isDate(value) {
  return date.test(value) && new Date(value).toISOString().startsWith(value);
}

function isStamp(value) {
  const match = stamp.exec(value);
  return match && isDate(match[1]);
}

// Only generated_at timestamps, run_date dates, run_id=run-<digits> and
// GITHUB_RUN_ID positive integers. Require the entire field value to match.
function metadata(key, value) {
  if ((key === 'generated_at' || key === 'timestamp') && isStamp(value)) return '<timestamp>';
  if (key === 'run_date' && isDate(value)) return '<date>';
  if (key === 'run_id' && /^run-[0-9]+$/.test(value)) return 'run-<id>';
  if (key === 'GITHUB_RUN_ID' && /^[1-9]\d*$/.test(value)) return '<id>';
  return value;
}

export function normalizeText(line, family) {
  switch (family) {
    case 'vcf':
      if (!line.startsWith('##')) return line;
      // VCF 4.5 §1.4 permits field reordering within structured lines.
      // Match only the three distinct contig attributes seen in the paired
      // artifacts. Preserve each value verbatim and keep the contig sequence.
      const contig=line.match(/^##contig=<(ID=[^,\s<>]+),(assembly=[^,\s<>]+),(length=\d+)>$/);
      if (contig) return '##contig=<'+contig[1]+','+contig[3]+','+contig[2]+'>';
      // Only single-field headers. fileDate also accepts compact YYYYMMDD.
      if (line.startsWith('##fileDate=') &&
          isDate(line.slice('##fileDate='.length).replace(/^(\d{4})(\d\d)(\d\d)$/, '$1-$2-$3'))) {
        return '##fileDate=<date>';
      }
      return line
        .replace(/^(##bcftools_(?:view|norm|call|mpileup|concat|convert|split-vep)Command=)[^\t]+$/, '$1<command>')
        .replace(/^(##bcftools_(?:view|norm|call|mpileup|concat|convert|split-vep)Version=)\d+\.\d+(?:\.\d+)?(?:\+htslib-\d+\.\d+(?:\.\d+)?)?$/, '$1<version>');
    case 'sam':
      // Only CL and VN in a program header with an ID and tagged fields throughout.
      if (!/^@PG(?:\t[A-Za-z][A-Za-z0-9]:[^\t]+)+$/.test(line) || !line.includes('\tID:')) return line;
      return line.replace(/\t(CL|VN):[^\t]+/g, '\t$1:<metadata>');
    case 'json':
      // Quoted string members only, including compact JSON. Never reserialize.
      return line.replace(/("(generated_at|timestamp|run_date|run_id|GITHUB_RUN_ID)"[ \t]*:[ \t]*")([^"\\]*)"(?=[ \t]*(?:[,}]|$))/g,
        (_, prefix, key, value) => prefix + metadata(key, value) + '"');
    case 'tsv':
    case 'text':
    case 'log':
      // TSV accepts only a complete # key=value comment. Never touch tabular rows.
      if (line.includes('\t') || (family === 'tsv' && !line.startsWith('# '))) return line;
      line = line.replace(/^(# )?(\w+)=(.*)$/, (_, comment = '', key, value) =>
        comment + key + '=' + metadata(key, value));
      if (family === 'tsv') return line;
      // Log prefixes require a following message. Only mask the generated directory
      // or script stem in Actions temp paths and the 2/30 hex Nextflow work hash.
      if (family === 'log') {
        line = line.replace(/^(\[?)(\d\S*?)(\]?)(?= +\S)/, (raw, open, value, close) =>
          open.length === close.length && isStamp(value) ? open + '<timestamp>' + close : raw);
      }
      return line
        .replace(/((?:^|[ ="'])\/home\/runner\/work\/_temp\/)[a-f0-9]{8}-(?:[a-f0-9]{4}-){3}[a-f0-9]{12}(?=\/|\.sh(?:$|[ "']))/g, '$1<uuid>')
        .replace(/((?:^|[ /="'])work\/)[a-f0-9]{2}\/[a-f0-9]{30}(?=\/|$|[ "'])/g, '$1<hash>');
    default:
      return line;
  }
}
