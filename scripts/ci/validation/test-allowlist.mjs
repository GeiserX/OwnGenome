import assert from 'node:assert/strict';
import test from 'node:test';
import { normalizeText } from './allowlist.mjs';

const first = '2024-02-29T01:23:45Z';
const second = '2025-03-01T11:22:33.456+01:00';
const uuid = '01234567-89ab-cdef-0123-456789abcdef';
const lines = (family, ...rows) => rows.map(row => normalizeText(row, family));

test('VCF header drift cannot hide an allele, genotype, sample or order change', () => {
  const row = '1\t7\t.\tA\tC\t42\tPASS\tNOTE=run-123\tGT\t0/1\t1/1';
  const before = lines('vcf', '##fileDate=20240229', row);
  const after = (value) => lines('vcf', '##fileDate=2025-03-01', value);
  assert.deepEqual(before, after(row));
  for (const changed of [row.replace('C', 'G'), row.replace('0/1', '0/0'), row.replace('123', '124')]) {
    assert.notDeepEqual(before, after(changed));
  }
  assert.notDeepEqual(before, lines('vcf', row, '##fileDate=20250301'));
  for (const header of ['#CHROM\tPOS\tFORMAT\trun-123', '##INFO=<ID=run-123,Date=20240229>',
    '##fileDate=20250229', '##fileDate=20240229\t42', '##source=example-1.2']) {
    assert.equal(normalizeText(header, 'vcf'), header);
  }
  assert.equal(normalizeText('##bcftools_viewCommand=view a', 'vcf'), '##bcftools_viewCommand=<command>');
  assert.equal(normalizeText('##bcftools_viewVersion=1.20+htslib-1.20', 'vcf'), '##bcftools_viewVersion=<version>');
});

test('SAM keeps program identity, order and non-program records', () => {
  const pg = '@PG\tID:x\tVN:1.0\tCL:tool arg\tPN:y';
  const normalized = normalizeText(pg, 'sam');
  assert.equal(normalized, '@PG\tID:x\tVN:<metadata>\tCL:<metadata>\tPN:y');
  assert.notEqual(normalized, normalizeText('@PG\tID:x\tCL:tool\tVN:2\tPN:y', 'sam'));
  for (const row of ['@HD\tVN:1.6', '@RG\tID:x\tCL:x', '@PG\t0\tref\tVN:1', 'read\t0\tref\tCL:Z:value']) {
    assert.equal(normalizeText(row, 'sam'), row);
  }
});

test('report and QC changes remain visible beside accepted timestamps', () => {
  for (const [family, format] of [
    ['json', stamp => '{"generated_at": "' + stamp + '","qc":42,"report":"ok"}'],
    ['log', stamp => '[' + stamp + '] qc=42 report=ok'],
  ]) {
    const before = normalizeText(format(first), family);
    assert.equal(before, normalizeText(format(second), family));
    for (const changed of [format(second).replace('42', '43'), format(second).replace('ok', 'no')]) {
      assert.notEqual(before, normalizeText(changed, family));
    }
  }
  assert.equal(normalizeText('{"run_id":"run-123", "value":42}', 'json'), '{"run_id":"run-<id>", "value":42}');
  assert.equal(normalizeText('# run_date=2024-02-29', 'tsv'), '# run_date=<date>');
  assert.equal(normalizeText('GITHUB_RUN_ID=123', 'text'), 'GITHUB_RUN_ID=<id>');
  const sample = 'run-123\t2024-02-29\t42';
  const table = lines('tsv', '# run_date=2024-02-29', sample);
  assert.deepEqual(table, ['# run_date=<date>', sample]);
  assert.notDeepEqual(table, lines('tsv', '# run_date=2025-03-01', sample.replace('42', '43')));
});

test('scratch paths preserve suffixes and unrelated data is literal', () => {
  const path = '/home/runner/work/_temp/' + uuid + '.sh work/ab/' + 'c'.repeat(30) + '/file';
  assert.equal(normalizeText(first + ' ' + path, 'log'), '<timestamp> /home/runner/work/_temp/<uuid>.sh work/<hash>/file');
  for (const literal of ['[' + first + ' qc=42', first + 'x qc=42', '/tmp/' + uuid + '.sh',
    '/home/runner/work/_temp/' + uuid + '.sh.csv', 'work/ab/' + 'c'.repeat(31) + '/file']) {
    assert.equal(normalizeText(literal, 'log'), literal);
  }
  for (const family of ['vcf', 'sam', 'json', 'html', 'tsv', 'log', 'text', 'other']) {
    for (const value of ['', '42', first, '2024-02-29', uuid, 'run_id=' + uuid, 'sample=run-123',
      'α\t' + path, '{"value":"' + first + '"}', 'generated_at=' + first + ' qc=42']) {
      assert.equal(normalizeText(value, family), value);
    }
  }
  assert.equal(normalizeText(path, 'other'), path);
});
