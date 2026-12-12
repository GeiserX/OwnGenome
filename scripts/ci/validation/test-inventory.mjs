import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import {
  copyFileSync, mkdirSync, mkdtempSync, readFileSync, readdirSync, rmSync,
  statSync, symlinkSync, unlinkSync, utimesSync, writeFileSync,
} from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import test from 'node:test';
import { fileURLToPath } from 'node:url';

const cli = fileURLToPath(new URL('./inventory.mjs', import.meta.url));
const hash = bytes => createHash('sha256').update(bytes).digest('hex');

function sandbox(t) {
  const root = mkdtempSync(join(tmpdir(), 'inventory-test-'));
  t.after(() => rmSync(root, { recursive: true, force: true }));
  const work = join(root, 'private-work');
  const repo = join(root, 'private-repo');
  const out = join(root, 'private-out');
  mkdirSync(work);
  mkdirSync(repo);
  return { root, work, repo, out };
}

function run(success, ...args) {
  const result = spawnSync(process.execPath, [cli, ...args], { encoding: 'utf8' });
  const log = result.stdout + result.stderr;
  assert.doesNotMatch(log, /private-|inventory-test-|[a-f0-9]{64}/);
  assert.equal(result.status, success ? 0 : 1, log);
  return log;
}

test('snapshot both trees, including rewrites, deletions and link text', t => {
  const { work, repo, out } = sandbox(t);
  const args = [work, repo, out];
  const edited = join(work, 'private-edit');
  const same = join(repo, 'private-edit');
  const link = join(repo, 'private-link');
  const removed = join(work, 'private-gone');
  const stamp = new Date('2001-01-01T00:00:00Z');
  writeFileSync(edited, 'old');
  writeFileSync(same, 'same');
  writeFileSync(removed, 'private-deleted');
  writeFileSync(join(work, 'private-stable'), 'unchanged');
  symlinkSync('private-missing', link);
  for (const path of [edited, same]) utimesSync(path, stamp, stamp);
  run(true, 'before', ...args);
  writeFileSync(edited, 'new');
  writeFileSync(same, 'same');
  for (const path of [edited, same]) utimesSync(path, stamp, stamp);
  unlinkSync(removed);
  unlinkSync(link);
  symlinkSync('../private-target', link);
  const bytes = Buffer.from([0, 255, 10, 13]);
  writeFileSync(join(work, 'private-new'), bytes);
  symlinkSync(work, join(repo, 'private-dir-link'));
  for (const dir of ['fixture', 'logs', 'report', 'mirror', '.git']) {
    mkdirSync(join(work, dir));
    writeFileSync(join(work, dir, 'private-ignore'), 'private-text');
  }
  writeFileSync(join(work, 'notes.md'), 'private-text');
  mkdirSync(join(repo, '.git'));
  writeFileSync(join(repo, '.git', 'private-ignore'), 'private-text');
  mkdirSync(join(repo, 'logs'));
  writeFileSync(join(repo, 'logs', 'private-real'), 'private-text');
  run(true, 'after', ...args, 'case-01');
  assert.deepEqual(readdirSync(out).filter(name => name.endsWith('.json')), ['case-01.json']);
  const raw = readFileSync(join(out, 'case-01.json'), 'utf8');
  assert.doesNotMatch(raw, /private-|time|inventory-test-/);
  const expected = [
    ['WORK/private-edit', 'modified', 'file', 'new'],
    ['REPO/private-edit', 'modified', 'file', 'same'],
    ['WORK/private-gone', 'deleted', 'file', 'private-deleted'],
    ['REPO/private-link', 'modified', 'symlink', '../private-target'],
    ['WORK/private-new', 'created', 'file', bytes],
    ['REPO/private-dir-link', 'created', 'symlink', work],
    ['REPO/logs/private-real', 'created', 'file', 'private-text'],
  ].map(([name, change, kind, payload]) => ({
    path: hash(name), change, kind, sha256: hash(payload),
  })).sort((a, b) => a.path.localeCompare(b.path));
  assert.deepEqual(JSON.parse(raw), { case: 'case-01', outputs: expected });
});

test('stream large payloads and keep only hashes and fingerprints in local state', t => {
  const { root, repo, out } = sandbox(t);
  const work = join(repo, 'private-nested');
  mkdirSync(work);
  const args = [work, repo, out];
  const bytes = Buffer.alloc(2 * 1024 * 1024 + 7, 0xff);
  bytes.write('private-payload');
  const file = join(work, 'private-output');
  const link = join(repo, 'private-link');
  symlinkSync('private-target', link);
  run(true, 'before', ...args);
  writeFileSync(file, bytes);
  unlinkSync(link);
  run(true, 'after', ...args, 'first');
  const first = join(out, 'first.json');
  const outputs = JSON.parse(readFileSync(first)).outputs;
  assert.equal(outputs.length, 2);
  assert.ok(outputs.some(row => row.path === hash('WORK/private-output') && row.sha256 === hash(bytes)));
  assert.ok(outputs.some(row => row.kind === 'symlink' && row.change === 'deleted' &&
    row.sha256 === hash('private-target')));
  for (const name of readdirSync(out)) {
    const path = join(out, name);
    assert.equal(statSync(path).mode & 0o077, 0);
    assert.ok(statSync(path).size < 2048);
    assert.doesNotMatch(readFileSync(path, 'utf8'), /private-|inventory-test-/);
  }
  run(true, 'before', ...args);
  bytes[bytes.length - 1] = 0;
  writeFileSync(file, bytes);
  run(true, 'after', ...args, 'second');
  assert.deepEqual(JSON.parse(readFileSync(join(out, 'second.json'))).outputs, [{
    path: hash('WORK/private-output'), change: 'modified', kind: 'file', sha256: hash(bytes),
  }]);
});

test('reject unsafe identities, missing snapshots and duplicate publication', t => {
  const { work, repo, out } = sandbox(t);
  const args = [work, repo, out];
  run(false, 'before', work, repo, join(work, 'private-out'));
  run(false, 'after', ...args, 'case-01');
  run(true, 'before', ...args);
  run(false, 'before', ...args);
  run(false, 'after', repo, work, out, 'case-01');
  run(false, 'after', ...args, '../private-escape');
  run(true, 'after', ...args, 'case-01');
  const file = join(out, 'case-01.json');
  const original = readFileSync(file, 'utf8');
  run(true, 'before', ...args);
  writeFileSync(join(repo, 'private-change'), 'private-value');
  run(false, 'after', ...args, 'case-01');
  assert.equal(readFileSync(file, 'utf8'), original);
});

test('reject damaged local state before emitting a deletion record', t => {
  const { work, repo, out } = sandbox(t);
  const path = join(work, 'private-file');
  writeFileSync(path, 'private-data');
  run(true, 'before', work, repo, out);
  unlinkSync(path);
  const state = join(out, '.inventory-state');
  const data = JSON.parse(readFileSync(state));
  data.files[0][0] = 'private-path';
  writeFileSync(state, JSON.stringify(data));
  run(false, 'after', work, repo, out, 'case-01');
  assert.deepEqual(readdirSync(out), ['.inventory-state']);
});

test('compare recursively with an exact roster and independent per-case bytes', t => {
  const { root, work, repo, out } = sandbox(t);
  const tsv = join(root, 'private-placement.tsv');
  const ids = Array.from({ length: 84 }, (_, i) => 'case-' + i);
  const roster = rows => writeFileSync(tsv, 'proposed_phase\tcase\tnotes\n' +
    rows.map(id => 'Base\t' + id + '\t\n').join(''));
  roster(ids);
  const base = join(root, 'private-base');
  const candidate = join(root, 'private-candidate');
  const shard = join(candidate, 'private-job', 'subdir');
  mkdirSync(base);
  mkdirSync(shard, { recursive: true });
  for (const id of ids) {
    const content = JSON.stringify({ case: id, outputs: [] }) + '\n';
    for (const folder of [base, shard]) writeFileSync(join(folder, id + '.json'), content);
  }
  const compare = success => run(success, 'compare', tsv, base, candidate);
  assert.match(compare(true), /84/);
  const file = join(shard, 'case-7.json');
  const original = join(base, 'case-7.json');
  unlinkSync(file);
  assert.match(compare(false), /case-7\b/);
  copyFileSync(original, file);
  const duplicate = join(candidate, 'case-7.json');
  copyFileSync(original, duplicate);
  assert.match(compare(false), /case-7\b/);
  unlinkSync(duplicate);
  writeFileSync(file, '{"case":"case-8","outputs":[]}\n');
  assert.match(compare(false), /case-7\b/);
  writeFileSync(file, 'private-malformed');
  run(false, 'compare', tsv, candidate, base);
  const empty = readFileSync(original);
  for (const invalid of [
    JSON.stringify({case:'case-7',outputs:[{path:'0'.repeat(64),change:'created',kind:'file',sha256:'1'.repeat(64),
      audit:{family:'other',rule:'zip-clock',pathHash:'0'.repeat(64),digest:'2'.repeat(64),area:'other',rows:null}}]})+'\n',
    '{"case":"case-7","case":"case-7","outputs":[]}\n',
    '{"case":"case-7","outputs":[],"mtime":0}\n',
    '{"case":"case-7","outputs":[{"path":"private-path"}]}\n',
  ]) {
    for (const path of [original, file]) writeFileSync(path, invalid);
    assert.match(compare(false), /case-7\b/);
  }
  writeFileSync(original, empty);
  unlinkSync(file);
  symlinkSync(original, file);
  assert.match(compare(false), /case-7\b/);
  unlinkSync(file);
  copyFileSync(original, file);
  writeFileSync(join(base, 'private-extra.json'), '{}');
  compare(false);
  unlinkSync(join(base, 'private-extra.json'));
  roster(ids.slice(1));
  compare(false);
  roster([...ids.slice(1), ids[1]]);
  compare(false);
  roster(ids);

  // Real snapshots from different roots must agree until one byte changes.
  for (const [dir, target, value] of [[work, original, 'A'], [repo, file, 'A'], [repo, file, 'B']]) {
    const other = dir === work ? repo : work;
    const output = join(dir, 'private-output');
    const state = dir === work ? out : join(root, 'private-second-out');
    run(true, 'before', dir, other, state);
    writeFileSync(output, 'private-payload-' + value);
    run(true, 'after', dir, other, state, 'case-7');
    const result = join(state, 'case-7.json');
    copyFileSync(result, target);
    unlinkSync(result);
    unlinkSync(output);
    if (target === file && value === 'A') compare(true);
  }
  assert.match(compare(false), /case-7\b/);
});
