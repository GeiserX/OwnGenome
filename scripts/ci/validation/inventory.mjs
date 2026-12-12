// Private, serial snapshots. Only CASE.json belongs in comparison artifacts.
// The hidden local state holds hashed paths and stat fingerprints so unchanged
// multi-GB inputs need only one read per job. Never print filesystem errors.
import { canonicalName, familyOf, semantic, recordDigest, limit } from './semantic.mjs';
import { createHash } from 'node:crypto';
import {
  closeSync, constants, fchownSync, fstatSync, lstatSync, mkdirSync, openSync,
  readFileSync, readdirSync, readlinkSync, readSync, realpathSync, renameSync,
  writeFileSync,
} from 'node:fs';
import { basename, dirname, join, resolve, sep } from 'node:path';

const caseId = /^[a-zA-Z0-9][a-zA-Z0-9_-]*$/;
const digest = /^[0-9a-f]{64}$/;
const skipWork = new Set(['fixture', 'logs', 'report', 'notes.md', 'mirror']);
const hash = data => createHash('sha256').update(data).digest('hex');
const encode = value => JSON.stringify(value) + '\n';
const stat = path => lstatSync(path, { bigint: true });
const buffer = Buffer.allocUnsafe(1024 * 1024);
const slash = Buffer.from('/');

function check(ok) {
  if (!ok) throw new Error('invalid inventory');
}

function checkRecord(path, kind, sha256) {
  check(typeof path === 'string' && digest.test(path));
  check(typeof sha256 === 'string' && digest.test(sha256));
  check(kind === 'file' || kind === 'symlink');
}

function fingerprint(s) {
  return [s.dev, s.ino, s.mode, s.size, s.mtimeNs, s.ctimeNs].join(':');
}

function payload(path, kind, stamp, relative) {
  const text = relative.toString();
  const valid = Buffer.from(text).equals(relative);
  const family = valid && kind === 'file' ? familyOf(text) : 'other';
  const mapped = valid ? canonicalName(text) : '';
  const pathHash = valid && mapped !== text ? hash('normalized\0'+mapped) : hash(relative);
  const area = /^WORK\/(?:tmp|nf-work|\.nextflow)(?:\/|$)/.test(text) ? 'scratch'
    : /^WORK\/genome\/(?:tools|reference)(?:\/|$)/.test(text) ? 'install'
    : /^WORK\/genome\//.test(text) ? 'results' : 'other';
  const chunks = [];
  const size = Number(stamp.split(':')[3]);
  const capture = family !== 'other' && size <= limit;
  function record(sha256) {
    const raw = capture ? Buffer.concat(chunks) : null;
    const rows = raw ? recordDigest(raw, family) : null;
    const norm = capture ? semantic(raw, family) : { digest: sha256, rule: 'exact' };
    const audit = family === 'other' && area === 'other' && pathHash === hash(relative) ? {} : {
      audit: { family, rule: norm.rule, pathHash, digest: norm.digest, area, rows }
    };
    return { sha256, ...audit };
  }
  if (kind === 'symlink') {
    const target = readlinkSync(path, { encoding: 'buffer' });
    check(fingerprint(stat(path)) === stamp);
    return record(hash(target));
  }
  const fd = openSync(path, constants.O_RDONLY | constants.O_NOFOLLOW | constants.O_NONBLOCK);
  try {
    const h = createHash('sha256');
    check(fingerprint(fstatSync(fd, { bigint: true })) === stamp);
    let n;
    while ((n = readSync(fd, buffer, 0, buffer.length, null)) > 0) {
      h.update(buffer.subarray(0, n));
      if (capture) chunks.push(Buffer.from(buffer.subarray(0, n)));
    }
    check(fingerprint(stat(path)) === stamp);
    return record(h.digest('hex'));
  } finally {
    closeSync(fd);
  }
}

// Preserve arbitrary filename bytes. Only the root label and the relative
// path enter the digest. Never descend into links, even links to directories.
function scan(roots, previous) {
  const files = new Map();
  const rootPaths = Object.values(roots).map(root => Buffer.from(root));
  function walk(dir, prefix, workRoot) {
    for (const name of readdirSync(dir, { encoding: 'buffer' })) {
      const leaf = name.toString();
      if (leaf === '.git' || (workRoot && skipWork.has(leaf))) continue;
      const path = Buffer.concat([dir, slash, name]);
      const relative = Buffer.concat([prefix, name]);
      const s = stat(path);
      if (s.isDirectory()) {
        // A nested WORK belongs only to WORK, never also to REPO.
        if (rootPaths.some(root => path.equals(root))) continue;
        walk(path, Buffer.concat([relative, slash]), false);
      } else if (s.isFile() || s.isSymbolicLink()) {
        const key = hash(relative);
        check(!files.has(key));
        const kind = s.isFile() ? 'file' : 'symlink';
        const stamp = fingerprint(s);
        const prior = previous.get(key);
        files.set(key, prior?.stamp === stamp ? prior : { stamp, kind, ...payload(path, kind, stamp, relative) });
      }
    }
  }
  for (const [label, root] of Object.entries(roots)) {
    walk(Buffer.from(root), Buffer.from(label + '/'), label === 'WORK');
  }
  return files;
}

function changes(previous, current) {
  const outputs = [];
  for (const [path, { stamp, kind, sha256, audit }] of current) {
    const prior = previous.get(path);
    if (prior?.stamp === stamp) continue;
    outputs.push({ path, change: prior ? 'modified' : 'created', kind, sha256, audit });
  }
  for (const [path, { kind, sha256, audit }] of previous) {
    if (!current.has(path)) outputs.push({ path, change: 'deleted', kind, sha256, audit });
  }
  return outputs.sort((a, b) => a.path < b.path ? -1 : 1);
}

// The non-sudo harness must be able to read the final hashes.
function giveToCaller(fd) {
  if (process.getuid() === 0 && process.env.SUDO_UID) {
    fchownSync(fd, Number(process.env.SUDO_UID), Number(process.env.SUDO_GID));
  }
}

function writePrivate(path, value, publish = false) {
  const fd = openSync(path, 'wx', 0o600);
  try {
    writeFileSync(fd, encode(value));
    if (publish) giveToCaller(fd);
  } finally {
    closeSync(fd);
  }
}

function snapshot(mode, work, repo, out, id) {
  const roots = { WORK: realpathSync(work), REPO: realpathSync(repo) };
  check(roots.WORK !== roots.REPO);
  out = resolve(out);
  const existing = lstatSync(out, { throwIfNoEntry: false });
  const dest = existing ? realpathSync(out) : join(realpathSync(dirname(out)), basename(out));
  for (const root of Object.values(roots)) {
    check(root !== sep && dest !== root && !dest.startsWith(root + sep));
  }
  if (!existing) {
    check(mode === 'before');
    mkdirSync(out, { mode: 0o700 });
    const fd = openSync(out, constants.O_DIRECTORY | constants.O_NOFOLLOW);
    try {
      giveToCaller(fd);
    } finally {
      closeSync(fd);
    }
  } else {
    check(existing.isDirectory());
  }

  const state = join(out, '.inventory-state');
  const next = join(out, '.inventory-next');
  const scope = hash(encode(roots));
  const saved = lstatSync(state, { throwIfNoEntry: false });
  let previous = new Map();
  if (saved) {
    check(saved.isFile());
    const data = JSON.parse(readFileSync(state, 'utf8'));
    check(data.scope === scope && data.next === mode && Array.isArray(data.files));
    previous = new Map(data.files);
    check(previous.size === data.files.length);
    for (const [path, { stamp, kind, sha256 }] of previous) {
      checkRecord(path, kind, sha256);
      check(typeof stamp === 'string' && /^-?\d+(:-?\d+){5}$/.test(stamp));
    }
  } else {
    check(mode === 'before');
  }
  const current = scan(roots, previous);
  if (mode === 'after') {
    writePrivate(join(out, id + '.json'), { case: id, outputs: changes(previous, current) }, true);
  }
  writePrivate(next, { scope, next: mode === 'before' ? 'after' : 'before', files: [...current] });
  renameSync(next, state);
}

function roster(tsv) {
  const [header, ...rows] = readFileSync(tsv, 'utf8').trimEnd().split(/\r?\n/);
  const columns = header.split('\t');
  const index = columns.indexOf('case');
  check(index >= 0 && index === columns.lastIndexOf('case'));
  const ids = rows.map(row => row.split('\t')[index]);
  check(ids.length === 84 && ids.every(id => id && caseId.test(id)) && new Set(ids).size === 84);
  return ids;
}

// Enforce the writer's canonical format, including unique sorted path hashes.
// Duplicate keys, extra fields and malformed output must fail even on both sides.
function manifest(file, id) {
  const raw = readFileSync(file, 'utf8');
  const data = JSON.parse(raw);
  check(data.case === id && Array.isArray(data.outputs));
  let last = '';
  const outputs = data.outputs.map(({ path, change, kind, sha256, audit }) => {
    checkRecord(path, kind, sha256);
    check(path > last);
    check(['created', 'modified', 'deleted'].includes(change));
    last = path;
    if (audit !== undefined) {
      check(audit && Object.keys(audit).join() === 'family,rule,pathHash,digest,area,rows');
      check(['other','scratch','install','results'].includes(audit.area));
      check(audit.rows === null || (['vcf','tsv'].includes(audit.family) && digest.test(audit.rows)));
      check(/^(?:vcf|sam|bam|pyc|zip|json|html|pair|tsv|text|log|other)$/.test(audit.family));
      check(audit.rule === 'exact' ||
        (audit.family === 'vcf' && audit.rule === 'vcf-header') ||
        (audit.family === 'zip' && audit.rule === 'zip-scratch-clock') ||
        (['zip','pyc'].includes(audit.family) && audit.rule === audit.family+'-clock') ||
        (['vcf','sam','json','pair','tsv','text','log'].includes(audit.family) && audit.rule === audit.family+'-metadata'));
      check(kind === 'file' || audit.family === 'other');
      check(digest.test(audit.digest) && digest.test(audit.pathHash));
      if (audit.rule === 'exact') check(audit.digest === sha256);
    }
    return { path, change, kind, sha256, audit };
  });
  check(raw === encode({ case: id, outputs }));
  const keys = new Set();
  const ambiguous = new Set();
  for (const row of outputs) {
    const key = row.audit?.pathHash ?? row.path;
    if (keys.has(key)) ambiguous.add(key);
    keys.add(key);
  }
  // Distinct files can share a masked task path. Retain the full path
  // on collisions so two jobs swapping outputs cannot compare equal.
  const canonical = outputs.map(({path,change,kind,sha256,audit}) => {
    const key = audit?.pathHash ?? path;
    return [ambiguous.has(key) ? path : key, change, kind, audit?.family ?? 'other', audit?.rule ?? 'exact', audit?.digest ?? sha256, audit?.rows ?? null];
  });
  canonical.sort((a,b) => a[0] < b[0] ? -1 : a[0] > b[0] ? 1 : 0);
  return hash(encode(canonical));
}

function collect(root, ids) {
  const cases = new Map();
  let invalid = 0;
  function walk(dir) {
    for (const entry of readdirSync(dir, { withFileTypes: true })) {
      const file = join(dir, entry.name);
      if (entry.isDirectory()) walk(file);
      else if (!entry.isFile()) invalid++;
      else if (entry.name.endsWith('.json')) {
        const id = entry.name.slice(0, -5);
        if (!ids.includes(id)) {
          invalid++;
        } else if (cases.has(id)) {
          cases.set(id, null);
        } else {
          try {
            cases.set(id, manifest(file, id));
          } catch {
            cases.set(id, null);
          }
        }
      }
    }
  }
  check(stat(root).isDirectory());
  walk(root);
  return { cases, invalid };
}

function compare(tsv, baseline, candidate) {
  const ids = roster(tsv);
  const left = collect(baseline, ids);
  const right = collect(candidate, ids);
  const bad = ids.filter(id => !left.cases.get(id) || left.cases.get(id) !== right.cases.get(id));
  const invalid = left.invalid + right.invalid;
  console.log(`cases=${ids.length} mismatched=${bad.length} invalid=${invalid}` +
    (bad.length ? ' ' + bad.join(' ') : ''));
  if (bad.length || invalid) process.exitCode = 1;
}

try {
  const [mode, ...args] = process.argv.slice(2);
  if (mode === 'compare' && args.length === 3) compare(...args);
  else if ((mode === 'before' && args.length === 3) ||
           (mode === 'after' && args.length === 4 && caseId.test(args[3]))) snapshot(mode, ...args);
  else check(false);
} catch {
  console.error('Inventory failed.');
  process.exitCode = 1;
}
