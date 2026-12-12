#!/usr/bin/env python3
"""Private-by-default metadata-only Nextflow task/work-path mapper.

Maps full 2/30 Nextflow work directory hashes to strict safe process names and
inventories every file/symlink under WORK/nf-work without symlink traversal.
Emits only digests, full 32-hex task hashes, safe process names, enums, and
counts. Never prints or writes raw paths, tags, sample IDs, or file contents.
"""
from __future__ import annotations

from collections import Counter
import hashlib
import os
import re
import stat
import sys

SCHEMA_VERSION = '1'
MAX_TRACE_BYTES = 64 * 1024 * 1024
MAX_PROCESS_LEN = 200

HEX2_RE = re.compile(r'^[0-9a-f]{2}$')
HEX30_RE = re.compile(r'^[0-9a-f]{30}$')
HEX2_BYTES_RE = re.compile(rb'^[0-9a-f]{2}$')
HEX30_BYTES_RE = re.compile(rb'^[0-9a-f]{30}$')
SHORT_HASH_RE = re.compile(r'^[0-9a-f]{2}/[0-9a-f]{6}$')
SAFE_PROCESS_RE = re.compile(r'^[A-Za-z][A-Za-z0-9_]*(?::[A-Za-z][A-Za-z0-9_]*)*$')
TRACE_NAME_RE = re.compile(r'^trace_.*\.txt$')

REQUIRED_TRACE_COLUMNS = ('hash', 'name', 'process', 'workdir')
VALID_TRACE_STATUSES = frozenset(('COMPLETED', 'CACHED'))

WORKDIRS_HEADER = 'task_hash\tworkdir_digest\ttask_name\tstatus\tentry_count\ttask_name_count\n'
PATHS_HEADER = (
    'work_path_digest\tkind\tstatus\ttask_hash\tworkdir_digest\t'
    'task_name\trel_path_digest\trel_collision\trel_group_size\n'
)
SUMMARY_HEADER = 'key\tvalue\n'


class TaskMapError(Exception):
    """Fail-closed error carrying only a static, privacy-safe reason token."""

    def __init__(self, code: str) -> None:
        super().__init__(code)
        self.code = code


def require(ok: bool, code: str) -> None:
    if not ok:
        raise TaskMapError(code)


def sha256_hex(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def lstat_is_dir(path: bytes) -> bool:
    try:
        st = os.lstat(path)
    except OSError:
        return False
    return stat.S_ISDIR(st.st_mode)


def require_real_dir(path: bytes, code: str) -> None:
    try:
        st = os.lstat(path)
    except OSError as exc:
        raise TaskMapError(code) from exc
    require(stat.S_ISDIR(st.st_mode), code)


def give_to_caller(fd: int) -> None:
    if os.geteuid() == 0:
        uid_s = os.environ.get('SUDO_UID', '')
        gid_s = os.environ.get('SUDO_GID', '')
        if uid_s.isdigit() and gid_s.isdigit():
            os.fchown(fd, int(uid_s), int(gid_s))


def write_private_file(out_dir: str, filename: str, content: str) -> None:
    path = os.path.join(out_dir, filename)
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, 'O_NOFOLLOW', 0)
    try:
        fd = os.open(path, flags, 0o600)
    except FileExistsError as exc:
        raise TaskMapError('output_exists') from exc
    except OSError as exc:
        raise TaskMapError('output_write_error') from exc
    try:
        data = content.encode('utf-8')
        view = memoryview(data)
        total = 0
        while total < len(data):
            written = os.write(fd, view[total:])
            require(written > 0, 'output_write_error')
            total += written
        give_to_caller(fd)
    finally:
        os.close(fd)


def prepare_out_dir(work_real: str, out_arg: str) -> str:
    require(bool(out_arg) and '\0' not in out_arg, 'invalid_out_dir')
    out_abs = os.path.abspath(out_arg)
    try:
        st = os.lstat(out_abs)
        exists = True
    except FileNotFoundError:
        st = None
        exists = False
    except OSError as exc:
        raise TaskMapError('invalid_out_dir') from exc

    if exists:
        require(st is not None and stat.S_ISDIR(st.st_mode), 'invalid_out_dir')
        dest_real = os.path.realpath(out_abs)
    else:
        parent = os.path.dirname(out_abs)
        require(os.path.isdir(parent), 'invalid_out_dir')
        dest_real = os.path.join(os.path.realpath(parent), os.path.basename(out_abs))

    require(work_real != os.sep and dest_real != os.sep, 'invalid_out_dir')
    require(
        dest_real != work_real
        and not dest_real.startswith(work_real + os.sep)
        and not work_real.startswith(dest_real + os.sep),
        'out_dir_overlaps_work',
    )

    if not exists:
        try:
            os.mkdir(out_abs, 0o700)
        except OSError as exc:
            raise TaskMapError('invalid_out_dir') from exc
        dir_flags = os.O_RDONLY | getattr(os, 'O_DIRECTORY', 0) | getattr(os, 'O_NOFOLLOW', 0)
        fd = os.open(out_abs, dir_flags)
        try:
            give_to_caller(fd)
        finally:
            os.close(fd)
    return out_abs


def locate_trace(work_real: bytes) -> tuple[bytes, str]:
    genome = os.path.join(work_real, b'genome')
    nf_results = os.path.join(genome, b'nf-results')
    pipeline_info = os.path.join(nf_results, b'pipeline_info')
    require_real_dir(genome, 'missing_pipeline_info')
    require_real_dir(nf_results, 'missing_pipeline_info')
    require_real_dir(pipeline_info, 'missing_pipeline_info')

    matches: list[bytes] = []
    for entry in sorted(os.listdir(pipeline_info)):
        try:
            name_str = entry.decode('utf-8')
        except UnicodeDecodeError:
            continue
        if not TRACE_NAME_RE.fullmatch(name_str):
            continue
        full = os.path.join(pipeline_info, entry)
        st = os.lstat(full)
        require(stat.S_ISREG(st.st_mode), 'invalid_trace_entry')
        matches.append(entry)

    require(len(matches) > 0, 'missing_trace')
    require(len(matches) == 1, 'ambiguous_trace')
    trace_name = matches[0]
    trace_path = os.path.join(pipeline_info, trace_name)
    trace_digest = sha256_hex(b'WORK/genome/nf-results/pipeline_info/' + trace_name)
    return trace_path, trace_digest


def read_trace_text(trace_path: bytes) -> str:
    flags = os.O_RDONLY | getattr(os, 'O_NOFOLLOW', 0)
    try:
        fd = os.open(trace_path, flags)
    except OSError as exc:
        raise TaskMapError('unreadable_trace') from exc
    try:
        st = os.fstat(fd)
        require(stat.S_ISREG(st.st_mode), 'invalid_trace_entry')
        require(0 < st.st_size <= MAX_TRACE_BYTES, 'invalid_trace_size')
        chunks: list[bytes] = []
        total = 0
        while True:
            chunk = os.read(fd, 65536)
            if not chunk:
                break
            total += len(chunk)
            require(total <= MAX_TRACE_BYTES, 'invalid_trace_size')
            chunks.append(chunk)
    finally:
        os.close(fd)

    raw = b''.join(chunks)
    require(b'\x00' not in raw, 'invalid_trace_encoding')
    try:
        return raw.decode('utf-8')
    except UnicodeDecodeError as exc:
        raise TaskMapError('invalid_trace_encoding') from exc


def derive_task_name(process: str, name: str) -> str:
    require(
        bool(SAFE_PROCESS_RE.fullmatch(process)) and len(process) <= MAX_PROCESS_LEN,
        'invalid_process',
    )
    if name == process:
        return process
    require(
        name.startswith(process + ' (') and name.endswith(')') and len(name) > len(process) + 3,
        'name_process_mismatch',
    )
    return process


def parse_workdir(workdir: str, expected_nf_work_prefixes: set[str]) -> tuple[str, str]:
    require(bool(workdir) and workdir != '-', 'invalid_workdir')
    require(workdir.startswith('/'), 'invalid_workdir')
    require('\0' not in workdir and '\r' not in workdir and '\n' not in workdir, 'invalid_workdir')
    stripped = workdir.rstrip('/')
    parts = stripped.split('/')
    require('..' not in parts and '.' not in parts, 'invalid_workdir')
    require(len(parts) >= 4, 'invalid_workdir')
    h2 = parts[-2]
    h30 = parts[-1]
    require(bool(HEX2_RE.fullmatch(h2)) and bool(HEX30_RE.fullmatch(h30)), 'invalid_workdir')
    prefix = '/'.join(parts[:-2]) or '/'
    require(prefix in expected_nf_work_prefixes, 'workdir_outside_nf_work')
    return h2, h30


def parse_trace(
    text: str,
    expected_nf_work_prefixes: set[str],
) -> tuple[dict[str, tuple[str, str, str, str]], int]:
    """Return ({task_hash: (h2, h30, task_name, workdir_digest)}, short_hash_collisions)."""
    lines = text.splitlines()
    require(len(lines) >= 2, 'empty_trace')

    header = lines[0].split('\t')
    require(len(header) == len(set(header)), 'duplicate_trace_header')
    col = {name: idx for idx, name in enumerate(header)}
    for req_col in REQUIRED_TRACE_COLUMNS:
        require(req_col in col, 'missing_trace_column')

    has_status = 'status' in col
    tasks: dict[str, tuple[str, str, str, str]] = {}
    short_hash_to_tasks: dict[str, set[str]] = {}

    for line in lines[1:]:
        if not line:
            continue
        fields = line.split('\t')
        require(len(fields) == len(header), 'malformed_trace_row')

        if has_status:
            status_val = fields[col['status']]
            require(status_val in VALID_TRACE_STATUSES, 'incomplete_trace_task')

        short_hash = fields[col['hash']]
        name_val = fields[col['name']]
        process_val = fields[col['process']]
        workdir_val = fields[col['workdir']]

        require(bool(SHORT_HASH_RE.fullmatch(short_hash)), 'invalid_short_hash')
        task_name = derive_task_name(process_val, name_val)
        h2, h30 = parse_workdir(workdir_val, expected_nf_work_prefixes)
        require(short_hash == f'{h2}/{h30[:6]}', 'hash_workdir_mismatch')

        task_hash = h2 + h30
        require(task_hash not in tasks, 'duplicate_trace_workdir')
        workdir_digest = sha256_hex(f'WORK/nf-work/{h2}/{h30}'.encode('ascii'))
        tasks[task_hash] = (h2, h30, task_name, workdir_digest)
        short_hash_to_tasks.setdefault(short_hash, set()).add(task_hash)

    require(len(tasks) >= 1, 'empty_trace')
    short_hash_collisions = sum(1 for s in short_hash_to_tasks.values() if len(s) > 1)
    return tasks, short_hash_collisions


def walk_entries(
    root_dir: bytes,
    work_prefix: bytes,
    rel_prefix: bytes | None,
) -> list[tuple[str, str, str | None]]:
    """Recursively inventory files and symlinks without following symlinks.

    Returns list of (work_path_digest, kind, rel_path_digest_or_None).
    """
    entries: list[tuple[str, str, str | None]] = []

    def _walk(cur_dir: bytes, cur_work_prefix: bytes, cur_rel_prefix: bytes | None) -> None:
        for name in os.listdir(cur_dir):
            full = cur_dir + b'/' + name
            work_rel = cur_work_prefix + name
            task_rel = (cur_rel_prefix + name) if cur_rel_prefix is not None else None
            st = os.lstat(full)
            if stat.S_ISDIR(st.st_mode):
                _walk(
                    full,
                    work_rel + b'/',
                    (task_rel + b'/') if task_rel is not None else None,
                )
            elif stat.S_ISREG(st.st_mode):
                entries.append((
                    sha256_hex(work_rel),
                    'file',
                    sha256_hex(task_rel) if task_rel is not None else None,
                ))
            elif stat.S_ISLNK(st.st_mode):
                entries.append((
                    sha256_hex(work_rel),
                    'symlink',
                    sha256_hex(task_rel) if task_rel is not None else None,
                ))
            else:
                raise TaskMapError('unsupported_file_type')

    _walk(root_dir, work_prefix, rel_prefix)
    return entries


def build_task_map(work_arg: str, out_arg: str) -> int:
    require(bool(work_arg) and '\0' not in work_arg, 'invalid_work_dir')
    require(os.path.isdir(work_arg), 'invalid_work_dir')
    work_abs = os.path.abspath(work_arg)
    work_real = os.path.realpath(work_arg)
    work_real_b = os.fsencode(work_real)

    nf_work_b = os.path.join(work_real_b, b'nf-work')
    require_real_dir(nf_work_b, 'missing_nf_work')

    trace_path, trace_digest = locate_trace(work_real_b)
    trace_text = read_trace_text(trace_path)

    expected_prefixes = {
        os.path.normpath(os.path.join(work_abs, 'nf-work')),
        os.path.normpath(os.path.join(work_real, 'nf-work')),
    }
    tasks, short_hash_collisions = parse_trace(trace_text, expected_prefixes)

    task_name_counts = Counter(task_name for (_, _, task_name, _) in tasks.values())
    task_name_collisions = sum(1 for count in task_name_counts.values() if count > 1)

    # Inventory nf-work on disk without following symlinks.
    # workdir_rows: list of (task_hash, workdir_digest, task_name, status, entry_count, task_name_count)
    workdir_rows: list[tuple[str, str, str, str, int, int]] = []
    # raw_path_rows: list of (work_path_digest, kind, status, task_hash, workdir_digest, task_name, rel_path_digest)
    raw_path_rows: list[tuple[str, str, str, str, str, str, str]] = []
    seen_work_path_digests: set[str] = set()
    found_trace_tasks: set[str] = set()

    def add_path_row(
        work_path_digest: str,
        kind: str,
        status: str,
        task_hash: str,
        workdir_digest: str,
        task_name: str,
        rel_path_digest: str,
    ) -> None:
        require(work_path_digest not in seen_work_path_digests, 'path_digest_collision')
        seen_work_path_digests.add(work_path_digest)
        raw_path_rows.append((
            work_path_digest,
            kind,
            status,
            task_hash,
            workdir_digest,
            task_name,
            rel_path_digest,
        ))

    for level1_name in os.listdir(nf_work_b):
        level1_path = nf_work_b + b'/' + level1_name
        level1_work_rel = b'WORK/nf-work/' + level1_name
        st1 = os.lstat(level1_path)

        if stat.S_ISREG(st1.st_mode):
            add_path_row(sha256_hex(level1_work_rel), 'file', 'unmapped', '-', '-', '-', '-')
            continue
        if stat.S_ISLNK(st1.st_mode):
            add_path_row(sha256_hex(level1_work_rel), 'symlink', 'unmapped', '-', '-', '-', '-')
            continue
        if not stat.S_ISDIR(st1.st_mode):
            raise TaskMapError('unsupported_file_type')

        if not HEX2_BYTES_RE.fullmatch(level1_name):
            entries = walk_entries(level1_path, level1_work_rel + b'/', None)
            workdir_rows.append(('-', sha256_hex(level1_work_rel), '-', 'unmapped', len(entries), 0))
            for wp_digest, kind, _ in entries:
                add_path_row(wp_digest, kind, 'unmapped', '-', '-', '-', '-')
            continue

        # level1_name is <2hex> directory
        level2_names = os.listdir(level1_path)
        if not level2_names:
            # Empty <2hex> shard directory with no mapped task dirs.
            workdir_rows.append(('-', sha256_hex(level1_work_rel), '-', 'unmapped', 0, 0))
            continue

        for level2_name in level2_names:
            level2_path = level1_path + b'/' + level2_name
            level2_work_rel = level1_work_rel + b'/' + level2_name
            st2 = os.lstat(level2_path)

            if stat.S_ISREG(st2.st_mode):
                add_path_row(sha256_hex(level2_work_rel), 'file', 'unmapped', '-', '-', '-', '-')
                continue
            if stat.S_ISLNK(st2.st_mode):
                add_path_row(sha256_hex(level2_work_rel), 'symlink', 'unmapped', '-', '-', '-', '-')
                continue
            if not stat.S_ISDIR(st2.st_mode):
                raise TaskMapError('unsupported_file_type')

            if not HEX30_BYTES_RE.fullmatch(level2_name):
                entries = walk_entries(level2_path, level2_work_rel + b'/', None)
                workdir_rows.append(('-', sha256_hex(level2_work_rel), '-', 'unmapped', len(entries), 0))
                for wp_digest, kind, _ in entries:
                    add_path_row(wp_digest, kind, 'unmapped', '-', '-', '-', '-')
                continue

            # Valid <2hex>/<30hex> real directory
            h2_str = level1_name.decode('ascii')
            h30_str = level2_name.decode('ascii')
            task_hash = h2_str + h30_str
            workdir_digest = sha256_hex(level2_work_rel)
            entries = walk_entries(level2_path, level2_work_rel + b'/', b'')

            if task_hash in tasks:
                _, _, task_name, expected_wd_digest = tasks[task_hash]
                require(workdir_digest == expected_wd_digest, 'workdir_digest_mismatch')
                found_trace_tasks.add(task_hash)
                workdir_rows.append((
                    task_hash,
                    workdir_digest,
                    task_name,
                    'mapped',
                    len(entries),
                    task_name_counts[task_name],
                ))
                for wp_digest, kind, rel_digest in entries:
                    require(rel_digest is not None, 'internal_rel_digest')
                    add_path_row(wp_digest, kind, 'mapped', task_hash, workdir_digest, task_name, rel_digest)
            else:
                workdir_rows.append((task_hash, workdir_digest, '-', 'unmapped', len(entries), 0))
                for wp_digest, kind, rel_digest in entries:
                    require(rel_digest is not None, 'internal_rel_digest')
                    add_path_row(wp_digest, kind, 'unmapped', task_hash, workdir_digest, '-', rel_digest)

    # Record trace tasks whose workdir is missing (or not a real directory) on disk.
    for task_hash, (_, _, task_name, workdir_digest) in tasks.items():
        if task_hash not in found_trace_tasks:
            workdir_rows.append((
                task_hash,
                workdir_digest,
                task_name,
                'missing',
                0,
                task_name_counts[task_name],
            ))

    # Count (task_name, rel_path_digest) collisions across mapped paths.
    rel_group_counts: Counter[tuple[str, str]] = Counter()
    for _, _, status, _, _, task_name, rel_path_digest in raw_path_rows:
        if status == 'mapped':
            rel_group_counts[(task_name, rel_path_digest)] += 1
    rel_path_collisions = sum(1 for count in rel_group_counts.values() if count > 1)

    workdir_rows.sort(key=lambda r: (r[1], r[0], r[2], r[3]))
    raw_path_rows.sort(key=lambda r: r[0])

    mapped_workdirs = sum(1 for r in workdir_rows if r[3] == 'mapped')
    missing_workdirs = sum(1 for r in workdir_rows if r[3] == 'missing')
    unmapped_workdirs = sum(1 for r in workdir_rows if r[3] == 'unmapped')
    total_paths = len(raw_path_rows)
    mapped_paths = sum(1 for r in raw_path_rows if r[2] == 'mapped')
    unmapped_paths = sum(1 for r in raw_path_rows if r[2] == 'unmapped')

    coverage_ok = (
        len(tasks) >= 1
        and missing_workdirs == 0
        and unmapped_workdirs == 0
        and unmapped_paths == 0
    )
    coverage = 'PASS' if coverage_ok else 'FAIL'

    workdirs_out = [WORKDIRS_HEADER]
    for task_hash, workdir_digest, task_name, status, entry_count, tn_count in workdir_rows:
        workdirs_out.append(
            f'{task_hash}\t{workdir_digest}\t{task_name}\t{status}\t{entry_count}\t{tn_count}\n'
        )

    paths_out = [PATHS_HEADER]
    for wp_digest, kind, status, task_hash, workdir_digest, task_name, rel_digest in raw_path_rows:
        if status == 'mapped':
            group_size = rel_group_counts[(task_name, rel_digest)]
            rel_collision = '1' if group_size > 1 else '0'
        else:
            group_size = 0
            rel_collision = '-'
        paths_out.append(
            f'{wp_digest}\t{kind}\t{status}\t{task_hash}\t{workdir_digest}\t'
            f'{task_name}\t{rel_digest}\t{rel_collision}\t{group_size}\n'
        )

    summary_rows = [
        ('schema_version', SCHEMA_VERSION),
        ('coverage', coverage),
        ('trace_digest', trace_digest),
        ('trace_tasks', str(len(tasks))),
        ('mapped_workdirs', str(mapped_workdirs)),
        ('missing_workdirs', str(missing_workdirs)),
        ('unmapped_workdirs', str(unmapped_workdirs)),
        ('total_paths', str(total_paths)),
        ('mapped_paths', str(mapped_paths)),
        ('unmapped_paths', str(unmapped_paths)),
        ('task_name_collisions', str(task_name_collisions)),
        ('rel_path_collisions', str(rel_path_collisions)),
        ('short_hash_collisions', str(short_hash_collisions)),
    ]
    summary_out = [SUMMARY_HEADER] + [f'{k}\t{v}\n' for k, v in summary_rows]

    out_dir = prepare_out_dir(work_real, out_arg)
    for filename in ('summary.tsv', 'workdirs.tsv', 'paths.tsv'):
        require(not os.path.lexists(os.path.join(out_dir, filename)), 'output_exists')
    write_private_file(out_dir, 'summary.tsv', ''.join(summary_out))
    write_private_file(out_dir, 'workdirs.tsv', ''.join(workdirs_out))
    write_private_file(out_dir, 'paths.tsv', ''.join(paths_out))

    if not coverage_ok:
        sys.stderr.write('task-map failed: incomplete_coverage\n')
        return 2
    return 0


def main(argv: list[str]) -> int:
    try:
        require(len(argv) == 3, 'usage')
        return build_task_map(argv[1], argv[2])
    except TaskMapError as exc:
        sys.stderr.write(f'task-map failed: {exc.code}\n')
        return 1
    except Exception:
        sys.stderr.write('task-map failed: unexpected_error\n')
        return 1


if __name__ == '__main__':
    sys.exit(main(sys.argv))
