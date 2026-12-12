#!/usr/bin/env python3
"""Offline synthetic tests for scripts/ci/validation/task-map.py."""
from __future__ import annotations

import hashlib
import os
from pathlib import Path
import stat
import subprocess
import sys
import tempfile

SCRIPT = Path(__file__).resolve().with_name('task-map.py')
SECRET_TOKENS = (
    'SECRET_SAMPLE',
    'PRIVATE_CASE',
    'SENSITIVE_TAG',
    'secret_payload',
    'secret_filename',
    'outside_secret',
    'stray_secret',
)


def sha256_hex(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def run_cli(work: Path, out: Path, extra_args: list[str] | None = None) -> subprocess.CompletedProcess[str]:
    cmd = [sys.executable, '-B', str(SCRIPT), str(work), str(out)]
    if extra_args is not None:
        cmd = [sys.executable, '-B', str(SCRIPT), *extra_args]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    combined = res.stdout + res.stderr
    for secret in SECRET_TOKENS:
        assert secret not in combined, f'secret leaked in logs: {secret}'
    assert str(work) not in combined, 'work path leaked in logs'
    assert str(out) not in combined, 'out path leaked in logs'
    assert 'Traceback' not in combined, 'traceback leaked in logs'
    return res


def assert_private_outputs(out: Path, work: Path) -> tuple[dict[str, str], list[dict[str, str]], list[dict[str, str]]]:
    assert (os.lstat(out).st_mode & 0o077) == 0, 'out_dir must be private (0700)'
    expected_files = {'summary.tsv', 'workdirs.tsv', 'paths.tsv'}
    assert set(os.listdir(out)) == expected_files
    for name in expected_files:
        p = out / name
        st = os.lstat(p)
        assert stat.S_ISREG(st.st_mode)
        assert (st.st_mode & 0o077) == 0, f'{name} must be 0600'
        text = p.read_text('utf-8')
        for secret in SECRET_TOKENS:
            assert secret not in text, f'secret {secret} leaked in {name}'
        assert str(work) not in text, f'work path leaked in {name}'
        assert str(out) not in text, f'out path leaked in {name}'
        assert 'nf-work' not in text, f'raw nf-work path leaked in {name}'

    summary = {}
    summary_lines = (out / 'summary.tsv').read_text('utf-8').splitlines()
    assert summary_lines[0] == 'key\tvalue'
    for line in summary_lines[1:]:
        k, v = line.split('\t')
        summary[k] = v

    def parse_tsv(name: str) -> list[dict[str, str]]:
        lines = (out / name).read_text('utf-8').splitlines()
        cols = lines[0].split('\t')
        return [dict(zip(cols, line.split('\t'))) for line in lines[1:]]

    return summary, parse_tsv('workdirs.tsv'), parse_tsv('paths.tsv')


def make_workspace(root: Path, name: str = 'PRIVATE_CASE_work') -> tuple[Path, Path, Path]:
    work = root / name
    nf_work = work / 'nf-work'
    pipeline_info = work / 'genome' / 'nf-results' / 'pipeline_info'
    nf_work.mkdir(parents=True)
    pipeline_info.mkdir(parents=True)
    return work, nf_work, pipeline_info


def write_trace(pipeline_info: Path, header: list[str], rows: list[list[str]], filename: str = 'trace_2026-12-12_01-02-03.txt') -> Path:
    trace = pipeline_info / filename
    lines = ['\t'.join(header)] + ['\t'.join(r) for r in rows]
    trace.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    return trace


def make_task_dir(nf_work: Path, h2: str, h30: str) -> Path:
    d = nf_work / h2 / h30
    d.mkdir(parents=True, exist_ok=True)
    return d


def test_normal_and_serial_vs_split_grouping() -> None:
    with tempfile.TemporaryDirectory(prefix='taskmap-test-') as td:
        root = Path(td)
        outside = root / 'outside_secret_dir'
        outside.mkdir()
        (outside / 'outside_secret_file.txt').write_text('secret_payload', encoding='utf-8')

        def build_leg(leg: str, hashes: list[tuple[str, str]], full_trace: bool) -> tuple[dict[str, str], list[dict[str, str]], list[dict[str, str]]]:
            work, nf_work, pinfo = make_workspace(root, f'PRIVATE_CASE_{leg}')
            out = root / f'out_{leg}'
            specs = [
                ('OWNGENOME:CLINVAR_SCREEN', 'OWNGENOME:CLINVAR_SCREEN (SECRET_SAMPLE_01)'),
                ('MOSDEPTH', 'MOSDEPTH (1)'),
                ('DELLY_SV', 'DELLY_SV'),
                ('VCFANNO', 'VCFANNO (SECRET_SAMPLE_01 (chr20))'),
            ]
            if full_trace:
                header = ['task_id', 'hash', 'name', 'status', 'process', 'tag', 'workdir']
            else:
                header = ['hash', 'name', 'process', 'workdir']
            rows = []
            for idx, ((h2, h30), (proc, tname)) in enumerate(zip(hashes, specs), start=1):
                tdir = make_task_dir(nf_work, h2, h30)
                (tdir / '.command.sh').write_text('secret_payload', encoding='utf-8')
                sub = tdir / 'nested'
                sub.mkdir()
                (sub / f'secret_filename_{idx}.tsv').write_text('secret_payload', encoding='utf-8')
                # Symlinks: to file, to outside dir, to parent loop, and broken
                os.symlink(str(outside / 'outside_secret_file.txt'), tdir / 'in_link')
                os.symlink(str(outside), tdir / 'dir_link')
                os.symlink('..', tdir / 'loop_link')
                os.symlink('/nonexistent/SENSITIVE_TAG', tdir / 'broken_link')
                wd_str = str(nf_work / h2 / h30)
                short_h = f'{h2}/{h30[:6]}'
                if full_trace:
                    st = 'CACHED' if idx == 2 else 'COMPLETED'
                    rows.append([str(idx), short_h, tname, st, proc, 'SENSITIVE_TAG', wd_str])
                else:
                    rows.append([short_h, tname, proc, wd_str])

            write_trace(pinfo, header, rows)
            res = run_cli(work, out)
            assert res.returncode == 0, res.stderr
            assert res.stdout == '' and res.stderr == ''
            summary, workdirs, paths = assert_private_outputs(out, work)
            assert summary['schema_version'] == '1'
            assert summary['coverage'] == 'PASS'
            assert summary['trace_tasks'] == '4'
            assert summary['mapped_workdirs'] == '4'
            assert summary['missing_workdirs'] == '0'
            assert summary['unmapped_workdirs'] == '0'
            assert summary['total_paths'] == '24'  # 4 tasks * (2 files + 4 symlinks)
            assert summary['mapped_paths'] == '24'
            assert summary['unmapped_paths'] == '0'
            assert summary['task_name_collisions'] == '0'
            assert summary['rel_path_collisions'] == '0'
            assert summary['short_hash_collisions'] == '0'

            # Verify exact inventory.mjs digest compatibility on one file and one symlink.
            h2_0, h30_0 = hashes[0]
            expected_file_wp = sha256_hex(f'WORK/nf-work/{h2_0}/{h30_0}/nested/secret_filename_1.tsv'.encode())
            expected_file_rel = sha256_hex(b'nested/secret_filename_1.tsv')
            expected_wd_digest = sha256_hex(f'WORK/nf-work/{h2_0}/{h30_0}'.encode())
            by_wp = {r['work_path_digest']: r for r in paths}
            assert expected_file_wp in by_wp
            row = by_wp[expected_file_wp]
            assert row['kind'] == 'file'
            assert row['status'] == 'mapped'
            assert row['task_hash'] == h2_0 + h30_0
            assert row['workdir_digest'] == expected_wd_digest
            assert row['task_name'] == 'OWNGENOME:CLINVAR_SCREEN'
            assert row['rel_path_digest'] == expected_file_rel
            assert row['rel_collision'] == '0'
            assert row['rel_group_size'] == '1'

            expected_dir_link_wp = sha256_hex(f'WORK/nf-work/{h2_0}/{h30_0}/dir_link'.encode())
            assert by_wp[expected_dir_link_wp]['kind'] == 'symlink'
            # Ensure dir_link was NOT traversed.
            traversed_wp = sha256_hex(f'WORK/nf-work/{h2_0}/{h30_0}/dir_link/outside_secret_file.txt'.encode())
            assert traversed_wp not in by_wp

            return summary, workdirs, paths

        serial_hashes = [
            ('aa', '0' * 29 + '1'),
            ('bb', '1' * 29 + '2'),
            ('cc', '2' * 29 + '3'),
            ('dd', '3' * 29 + '4'),
        ]
        split_hashes = [
            ('11', 'a' * 29 + '1'),
            ('22', 'b' * 29 + '2'),
            ('33', 'c' * 29 + '3'),
            ('44', 'd' * 29 + '4'),
        ]
        _, _, serial_paths = build_leg('serial', serial_hashes, full_trace=False)
        _, _, split_paths = build_leg('split', split_hashes, full_trace=True)

        # Serial vs split grouping by (task_name, rel_path_digest, kind) matches 1-to-1!
        serial_keys = {(r['task_name'], r['rel_path_digest'], r['kind']) for r in serial_paths}
        split_keys = {(r['task_name'], r['rel_path_digest'], r['kind']) for r in split_paths}
        assert serial_keys == split_keys
        assert len(serial_keys) == 24


def test_collisions_supported() -> None:
    with tempfile.TemporaryDirectory(prefix='taskmap-test-') as td:
        root = Path(td)
        work, nf_work, pinfo = make_workspace(root)
        out = root / 'out'
        # Two tasks with:
        # 1) Same 2/6 short hash prefix ('ab/123456') -> short_hash_collision
        # 2) Same process ('VCFANNO') -> task_name_collision & rel_path_collision on shared files
        h2 = 'ab'
        h30_a = '123456' + 'a' * 24
        h30_b = '123456' + 'b' * 24
        dir_a = make_task_dir(nf_work, h2, h30_a)
        dir_b = make_task_dir(nf_work, h2, h30_b)
        (dir_a / '.command.out').write_text('a', encoding='utf-8')
        (dir_b / '.command.out').write_text('b', encoding='utf-8')
        (dir_a / 'only_a.txt').write_text('a', encoding='utf-8')
        (dir_b / 'only_b.txt').write_text('b', encoding='utf-8')

        write_trace(
            pinfo,
            ['hash', 'name', 'process', 'workdir'],
            [
                ['ab/123456', 'VCFANNO (SECRET_SAMPLE_A)', 'VCFANNO', str(dir_a)],
                ['ab/123456', 'VCFANNO (SECRET_SAMPLE_B)', 'VCFANNO', str(dir_b)],
            ],
        )
        res = run_cli(work, out)
        assert res.returncode == 0, res.stderr
        summary, workdirs, paths = assert_private_outputs(out, work)
        assert summary['coverage'] == 'PASS'
        assert summary['trace_tasks'] == '2'
        assert summary['mapped_workdirs'] == '2'
        assert summary['task_name_collisions'] == '1'
        assert summary['rel_path_collisions'] == '1'
        assert summary['short_hash_collisions'] == '1'

        assert all(w['task_name_count'] == '2' for w in workdirs)
        assert {w['task_hash'] for w in workdirs} == {h2 + h30_a, h2 + h30_b}

        cmd_rel = sha256_hex(b'.command.out')
        colliding = [p for p in paths if p['rel_path_digest'] == cmd_rel]
        unique = [p for p in paths if p['rel_path_digest'] != cmd_rel]
        assert len(colliding) == 2
        assert all(p['rel_collision'] == '1' and p['rel_group_size'] == '2' for p in colliding)
        assert len(unique) == 2
        assert all(p['rel_collision'] == '0' and p['rel_group_size'] == '1' for p in unique)


def test_missing_workdir_invalidates_coverage() -> None:
    with tempfile.TemporaryDirectory(prefix='taskmap-test-') as td:
        root = Path(td)
        work, nf_work, pinfo = make_workspace(root)
        out = root / 'out'
        h2, h30_ok = 'aa', '0' * 30
        h30_missing = 'f' * 30
        d_ok = make_task_dir(nf_work, h2, h30_ok)
        (d_ok / '.exitcode').write_text('0', encoding='utf-8')

        write_trace(
            pinfo,
            ['hash', 'name', 'process', 'workdir'],
            [
                [f'{h2}/{h30_ok[:6]}', 'MOSDEPTH (SECRET_SAMPLE)', 'MOSDEPTH', str(d_ok)],
                [f'{h2}/{h30_missing[:6]}', 'DELLY (SECRET_SAMPLE)', 'DELLY', str(nf_work / h2 / h30_missing)],
            ],
        )
        res = run_cli(work, out)
        assert res.returncode == 2
        assert res.stderr == 'task-map failed: incomplete_coverage\n'
        summary, workdirs, _ = assert_private_outputs(out, work)
        assert summary['coverage'] == 'FAIL'
        assert summary['mapped_workdirs'] == '1'
        assert summary['missing_workdirs'] == '1'
        by_hash = {w['task_hash']: w for w in workdirs}
        assert by_hash[h2 + h30_missing]['status'] == 'missing'
        assert by_hash[h2 + h30_missing]['task_name'] == 'DELLY'
        assert by_hash[h2 + h30_missing]['entry_count'] == '0'


def test_symlinked_task_workdir_not_traversed_and_invalidates() -> None:
    with tempfile.TemporaryDirectory(prefix='taskmap-test-') as td:
        root = Path(td)
        work, nf_work, pinfo = make_workspace(root)
        out = root / 'out'
        outside = root / 'outside_secret_target'
        outside.mkdir()
        (outside / 'secret_filename.txt').write_text('secret_payload', encoding='utf-8')
        h2, h30 = 'cc', '1' * 30
        (nf_work / h2).mkdir()
        os.symlink(str(outside), nf_work / h2 / h30)

        write_trace(
            pinfo,
            ['hash', 'name', 'process', 'workdir'],
            [[f'{h2}/{h30[:6]}', 'ROH (SECRET_SAMPLE)', 'ROH', str(nf_work / h2 / h30)]],
        )
        res = run_cli(work, out)
        assert res.returncode == 2
        summary, workdirs, paths = assert_private_outputs(out, work)
        assert summary['coverage'] == 'FAIL'
        assert summary['missing_workdirs'] == '1'
        assert summary['unmapped_paths'] == '1'
        assert len(workdirs) == 1 and workdirs[0]['status'] == 'missing'
        assert len(paths) == 1 and paths[0]['kind'] == 'symlink' and paths[0]['status'] == 'unmapped'


def test_unmapped_workdir_and_stray_paths_invalidate_coverage() -> None:
    with tempfile.TemporaryDirectory(prefix='taskmap-test-') as td:
        root = Path(td)
        work, nf_work, pinfo = make_workspace(root)
        out = root / 'out'
        d_mapped = make_task_dir(nf_work, 'aa', '0' * 30)
        (d_mapped / 'ok.txt').write_text('ok', encoding='utf-8')

        # Unmapped <2hex>/<30hex> workdir with a file
        d_unmapped = make_task_dir(nf_work, 'bb', '9' * 30)
        (d_unmapped / 'stray_secret.txt').write_text('secret_payload', encoding='utf-8')

        # Stray top-level file, stray non-hex dir, empty stray dir, empty 2-hex dir, non-30-hex subdir
        (nf_work / 'stray_secret_top.txt').write_text('secret_payload', encoding='utf-8')
        (nf_work / 'stage').mkdir()
        (nf_work / 'stage' / 'stray_secret_stage.txt').write_text('secret_payload', encoding='utf-8')
        (nf_work / 'empty_stray').mkdir()
        (nf_work / 'ee').mkdir()
        (nf_work / 'aa' / 'not30hex').mkdir()

        write_trace(
            pinfo,
            ['hash', 'name', 'process', 'workdir'],
            [['aa/000000', 'CPIC_LOOKUP (SECRET_SAMPLE)', 'CPIC_LOOKUP', str(d_mapped)]],
        )
        res = run_cli(work, out)
        assert res.returncode == 2
        assert res.stderr == 'task-map failed: incomplete_coverage\n'
        summary, workdirs, paths = assert_private_outputs(out, work)
        assert summary['coverage'] == 'FAIL'
        assert summary['mapped_workdirs'] == '1'
        assert summary['unmapped_workdirs'] == '5'  # bb/9*30, stage, empty_stray, ee, aa/not30hex
        assert summary['mapped_paths'] == '1'
        assert summary['unmapped_paths'] == '3'  # bb/9*30/stray, top stray, stage/stray

        unmapped_wd = [w for w in workdirs if w['task_hash'] == 'bb' + '9' * 30]
        assert len(unmapped_wd) == 1
        assert unmapped_wd[0]['status'] == 'unmapped'
        assert unmapped_wd[0]['task_name'] == '-'
        assert unmapped_wd[0]['entry_count'] == '1'

        unmapped_paths = [p for p in paths if p['status'] == 'unmapped']
        assert len(unmapped_paths) == 3
        assert all(p['rel_collision'] == '-' and p['rel_group_size'] == '0' for p in unmapped_paths)


def test_fail_closed_negative_cases() -> None:
    with tempfile.TemporaryDirectory(prefix='taskmap-test-') as td:
        root = Path(td)

        # 1. Bad CLI args
        res = run_cli(root, root / 'o', extra_args=[str(root)])
        assert res.returncode == 1 and res.stderr == 'task-map failed: usage\n'

        # 2. Missing trace
        w, nfw, pinfo = make_workspace(root, 'case_missing_trace')
        out = root / 'out_missing_trace'
        res = run_cli(w, out)
        assert res.returncode == 1 and res.stderr == 'task-map failed: missing_trace\n'
        assert not out.exists()

        # 3. Ambiguous trace (2 trace files)
        d = make_task_dir(nfw, 'aa', '0' * 30)
        row = ['aa/000000', 'PROC (SECRET_SAMPLE)', 'PROC', str(d)]
        write_trace(pinfo, ['hash', 'name', 'process', 'workdir'], [row], 'trace_2026-12-12_01-00-00.txt')
        write_trace(pinfo, ['hash', 'name', 'process', 'workdir'], [row], 'trace_2026-12-12_02-00-00.txt')
        res = run_cli(w, root / 'out_ambig')
        assert res.returncode == 1 and res.stderr == 'task-map failed: ambiguous_trace\n'

        # Helper for single-trace negative cases
        def check_bad_trace(
            label: str,
            header: list[str],
            rows: list[list[str]],
            expected_code: str,
        ) -> None:
            w2, nfw2, pinfo2 = make_workspace(root, f'case_{label}')
            d2 = make_task_dir(nfw2, 'aa', '0' * 30)
            resolved_rows = [[cell.replace('{WD}', str(d2)).replace('{NFW}', str(nfw2)) for cell in r] for r in rows]
            write_trace(pinfo2, header, resolved_rows)
            o2 = root / f'out_{label}'
            r2 = run_cli(w2, o2)
            assert r2.returncode == 1, f'{label}: expected exit 1, got {r2.returncode} ({r2.stderr})'
            assert r2.stderr == f'task-map failed: {expected_code}\n', f'{label}: got {r2.stderr!r}'
            assert not o2.exists(), f'{label}: should not create output on fatal error'

        hdr = ['hash', 'name', 'process', 'workdir']
        check_bad_trace('empty_trace', hdr, [], 'empty_trace')
        check_bad_trace('missing_col', ['hash', 'name', 'process'], [['aa/000000', 'PROC', 'PROC']], 'missing_trace_column')
        check_bad_trace('dup_header', ['hash', 'name', 'process', 'workdir', 'hash'], [['aa/000000', 'PROC', 'PROC', '{WD}', 'aa/000000']], 'duplicate_trace_header')
        check_bad_trace('malformed_row', hdr, [['aa/000000', 'PROC', 'PROC']], 'malformed_trace_row')
        check_bad_trace('failed_status', hdr + ['status'], [['aa/000000', 'PROC', 'PROC', '{WD}', 'FAILED']], 'incomplete_trace_task')
        check_bad_trace('unsafe_process_space', hdr, [['aa/000000', 'PROC (SECRET_SAMPLE)', 'PROC (SECRET_SAMPLE)', '{WD}']], 'invalid_process')
        check_bad_trace('unsafe_process_slash', hdr, [['aa/000000', 'PROC/SECRET_SAMPLE', 'PROC/SECRET_SAMPLE', '{WD}']], 'invalid_process')
        check_bad_trace('unsafe_process_dash', hdr, [['aa/000000', '-', '-', '{WD}']], 'invalid_process')
        check_bad_trace('name_mismatch', hdr, [['aa/000000', 'OTHER (SECRET_SAMPLE)', 'PROC', '{WD}']], 'name_process_mismatch')
        check_bad_trace('empty_parens', hdr, [['aa/000000', 'PROC ()', 'PROC', '{WD}']], 'name_process_mismatch')
        check_bad_trace('hash_mismatch', hdr, [['bb/000000', 'PROC', 'PROC', '{WD}']], 'hash_workdir_mismatch')
        check_bad_trace('bad_short_hash', hdr, [['zz/000000', 'PROC', 'PROC', '{WD}']], 'invalid_short_hash')
        check_bad_trace('workdir_outside', hdr, [['aa/000000', 'PROC', 'PROC', '/tmp/other/aa/' + '0' * 30]], 'workdir_outside_nf_work')
        check_bad_trace('workdir_dotdot', hdr, [['aa/000000', 'PROC', 'PROC', '{NFW}/../nf-work/aa/' + '0' * 30]], 'invalid_workdir')
        check_bad_trace('dup_workdir', hdr, [
            ['aa/000000', 'PROC_A (SECRET_SAMPLE)', 'PROC_A', '{WD}'],
            ['aa/000000', 'PROC_B (SECRET_SAMPLE)', 'PROC_B', '{WD}'],
        ], 'duplicate_trace_workdir')

        # 4. Out dir inside work dir
        w3, nfw3, pinfo3 = make_workspace(root, 'case_overlap')
        d3 = make_task_dir(nfw3, 'aa', '0' * 30)
        write_trace(pinfo3, hdr, [['aa/000000', 'PROC', 'PROC', str(d3)]])
        r3 = run_cli(w3, w3 / 'nested-out')
        assert r3.returncode == 1 and r3.stderr == 'task-map failed: out_dir_overlaps_work\n'

        # 5. Existing output file refuses overwrite
        o3 = root / 'out_existing'
        o3.mkdir(mode=0o700)
        (o3 / 'paths.tsv').write_text('existing', encoding='utf-8')
        r4 = run_cli(w3, o3)
        assert r4.returncode == 1 and r4.stderr == 'task-map failed: output_exists\n'
        assert not (o3 / 'summary.tsv').exists()

        # 6. Symlinked trace rejected
        w4, nfw4, pinfo4 = make_workspace(root, 'case_symtrace')
        d4 = make_task_dir(nfw4, 'aa', '0' * 30)
        real_trace = root / 'real_trace.txt'
        real_trace.write_text('hash\tname\tprocess\tworkdir\naa/000000\tPROC\tPROC\t' + str(d4) + '\n', encoding='utf-8')
        os.symlink(str(real_trace), pinfo4 / 'trace_2026-12-12_01-02-03.txt')
        r5 = run_cli(w4, root / 'out_symtrace')
        assert r5.returncode == 1 and r5.stderr == 'task-map failed: invalid_trace_entry\n'

        # 7. FIFO inside nf-work fails closed
        w5, nfw5, pinfo5 = make_workspace(root, 'case_fifo')
        d5 = make_task_dir(nfw5, 'aa', '0' * 30)
        os.mkfifo(d5 / 'secret_fifo')
        write_trace(pinfo5, hdr, [['aa/000000', 'PROC', 'PROC', str(d5)]])
        r6 = run_cli(w5, root / 'out_fifo')
        assert r6.returncode == 1 and r6.stderr == 'task-map failed: unsupported_file_type\n'

        # 8. Symlinked nf-work fails closed
        w6 = root / 'case_sym_nfwork'
        (w6 / 'genome' / 'nf-results' / 'pipeline_info').mkdir(parents=True)
        real_nfw = root / 'real_nfw'
        real_nfw.mkdir()
        os.symlink(str(real_nfw), w6 / 'nf-work')
        r7 = run_cli(w6, root / 'out_sym_nfw')
        assert r7.returncode == 1 and r7.stderr == 'task-map failed: missing_nf_work\n'

        # 9. Symlinked out_dir fails closed
        real_out = root / 'real_out'
        real_out.mkdir(mode=0o700)
        sym_out = root / 'sym_out'
        os.symlink(str(real_out), sym_out)
        r8 = run_cli(w3, sym_out)
        assert r8.returncode == 1 and r8.stderr == 'task-map failed: invalid_out_dir\n'

        # 10. Non-UTF8 and NUL bytes in trace fail closed
        w7, nfw7, pinfo7 = make_workspace(root, 'case_bad_bytes')
        make_task_dir(nfw7, 'aa', '0' * 30)
        (pinfo7 / 'trace_2026-12-12_01-02-03.txt').write_bytes(b'hash\tname\tprocess\tworkdir\n\xff\xfe\n')
        r9 = run_cli(w7, root / 'out_bad_utf8')
        assert r9.returncode == 1 and r9.stderr == 'task-map failed: invalid_trace_encoding\n'
        (pinfo7 / 'trace_2026-12-12_01-02-03.txt').write_bytes(b'hash\tname\tprocess\tworkdir\naa/000000\tPROC\x00\tPROC\t/x\n')
        r10 = run_cli(w7, root / 'out_nul')
        assert r10.returncode == 1 and r10.stderr == 'task-map failed: invalid_trace_encoding\n'

        # 11. Pre-existing empty out_dir succeeds
        pre_out = root / 'preexisting_out'
        pre_out.mkdir(mode=0o700)
        r11 = run_cli(w3, pre_out)
        assert r11.returncode == 0
        summary11, _, _ = assert_private_outputs(pre_out, w3)
        assert summary11['coverage'] == 'PASS'


def main() -> None:
    test_normal_and_serial_vs_split_grouping()
    test_collisions_supported()
    test_missing_workdir_invalidates_coverage()
    test_symlinked_task_workdir_not_traversed_and_invalidates()
    test_unmapped_workdir_and_stray_paths_invalidate_coverage()
    test_fail_closed_negative_cases()
    print('Task map coverage, collision, fail-closed and privacy checks passed.')


if __name__ == '__main__':
    main()
