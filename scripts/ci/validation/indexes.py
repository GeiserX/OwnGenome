"""Keep only the registered fixture indexes and digest the indexed reads privately."""
import gzip
import hashlib
import os
from pathlib import Path
import re
import struct
import subprocess
import sys


def digest(data):
    return hashlib.sha256(data).hexdigest()


def query(image, vcf, regions):
    cmd = ['docker', 'run', '--rm', '--network', 'none',
           '-v', str(vcf.parent) + ':/input:ro', image, 'bcftools', 'view', '-H']
    if regions:
        cmd += ['-r', ','.join(regions)]
    return subprocess.run(cmd + ['/input/' + vcf.name], stdout=subprocess.PIPE,
                          stderr=subprocess.DEVNULL, check=True, timeout=120).stdout


def verify(image, vcf, raw, read=query):
    body = gzip.decompress(raw)
    if not body.startswith(b'TBI\x01') or len(body) < 36:
        raise ValueError('index format')
    count, *_, size = struct.unpack_from('<8i', body, 4)
    names = body[36:36+size].split(b'\0')
    if count < 0 or size < 0 or len(names) != count+1 or names[-1]:
        raise ValueError('invalid dictionary')
    regions = [n.decode('ascii') for n in names[:-1]]
    if not all(re.fullmatch(r'(?:chr)?(?:[1-9]|1[0-9]|2[0-2]|X|Y|M|MT)', n) for n in regions):
        raise ValueError('unexpected dictionary')
    sequential = read(image, vcf, [])
    indexed = read(image, vcf, regions or ['chr1'])
    if sequential != indexed or (not regions and sequential):
        raise ValueError('index mismatch')
    return len(regions), len(sequential.splitlines()), digest(sequential)


def capture(work, case, dest, image, targets):
    todo = {k:v for c,k,v in targets if c == case}
    if not todo:
        return
    dest.mkdir(exist_ok=True, mode=0o700)
    label = 'genome-refblocks' if case == 'pharmcat-indel-refblocks-1' else 'genome'
    for base, dirs, files in os.walk(work / label):
        if Path(base) == work / label:
            dirs[:] = [d for d in dirs if d not in ('tools', 'reference')]
        for name in files:
            if not name.endswith('.vcf.gz.tbi'):
                continue
            index = Path(base) / name
            path = b'WORK/' + os.fsencode(index.relative_to(work))
            key = digest(path)
            if key not in todo:
                continue
            vcf = index.with_suffix('')
            if digest(path[:-4]) != todo.pop(key) or any(p != p.resolve() or not p.is_file() for p in (index,vcf)):
                raise ValueError('unexpected path')
            raw = index.read_bytes()
            stats = verify(image, vcf, raw)
            with (dest / (key + '.tbi')).open('xb') as out:
                out.write(raw)
            with (dest / (key + '.tsv')).open('x') as out:
                print(case, key, digest(raw), digest(path[:-4]), digest(vcf.read_bytes()), *stats, sep='\t', file=out)
    if todo:
        raise ValueError('missing index')


if __name__ == '__main__':
    try:
        lines = Path(__file__).with_name('indexes.tsv').read_text().splitlines()[1:]
        capture(Path(sys.argv[1]).resolve(), sys.argv[2], Path(sys.argv[3]), sys.argv[4],
                [line.split('\t') for line in lines])
    except Exception:
        sys.exit('fixture index evidence failed')
