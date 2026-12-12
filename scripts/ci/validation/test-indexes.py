import gzip
from pathlib import Path
import struct
from tempfile import TemporaryDirectory
from unittest.mock import patch
from indexes import capture, verify, digest

raw = gzip.compress(b'TBI\x01' + struct.pack('<8i', 1, 2, 1, 2, 0, 35, 0, 5) + b'chr1\x00')
def equal(image, vcf, regions):
    assert regions in ([], ['chr1'])
    return b'one\ntwo\n'

assert verify('fake', None, raw, equal) == (1, 2, digest(b'one\ntwo\n'))
for bad, reader in [(raw, lambda i, v, r: b'one' if r else b'two'),
                    (gzip.compress(b'not an index'), equal),
                    (gzip.compress(gzip.decompress(raw).replace(b'chr1', b'priv')), equal)]:
    try:
        verify('fake', None, bad, reader)
    except ValueError:
        continue
    raise AssertionError('invalid evidence accepted')

with TemporaryDirectory() as tmp:
    base = Path(tmp).resolve()
    dest = base/'out'
    (base/'genome').mkdir()
    name = 'genome/input.vcf.gz'
    (base/name).write_bytes(b'private')
    (base/(name+'.tbi')).write_bytes(raw)
    (base/'genome/other.vcf.gz.tbi').write_bytes(b'not selected')
    key = digest(('WORK/'+name+'.tbi').encode())
    targets = [('test',key,digest(('WORK/'+name).encode()))]
    with patch('indexes.query', equal), patch('indexes.verify', return_value=(1,2,digest(b'one\ntwo\n'))):
        capture(base, 'test', dest, 'fake', targets)
    assert {p.name for p in dest.iterdir()} == {key+'.tsv', key+'.tbi'}
    assert (dest/(key+'.tbi')).read_bytes()==raw
    assert b'private' not in (dest/(key+'.tsv')).read_bytes()
    (base/(name+'.tbi')).unlink()
    try:
        capture(base, 'test', dest, 'fake', targets)
    except ValueError:
        pass
    else:
        raise AssertionError('missing index accepted')
print('Fixture index selection and read controls passed.')
