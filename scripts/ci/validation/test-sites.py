import os
import gzip
from sites import encode
head = b'##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tfake_subject\n'
row = b'chr1\t2\tprivate\tA\tG\t45\tPASS\tQ=3\tGT:DP\t0/1:9\n'
key = os.urandom(32)
def probe(payload):
    return encode(head+payload,key)[0].splitlines()[1].split('\t')
base = probe(row)
assert len(base)==12 and all(len(h)==64 for h in base[4:])
assert encode(head+row,key)==encode(gzip.compress(head+row),key)
assert 'private' not in str(base) and 'fake_subject' not in str(base) and '0/1' not in str(base)
for old,new,indices in [(b'0/1',b'1/1',[9,10,11]),(b'45',b'44',[5,11]),(b'Q=3',b'Q=4',[7,11]),(b'GT:DP',b'GT:AD',[8,10,11]),(b'\tG\t',b'\tC\t',[3,11])]:
    assert [i for i,(a,b) in enumerate(zip(base,probe(row.replace(old,new)))) if a!=b]==indices
for invalid in [b'identifier',b'/private/path',b'chrX\tbad']:
    try:
        probe(row.replace(b'chr1',invalid))
    except ValueError:
        continue
    raise AssertionError('invalid site accepted')
assert len(probe(row.replace(b'\tG\t',b'\t<STR3>,<STR8>\t')))==12
print('Site digest and privacy checks passed.')
