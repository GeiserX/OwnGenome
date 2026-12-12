"""Artifact-only fingerprints of the seven known fixture outputs. Never print rows."""
import gzip
import json
import hashlib
import hmac
import os
from pathlib import Path
import re
import sys

CLINICAL = {
    '22fed2d491337b549039f8a126a45372e9a599b39ef118984313558d4327c796',
    '50738a0f539b629b084715d30f8aadef979031873ed81ccc24bbff5e5078f92d',
    '68ab7f6b455e3755beb5e213bb9d630e0099e49ce069c875de2ade70fdc35517',
    '89cd593cdb96f1489113f933b40b7a07a08dd11f86bed121e21547bd9621cfae',
    'e4872b37aff6df02ff4a95e8ececa452789a215be5c7383810c0dee7118d1e92',
    'f9a35aac7c9a0a6e3406f33e910f2e782bc6527aed23b35c3350cc3b5ffc0b13',
}
TARGETS = {'reports-and-pgx-correctness-clinical': CLINICAL,
           'bash-step-09-str': {'c48132e7f80289f0bd37b19ea7f3d5e89e41d975deb72dfca3d46aaf52a66a51'}}
HEADER = 'chrom\tpos\tref\talt\tid\tqual\tfilter\tinfo\tformat\tcalls\tformat_calls\trow\tinfo_sorted\tinfo_fields\n'
def require(ok):
    if not ok:
        raise ValueError('unexpected fixture structure')

def encode(raw, key, detail=False):
    if raw.startswith(b'\x1f\x8b'):
        raw = gzip.decompress(raw)
    require(b'\n#CHROM\t' in raw)
    stream = raw[raw.index(b'\n#CHROM\t')+1:]
    rows = stream.splitlines()
    header = rows[0].split(b'\t')
    require(header[:8] == b'#CHROM POS ID REF ALT QUAL FILTER INFO'.split())
    require(len(header)==8 or (len(header)>9 and header[8]==b'FORMAT'))
    def tag(i, value):
        return hmac.digest(key, bytes([i])+value, 'sha256').hex()
    report = [HEADER]
    for row in rows[1:]:
        f = row.split(b'\t')
        require(len(f)==len(header))
        require(re.fullmatch(rb'(?:chr)?(?:[1-9]|1[0-9]|2[0-2]|X|Y|M|MT)', f[0]))
        require(re.fullmatch(rb'[1-9][0-9]{0,9}',f[1]))
        require(re.fullmatch(rb'[ACGTN]{1,4096}', f[3]))
        require(re.fullmatch(rb'(?:[ACGTN]{1,4096}|\*|\.|<STR[0-9]+>|<NON_REF>)(?:,(?:[ACGTN]{1,4096}|\*|<STR[0-9]+>|<NON_REF>))*', f[4]))
        fields = [f[2], *f[5:8], *[b'\t'.join(f[a:b]) for a,b in [(8,9),(9,None),(8,None)]], row]
        # Diagnostic only. Keep the original row and the ordered INFO hash.
        # Stable sorting retains duplicate-key order, flags and empty fields.
        parts = sorted(f[7].split(b';'), key=lambda item: item.partition(b'=')[0])
        info = []
        if detail:
            for item in parts:
                k = item.partition(b'=')[0]
                require(k in (b'.', b'') or re.fullmatch(rb'[A-Za-z0-9_][A-Za-z0-9_.-]{0,79}', k))
                info.append([k.decode('ascii'), tag(9,item)])
        report.append('\t'.join([f[i].decode('ascii') for i in [0,1,3,4]] +
                                [tag(i,v) for i,v in enumerate(fields)] +
                                [tag(8,b';'.join(parts)),json.dumps(info,separators=(',',':'))])+'\n')
    return ''.join(report), hashlib.sha256(stream).hexdigest()

def collect(work, target, dest, secret):
    key = secret.read_bytes()
    require(len(key)==32)
    seen = set()
    for base, dirs, files in os.walk(work / 'genome'):
        if Path(base)==work/'genome':
            dirs[:] = [d for d in dirs if d not in ('reference','tools')]
        for name in files:
            if not name.endswith(('.vcf','.vcf.gz')):
                continue
            path=Path(base)/name
            ident=hashlib.sha256(b'WORK/'+os.fsencode(path.relative_to(work))).hexdigest()
            if ident not in TARGETS[target]:
                continue
            require(path==path.resolve() and path.is_file() and ident not in seen)
            text,digest=encode(path.read_bytes(),key,target=="bash-step-09-str")
            with (dest/(ident+'.tsv')).open('x') as out:
                out.write(text)
            with (dest/(ident+'.sha256')).open('x') as out:
                out.write(digest+'\n')
            seen.add(ident)
    require(seen==TARGETS[target])

if __name__ == '__main__':
    try:
        collect(Path(sys.argv[1]),sys.argv[2],Path(sys.argv[3]),Path(sys.argv[4]))
    except Exception:
        sys.exit('fixture digest capture failed')
