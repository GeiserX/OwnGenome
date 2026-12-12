import hashlib,json
from pathlib import Path
v=Path('data/SYN/sv_gridss/SYN_gridss.vcf.gz')
r=json.loads(Path(str(v)+'.ogkey').read_text())
assert r['step']=='04b' and r['self']=='vcf'
h=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert r['outputs']['vcf']['sha256']==h(v)
assert r['outputs']['vcf']['size']==v.stat().st_size
for role in ('res/reference#.dict','res/reference#~.dict'):
 assert r['inputs'][role]=='sha256:'+h(Path('out/original.dict'))
print('Both dictionaries and the published VCF match receipt',r['key'])
