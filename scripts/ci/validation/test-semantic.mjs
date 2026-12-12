import assert from 'node:assert/strict';
import { execFileSync, spawnSync } from 'node:child_process';
import { gzipSync } from 'node:zlib';
import { mkdtempSync, mkdirSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import test from 'node:test';
import { canonicalName, semantic } from './semantic.mjs';

const zip = (year, text) => execFileSync('python3', ['-c', [
  'import zipfile, sys, io',
  'buf=io.BytesIO()',
  'with zipfile.ZipFile(buf,"w") as z:',
  '  z.writestr(zipfile.ZipInfo("record.tsv",(int(sys.argv[1]),1,1,0,0,0)),sys.argv[2])',
  'sys.stdout.buffer.write(buf.getvalue())'
].join('\n'), String(year), text]);

test('ZIP clock fields can change, member bytes cannot', () => {
  const first = semantic(zip(2024,'score\t7'), 'zip');
  assert.equal(first.rule, 'zip-clock');
  assert.deepEqual(first, semantic(zip(2026,'score\t7'), 'zip'));
  assert.notEqual(first.digest, semantic(zip(2026,'score\t8'), 'zip').digest);
  assert.equal(semantic(Buffer.from('truncated'), 'zip').rule, 'exact');
});

test('normalize only well formed generated path segments', () => {
  assert.equal(canonicalName('WORK/nf-work/af/'+'3'.repeat(30)+'/table.tsv'), 'WORK/nf-work/<task>/table.tsv');
  assert.equal(canonicalName('WORK/sample-1234/table.tsv'), 'WORK/sample-1234/table.tsv');
});

test('all 84 must match after the actual inventory and comparison code', t => {
  const d = mkdtempSync(join(tmpdir(),'pair-'));
  t.after(() => rmSync(d, { recursive:true, force:true }));
  const cli = fileURLToPath(new URL('./inventory.mjs', import.meta.url));
  const run = (...args) => spawnSync(process.execPath,[cli,...args], {encoding:'utf8'}).status;
  const table=join(d,'roster.tsv');
  const ids=Array.from({length:84}, (_,i)=>'t'+i);
  writeFileSync(table,'case\n'+ids.join('\n')+'\n');
  function arm(index, date, base, gt, qc) {
    const root=join(d,String(index));
    const work=join(root,'work'), repo=join(root,'repo'), out=join(root,'hashes');
    for (const dir of [work,repo]) mkdirSync(dir,{recursive:true});
    assert.equal(run('before',work,repo,out),0);
    const vcf='##fileformat=VCFv4.2\n##fileDate='+date+'\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\n1\t5\t.\tC\t'+base+'\t.\tPASS\t.\tGT\t'+gt+'\n';
    writeFileSync(join(work,'result.vcf.gz'),gzipSync(vcf));
    writeFileSync(join(work,'qc.tsv'),'# run_date='+date+'\nscore\t'+qc+'\n');
    assert.equal(run('after',work,repo,out,'t0'),0);
    for (const id of ids.slice(1)) writeFileSync(join(out,id+'.json'),JSON.stringify({case:id,outputs:[{
      path:'a'.repeat(64),change:'created',kind:'file',sha256:'b'.repeat(64)
    }]})+'\n');
    return out;
  }
  const first=arm(1,'2025-04-01','A','0/1',12);
  for (const [i,base,gt,qc,want] of [[2,'A','0/1',12,0],[3,'G','0/1',12,1],[4,'A','1/1',12,1],[5,'A','0/1',13,1]]) {
    assert.equal(run('compare',table,first,arm(i,'2026-02-02',base,gt,qc)),want);
  }
});

test('reject ambiguous format, payload and placeholder collisions', () => {
  const src=Buffer.from('##fileformat=VCFv4.2\n##fileDate=20240102\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t2\t.\tC\tG\t.\tPASS\t.\n');
  const packed=gzipSync(src);
  assert.equal(semantic(packed,'vcf').rule,'vcf-header');
  const remark=Buffer.concat([packed.subarray(0,10),Buffer.from('kept\0'),packed.subarray(10)]);
  remark[3]=16;
  for (const content of [remark, Buffer.concat([packed,Buffer.from([0])]),Buffer.from('##fileDate=20260101\nbroken')]) {
    assert.equal(semantic(content,'vcf').rule,'exact');
  }
  const html=Buffer.from('<textarea><meta name="generated_at" content="2025-01-01T00:00:00Z"></textarea>');
  assert.equal(semantic(html,'html').rule,'exact');
  const literal=semantic(Buffer.from('{"generated_at":"<timestamp>"}'),'json');
  const clock=semantic(Buffer.from('{"generated_at":"2025-01-01T00:00:00Z"}'),'json');
  assert.notDeepEqual(literal,clock);
  assert.equal(literal.rule,'exact');
  assert.notEqual(clock.rule,'exact');
});

test('keep ZIP member basenames and data while masking only the matching temporary root', () => {
  const fixture=(prefix, text)=>execFileSync('python3',['-c',[
    'import zipfile, sys, io',
    'buf=io.BytesIO()',
    'with zipfile.ZipFile(buf,"w") as z:',
    '  z.writestr(sys.argv[1]+"/data.tsv",sys.argv[2])',
    '  z.writestr(sys.argv[1]+"/metadata.txt","note")',
    'sys.stdout.buffer.write(buf.getvalue())'
  ].join('\n'), prefix, text]);
  const x=semantic(fixture('tmp0123abcd','qc=4'),'zip');
  assert.equal(x.rule,'zip-scratch-clock');
  assert.deepEqual(x,semantic(fixture('tmp6789efgh','qc=4'),'zip'));
  assert.notDeepEqual(x,semantic(fixture('tmp6789efgh','qc=3'),'zip'));
  assert.notDeepEqual(x,semantic(fixture('leg6789efgh','qc=4'),'zip'));
});

test('a change beside a generated invocation id remains visible', () => {
  const pair=(id,tail)=>semantic(Buffer.from(['a','b',id,'d','e','f','g',tail,''].join('\n')),'pair');
  const a=pair('step03-20261111T060708Z-123','7');
  assert.equal(a.rule,'pair-metadata');
  assert.deepEqual(a,pair('step03-20261212T010203Z-12345','7'));
  assert.notDeepEqual(a,pair('step03-20261212T010203Z-12345','8'));
  assert.notDeepEqual(a,pair('other-20261212T010203Z-12345','7'));
});

test('contig field order cannot mask altered lengths or names', () => {
  const format=(attrs)=>semantic(Buffer.from('##fileformat=VCFv4.2\n##fileDate=20250102\n##contig=<'+attrs+'>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'),'vcf');
  const a=format('ID=1,length=12,assembly=X');
  assert.deepEqual(a,format('ID=1,assembly=X,length=12'));
  assert.notDeepEqual(a,format('ID=1,assembly=X,length=13'));
  assert.notDeepEqual(a,format('ID=2,assembly=X,length=12'));
});
