// Keep raw evidence alongside semantic hashes. Unrecognized or oversized
// formats stay byte-exact. Never sort records, columns or report arrays.
import { createHash } from 'node:crypto';
import { gunzipSync, inflateRawSync } from 'node:zlib';
import { normalizeText } from './allowlist.mjs';
const sha = x => createHash('sha256').update(x).digest('hex');
export const limit = 24 * 1024 * 1024;

export function familyOf(name) {
  const leaf = name.split('/').pop();
  if (leaf.endsWith('.g.vcf.gz.pair.tsv')) return 'pair';
  if (/\.vcf(?:\.(?:gz|bgz))?$/i.test(leaf)) return 'vcf';
  if (/\.sam$/i.test(leaf)) return 'sam';
  if (/\.bam$/i.test(leaf)) return 'bam';
  if (/\.pyc$/.test(leaf)) return 'pyc';
  if (/\.zip$/i.test(leaf)) return 'zip';
  if (/\.json$/i.test(leaf)) return 'json';
  if (/\.html?$/i.test(leaf)) return 'html';
  if (/\.tsv(?:\.gz)?$/i.test(leaf)) return 'tsv';
  if (/\.(?:txt|md)$/.test(leaf)) return 'text';
  if (/\.log(?:\.\d+)?$|^\.command\.(?:out|err)$/.test(leaf)) return 'log';
  return 'other';
}

// Explicit generated paths only. Collisions are rejected by the comparator.
export function canonicalName(name) {
  if (/<(?:run|task|stamp)>/.test(name)) return name;
  return name.replace(/(\/(?:nf-work|work)\/)[0-9a-f]{2}\/[0-9a-f]{30}(?=\/)/g, '$1<task>')
    .replace(/(\/\.nextflow\/cache\/)[a-f0-9]{8}-(?:[a-f0-9]{4}-){3}[a-f0-9]{12}(?=\/)/g, '$1<run>')
    .replace(/(\/pipeline_info\/(?:trace|timeline|report|dag)_)\d{4}-\d\d-\d\d_\d\d-\d\d-\d\d(?=\.)/g, '$1<stamp>');
}

// Ordinary single-disk zip archives. Mask just the four DOS clock bytes
// in each matched local and central header and the exact temporary root
// described below. Do not rewrite data, member basenames,
// CRCs, extra fields, compression settings, comments or member order.
function zipClock(bytes, details) {
  const end = bytes.length - 22;
  if (end < 0 || bytes.readUInt32LE(end) !== 0x06054b50 ||
      bytes.readUInt16LE(end+20) || bytes.readUInt32LE(end+4)) return bytes;
  const count = bytes.readUInt16LE(end+10);
  let pos = bytes.readUInt32LE(end+16);
  if (pos + bytes.readUInt32LE(end+12) !== end ||
      count !== bytes.readUInt16LE(end+8)) return bytes;
  const out = Buffer.from(bytes);
  let expected = 0;
  const entries=[];
  for (let i = 0; i < count; i++) {
    if (pos+46 > end || out.readUInt32LE(pos) !== 0x02014b50) return bytes;
    const local = out.readUInt32LE(pos+42);
    if (local !== expected || local+30 > pos || out.readUInt32LE(local) !== 0x04034b50 ||
        (out.readUInt16LE(local+6) & 9) ||
        !out.subarray(local+4,local+30).equals(out.subarray(pos+6,pos+32))) return bytes;
    const name = out.readUInt16LE(pos+28);
    const extra = out.readUInt16LE(pos+30);
    const first=out.subarray(local+30,local+30+name);
    if (!first.equals(out.subarray(pos+46,pos+46+name))) return bytes;
    entries.push({local:local+30,central:pos+46,name:first.toString('latin1')});
    expected = local+30+name+extra+out.readUInt32LE(local+18);
    if (expected > bytes.readUInt32LE(end+16)) return bytes;
    out.fill(0,local+10,local+14);
    out.fill(0,pos+12,pos+16);
    pos += 46+name+extra+out.readUInt16LE(pos+32);
  }
  if (pos!==end || expected!==bytes.readUInt32LE(end+16)) return bytes;
  // The two-member archives use a Python temporary directory as their
  // shared internal root. Preserve the exact filenames and compressed bytes.
  if (entries.length===2 && entries.some(e=>/^tmp[a-z0-9_]{8}\/metadata\.txt$/.test(e.name)) &&
      entries.some(e=>/^tmp[a-z0-9_]{8}\/data\.(tsv|vcf)$/.test(e.name)) &&
      entries[0].name.slice(0,11)===entries[1].name.slice(0,11)) {
    for (const e of entries) {
      out.fill(0,e.local+3,e.local+11);
      out.fill(0,e.central+3,e.central+11);
    }
    details.scratch=true;
  }
  return out;
}

// A single standard gzip member or a stream of BGZF members. Keep every
// non-clock header field except the BGZF length implied by recompression.
// Reject names, comments, other extra fields, padding and trailing bytes.
function checkedGzip(raw) {
  const body = gunzipSync(raw,{maxOutputLength:limit});
  let p=0;
  const headers=[];
  while (p<raw.length) {
    if (raw.readUInt16LE(p)!==0x8b1f || raw[p+2]!==8) return null;
    const flag=raw[p+3];
    if (flag!==0 && flag!==4) return null;
    const start=p+(flag===0?10:18);
    if (flag===4 && !raw.subarray(p+10,p+16).equals(Buffer.from([6,0,66,67,2,0]))) return null;
    const {engine}=inflateRawSync(raw.subarray(start),{info:true,maxOutputLength:limit});
    const end=start+engine.bytesWritten+8;
    if (end>raw.length || (flag===0 && (p!==0||end!==raw.length)) ||
        (flag===4 && p+raw.readUInt16LE(p+16)+1!==end)) return null;
    headers.push([flag,raw[p+8],raw[p+9]]);
    p=end;
  }
  return {body, headers};
}

function textBytes(raw, family) {
  const text = raw.toString('utf8');
  if (text.includes('\0') || !Buffer.from(text).equals(raw)) return raw;
  const lines = text.split('\n');
  if (lines.length > 250000 || /<(?:timestamp|date|id|command|version|metadata|uuid|hash)>/.test(text)) return raw;
  if (family==='html') return raw;
  if (family==='pair') {
    // scripts/03-deepvariant.sh passes this exact UTC invocation ID to record-pair.
    if (lines.length!==9 || lines[8]!=='' || !/^step03-\d{8}T\d{6}Z-[1-9]\d*$/.test(lines[2])) return raw;
    lines[2]='step03-<id>';
    return Buffer.from(lines.join('\n'));
  }
  if (family==='json') JSON.parse(text);
  if (family==='vcf') {
    if (!/^##fileformat=VCFv4\.\d$/.test(lines[0])) return raw;
    const i=lines.findIndex(l=>!l.startsWith('##'));
    if (i<1 || !/^#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO(?:\tFORMAT\t\S+.*)?$/.test(lines[i])) return raw;
    const width=lines[i].split('\t').length;
    if (lines.slice(i+1).some((l,n)=> !l ? n!==lines.length-i-2 :
        l.startsWith('#') || !/^[^\s]+\t\d+\t/.test(l) || l.split('\t').length!==width)) return raw;
  }
  if (family==='sam') {
    if (!lines[0].startsWith('@HD\tVN:')) return raw;
    let records=false;
    for (const line of lines) {
      if (!line) continue;
      if (line.startsWith('@')) { if (records) return raw; }
      else { if (line.split('\t').length<11) return raw; records=true; }
    }
  }
  return Buffer.from(lines.map(line => normalizeText(line, family)).join('\n'));
}

export function semantic(raw, family) {
  const strict = { digest: sha(raw), rule: 'exact' };
  if (raw.length > limit) return strict;
  try {
    let normalized, rule;
    if (family === 'zip') {
      const details={};
      normalized = zipClock(raw, details);
      rule = details.scratch ? 'zip-scratch-clock' : 'zip-clock';
    } else if (family === 'pyc' && raw.length > 16 && raw.readUInt16LE(2) === 0x0a0d &&
               raw.readUInt32LE(4) === 0 && raw.readUInt16LE(0) >= 3390 && raw.readUInt16LE(0) < 3700) {
      // CPython timestamp-based bytecode only, retain source size and code.
      normalized = Buffer.from(raw);
      normalized.fill(0,8,12);
      rule = 'pyc-clock';
    } else if (family === 'vcf' && raw[0] === 31 && raw[1] === 139) {
      const parsed=checkedGzip(raw);
      if (!parsed) return strict;
      const {body,headers}=parsed;
      const data=textBytes(body,'vcf');
      if (data.equals(body)) return strict;
      return { digest:sha(Buffer.concat([Buffer.from(JSON.stringify(headers)+'\n'),data])), rule:'vcf-header' };
    } else if (['vcf','sam','json','pair','tsv','text','log'].includes(family)) {
      normalized = textBytes(raw, family);
      rule = family+'-metadata';
    } else return strict;
    return normalized.equals(raw) ? strict : { digest: sha(normalized), rule };
  } catch { return strict; }
}


// Diagnostic partitions never affect the pass condition. Preserve row order.
// The record hash distinguishes a changed record from a header-only mismatch.
export function recordDigest(raw, family) {
  if (raw.length > limit || (family !== 'vcf' && family !== 'tsv')) return null;
  try {
    const b = raw[0]===31 && raw[1]===139 ? checkedGzip(raw)?.body : raw;
    if (!b || b.includes(0)) return null;
    const text = b.toString('utf8');
    if (!Buffer.from(text).equals(b)) return null;
    const lines = text.split('\n');
    if (lines.length > 250000) return null;
    if (family==='vcf') {
      const start=lines.findIndex(l=>l.startsWith('#CHROM\tPOS\t'));
      if (start<1) return null;
      return sha(lines.slice(start).join('\n'));
    }
    return sha(lines.filter(l=>!l.startsWith('# ')).join('\n'));
  } catch { return null; }
}
