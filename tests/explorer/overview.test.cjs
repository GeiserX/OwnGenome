'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const { matches, locus, bands, region } = require('../../assets/live/explorer-data.js');

test('map coordinates are half-open and VCF positions are already one-based', () => {
  assert.equal(locus({chrom:'chr1', s:0, e:3}), 'chr1:1-3');
  assert.equal(locus({chrom:'chr1', s:0, e:3, pos:1}), 'chr1:1');
  assert.equal(locus(null), '');
});

test('match evidence and changes without interpreting HGVS punctuation as a pattern', () => {
  const record = {finding:{gene:'TEST', evidence:[['ID', 'rs123']]}, row:{hgvs:'c.123+1G>A'}};
  assert.ok(matches(record, ' RS123 '));
  assert.ok(matches(record, 'c.123+1g>a'));
  assert.ok(matches(record, 'test'));
  assert.ok(!matches(record, 'rs12'));
  assert.ok(!matches(record, '.*'));
});

test('bands preserve length, gaps and centromeres', () => {
  const model = {chroms:[{n:'chr1',len:100,cen:[40,50]}, {n:'chr2',len:50,cen:[10,20]}],
    bands:{chr1:{n:2,s:[0,50],e:[40,100],o:{stain:['gneg','gpos100']}}}};
  const blocks = bands(model);
  assert.equal(blocks[0].start, 0);
  assert.equal(blocks[0].end, .4);
  assert.equal(blocks[1].start, .5);
  assert.equal(blocks[1].end, 1);
  assert.equal(blocks.at(-1).end, .5);
});

test('five million sorted calls, 1000 random 2 kb windows, bounded lookup cost', () => {
  const positions = new Uint32Array(5000000);
  for (let i=0; i<positions.length; i++) positions[i] = i*40;
  let reads = 0;
  const tracked = new Proxy(positions, { get(target, key) {
    if (key !== 'length') reads++;
    return target[key];
  }});
  const start = performance.now();
  for (let i=0; i<1000; i++) {
    const first = (i * 37337) % 4999950;
    assert.deepEqual(region(tracked, first*40, first*40+2000), [first, first+50]);
  }
  assert.ok(reads <= 46000, 'each window needs at most two binary searches');
  assert.ok(performance.now() - start < 1000, 'viewport searches exceeded one second');
});
