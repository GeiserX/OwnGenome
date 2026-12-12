'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const { routes, medicines } = require('../../assets/live/explorer-tours.js');
const f = {gene:'DEMO', level:'medicine', card:'cpic', evidence:[['Status','non-normal']]};
const card = {id:'cpic', drug_reference:{DEMO:['example']}, lines:[]};
test('offer only tours backed by visible findings and cards', () => {
  assert.deepEqual(routes([], []).map(t=>t.id), []);
  assert.deepEqual(routes([{finding:f}], ['traits-panel']).map(t=>t.id), ['medicine','traits-panel']);
  const finds = ['review','carrier','act'].map(level=>({finding:{level}}));
  assert.deepEqual(routes(finds,['ancestry-fine']).map(t=>t.id), ['act','carrier','review','ancestry-fine']);
});
test('drug names stay attached to a single supported and unambiguous CPIC call', () => {
  assert.deepEqual(medicines(f,card), ['example']);
  assert.deepEqual(medicines({...f,gene:'HLA-B'}, {...card,drug_reference:{'HLA-B':['example']}}), []);
  assert.deepEqual(medicines(f,null), []);
  assert.deepEqual(medicines({...f, card:'pharmcat'},card), []);
  assert.deepEqual(medicines({...f, gene:'OTHER'},card), []);
  assert.deepEqual(medicines({...f, evidence:[['Status','ambiguous']]},card), []);
  assert.deepEqual(medicines({...f, evidence:[...f.evidence,['Status','incomplete']]},card), []);
  assert.deepEqual(medicines(f,{...card, lines:['WARNING: call needs review']}), []);
});
