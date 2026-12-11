'use strict';
var test = require('node:test');
var assert = require('node:assert/strict');
var core = require('../src/core.js');
var sample = require('../src/sample.js');
var writeAb1 = require('./abif-writer.js').writeAb1;

function goodRead(seq) {
  return { bases: seq, qual: seq.split('').map(function () { return 40; }) };
}

test('reverse complement handles IUPAC codes', function () {
  assert.equal(core.revComp('ACGTRYN'), 'NRYACGT');
  assert.equal(core.revComp(core.revComp('GATTACAKM')), 'GATTACAKM');
});

test('FASTA parsing keeps the first record and strips numbers/spaces', function () {
  var f = core.parseFasta('>my ref\nACGT acgt\n1 ttaa\n>second\nGGGG\n');
  assert.equal(f.name, 'my ref');
  assert.equal(f.seq, 'ACGTACGTTTAA');
  assert.equal(core.parseFasta('acgu\n').seq, 'ACGT');
});

test('global-ish alignment places an identical read correctly', function () {
  var ref = sample.randomSeq(500, 1);
  var a = core.align(ref.slice(100, 300), ref);
  assert.equal(a.targetStart, 100);
  assert.equal(a.targetEnd, 300);
  assert.equal(a.query, a.target);
});

test('affine gaps keep a 3 bp deletion in one block', function () {
  var ref = sample.randomSeq(400, 2);
  var read = ref.slice(50, 200) + ref.slice(203, 350);
  var a = core.align(read, ref);
  assert.match(a.query, /[ACGT]---[ACGT]/);
  assert.equal((a.query.match(/-/g) || []).length, 3);
});

test('checkRead: perfect clone gives "correct"', function () {
  var ref = sample.randomSeq(800, 3);
  var r = core.checkRead(goodRead(ref.slice(100, 700)), ref);
  assert.equal(r.verdict, 'correct');
  assert.equal(r.strand, 1);
  assert.deepEqual(r.coverage, [101, 700]);
});

test('checkRead: reverse read with substitution, insertion and deletion', function () {
  var ref = sample.randomSeq(1000, 4);
  // ref pos 301 (1-based) C/A/G/T -> something else
  var b = ref[300], alt = b === 'A' ? 'C' : 'A';
  var clone = ref.slice(0, 300) + alt + ref.slice(301, 500) + 'GGT' + ref.slice(500, 700) + ref.slice(702);
  var read = core.revComp(clone.slice(150, 850));
  var r = core.checkRead(goodRead(read), ref);
  assert.equal(r.strand, -1);
  assert.equal(r.verdict, 'mutation');
  var types = r.events.map(function (e) { return e.type + '@' + e.refPos; });
  assert.ok(types.indexOf('substitution@301') >= 0, types.join());
  var ins = r.events.find(function (e) { return e.type === 'insertion'; });
  assert.equal(ins.length, 3);
  assert.ok(Math.abs(ins.refPos - 500) <= 3, 'insertion near 500: ' + ins.refPos);
  var del = r.events.find(function (e) { return e.type === 'deletion'; });
  assert.equal(del.length, 2);
  assert.ok(Math.abs(del.refPos - 701) <= 2, 'deletion near 701: ' + del.refPos);
  assert.match(r.message, /Mutation at 301/);
});

test('checkRead: low-quality mismatch is flagged, not called a mutation', function () {
  var ref = sample.randomSeq(600, 5);
  var seq = ref.slice(50, 550);
  var i = 200, alt = seq[i] === 'A' ? 'G' : 'A';
  seq = seq.slice(0, i) + alt + seq.slice(i + 1);
  var read = goodRead(seq);
  read.qual[i] = 8;
  var r = core.checkRead(read, ref);
  assert.equal(r.verdict, 'correct-check');
  assert.equal(r.events.length, 1);
  assert.equal(r.events[0].confident, false);
});

test('checkRead: N in the read is "unclear", not a mutation', function () {
  var ref = sample.randomSeq(600, 6);
  var seq = ref.slice(50, 550);
  seq = seq.slice(0, 100) + 'N' + seq.slice(101);
  var r = core.checkRead(goodRead(seq), ref);
  assert.equal(r.verdict, 'correct-check');
  assert.equal(r.events[0].type, 'ambiguous');
});

test('checkRead: wrong reference is reported as no match', function () {
  var ref = sample.randomSeq(800, 7);
  var other = sample.randomSeq(600, 8);
  var r = core.checkRead(goodRead(other.slice(0, 500)), ref);
  assert.equal(r.verdict, 'no-match');
});

test('checkRead: circular reference handles reads across the origin', function () {
  var ref = sample.randomSeq(3000, 9);
  var read = ref.slice(2700) + ref.slice(0, 300);
  var r = core.checkRead(goodRead(read), ref, { circular: true });
  assert.equal(r.verdict, 'correct');
  assert.equal(r.coverage[0], 2701);
  assert.equal(r.coverage[1], 300);
  assert.equal(r.wrapsOrigin, true);
});

test('Mott trimming drops poor ends', function () {
  var q = [5, 5, 5, 5, 40, 40, 40, 40, 40, 40, 5, 5, 5];
  assert.deepEqual(core.mottTrim(q, 'NNNNACGTACNNN'), [4, 10]);
  assert.deepEqual(core.mottTrim(null, 'NNACGTN'), [2, 6]);
});

test('ABIF round trip: base calls, qualities, peaks and traces', function () {
  var ex = sample.example();
  var buf = writeAb1(ex.read);
  var parsed = core.parseAb1(new Uint8Array(buf));
  assert.equal(parsed.bases, ex.read.bases);
  assert.deepEqual(parsed.qual, ex.read.qual);
  assert.deepEqual(parsed.peaks, ex.read.peaks);
  assert.equal(parsed.traces.A.length, ex.read.traces.A.length);
  assert.equal(parsed.traces.G[100], ex.read.traces.G[100]);
  assert.equal(parsed.sampleName, 'Example_clone3_rev');
});

test('ABIF reader rejects other files', function () {
  assert.throws(function () { core.parseAb1(new Uint8Array(Buffer.from('>seq\nACGT\nACGTACGTACGTACGTACGTACGTACGTACGT'))); }, /Not an ABIF/);
});

test('the built-in example finds the planted mutation and the weak peak', function () {
  var ex = sample.example();
  var r = core.checkRead(ex.read, ex.reference);
  assert.equal(r.strand, -1);
  assert.equal(r.verdict, 'mutation');
  var sub = r.events.filter(function (e) { return e.confident; });
  assert.equal(sub.length, 1);
  assert.equal(sub[0].refPos, 612);
  assert.equal(sub[0].ref, 'A');
  assert.equal(sub[0].read, 'G');
  var weak = r.events.filter(function (e) { return !e.confident; });
  assert.equal(weak.length, 1);
  assert.equal(weak[0].refPos, 840);
  assert.equal(r.verdict, 'mutation');
});
