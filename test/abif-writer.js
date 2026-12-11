// Minimal ABIF writer used to build .ab1 test files.
'use strict';

function writeAb1(read, opts) {
  opts = opts || {};
  var order = opts.order || 'GATC';
  var entries = [];
  function add(name, num, type, elSize, data) {
    entries.push({ name: name, num: num, type: type, elSize: elSize, data: data });
  }
  function shortsBuf(arr) {
    var b = Buffer.alloc(arr.length * 2);
    for (var i = 0; i < arr.length; i++) b.writeInt16BE(arr[i], i * 2);
    return b;
  }
  for (var c = 0; c < 4; c++) add('DATA', 9 + c, 4, 2, shortsBuf(read.traces[order[c]]));
  add('FWO_', 1, 2, 1, Buffer.from(order, 'latin1'));
  add('PBAS', 2, 2, 1, Buffer.from(read.bases, 'latin1'));
  add('PLOC', 2, 4, 2, shortsBuf(read.peaks));
  add('PCON', 2, 2, 1, Buffer.from(read.qual));
  var name = read.sampleName || 'test';
  add('SMPL', 1, 18, 1, Buffer.concat([Buffer.from([name.length]), Buffer.from(name, 'latin1')]));

  var header = Buffer.alloc(128);
  var dataParts = [], offset = 128;
  entries.forEach(function (e) {
    if (e.data.length > 4) { e.offset = offset; dataParts.push(e.data); offset += e.data.length; }
  });
  var dirOffset = offset;
  var dir = Buffer.alloc(entries.length * 28);
  entries.forEach(function (e, i) {
    var p = i * 28;
    dir.write(e.name, p, 'latin1');
    dir.writeInt32BE(e.num, p + 4);
    dir.writeInt16BE(e.type, p + 8);
    dir.writeInt16BE(e.elSize, p + 10);
    dir.writeInt32BE(e.data.length / e.elSize, p + 12);
    dir.writeInt32BE(e.data.length, p + 16);
    if (e.data.length > 4) dir.writeInt32BE(e.offset, p + 20);
    else e.data.copy(dir, p + 20);
  });
  header.write('ABIF', 0, 'latin1');
  header.writeInt16BE(101, 4);
  header.write('tdir', 6, 'latin1');
  header.writeInt32BE(1, 10);
  header.writeInt16BE(1023, 14);
  header.writeInt16BE(28, 16);
  header.writeInt32BE(entries.length, 18);
  header.writeInt32BE(dir.length, 22);
  header.writeInt32BE(dirOffset, 26);
  return Buffer.concat([header].concat(dataParts, [dir]));
}

module.exports = { writeAb1: writeAb1 };
