/*
 * Core: sequence helpers, ABIF (.ab1) reader, quality trimming,
 * affine-gap pairwise alignment and the variant/verdict summary.
 * Works in the browser (window.SangerCore) and in Node (module.exports).
 */
(function (root) {
  'use strict';

  // ---------- Sequence helpers ----------

  var COMP = {
    A: 'T', C: 'G', G: 'C', T: 'A', U: 'A', N: 'N',
    R: 'Y', Y: 'R', S: 'S', W: 'W', K: 'M', M: 'K',
    B: 'V', V: 'B', D: 'H', H: 'D', '-': '-'
  };

  // IUPAC code -> set of bases it stands for
  var IUPAC = {
    A: 'A', C: 'C', G: 'G', T: 'T', U: 'T',
    R: 'AG', Y: 'CT', S: 'CG', W: 'AT', K: 'GT', M: 'AC',
    B: 'CGT', D: 'AGT', H: 'ACT', V: 'ACG', N: 'ACGT'
  };

  function cleanSeq(s) {
    return String(s || '').toUpperCase().replace(/U/g, 'T').replace(/[^ACGTRYSWKMBDHVN]/g, '');
  }

  function revComp(s) {
    var out = new Array(s.length);
    for (var i = 0, n = s.length; i < n; i++) {
      out[n - 1 - i] = COMP[s[i]] || 'N';
    }
    return out.join('');
  }

  // Parse FASTA (first record) or plain sequence text.
  function parseFasta(text) {
    text = String(text || '').replace(/^﻿/, '');
    var lines = text.split(/\r?\n/);
    var name = '';
    var seq = [];
    var seen = false;
    for (var i = 0; i < lines.length; i++) {
      var line = lines[i].trim();
      if (!line || line[0] === ';') continue;
      if (line[0] === '>') {
        if (seen) break; // only the first record
        seen = true;
        name = line.slice(1).trim();
        continue;
      }
      seq.push(line.replace(/[\s\d]/g, ''));
    }
    return { name: name, seq: cleanSeq(seq.join('')) };
  }

  // Do two (possibly ambiguous) bases share at least one possibility?
  function compatible(a, b) {
    var sa = IUPAC[a], sb = IUPAC[b];
    if (!sa || !sb) return false;
    for (var i = 0; i < sa.length; i++) if (sb.indexOf(sa[i]) >= 0) return true;
    return false;
  }

  function isAmbiguous(b) {
    return !(b === 'A' || b === 'C' || b === 'G' || b === 'T');
  }

  // ---------- ABIF (.ab1) reader ----------

  function toDataView(buf) {
    if (buf instanceof DataView) return buf;
    if (buf instanceof ArrayBuffer) return new DataView(buf);
    if (ArrayBuffer.isView(buf)) return new DataView(buf.buffer, buf.byteOffset, buf.byteLength);
    throw new Error('Unsupported buffer type');
  }

  function parseAb1(buffer) {
    var dv = toDataView(buffer);
    if (dv.byteLength < 34) throw new Error('File is too small to be an .ab1 trace.');
    var magic = String.fromCharCode(dv.getUint8(0), dv.getUint8(1), dv.getUint8(2), dv.getUint8(3));
    if (magic !== 'ABIF') throw new Error('Not an ABIF (.ab1) file.');

    // Root directory entry starts at byte 6.
    var dirCount = dv.getInt32(6 + 12, false);
    var dirOffset = dv.getInt32(6 + 20, false);
    var dirEntrySize = dv.getInt16(6 + 10, false) || 28;
    if (dirOffset < 0 || dirOffset + dirCount * dirEntrySize > dv.byteLength) {
      throw new Error('Damaged .ab1 file (directory out of range).');
    }

    var tags = {};
    for (var i = 0; i < dirCount; i++) {
      var p = dirOffset + i * dirEntrySize;
      var name = String.fromCharCode(dv.getUint8(p), dv.getUint8(p + 1), dv.getUint8(p + 2), dv.getUint8(p + 3));
      var num = dv.getInt32(p + 4, false);
      var entry = {
        type: dv.getInt16(p + 8, false),
        elSize: dv.getInt16(p + 10, false),
        count: dv.getInt32(p + 12, false),
        size: dv.getInt32(p + 16, false),
        // Data of 4 bytes or less is stored in the offset field itself.
        offset: dv.getInt32(p + 16, false) <= 4 ? p + 20 : dv.getInt32(p + 20, false)
      };
      tags[name + num] = entry;
    }

    function bytes(tag) {
      var e = tags[tag];
      if (!e || e.offset + e.size > dv.byteLength) return null;
      return new Uint8Array(dv.buffer, dv.byteOffset + e.offset, e.size);
    }
    function str(tag) {
      var b = bytes(tag);
      if (!b) return null;
      var s = '';
      for (var i = 0; i < b.length; i++) s += String.fromCharCode(b[i]);
      return s;
    }
    function shorts(tag) {
      var e = tags[tag];
      if (!e || e.offset + e.count * 2 > dv.byteLength) return null;
      var out = new Int16Array(e.count);
      for (var i = 0; i < e.count; i++) out[i] = dv.getInt16(e.offset + i * 2, false);
      return out;
    }
    function pstring(tag) {
      var b = bytes(tag);
      if (!b || !b.length) return '';
      var n = Math.min(b[0], b.length - 1);
      var s = '';
      for (var i = 1; i <= n; i++) s += String.fromCharCode(b[i]);
      return s;
    }

    // Edited base calls (PBAS2) are preferred, original calls (PBAS1) as fallback.
    var bases = str('PBAS2') || str('PBAS1');
    if (!bases) throw new Error('No base calls found in this .ab1 file.');
    bases = bases.replace(/\0+$/, '').toUpperCase();

    var peaks = shorts('PLOC2') || shorts('PLOC1');
    var qualBytes = bytes('PCON2') || bytes('PCON1');
    var qual = null;
    if (qualBytes) {
      qual = new Array(qualBytes.length);
      for (var q = 0; q < qualBytes.length; q++) qual[q] = qualBytes[q] > 127 ? 0 : qualBytes[q];
    }

    var order = (str('FWO_1') || 'GATC').slice(0, 4).toUpperCase();
    var traces = {};
    for (var c = 0; c < 4; c++) {
      var t = shorts('DATA' + (9 + c));
      if (t) traces[order[c]] = t;
    }

    var n = bases.length;
    return {
      sampleName: pstring('SMPL1'),
      bases: cleanSeqKeepLength(bases),
      qual: qual && qual.length >= n ? qual.slice(0, n) : null,
      peaks: peaks && peaks.length >= n ? Array.prototype.slice.call(peaks, 0, n) : null,
      traces: Object.keys(traces).length === 4 ? traces : null
    };
  }

  // Keep one character per base call so positions stay in step with peaks.
  function cleanSeqKeepLength(s) {
    var out = '';
    for (var i = 0; i < s.length; i++) {
      var ch = s[i] === 'U' ? 'T' : s[i];
      out += IUPAC[ch] ? ch : 'N';
    }
    return out;
  }

  // ---------- Quality trimming (modified Mott algorithm) ----------

  // Returns [start, end) of the best-quality stretch. Without qualities,
  // trims leading/trailing Ns only.
  function mottTrim(qual, seq, cutoff) {
    var n = seq.length;
    if (!qual) {
      var s = 0, e = n;
      while (s < e && seq[s] === 'N') s++;
      while (e > s && seq[e - 1] === 'N') e--;
      return [s, e];
    }
    cutoff = cutoff == null ? 0.05 : cutoff;
    var best = 0, bestS = 0, bestE = 0, run = 0, runS = 0;
    for (var i = 0; i < n; i++) {
      var perr = Math.pow(10, -qual[i] / 10);
      run += cutoff - perr;
      if (run <= 0) { run = 0; runS = i + 1; continue; }
      if (run > best) { best = run; bestS = runS; bestE = i + 1; }
    }
    return [bestS, bestE];
  }

  // ---------- Affine-gap alignment (Gotoh) ----------

  var DEFAULT_SCORING = { match: 2, mismatch: -3, ambiguous: 0, gapOpen: -6, gapExtend: -1 };

  function pairScore(a, b, sc) {
    if (a === b && !isAmbiguous(a)) return sc.match;
    if (isAmbiguous(a) || isAmbiguous(b)) return compatible(a, b) ? sc.ambiguous : sc.mismatch;
    return sc.mismatch;
  }

  /*
   * Aligns query (read) to target (reference) with free end gaps on both
   * sequences ("overlap" alignment): the read may start/end anywhere in the
   * reference and may hang over its ends without penalty.
   * Gap of length L costs gapOpen + (L - 1) * gapExtend.
   */
  function align(query, target, scoring) {
    var sc = Object.assign({}, DEFAULT_SCORING, scoring || {});
    var n = query.length, m = target.length;
    if (!n || !m) throw new Error('Both sequences must be non-empty.');
    if ((n + 1) * (m + 1) > 60e6) throw new Error('Sequences are too long to align here (limit about 60 million cells).');

    var NEG = -1e9;
    var W = m + 1;
    // Rolling score rows: H = best, E = gap in query (move along target), F = gap in target.
    var Hp = new Float64Array(W), Hc = new Float64Array(W);
    var Ep = new Float64Array(W), Ec = new Float64Array(W);
    var Fp = new Float64Array(W), Fc = new Float64Array(W);
    // Traceback byte per cell:
    // bits 0-1: source of H (0 diag, 1 E, 2 F, 3 start)
    // bit 2: E opened from H (else extended)
    // bit 3: F opened from H (else extended)
    var tb = new Uint8Array((n + 1) * W);
    var open = sc.gapOpen, ext = sc.gapExtend;

    for (var j = 0; j <= m; j++) { Hp[j] = 0; Ep[j] = NEG; Fp[j] = NEG; tb[j] = 3; }

    var bestScore = NEG, bestI = 0, bestJ = 0;

    for (var i = 1; i <= n; i++) {
      Hc[0] = 0; Ec[0] = NEG; Fc[0] = NEG; tb[i * W] = 3;
      var qi = query[i - 1];
      var row = i * W;
      for (j = 1; j <= m; j++) {
        // E: gap in query, consumes target[j-1] (deletion in read)
        var eOpen = Hc[j - 1] + open, eExt = Ec[j - 1] + ext;
        var e, bits = 0;
        if (eOpen >= eExt) { e = eOpen; bits |= 4; } else e = eExt;
        // F: gap in target, consumes query[i-1] (insertion in read)
        var fOpen = Hp[j] + open, fExt = Fp[j] + ext;
        var f;
        if (fOpen >= fExt) { f = fOpen; bits |= 8; } else f = fExt;
        var d = Hp[j - 1] + pairScore(qi, target[j - 1], sc);
        var h = d, src = 0;
        if (e > h) { h = e; src = 1; }
        if (f > h) { h = f; src = 2; }
        Hc[j] = h; Ec[j] = e; Fc[j] = f;
        tb[row + j] = bits | src;
      }
      // Free trailing gap in target: read may end before the reference ends.
      if (i === n) {
        for (j = 0; j <= m; j++) if (Hc[j] > bestScore) { bestScore = Hc[j]; bestI = n; bestJ = j; }
      }
      // Free trailing overhang of the read past the reference end.
      if (Hc[m] > bestScore || (i === n && Hc[m] >= bestScore)) {
        if (Hc[m] > bestScore) { bestScore = Hc[m]; bestI = i; bestJ = m; }
      }
      var t;
      t = Hp; Hp = Hc; Hc = t;
      t = Ep; Ep = Ec; Ec = t;
      t = Fp; Fp = Fc; Fc = t;
    }

    // Traceback
    var qa = [], ta = [], qIdx = [], tIdx = [];
    i = bestI; j = bestJ;
    var state = 0; // 0 = H, 1 = E, 2 = F
    while (i > 0 && j > 0) {
      var cell = tb[i * W + j];
      if (state === 0) {
        var s = cell & 3;
        if (s === 0) {
          qa.push(query[i - 1]); ta.push(target[j - 1]); qIdx.push(i - 1); tIdx.push(j - 1);
          i--; j--;
        } else state = s;
      } else if (state === 1) {
        qa.push('-'); ta.push(target[j - 1]); qIdx.push(-1); tIdx.push(j - 1);
        if (cell & 4) state = 0;
        j--;
      } else {
        qa.push(query[i - 1]); ta.push('-'); qIdx.push(i - 1); tIdx.push(-1);
        if (cell & 8) state = 0;
        i--;
      }
    }
    qa.reverse(); ta.reverse(); qIdx.reverse(); tIdx.reverse();

    var qStart = qIdx.find(function (x) { return x >= 0; });
    var tStart = tIdx.find(function (x) { return x >= 0; });
    var qEnd = -1, tEnd = -1;
    for (var k = qIdx.length - 1; k >= 0; k--) if (qIdx[k] >= 0) { qEnd = qIdx[k] + 1; break; }
    for (k = tIdx.length - 1; k >= 0; k--) if (tIdx[k] >= 0) { tEnd = tIdx[k] + 1; break; }

    return {
      score: bestScore,
      query: qa.join(''), target: ta.join(''),
      queryIndex: qIdx, targetIndex: tIdx,
      queryStart: qStart == null ? 0 : qStart, queryEnd: qEnd < 0 ? 0 : qEnd,
      targetStart: tStart == null ? 0 : tStart, targetEnd: tEnd < 0 ? 0 : tEnd
    };
  }

  // ---------- Read vs reference check ----------

  /*
   * read: { bases, qual?, peaks?, traces? } (bases in the sequenced orientation)
   * reference: string
   * options: { minQuality (default 20), trim (default true), circular (default false) }
   */
  function checkRead(read, reference, options) {
    options = options || {};
    var minQ = options.minQuality == null ? 20 : options.minQuality;
    var ref = cleanSeq(reference);
    var bases = read.bases;
    if (!bases || !bases.length) throw new Error('The read has no bases.');
    if (!ref.length) throw new Error('The reference is empty.');

    var trim = options.trim === false ? [0, bases.length] : mottTrim(read.qual, bases);
    if (trim[1] - trim[0] < 20) {
      return { ok: false, verdict: 'unusable', message: 'The read has fewer than 20 good-quality bases, so it cannot be checked.', trim: trim };
    }
    var used = bases.slice(trim[0], trim[1]);

    // For a circular reference (plasmid), allow reads across the origin.
    var target = ref, circ = !!options.circular && ref.length > 1;
    if (circ) target = ref + ref.slice(0, Math.min(ref.length, used.length + 200));

    var fwd = align(used, target, options.scoring);
    var rc = revComp(used);
    var rev = align(rc, target, options.scoring);
    var strand = rev.score > fwd.score ? -1 : 1;
    var aln = strand === 1 ? fwd : rev;
    var qSeq = strand === 1 ? used : rc;

    // Map an index in qSeq back to the original read index.
    function origIndex(qi) {
      return strand === 1 ? trim[0] + qi : trim[1] - 1 - qi;
    }
    function qualAt(qi) {
      if (!read.qual) return null;
      return read.qual[origIndex(qi)];
    }
    function refPos(ti) { return (ti % ref.length) + 1; } // 1-based

    var events = [];
    var cols = aln.query.length;
    var matches = 0, aligned = 0, lowQualCols = 0;
    var c = 0;
    while (c < cols) {
      var qb = aln.query[c], tb = aln.target[c];
      if (qb !== '-' && tb !== '-') {
        aligned++;
        var q = qualAt(aln.queryIndex[c]);
        if (q != null && q < minQ) lowQualCols++;
        if (qb === tb && !isAmbiguous(qb)) { matches++; c++; continue; }
        var ambiguous = isAmbiguous(qb) || isAmbiguous(tb);
        if (ambiguous && compatible(qb, tb) && isAmbiguous(tb) && !isAmbiguous(qb)) {
          // Read resolves an ambiguous reference base: fine.
          matches++; c++; continue;
        }
        events.push({
          type: isAmbiguous(qb) ? 'ambiguous' : 'substitution',
          refPos: refPos(aln.targetIndex[c]),
          ref: tb, read: qb,
          readIndex: origIndex(aln.queryIndex[c]),
          quality: q,
          column: c,
          length: 1
        });
        c++;
        continue;
      }
      // Gap run
      var start = c;
      var kind = qb === '-' ? 'deletion' : 'insertion';
      var refS = '', readS = '', quals = [];
      while (c < cols && (kind === 'deletion' ? aln.query[c] === '-' : aln.target[c] === '-')) {
        refS += aln.target[c]; readS += aln.query[c];
        if (kind === 'insertion') { var qq = qualAt(aln.queryIndex[c]); if (qq != null) quals.push(qq); }
        c++;
      }
      var ev = {
        type: kind,
        column: start,
        length: c - start,
        ref: refS.replace(/-/g, ''), read: readS.replace(/-/g, '')
      };
      if (kind === 'deletion') {
        ev.refPos = refPos(aln.targetIndex[start]);
        // Quality of the flanking read bases
        var left = neighbourQuery(aln, start, -1), right = neighbourQuery(aln, c - 1, 1);
        var fq = [left, right].filter(function (x) { return x != null; }).map(qualAt).filter(function (x) { return x != null; });
        ev.quality = fq.length ? Math.min.apply(null, fq) : null;
        ev.readIndex = left != null ? origIndex(left) : (right != null ? origIndex(right) : null);
      } else {
        // Insertion sits after this reference position.
        var lt = neighbourTarget(aln, start, -1);
        ev.refPos = lt != null ? refPos(lt) : refPos(aln.targetStart) - 1;
        ev.quality = quals.length ? Math.min.apply(null, quals) : null;
        ev.readIndex = origIndex(aln.queryIndex[start]);
      }
      events.push(ev);
    }

    events.forEach(function (ev) {
      ev.confident = ev.type !== 'ambiguous' && (ev.quality == null || ev.quality >= minQ);
    });

    var covStart = refPos(aln.targetStart);
    var covEnd = refPos(aln.targetEnd - 1);
    var identity = aligned ? matches / aligned : 0;

    var confident = events.filter(function (e) { return e.confident; });
    var uncertain = events.filter(function (e) { return !e.confident; });
    var verdict, message;
    if (identity < 0.8 || aln.query.length < 20) {
      verdict = 'no-match';
      message = 'The read does not match this reference well (' + Math.round(identity * 100) + '% identity). Check that you picked the right reference.';
    } else if (confident.length === 0) {
      verdict = uncertain.length ? 'correct-check' : 'correct';
      message = 'Clone correct over reference ' + covStart + '–' + covEnd +
        (uncertain.length ? ' (' + uncertain.length + ' low-quality position' + (uncertain.length > 1 ? 's' : '') + ' to check by eye).' : '.');
    } else {
      verdict = 'mutation';
      message = confident.map(describeEvent).join('; ');
    }

    return {
      ok: true,
      verdict: verdict,
      message: message,
      strand: strand,
      trim: trim,
      identity: identity,
      alignedBases: aligned,
      lowQualityBases: lowQualCols,
      coverage: [covStart, covEnd],
      wrapsOrigin: circ && aln.targetEnd > ref.length,
      events: events,
      alignment: aln,
      readLength: bases.length,
      refLength: ref.length,
      minQuality: minQ
    };
  }

  function neighbourQuery(aln, col, dir) {
    for (var k = col + dir; k >= 0 && k < aln.queryIndex.length; k += dir) {
      if (aln.queryIndex[k] >= 0) return aln.queryIndex[k];
    }
    return null;
  }
  function neighbourTarget(aln, col, dir) {
    for (var k = col + dir; k >= 0 && k < aln.targetIndex.length; k += dir) {
      if (aln.targetIndex[k] >= 0) return aln.targetIndex[k];
    }
    return null;
  }

  function describeEvent(e) {
    if (e.type === 'substitution') return 'Mutation at ' + e.refPos + ' (' + e.ref + '→' + e.read + ')';
    if (e.type === 'ambiguous') return 'Unclear base at ' + e.refPos + ' (' + e.ref + '→' + e.read + ')';
    if (e.type === 'deletion') {
      return e.length === 1 ? 'Deletion at ' + e.refPos + ' (' + e.ref + ')'
        : 'Deletion of ' + e.length + ' bp at ' + e.refPos + '–' + (e.refPos + e.length - 1) + ' (' + e.ref + ')';
    }
    return 'Insertion of ' + e.length + ' bp after ' + e.refPos + ' (' + e.read + ')';
  }

  var api = {
    cleanSeq: cleanSeq,
    revComp: revComp,
    parseFasta: parseFasta,
    parseAb1: parseAb1,
    mottTrim: mottTrim,
    align: align,
    checkRead: checkRead,
    describeEvent: describeEvent,
    compatible: compatible,
    DEFAULT_SCORING: DEFAULT_SCORING
  };

  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.SangerCore = api;
})(typeof window !== 'undefined' ? window : this);
