/* Sequence alignment check page: file loading, running the check and drawing the results. */
(function () {
  'use strict';

  var Core = window.SangerCore;
  var $ = function (id) { return document.getElementById(id); };
  var COMP = { A: 'T', C: 'G', G: 'C', T: 'A' };
  var BASE_COLOURS = { A: '#1a9850', C: '#1f63d6', G: '#222222', T: '#d7301f' };
  var state = { read: null, ref: null };

  function esc(s) {
    return String(s).replace(/[&<>"']/g, function (c) {
      return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c];
    });
  }
  function fmt(n) { return Number(n).toLocaleString('en-US'); }

  // ---------- Loading inputs ----------

  function readAsBuffer(file) {
    return new Promise(function (resolve, reject) {
      var fr = new FileReader();
      fr.onload = function () { resolve(fr.result); };
      fr.onerror = function () { reject(new Error('Could not read ' + file.name)); };
      fr.readAsArrayBuffer(file);
    });
  }

  function isAbif(buf) {
    var b = new Uint8Array(buf, 0, Math.min(4, buf.byteLength));
    return b.length === 4 && b[0] === 65 && b[1] === 66 && b[2] === 73 && b[3] === 70;
  }

  function decodeText(buf) {
    return new TextDecoder('utf-8').decode(buf);
  }

  // GenBank: sequence after ORIGIN, topology from the LOCUS line.
  function parseReferenceText(text) {
    if (/^\s*LOCUS\b/m.test(text) && /^ORIGIN/m.test(text)) {
      var locus = (text.match(/^\s*LOCUS.*$/m) || [''])[0];
      var name = (locus.split(/\s+/)[1] || '').trim();
      var origin = text.split(/^ORIGIN.*$/m)[1] || '';
      origin = origin.split(/^\/\//m)[0];
      return { name: name, seq: Core.cleanSeq(origin), circular: /\bcircular\b/i.test(locus) };
    }
    var f = Core.parseFasta(text);
    return { name: f.name, seq: f.seq, circular: null };
  }

  function loadReadFile(file) {
    return readAsBuffer(file).then(function (buf) {
      if (isAbif(buf)) {
        var r = Core.parseAb1(buf);
        return { name: file.name, data: r, kind: 'ab1' };
      }
      if (/\.(ab1|abi|ab)$/i.test(file.name)) throw new Error(file.name + ' does not look like a valid .ab1 trace file.');
      var f = Core.parseFasta(decodeText(buf));
      if (!f.seq) throw new Error('No DNA sequence found in ' + file.name + '.');
      return { name: file.name, data: { bases: f.seq, qual: null, peaks: null, traces: null, sampleName: f.name }, kind: 'text' };
    });
  }

  function loadRefFile(file) {
    return readAsBuffer(file).then(function (buf) {
      if (isAbif(buf)) throw new Error('That is a trace file. The reference should be FASTA, GenBank or plain sequence.');
      var b = new Uint8Array(buf, 0, Math.min(buf.byteLength, 16));
      if (b[0] === 9 && /\.dna$/i.test(file.name)) throw new Error('SnapGene .dna files cannot be read here. In SnapGene choose File › Export › GenBank or FASTA.');
      var r = parseReferenceText(decodeText(buf));
      if (!r.seq) throw new Error('No DNA sequence found in ' + file.name + '.');
      r.file = file.name;
      return r;
    });
  }

  function showLoaded(which) {
    var box = $(which + 'Loaded'), drop = $(which + 'Drop'), paste = $(which + 'PasteBox');
    var item = state[which];
    if (!item) { box.hidden = true; drop.hidden = false; paste.hidden = false; return; }
    var info;
    if (which === 'read') {
      var d = item.data;
      info = fmt(d.bases.length) + ' bases' + (item.kind === 'ab1' ? (d.traces ? ' · trace' : ' · no trace data') + (d.qual ? ' · quality values' : '') : ' · sequence only');
    } else {
      info = fmt(item.seq.length) + ' bp' + (item.circular ? ' · circular' : '');
    }
    box.innerHTML = '<svg width="22" height="22" viewBox="0 0 24 24" aria-hidden="true"><circle cx="12" cy="12" r="10" fill="#d6336c"/><path d="M7 12.5l3.2 3L17 9" fill="none" stroke="#fff" stroke-width="2.2" stroke-linecap="round"/></svg>' +
      '<span class="what"><b>' + esc(item.label) + '</b><small>' + esc(info) + '</small></span>' +
      '<button type="button" data-clear="' + which + '">Change</button>';
    box.hidden = false; drop.hidden = true; paste.hidden = true;
  }

  function setError(msg) {
    var e = $('err');
    e.textContent = msg || '';
    e.hidden = !msg;
  }

  function wireDrop(which, loader) {
    var drop = $(which + 'Drop'), input = $(which + 'File');
    ['dragenter', 'dragover'].forEach(function (t) {
      drop.addEventListener(t, function () { drop.classList.add('over'); });
    });
    ['dragleave', 'drop'].forEach(function (t) {
      drop.addEventListener(t, function () { drop.classList.remove('over'); });
    });
    input.addEventListener('change', function () {
      var file = input.files && input.files[0];
      if (!file) return;
      setError('');
      loader(file).then(function (item) {
        item.label = file.name;
        state[which] = item;
        if (which === 'ref' && item.circular != null) $('circular').checked = item.circular;
        showLoaded(which);
      }).catch(function (err) {
        setError(err.message);
      }).then(function () { input.value = ''; });
    });
  }

  // ---------- Running ----------

  function currentRead() {
    if (state.read) return state.read;
    var txt = $('readPaste').value.trim();
    if (!txt) return null;
    var f = Core.parseFasta(txt);
    if (!f.seq) return null;
    return { label: f.name || 'Pasted read', kind: 'text', data: { bases: f.seq, qual: null, peaks: null, traces: null } };
  }
  function currentRef() {
    if (state.ref) return state.ref;
    var txt = $('refPaste').value.trim();
    if (!txt) return null;
    var r = parseReferenceText(txt);
    if (!r.seq) return null;
    r.label = r.name || 'Pasted reference';
    return r;
  }

  function run() {
    setError('');
    var read = currentRead(), ref = currentRef();
    if (!read && !ref) return setError('Add a read and a reference first.');
    if (!read) return setError('Add a sequencing read: drop an .ab1 file or paste the sequence.');
    if (!ref) return setError('Add the reference sequence the read should match.');
    var btn = $('go');
    btn.disabled = true; btn.textContent = 'Checking…';
    setTimeout(function () {
      try {
        var res = Core.checkRead(read.data, ref.seq, { circular: $('circular').checked, minQuality: +$('minQ').value });
        render(res, read, ref);
      } catch (err) {
        setError(err.message || String(err));
      }
      btn.disabled = false; btn.textContent = 'Check read';
    }, 30);
  }

  // ---------- Results ----------

  var ICONS = {
    ok: '<svg width="26" height="26" viewBox="0 0 24 24"><path d="M5 12.5l4.5 4.5L19 7.5" fill="none" stroke="#fff" stroke-width="2.6" stroke-linecap="round" stroke-linejoin="round"/></svg>',
    look: '<svg width="26" height="26" viewBox="0 0 24 24"><circle cx="11" cy="11" r="6" fill="none" stroke="#fff" stroke-width="2.4"/><path d="M15.5 15.5L20 20" stroke="#fff" stroke-width="2.6" stroke-linecap="round"/></svg>',
    warn: '<svg width="26" height="26" viewBox="0 0 24 24"><path d="M12 6v8" stroke="#fff" stroke-width="2.8" stroke-linecap="round"/><circle cx="12" cy="18.5" r="1.7" fill="#fff"/></svg>',
    none: '<svg width="26" height="26" viewBox="0 0 24 24"><path d="M7 7l10 10M17 7L7 17" stroke="#fff" stroke-width="2.6" stroke-linecap="round"/></svg>'
  };

  function verdictHtml(res) {
    var cls, icon, title, text = esc(res.message);
    if (res.verdict === 'correct') { cls = 'v-correct'; icon = ICONS.ok; title = 'Clone correct'; text = 'No differences from the reference over positions ' + fmt(res.coverage[0]) + '–' + fmt(res.coverage[1]) + '.'; }
    else if (res.verdict === 'correct-check') { cls = 'v-check'; icon = ICONS.look; title = 'Looks correct, check by eye'; text = 'No clear mutation over positions ' + fmt(res.coverage[0]) + '–' + fmt(res.coverage[1]) + ', but ' + countWord(res.events.length, 'position has', 'positions have') + ' weak or unclear base calls. Look at the trace below.'; }
    else if (res.verdict === 'mutation') {
      cls = 'v-mutation'; icon = ICONS.warn;
      var n = res.events.filter(function (e) { return e.confident; }).length;
      title = n === 1 ? esc(Core.describeEvent(res.events.filter(function (e) { return e.confident; })[0])) : n + ' differences from the reference';
      text = n === 1 ? 'Clear, good-quality difference. Positions ' + fmt(res.coverage[0]) + '–' + fmt(res.coverage[1]) + ' covered.' : text;
    } else if (res.verdict === 'unusable') { cls = 'v-none'; icon = ICONS.none; title = 'Read too poor to check'; }
    else { cls = 'v-none'; icon = ICONS.none; title = 'Read does not match this reference'; }
    return '<div class="verdict ' + cls + ' fade"><span class="ic" aria-hidden="true">' + icon + '</span><div><h2>' + title + '</h2><p>' + text + '</p></div></div>';
  }

  function countWord(n, one, many) { return n + ' ' + (n === 1 ? one : many); }

  function statsHtml(res, read) {
    var q = read.data.qual;
    var items = [
      ['Read direction', res.strand === 1 ? 'Forward' : 'Reverse'],
      ['Bases used', fmt(res.trim[1] - res.trim[0]) + ' of ' + fmt(res.readLength)],
      ['Reference covered', fmt(res.coverage[0]) + '–' + fmt(res.coverage[1])],
      ['Identity', (res.identity * 100).toFixed(1) + ' %']
    ];
    if (q) items.push(['Bases below Q' + res.minQuality, fmt(res.lowQualityBases)]);
    return '<div class="stats fade">' + items.map(function (it) {
      return '<div class="stat"><small>' + it[0] + '</small><b>' + it[1] + '</b></div>';
    }).join('') + '</div>' +
      (res.wrapsOrigin ? '<p class="note">The read runs across position 1 of the circular reference.</p>' : '') +
      (!q ? '<p class="note">This read has no quality values, so every difference is listed as found. Use an .ab1 file to see quality and the trace.</p>' : '');
  }

  function typeLabel(e) {
    return { substitution: 'Substitution', insertion: 'Insertion', deletion: 'Deletion', ambiguous: 'Unclear base' }[e.type];
  }
  function changeText(e) {
    if (e.type === 'insertion') return '+' + e.read;
    if (e.type === 'deletion') return '−' + e.ref;
    return e.ref + ' → ' + e.read;
  }
  function posText(e) {
    if (e.type === 'insertion') return 'after ' + fmt(e.refPos);
    if (e.type === 'deletion' && e.length > 1) return fmt(e.refPos) + '–' + fmt(e.refPos + e.length - 1);
    return fmt(e.refPos);
  }

  function tableHtml(res) {
    if (!res.events.length) return '<p class="none">No differences in the aligned region.</p>';
    return '<div class="tblwrap fade"><table class="diffs"><thead><tr><th>Reference position</th><th>Type</th><th>Change</th><th>Quality</th><th>Call</th></tr></thead><tbody>' +
      res.events.map(function (e, i) {
        return '<tr class="ev" data-ev="' + i + '" tabindex="0"><td>' + posText(e) + '</td><td>' + typeLabel(e) + '</td><td><code>' + esc(changeText(e)) + '</code></td><td>' +
          (e.quality == null ? '–' : 'Q' + e.quality) + '</td><td>' +
          (e.confident ? '<span class="tag mut">Mutation</span>' : '<span class="tag chk">Check by eye</span>') + '</td></tr>';
      }).join('') + '</tbody></table></div>';
  }

  // Map alignment column -> original read index (or -1).
  function makeIndexMapper(res) {
    return function (qi) {
      if (qi < 0) return -1;
      return res.strand === 1 ? res.trim[0] + qi : res.trim[1] - 1 - qi;
    };
  }

  function alignmentHtml(res, read, refLen) {
    var aln = res.alignment, toRead = makeIndexMapper(res), qual = read.data.qual;
    var colEvent = {};
    res.events.forEach(function (e, i) {
      for (var c = e.column; c < e.column + e.length; c++) colEvent[c] = i;
    });
    var W = 60, out = [];
    var total = aln.query.length;
    var padw = String(Math.max(refLen, res.readLength)).length;
    function pad(s) { s = String(s); while (s.length < padw) s = ' ' + s; return s; }
    for (var s = 0; s < total; s += W) {
      var e = Math.min(total, s + W);
      var refLine = '', midLine = '', readLine = '';
      var firstRef = null, lastRef = null, firstRead = null, lastRead = null;
      for (var c = s; c < e; c++) {
        var tb = aln.target[c], qb = aln.query[c];
        var ti = aln.targetIndex[c], ri = toRead(aln.queryIndex[c]);
        if (ti >= 0) { var rp = (ti % refLen) + 1; if (firstRef == null) firstRef = rp; lastRef = rp; }
        if (ri >= 0) { if (firstRead == null) firstRead = ri + 1; lastRead = ri + 1; }
        var ev = colEvent[c];
        var low = qual && ri >= 0 && qual[ri] < res.minQuality;
        var cls = '';
        if (ev != null) {
          var et = res.events[ev].type;
          cls = et === 'substitution' ? 'mm' : (et === 'ambiguous' ? 'amb' : 'gp');
        }
        var attr = ev != null ? ' data-ev="' + ev + '"' : '';
        refLine += cls ? '<span class="' + cls + '"' + attr + '>' + tb + '</span>' : tb;
        readLine += cls ? '<span class="' + cls + '"' + attr + '>' + qb + '</span>' : (low ? '<span class="lq">' + qb + '</span>' : qb);
        midLine += tb === qb && tb !== '-' ? '|' : (ev != null && res.events[ev].type !== 'substitution' ? ' ' : (Core.compatible(tb, qb) ? ':' : ' '));
      }
      out.push('<div class="blk"><span class="lab">Ref  </span><span class="pos">' + pad(firstRef == null ? '' : firstRef) + '</span> ' + refLine + ' <span class="pos">' + (lastRef == null ? '' : lastRef) + '</span>\n' +
        '     ' + pad('') + ' ' + midLine + '\n' +
        '<span class="lab">Read </span><span class="pos">' + pad(firstRead == null ? '' : firstRead) + '</span> ' + readLine + ' <span class="pos">' + (lastRead == null ? '' : lastRead) + '</span></div>');
    }
    return '<p class="alnkey"><span><i class="mm" style="background:#ffd88a">A</i>substitution</span><span><i style="background:#ffd0c8;color:#b42318">-</i>insertion / deletion</span><span><i style="background:#eaf1fd;color:#1f63d6">N</i>unclear</span>' +
      (qual ? '<span><i style="color:#9aaeb5">A</i>below Q' + res.minQuality + '</span>' : '') +
      '<span>Read positions are counted on the read as sequenced.</span></p>' +
      '<div class="alnbox fade" id="aln">' + out.join('') + '</div>';
  }

  // ---------- Chromatogram ----------

  function tracesHtml(res, read) {
    var d = read.data;
    if (!d.traces || !d.peaks) return '';
    if (!res.events.length) return '';
    var legend = '<p class="legend">' + ['A', 'C', 'G', 'T'].map(function (b) {
      return '<span><i style="background:' + BASE_COLOURS[b] + '"></i>' + b + '</span>';
    }).join('') + '<span>Grey bars: base quality</span>' + (res.strand === -1 ? '<span>Reverse read, shown flipped to match the reference</span>' : '') + '</p>';
    return '<h2 class="sect">Trace at each difference</h2>' + legend + '<div class="traces">' + res.events.map(function (e, i) {
      return '<div class="trace fade" id="tr-' + i + '"><h3><span>' + posText(e) + ' · ' + esc(changeText(e)) + '</span><small>' +
        (e.confident ? 'Mutation' : 'Check by eye') + (e.quality != null ? ' · Q' + e.quality : '') + '</small></h3><canvas data-ev="' + i + '" role="img" aria-label="Trace around reference position ' + e.refPos + '"></canvas></div>';
    }).join('') + '</div>';
  }

  function drawTrace(canvas, res, read, ev) {
    var d = read.data, aln = res.alignment, toRead = makeIndexMapper(res);
    var rev = res.strand === -1;
    var cols = aln.query.length;
    var c0 = Math.max(0, ev.column - 7), c1 = Math.min(cols - 1, ev.column + ev.length - 1 + 7);

    // Trace x for each column (interpolated where the read has a gap).
    var xs = [];
    for (var c = c0; c <= c1; c++) {
      var ri = toRead(aln.queryIndex[c]);
      xs.push(ri >= 0 ? d.peaks[ri] : null);
    }
    var known = xs.map(function (x, k) { return x == null ? null : k; }).filter(function (k) { return k != null; });
    if (!known.length) return;
    for (var k = 0; k < xs.length; k++) {
      if (xs[k] != null) continue;
      var L = null, R = null;
      for (var a = k - 1; a >= 0; a--) if (xs[a] != null && known.indexOf(a) >= 0) { L = a; break; }
      for (var b = k + 1; b < xs.length; b++) if (known.indexOf(b) >= 0) { R = b; break; }
      if (L != null && R != null) xs[k] = xs[L] + (xs[R] - xs[L]) * (k - L) / (R - L);
      else if (L != null) xs[k] = xs[L] + (rev ? -12 : 12) * (k - L);
      else xs[k] = xs[R] - (rev ? -12 : 12) * (R - k);
    }
    var lo = Infinity, hi = -Infinity;
    xs.forEach(function (x) { lo = Math.min(lo, x); hi = Math.max(hi, x); });
    lo = Math.max(0, Math.floor(lo - 8)); hi = Math.ceil(hi + 8);
    var traceLen = d.traces.A.length;
    hi = Math.min(traceLen - 1, hi);

    var dpr = window.devicePixelRatio || 1;
    var cssW = canvas.clientWidth || 320, cssH = canvas.clientHeight || 170;
    canvas.width = Math.round(cssW * dpr); canvas.height = Math.round(cssH * dpr);
    var g = canvas.getContext('2d');
    g.setTransform(dpr, 0, 0, dpr, 0, 0);
    g.clearRect(0, 0, cssW, cssH);

    var top = 40, bottom = cssH - 6, h = bottom - top;
    function X(tx) {
      var f = (tx - lo) / Math.max(1, hi - lo);
      if (rev) f = 1 - f;
      return 34 + f * (cssW - 42);
    }

    // Highlight band for the event columns
    var ex0 = Infinity, ex1 = -Infinity;
    for (c = ev.column; c < ev.column + ev.length; c++) {
      var xx = X(xs[c - c0]); ex0 = Math.min(ex0, xx); ex1 = Math.max(ex1, xx);
    }
    var half = Math.abs(X(lo + 6) - X(lo));
    g.fillStyle = ev.confident ? 'rgba(255,190,80,.28)' : 'rgba(31,99,214,.12)';
    g.fillRect(ex0 - half, 0, ex1 - ex0 + 2 * half, cssH);

    // Quality bars
    if (d.qual) {
      g.fillStyle = 'rgba(86,112,122,.13)';
      for (c = c0; c <= c1; c++) {
        var r2 = toRead(aln.queryIndex[c]);
        if (r2 < 0) continue;
        var qh = Math.min(60, d.qual[r2]) / 60 * h;
        var qx = X(d.peaks[r2]);
        g.fillRect(qx - half * 0.7, bottom - qh, half * 1.4, qh);
      }
    }

    // Traces
    var max = 1;
    'ACGT'.split('').forEach(function (ch) {
      var t = d.traces[ch];
      for (var x = lo; x <= hi; x++) if (t[x] > max) max = t[x];
    });
    g.lineWidth = 1.6;
    g.lineJoin = 'round';
    'ACGT'.split('').forEach(function (ch) {
      var t = d.traces[ch];
      var shown = rev ? COMP[ch] : ch;
      g.strokeStyle = BASE_COLOURS[shown];
      g.beginPath();
      for (var x = lo; x <= hi; x++) {
        var y = bottom - (t[x] / max) * h * 0.95;
        if (x === lo) g.moveTo(X(x), y); else g.lineTo(X(x), y);
      }
      g.stroke();
    });

    // Letters: reference row and read row
    g.textAlign = 'center';
    g.font = '600 12px ' + getComputedStyle(document.body).getPropertyValue('--mono');
    for (c = c0; c <= c1; c++) {
      var px = X(xs[c - c0]);
      var tb = aln.target[c], qb = aln.query[c];
      var diff = c >= ev.column && c < ev.column + ev.length;
      g.fillStyle = '#56707a';
      g.fillText(tb, px, 14);
      g.fillStyle = qb === '-' ? '#b42318' : (BASE_COLOURS[qb] || '#56707a');
      g.font = (diff ? '800 ' : '600 ') + '12px ' + getComputedStyle(document.body).getPropertyValue('--mono');
      g.fillText(qb, px, 30);
    }
    g.textAlign = 'left';
    g.font = '600 10px Figtree, system-ui, sans-serif';
    g.fillStyle = '#9aaeb5';
    g.fillText('ref', 2, 14);
    g.fillText('read', 2, 30);
  }

  var last = null;

  function render(res, read, ref) {
    var out = $('results');
    last = { res: res, read: read, ref: ref };
    var html = verdictHtml(res);
    if (res.ok && res.verdict !== 'no-match') {
      html += statsHtml(res, read);
      html += '<h2 class="sect">Differences<small>' + (res.events.length ? 'click a row to see its trace' : '') + '</small></h2>' + tableHtml(res);
      html += tracesHtml(res, read);
      html += '<h2 class="sect">Alignment<small>' + esc(read.label) + ' against ' + esc(ref.label) + '</small></h2>' + alignmentHtml(res, read, ref.seq.length);
    } else if (res.ok) {
      html += statsHtml(res, read);
    }
    out.innerHTML = html;
    out.hidden = false;
    drawAll();
    out.scrollIntoView({ behavior: matchMedia('(prefers-reduced-motion: reduce)').matches ? 'auto' : 'smooth', block: 'start' });
  }

  function drawAll() {
    if (!last) return;
    var canvases = document.querySelectorAll('#results canvas[data-ev]');
    Array.prototype.forEach.call(canvases, function (cv) {
      drawTrace(cv, last.res, last.read, last.res.events[+cv.getAttribute('data-ev')]);
    });
  }

  function focusEvent(i) {
    var card = $('tr-' + i);
    var target = card || document.querySelector('#aln [data-ev="' + i + '"]');
    if (!target) return;
    target.scrollIntoView({ behavior: matchMedia('(prefers-reduced-motion: reduce)').matches ? 'auto' : 'smooth', block: 'center' });
    if (card) {
      card.classList.add('flash');
      setTimeout(function () { card.classList.remove('flash'); }, 1200);
    }
  }

  // ---------- Example ----------

  function loadExample() {
    var ex = window.SangerSample.example();
    state.read = { label: 'Example_clone3_rev.ab1 (simulated)', kind: 'ab1', data: ex.read };
    state.ref = { label: ex.referenceName, seq: ex.reference, circular: false };
    $('circular').checked = false;
    showLoaded('read'); showLoaded('ref');
    run();
  }

  // ---------- Wiring ----------

  wireDrop('read', loadReadFile);
  wireDrop('ref', loadRefFile);
  $('form').addEventListener('submit', function (e) { e.preventDefault(); run(); });
  $('example').addEventListener('click', loadExample);
  document.addEventListener('click', function (e) {
    var clr = e.target.closest('[data-clear]');
    if (clr) { state[clr.getAttribute('data-clear')] = null; showLoaded(clr.getAttribute('data-clear')); return; }
    var evEl = e.target.closest('#results [data-ev]');
    if (evEl && evEl.tagName !== 'CANVAS') focusEvent(+evEl.getAttribute('data-ev'));
  });
  document.addEventListener('keydown', function (e) {
    if ((e.key === 'Enter' || e.key === ' ') && e.target.matches && e.target.matches('tr.ev')) {
      e.preventDefault(); focusEvent(+e.target.getAttribute('data-ev'));
    }
  });
  // Dropping a file outside the drop zones should not open it in the tab.
  window.addEventListener('dragover', function (e) { if (!e.target.closest || !e.target.closest('.drop')) e.preventDefault(); });
  window.addEventListener('drop', function (e) { if (!e.target.closest || !e.target.closest('.drop')) e.preventDefault(); });
  var rt;
  window.addEventListener('resize', function () { clearTimeout(rt); rt = setTimeout(drawAll, 120); });

  window.SangerApp = { run: run, loadExample: loadExample };
})();
