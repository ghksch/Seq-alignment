/*
 * Synthetic example data: a made-up reference and a simulated Sanger read
 * (base calls, quality values, peak positions and four trace channels).
 * Used by the "Try an example" button and by the tests.
 */
(function (root) {
  'use strict';

  function rng(seed) {
    var s = seed >>> 0;
    return function () {
      s = (s + 0x6D2B79F5) >>> 0;
      var t = s;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  function randomSeq(len, seed) {
    var r = rng(seed), s = '';
    for (var i = 0; i < len; i++) s += 'ACGT'[Math.floor(r() * 4)];
    return s;
  }

  var COMP = { A: 'T', C: 'G', G: 'C', T: 'A', N: 'N' };
  function revComp(s) {
    var o = '';
    for (var i = s.length - 1; i >= 0; i--) o += COMP[s[i]] || 'N';
    return o;
  }

  /*
   * Simulate a read of `bases` with Phred qualities `qual`.
   * Returns { bases, qual, peaks, traces: {A,C,G,T} } like SangerCore.parseAb1.
   * `mixed` maps base index -> second base to give a double peak there.
   */
  function simulateTrace(bases, qual, seed, mixed) {
    var r = rng(seed || 7);
    var spacing = 12, lead = 20;
    var n = bases.length;
    var len = lead * 2 + n * spacing;
    var traces = { A: new Int16Array(len), C: new Int16Array(len), G: new Int16Array(len), T: new Int16Array(len) };
    var peaks = new Array(n);
    var sigma = 2.6;

    function addPeak(ch, centre, height) {
      var t = traces[ch];
      if (!t) return;
      for (var x = Math.max(0, Math.floor(centre - 4 * sigma)); x <= Math.min(len - 1, Math.ceil(centre + 4 * sigma)); x++) {
        var v = t[x] + height * Math.exp(-((x - centre) * (x - centre)) / (2 * sigma * sigma));
        t[x] = Math.min(32000, Math.round(v));
      }
    }

    for (var i = 0; i < n; i++) {
      var centre = lead + i * spacing + (r() - 0.5) * 1.5;
      peaks[i] = Math.round(centre);
      var q = qual[i];
      // Lower quality -> weaker main peak and more background.
      var h = 300 + q * 25 + r() * 200;
      addPeak(bases[i], centre, h);
      var noise = (60 - Math.min(q, 60)) * 6;
      'ACGT'.split('').forEach(function (ch) {
        if (ch !== bases[i]) addPeak(ch, centre + (r() - 0.5) * 4, r() * noise);
      });
      if (mixed && mixed[i]) addPeak(mixed[i], centre, h * 0.7);
    }
    return { bases: bases, qual: qual.slice(), peaks: peaks, traces: traces };
  }

  // Typical Sanger quality profile: poor start, long good middle, decay at the end.
  function qualityProfile(n, seed) {
    var r = rng(seed || 3), q = new Array(n);
    for (var i = 0; i < n; i++) {
      var base;
      if (i < 25) base = 8 + i * 1.2;
      else if (i > n - 90) base = Math.max(4, 50 - (i - (n - 90)) * 0.6);
      else base = 50;
      q[i] = Math.max(2, Math.min(60, Math.round(base + (r() - 0.5) * 12)));
    }
    return q;
  }

  /*
   * The example: a 1,200 bp reference and a reverse read covering roughly
   * positions 150-1050, with one real point mutation (ref 612 A->G) and one
   * weak double peak (ref 840).
   */
  function example() {
    var ref = randomSeq(1200, 20251211);
    // Make sure the mutation site really is an A in the reference.
    ref = ref.slice(0, 611) + 'A' + ref.slice(612);
    var ref839 = ref[839];
    var clone = ref.slice(0, 611) + 'G' + ref.slice(612);
    var fwdPart = clone.slice(150, 1050);
    // Junk the read sees before entering the insert region (vector/primer side).
    var read = revComp(fwdPart);
    var n = read.length;
    var qual = qualityProfile(n, 11);
    // Reference position 840 (1-based) -> index 839 in clone -> read index:
    var idx840 = (1050 - 1) - 839;
    var alt = { A: 'G', C: 'T', G: 'A', T: 'C' }[COMP[ref839]];
    // Double peak where the base caller picked the wrong base.
    qual[idx840] = 12;
    var mixed = {};
    mixed[idx840] = read[idx840];
    read = read.slice(0, idx840) + alt + read.slice(idx840 + 1);
    var trace = simulateTrace(read, qual, 99, mixed);
    trace.sampleName = 'Example_clone3_rev';
    return { reference: ref, referenceName: 'Example insert (made-up sequence)', read: trace };
  }

  var api = { rng: rng, randomSeq: randomSeq, simulateTrace: simulateTrace, qualityProfile: qualityProfile, example: example };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.SangerSample = api;
})(typeof window !== 'undefined' ? window : this);
