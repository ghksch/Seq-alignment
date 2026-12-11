# Sequence alignment check

Check a Sanger sequencing read against the sequence it should match, right in your browser.

Drop in an `.ab1` trace (or a FASTA / plain sequence) and a reference (FASTA, GenBank or plain sequence). Sequence alignment check

- trims the poor-quality ends of the read (modified Mott algorithm on the Phred quality values),
- tries both strands, so reverse reads need no extra step,
- aligns read and reference with its own affine-gap alignment (Gotoh; free end gaps, so the read can sit anywhere in the reference),
- lists every substitution, insertion and deletion with its reference position and base quality,
- shows the chromatogram around each difference, flipped to the reference strand for reverse reads,
- gives a verdict: *clone correct*, *looks correct, check by eye*, or *mutation at position X*.

Differences on bases below the quality threshold (Q20 by default) and ambiguous calls such as `N` are marked "check by eye" instead of being called mutations. Circular references (plasmids) are supported, so reads may run across position 1.

## How it works

1. **Quality trimming.** The poor ends of the read are cut with the modified Mott algorithm: it keeps the stretch where the Phred error probabilities stay below 0.05 on balance. Reads without quality values only lose leading and trailing `N`s.
2. **Alignment.** The trimmed read and its reverse complement are each aligned to the reference with the Needleman–Wunsch algorithm, using Gotoh's affine gap costs (opening a gap costs more than extending it, so a 3 bp deletion stays one event). End gaps are free on both sequences (semi-global or "overlap" alignment), so the read can start and end anywhere in the reference. The strand with the higher score wins. Scoring: match +2, mismatch −3, gap open −6, gap extension −1; ambiguous bases (IUPAC codes such as `N`) score 0.
3. **Calling differences.** Every mismatch and gap in the alignment is listed with its reference position. Differences on bases below the quality threshold (Q20 by default, about 1 error in 100) and ambiguous calls are marked "check by eye"; the rest count as mutations.

## Use it

Open **`sequence-alignment-check.html`** in any modern browser. It is one self-contained file and works offline with a double-click. Press **Try an example** to see a simulated reverse read with one real mutation and one weak double peak.

Nothing is uploaded: files are read by the page itself and never leave your computer. The page makes no network requests.

SnapGene `.dna` files are not read directly; export them as GenBank or FASTA first.

## Develop

```
npm test        # unit tests (Node 18 or newer, no dependencies)
npm run build   # rebuilds sequence-alignment-check.html from src/
```

- `src/core.js`: sequence helpers, ABIF reader, quality trimming, alignment and the verdict
- `src/sample.js`: simulated example read and reference
- `src/app.js`, `src/index.html`, `src/styles.css`: the page
- `test/`: tests, including a small ABIF writer used to build `.ab1` test files

## Disclaimer

Sequence alignment check is a helper for reading sequencing results. It is provided as is, without any warranty of correctness or fitness for a particular purpose. Always confirm important calls by looking at the trace yourself.

The Figtree font is included under the SIL Open Font License 1.1 (`src/fonts/OFL.txt`).
