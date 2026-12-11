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
