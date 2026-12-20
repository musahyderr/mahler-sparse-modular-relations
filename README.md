# Mahler measure bounds from sparse modular relations

**Musa Hyder** · [musahyder7@gmail.com](mailto:musahyder7@gmail.com) · [ORCID 0009-0005-4038-0305](https://orcid.org/0009-0005-4038-0305)

Musa Hyder is an independent mathematics researcher based in Hyderabad, India. He studies Mahler measure and sparse polynomials, with a particular emphasis on making computational proofs easy for others to check.

**AI assistance.** ChatGPT and Gemini assisted with proof development, critical review and manuscript preparation, and ChatGPT helped write the verification code.

Read [the manuscript](paper2.pdf) together with [the technical appendix](appendix.pdf). Verification is internal. Independent peer review and priority remain open.

## Results and reading order

1. **The general bound.** Read Theorem 2 and Section 2 of `paper2.pdf`. Over a prime field, a test with at most s terms has a common divisor with the reduction of P of degree at least $\delta d$. The estimate controls (D/d) log M(P), allowing multiplicities. At fixed $\delta$, the logarithm of the reciprocal bound is s log s + s log log s + $O_\delta(s)$. This argument is analytic.
2. **The nine-term bound.** Read Theorem 1 and Sections 3–5. For the monic irreducible P specified there, a nonzero multiple after reduction modulo any integer $q \ge 2$ with at most nine terms and span at most Ad gives $A\log M(P)>10^{-12}$. Section 3 uses a finite certificate, documented in `appendix.pdf`. The final paragraph of Section 5 gives a separate $10^{-18}$ argument that needs neither the Fourier certificate nor the quotient polytope.
3. **Context.** Chen's Theorem 3(2) already implies qualitative existence. Section 2.4 specializes the earlier argument with different parameters. The draft claims explicit estimates, with no claim of priority or optimality. It does not resolve unrestricted Lehmer.

## Reproduce the finite certificate

Extract the archive. From the directory containing this file, use Python 3.10 or later with assertions enabled. Only the standard library is needed. No network access, historical search, external table or prebuilt executable is used. In a Unix shell, run

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py > actual.txt && cmp actual.txt EXPECTED.txt
```

On systems without GNU sha256sum, use `shasum -a 256 -c SHA256SUMS`. The reference output ends with `PASS | Paper 2 finite inequalities`. The hashes detect accidental changes. Authenticate the archive with its separately supplied digest.

The only certificate data are the 41 signed integers printed in the appendix and embedded in `verify.py`. The program checks a Bernstein subdivision with rational log bounds, Fourier coefficients and their signed placement counts, projection envelopes, four-coordinate residue bounds, two large-determinant estimates and final numerical inequalities. The projection counts use the span of positive grouped resonances.

## Optional cross-checks

```sh
python3 -B checks/printed.py
python3 -B checks/check_cover.py
python3 -B checks/check_unified.py
python3 -B checks/reject.py
```

- `printed.py` matches the numerical tables in the LaTeX sources to the script and reference transcript. Compare the live transcript first.
- `check_cover.py` derives Bernstein coefficients by a real-part identity and subdivides with binomial matrices. The tighter logarithm enclosure takes 1,986 leaves. The primary enclosure takes 1,987. Both reach depth 18. It also recomputes the four determinant margins by successive ratios.
- `check_unified.py` recomputes profile counts via subset sums, coefficients via direct convolution, and prices by separate aggregation. It imports the candidate to compare intermediates using CPython profiling. The last line should say `All exact cross-checks passed.`
- `reject.py` runs six negative controls on disposable copies, including disabled assertions and one-unit errors in both a printed ceiling and a dimension count.

These tests cover finite arithmetic. A referee should separately check the loss of valuation for incomplete minors, degree-weighted averaging, the volume inequalities, deletion after projection to distinct heights, and the signs and dyadic row weights in the last determinant.

## Rebuild both PDFs

The archive contains only the LaTeX sources under `src/`. Use a recent TeX Live with pdfLaTeX, Latin Modern, AMS packages, geometry, microtype, xcolor, fancyhdr, booktabs and hyperref. From the same directory run

```sh
bash build.sh
```

The script builds in a temporary directory and writes both PDFs to `rebuild/`. Byte equality of PDFs is sensitive to the TeX installation. Differences across installations should be checked at the level of typeset mathematics.

## Licensing

The manuscript, appendix and documentation use CC BY 4.0. Scripts use MIT. See [LICENSE](LICENSE).
