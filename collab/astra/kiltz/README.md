# Elliptic Curve Discrete Logarithms in L[1/2,2] Time

Eike Kiltz  
Ruhr University Bochum and Max Planck Institute for Security and Privacy  
Research preprint, 16 December 2026

## Building the paper

The standalone source is `fourfold.tex`. The bibliography is included. Run pdfLaTeX three times to resolve the cross-references.

```sh
pdflatex -halt-on-error fourfold.tex
pdflatex -halt-on-error fourfold.tex
pdflatex -halt-on-error fourfold.tex
```

## Reading the argument

- Section 1 states the results and explains the time constant.
- Sections 2–15 derive the deterministic summation procedure. Section 7.1 gives the search for the linear forms.
- Sections 16–21 construct and compose the two sums and recover the logarithm.
- Section 22 reduces general inputs to prime order, including the membership test and the cost of factoring.
- Section 23 proves the prime-order bound. Lemma 23.1 evaluates the product directly, and Section 23.4 constructs the auxiliary torsion.
- Appendices A–J supply the numerical estimates.
