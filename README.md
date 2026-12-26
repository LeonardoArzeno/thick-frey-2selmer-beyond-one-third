# Breaking the Q = X^{1/2} Barrier for Thickened Frey Curves: Unconditional Power-Saving 2-Selmer Equidistribution Down to Q = X^{1/3 + ε} via Double Poisson Summation and the Kuznetsov Trace Formula

**Author:** Leonardo Arzeno ([ORCID 0009-0006-0536-4673](https://orcid.org/0009-0006-0536-4673))  
**Date:** December 25, 2026 (`v1.0.0`)  
**MSC 2020:** `Primary 11N36, 11G05; Secondary 11L05, 11F72, 11N13`    
**Repository:** https://github.com/LeonardoArzeno/thick-frey-2selmer-beyond-one-third  
**Zenodo DOI:** [10.5281/zenodo.25643595](https://doi.org/10.5281/zenodo.25643595) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25643595.svg)](https://doi.org/10.5281/zenodo.25643595)

## Overview

Shatters the Q = X^{1/2} Cauchy–Schwarz diagonal barrier of Paper 13 (doi:10.5281/zenodo.24844884) unconditionally across the entire range 1/3 < theta < 1 (Q = X^theta), proving T_{chi;a,b}(X, Q) <<_theta X Q X^{-delta(theta)} with delta(theta) = (1/7) min((theta - 1/3)/2, (1 - theta)/9) > 0. Replaces Vaughan's identity by Heath-Brown's identity (K = 3, Z = X^{1/3}) on both Lambda(p+2q_0) and Lambda(p), isolates the smooth shifted divisor correlation d n_1 n_2 - d' u_1 u_2 = 2q_0, eliminates all mod-8 constraints on u_1 via real primitive characters mod 8, applies double Poisson summation to obtain trivial-nebentypus Kloosterman sums S(h bar{r_omega}, ell; d' u_1), and closes via Deshouillers–Iwaniec's Kuznetsov trace formula and two-sided exceptional large sieve with Kim–Sarnak theta_KS = 7/64. Extends exact 2-Selmer equidistribution (mean 10.5 globally, 6.0 on the 8 rigid classes, 25% rank-0 and Sha[2]=0) down to Q > X^{1/3}.

## Scope and Dependencies

100% self-contained on published classical theorems: Heath-Brown (1982, 1995), Deshouillers–Iwaniec (1982), Kim–Sarnak (2003), Blomer–Harcos–Michel (2007), and Huxley (1972). Corollary 1.2 combines Theorem 1.1 with the Lean-4 sorry-free 32-cell 2-Selmer table of Paper 13 (doi:10.5281/zenodo.24844884).

## Repository Contents & MD5 Checksums

| File | Size (bytes) | MD5 |
|---|---:|---|
| `paper/Artigo5_Frey_Curves_Break_Q_One_Third.pdf` | 576,319 | `EB8060739BDB6E3EE8F175A36A0BADCC` |
| `paper/Artigo5_Frey_Curves_Break_Q_One_Third.tex` | 50,802 | `FAB7B8D68343C06FE09B73E1DC29BB42` |
| `scripts/verify_frey_Q_one_third.py` | 13,443 | `F52631D6CE28EC1CE2CC103864A3FC1D` |

## Reproducing Verification & PDF

```bash
python scripts/verify_frey_Q_one_third.py
pdflatex -interaction=nonstopmode paper/Artigo5_Frey_Curves_Break_Q_One_Third.tex
pdflatex -interaction=nonstopmode paper/Artigo5_Frey_Curves_Break_Q_One_Third.tex
```

## License

Preprint and accompanying documentation are released under **CC BY 4.0**; verification scripts are released under **MIT**.
