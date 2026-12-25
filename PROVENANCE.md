# Provenance

- Author: Anonymous. The work is AI-assisted: the mathematics, the scripts and the text were produced with AI
  assistance and checked internally through AI-model passes.
- Subject: the non-vanishing condition of Merle, Raphael, Rodnianski and Szeftel, arXiv:1912.10998v1 (with its
  companions arXiv:1912.11009 and arXiv:1912.11005). Equation and page numbers in the paper refer to the arXiv
  version of arXiv:1912.10998.
- Inputs from other works are cited in the paper (Sections 1.2, 9, 10 and 11). No third-party text, data or code
  is included in this archive; the PDF embeds third-party fonts under their own licences (licences/FONTS.txt).
- Software used: see ENVIRONMENT.md. The reference outputs in `expected/` were produced by the scripts in `code/`
  on the reference machine described there and replayed with `run.sh` (quick and full modes) on 25 December 2026.
- The tables in `paper/tables/` are generated from the reference outputs by `code/make_tables.py`; the figure by
  `code/make_figure.py`. The PDF `paper/implosion-nondegeneracy-condition.pdf` was built from `paper/main.tex` with
  pdfTeX (three passes, `-halt-on-error`).
- Checksums of every file are in SHA256SUMS (also MANIFEST.sha256).
