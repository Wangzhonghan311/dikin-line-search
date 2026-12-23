# A sharp range guarantee for Dikin ellipsoid minimization with bidirectional line search

The sharp guarantee for two constraints is approximately 0.300996817843661. The checker verifies the algebraic identities, enclosures and sample constructions. The continuous argument is in the paper.

## Reproduction

Run `python3 -I -S verify.py` with Python 3.10 or newer. No third-party packages are needed. A successful run reports negative controls rejected and ends with PASS. Compare the output with `verification.txt`.

Run `shasum -a 256 -c SHA256SUMS` before rebuilding. Compile `main.tex` with Tectonic or run pdfLaTeX twice in a fresh directory. The references are inline. The mathematical argument is self-contained except for the sources identified in the text.

## Contributions and AI use

Zhonghan Wang directed the research, set its goals and verification criteria, and takes responsibility for the paper. OpenAI Codex developed the argument, checked sources, wrote verification code and drafted the text. Google Gemini separately reviewed the anonymized proof.

## Licenses

The paper and TeX source use [CC BY 4.0](LICENSE-PAPER.md). The checker and CI workflow use [Apache 2.0](LICENSE-APACHE).
