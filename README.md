# Can a spin compass approach half contrast without losing its hyperfine scale?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). Equal contributions including supervision and computing resources.

The [research note](proof.pdf) and [source](proof.md) give the proposed uniform gap question and partial results for review. The idealized model has equal reaction rates, a free reference electron and an unpolarized spin-half bath coupled only to the other electron. The total squared hyperfine field h, in squared external-field units, lies in a fixed positive finite band. Can the difference of complete singlet yields approach or exceed 1/2 there? We do not resolve the general problem.

## Reproduce the checks

Python 3.10+, with assertions enabled. Dependencies tested: NumPy 2.5.5, SymPy 1.14.0, mpmath 1.3.0. Run in this directory:

```sh
python3 verify.py examples.json
python3 reject.py
python3 moments.py
python3 spectral.py
python3 audit.py
```

- [verify.py](verify.py) uses Python integer arithmetic in NumPy object arrays. It proves the two strict lower bounds from [examples.json](examples.json) using the residual test in Section 11. It does not bound all field directions from above.
- [reject.py](reject.py) corrupts eight inputs, including an unsupported claim of a half-contrast violation.
- [moments.py](moments.py) computes the second and fourth moments in two ways on eight rational examples. [spectral.py](spectral.py) independently reconstructs the four example yields by tensor products and a 70-decimal-digit spectral sum. Its small integer matrix entries before scaling are represented exactly by the initial double-precision arrays for these examples.
- [audit.py](audit.py) checks 120 sign-test and yield calculations in electron product coordinates, including eigenvalue ties and zero modes. These finite numerical checks are not proofs of the analytic bounds.

## Trial format

Use a JSON array of cases. [make.py](make.py) suggests the dyadic solutions for the two examples by numerical diagonalization. Running it overwrites examples.json and may vary by numerical library. The checker is independent of this generation step.

- denominator: positive integer d. Divide rate, all entries of B and each of two directions by d. Each B matrix is **half** of the conventional spin-operator hyperfine tensor in the chosen units. The nuclear Pauli convention is given on page 2.
- bits and digits: denominator exponent for the dyadic trial solutions and certified absolute yield error exponent in base ten, respectively.
- solutions: two sparse matrices, one per direction, each a list of [row, column, real numerator, imaginary numerator] with zero-based indices. Missing entries are zero. Bits of a basis index in increasing significance are the active electron, reference electron and nuclear spins in order; bit zero on a given site means positive Z eigenvalue.
- strict_lower: two integers [numerator, positive denominator] for a strict contrast lower bound to verify, including both yield errors.

For practicality the checker takes 1–8 nuclei. A certified strict lower bound of 1/2 would disprove the conjecture. A sequence tending to 1/2 requires a proof controlling every member and the limiting scale; no finite set of bounds below 1/2 establishes this.

## Documentation

Rebuild the PDF using [layout.tex](layout.tex), newtx and Source Sans Pro: `pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext`.

Prepared with OpenAI Codex (gpt-6.3-astra xhigh), Python, NumPy, SymPy, mpmath, Ruff, Pandoc, TeX, Poppler, arXiv, Crossref, OpenAlex and GitHub. [Selected tool records](development.jsonl) are redacted research and validation excerpts, not a full transcript.

Text and data: CC BY 4.0. Code: Apache-2.0.
