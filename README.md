# PC-90248 · The cost of allowing backward steps is quadratic

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90248) · [Proof PDF](proof.pdf) · [Proof and sources](submission/proof.md) · [Log](log.md) · [Dated records](trace/actions.jsonl)

We prove D(q) = O(q²) for the advantage of unrestricted dual walks over monotone walks, in the volume limit first. Together with the [previous lower proof](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/e91d85a239dc1351330c645db3addc1e0654d46a/detours/lower.md) this gives the quadratic order without determining a coefficient.

The proof charges the gain to disjoint groups of four marks. A multiscale argument locates a nearby empty box. Replacing four marks by five then makes the box unavoidable on a new optimum. Counting the reverse edits controls the bias from choosing a path after observing the environment.

## Reproduction

Expert review; no official checker. The upper proof is analytic. The optional diagnostics run with standard Python 3.12.3 and assertions enabled from this directory:

```sh
python3 -IBS submission/paths.py
python3 -IBS submission/stationary.py
```

[Outputs](check_output.txt). The finite tests do not estimate a limiting exponent or establish the asymptotic inequalities. In particular the replacement tests are finite illustrations, not a substitute for controlling irregular scales.

Rebuild with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code, verification and drafting. Text and data: CC BY 4.0. Code: Apache-2.0. External materials retain their terms.
