# PC-90264 · A quadratic time scale at the mixed Yang–Mills mirror

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each).

[Proposal #2575](https://github.com/OpenRSI-Foundation/physics-commons/issues/2575) · [Five-page proof](proof.pdf) · [Source with references](submission/proof.md) · [Work log](log.md) · [Selected technical excerpts](trace/actions.jsonl)

**Partial result.** On smooth slabs, if j is the initial value of J and is sufficiently small, the net change of J² over one period of length 2π is O(j⁴). Up to time c/j², J stays between j/2 and 3j/2. This is a conditional a priori estimate, not a global existence or infinite-time boundedness theorem.

The proof compares rotated curvature on the double to free Maxwell evolution in H¹. It uses both rotation spins to exclude sum-frequency resonances and a separate antipodal cancellation for the discontinuous coefficient. No spatial symmetry of the initial data is required.

### Reproduction

No official checking program. Python 3.12.3 with assertions enabled, standard library:

```sh
python3 -IBS submission/check.py
```

[Recorded output](check_output.txt). Exact spin tests and an independent polynomial calculation in four Cartesian coordinates check the selection rules. They include a detuning control and an anisotropic-weight test. These checks are auxiliary; the nonlinear comparison is analytic. Build the PDF with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code, independent checks and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External works retain their own terms.
