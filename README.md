# Classical and quantum completeness of homogeneous universes with exponential potentials

**Arhan Canli** (Quantavane). Preprint, version 1.0, 31 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
With a massless scalar field φ as clock, the quantum constraint of a homogeneous universe is

    −∂²Ψ/∂φ² = ΘΨ,   Θ = p² − |q|² − U(a, y),

where a is the logarithm of the volume, y the shape of space, and U typically a finite sum of exponentials of linear functions. Two questions are compared:

- Does Θ, defined on smooth functions of compact support, have **exactly one self-adjoint extension**? Then the equation alone fixes the quantum evolution.
- Does **almost every classical universe** (orbit with H ≥ 0) exist for all clock times?

An [earlier preprint](https://github.com/arhancanli/quantavane-when-is-quantum-cosmology-unique) conjectured in its version 1.0 that the answers always agree. For general finite sums this is false. Here is what is true and how it fails.

## The results
1. **All coefficients of U positive: the answers agree, without an exceptional case.** There is one extension if and only if no sum of the exponents with nonnegative coefficients is timelike. This includes the borderline case on the light cone, for instance U = e^{a+y} + e^{y}.
2. **One extension, although classical universes escape.** For

       U = 5e^{a+2x} − 4e^{a+4x} + e^{a+6x} + e^{2a+8x}(e^{4y} + e^{−4y} − 2)

   an open set of classical universes reaches infinite volume, with bounded shape, in finite clock time. With Planck constant ħ ≥ 1/4 there is exactly one extension, for 0 < ħ ≤ 0.03 there are infinitely many; for the values between them nothing is shown. The zero-point energy of the narrow valley around y = 0 removes the well in which the classical universe escapes.
3. **Infinitely many extensions, although almost every classical universe is complete.** This happens for

       U = e^{6(t+x)}(e^y + e^{−y} − 2) − e^{3(t+x)} + 5e^{t+2x} − 4e^{t+4x} + e^{t+6x}.

4. **One common power of the volume, U = e^{ka}W(y), degenerate static shapes.** Under uniform bounds on W, the answers agree if the critical points of W at levels ≥ 0 are finitely many, at positive levels, and each has a Hessian with a negative eigenvalue, or a nonnegative Hessian with a one-dimensional kernel and a reduced function of finite order, or is a strict local minimum.
5. **One shape variable:** for U = e^{ka}W(y) with any finite sum W of exponentials the answers agree, outside three families that stay open (see below).

In results 2 and 3 there is no direction in which all terms of U scale with the same power. For potentials with such a direction, as curvature terms have it, the agreement is still a **conjecture**.

## What was known
- Classical and quantum completeness are different properties in general: **Jeffrey Rauch** and **Michael Reed** (1973); see also the book of Reed and **Barry Simon**. For Schrödinger operators on noncompact manifolds: **Mikhail Shubin** (1999). On closed manifolds: **Yves Colin de Verdière** and **Corentin Le Bihan** (2022), **Kouichi Taira** (2026), and [an earlier preprint](https://github.com/arhancanli/quantavane-classical-quantum-completeness).
- Zero-point energy of a narrowing valley: **Barry Simon** (1983), **Martin Lüscher** (1983), **Bernard de Wit**, **Martin Lüscher** and **Hermann Nicolai** (1989); for magnetic fields **Yves Colin de Verdière** and **Françoise Truc**.
- No quantum states follow unstable classical channels: **Ira Herbst** and **Erik Skibsted** ([arXiv:0710.0594](https://arxiv.org/abs/0710.0594)). Result 4 rests on the same mechanism.
- Static shapes of homogeneous spaces without matter are invariant Einstein metrics: **McKenzie Wang**, **Wolfgang Ziller**, **Christoph Böhm**.
- Earlier parts of this work: [one evolution for Bianchi models](https://github.com/arhancanli/quantavane-unique-quantum-cosmology), [billiards with walls of both signs](https://github.com/arhancanli/quantavane-quantum-billiards-evolution), [static shapes](https://github.com/arhancanli/quantavane-when-is-quantum-cosmology-unique). Results 4 and 5 use theorems of the last two.

The search for earlier work was limited. We make no claim of priority.

## What is not shown
- All models have finitely many variables. Nothing is proved about the full theory of quantum gravity.
- The clock is a massless scalar field, and one ordering of the operator is treated.
- We know no model with ordinary matter in which result 2 or 3 occurs. They are mathematical examples inside the class of potentials that homogeneous cosmology uses.
- Open for U = e^{ka}W: critical points at the level zero that are not minima; directions in which W tends to zero (except from above and more slowly than e^{−k|y|}); negative walls on the light cone; for several shape variables also static shapes with a larger kernel of the Hessian, shapes that become static at infinity, and valleys.
- One extension does not mean that a singularity is absent.

## Program
The proofs are by hand. `programs/checks.py` (Python 3.9 or newer without packages, a few seconds) checks the numbers of the two examples with fractions and follows their classical motions in floating-point arithmetic, together with a ground state energy, a remainder and four degenerate examples. These are tests, not proofs. The program contains controls, false statements that it has to reject. Apart from the eigenvalue and the remainder, the operator parts of the proofs are not checked by a program.

    cd programs
    ./run_and_check.sh python3 checks.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
