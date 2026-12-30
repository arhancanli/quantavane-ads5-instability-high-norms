# Instability of five-dimensional anti-de Sitter space in high Sobolev norms

**Arhan Canli** (Quantavane). Preprint, version 1.0.1, 31 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
Anti-de Sitter space with a reflecting boundary confines gravitational waves. Small waves cross it again and again, and small nonlinear effects can add up over long times. Is this space stable? The answer depends on how the size of a wave is measured. The paper measures it in Sobolev norms with many derivatives, for the vacuum Einstein equations in five dimensions with negative cosmological constant, in one symmetry class: the three-spheres around the centre are squashed along the Hopf fibres (biaxial Bianchi IX).

## Results
X_σ is a Sobolev norm with about σ + 1 derivatives of the wave.

- **Theorem A (instability in high Sobolev norms).** For every σ > 8 and every ν between 0 and 1 there are smooth vacuum data of size at most ν in X_σ whose solution is smooth up to some time, at which its size in X_σ is at least 1/ν. The metric stays close to anti-de Sitter space, and any given weaker norm stays below ν.
- **Corollary B.** Anti-de Sitter space is not stable in the sense of Lyapunov in X_σ, also not up to symmetries of the equations.
- **Theorem C (curvature).** The same growth occurs in a norm of k derivatives of the Weyl tensor, for every k ≥ 8. This norm uses only the geometry.

On the way:

1. **Growth in the resonant system.** The resonant system is the average of the equations over the periods of the linear waves; for this class it was derived by Dominika Hunik-Kostyra and Andrzej Rostworowski ([2002.08393](https://arxiv.org/abs/2002.08393)). For every δ > 0 it has a smooth solution whose high Sobolev norm grows from at most δ to at least 1/δ, while a lower norm stays of size δ. The proof uses a computer-assisted certificate for one stationary wave. Theorems A and C use the same wave.
2. **Approximation.** Take the initial data ε times a fixed smooth profile. For small ε the solution of the vacuum equations of this class follows the resonant system up to an error of order ε² in every Sobolev norm, for times up to T/ε², as long as the solution of the resonant system is smooth up to T. No computer is used. This includes a proof that resonances of the types (+++) and (+−−) are absent. Hunik-Kostyra and Rostworowski had proved a part of this and found the rest numerically.
3. **Growth by a factor for a fixed profile.** For every K there is one profile such that a high Sobolev norm grows from ε to at least Kε within a time of order ε⁻², for all ε < ε₀(K).

## The mechanism
A wave delays the light rays that cross it. In a wave that is stationary up to rotation the rays only rotate. A small ripple on this wave, whose own frequency equals the frequency of rotation, acts on each ray always in the same phase, and compresses part of the rays more and more. A packet of very short waves on these rays is compressed with them: it is blueshifted by any factor that is wanted. The packet can be so short that it carries almost no energy and does not disturb the wave that carries it. High derivatives see it, low ones do not.

## What is not claimed
- **No black hole and no trapped surface.** The conjecture that arbitrarily small perturbations of anti-de Sitter space lead to trapped surfaces is not proved here.
- **Stability with a loss of derivatives is not excluded.** Data and solution are measured in the same norm. Any given weaker norm of the solution stays small, and in all stronger norms the data are already large. In particular instability in the topology of C^∞ is not shown.
- No growth of low norms, no cascade of the bulk of the energy, no single solution with an unbounded norm.
- No upper bound for the time, no values of the constants.
- One symmetry class only.

## What was known
- **Conjecture and numerics:** the instability of anti-de Sitter space, with formation of trapped surfaces, was conjectured by **Mihalis Dafermos** and **Gustav Holzegel** in 2006. **Piotr Bizoń** and **Andrzej Rostworowski** studied it numerically for a scalar field ([1104.3702](https://arxiv.org/abs/1104.3702)) and for the present symmetry class ([1710.03438](https://arxiv.org/abs/1710.03438)).
- **Proofs with matter:** **Georgios Moschidis** ([1704.08681](https://arxiv.org/abs/1704.08681), [1812.04268](https://arxiv.org/abs/1812.04268)).
- **A statement of the same form:** **Christoph Kehle** and Moschidis proved growth from ε to 1/ε for a scalar field on Schwarzschild–anti-de Sitter space and conjectured it there for the vacuum equations ([2604.12118](https://arxiv.org/abs/2604.12118), Conjecture 1.7). The paper has no result on that background.
- **The resonant system:** **Venkat Balasubramanian**, **Alex Buchel**, **Stephen Green**, **Luis Lehner** and **Steven Liebling** ([1403.6471](https://arxiv.org/abs/1403.6471)); **Ben Craps**, **Oleg Evnin** and **Joris Vanhoof** ([1407.6273](https://arxiv.org/abs/1407.6273), [1412.3249](https://arxiv.org/abs/1412.3249)); in this class **Dominika Hunik-Kostyra** and Rostworowski.
- **This symmetry class:** extension principle by **Dominic Dold** ([1711.06700](https://arxiv.org/abs/1711.06700)).
- **Long times:** **Fotios Dimitrakopoulos** and **I-Sheng Yang** ([1507.02684](https://arxiv.org/abs/1507.02684)).
- **Growth of Sobolev norms:** **James Colliander**, **Markus Keel**, **Gigliola Staffilani**, **Hideo Takaoka** and **Terence Tao** ([0808.1742](https://arxiv.org/abs/0808.1742)); **Oana Pocovnicu** for a wave equation in one dimension ([1111.6060](https://arxiv.org/abs/1111.6060)), growth by a factor by way of a resonant equation.
- **Growth by a transport operator:** **Alberto Maspero** and **Federico Murgante**; **Beatrice Langella**, Maspero, Murgante and **Shulamit Terracina** ([2604.08343](https://arxiv.org/abs/2604.08343)). This principle is not ours.
- **Packets transported along the characteristics of a small solution:** a known method for quasilinear equations; a recent example is the work of **Wenjie Deng** and **Kerun Shao** on the Euler equations ([2612.26881](https://arxiv.org/abs/2612.26881)).
- **Recent public texts:** **Tianyu Chen** on the resonant system of vacuum gravity in four dimensions, with numerical growth ([entry 12722](https://github.com/OpenRSI-Foundation/physics-commons/issues/12722)); **Huai-Ming Yu** on long times for a scalar field in four dimensions ([entry 14730](https://github.com/OpenRSI-Foundation/physics-commons/issues/14730)).

More references are in the paper. We have not found an earlier proof that anti-de Sitter space is unstable, in some norm, as a solution of the vacuum Einstein equations. The search, of 30 December 2026, was limited.

## Programs
- `certificate.py` with `coefficients_a.py`: certifies the facts about the stationary wave that Theorems A, C and 1 need, in interval arithmetic. About one minute.
- `independent_check.py` with `coefficients_b.py`: a second program, written without use of the other one. It agrees exactly with the coefficients printed in 2002.08393 and with all digits of the certificate, and tests the vanishing resonances.
- `vanishing_coefficients.py`: a third test of the vanishing resonances in exact fractions, standard library only.
- `approximation_test.py`: integrates the field equations and compares with the resonant system for ε = 0.02, 0.01, 0.005. The error falls by factors 3.7 and 3.8 (4 is expected in the limit). With wrong coefficients the factors are 2.0. About one minute.
- `locked_ray.py`: follows light rays on the wave with its ripple. About three minutes.
- `packet_growth.py`: follows short wave packets on the wave with its ripple in the resonant system. In the longest run a high norm of the shorter packet grows by a factor of about 19 and that of the wave does not change; without the ripple nothing grows. About one minute.

The last three illustrate the approximation, the compression of the rays and the growth of packets; they are not part of the proofs. Python 3.10 or newer with numpy and python-flint.

    cd programs
    python3 -m pip install numpy python-flint
    ./run_and_check.sh python3 certificate.py

and in the same way for the other programs. Each must end with the line `RESULT ALL CHECKS PASSED`.

AI tools were used for assistance in all parts of this work. The author takes responsibility for the content.

## Licence
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
