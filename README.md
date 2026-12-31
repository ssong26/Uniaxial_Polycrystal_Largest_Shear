# The exact largest shear modulus of isotropic polycrystals for some uniaxial crystals

Siyuan Song. Paper: [`paper/uniaxial_largest_shear.pdf`](paper/uniaxial_largest_shear.pdf), source [`paper/uniaxial_largest_shear.tex`](paper/uniaxial_largest_shear.tex).
Problem: [Physics Commons PC-91524](https://openrsi.foundation/openrsi-physics/commons/p/PC-091524/).

## Result

Let μ_max be the largest shear modulus of the isotropic polycrystals of a uniaxial (transversely isotropic) crystal in three dimensions, over all bulk moduli, in the closure of all effective tensors, with no assumption on the arrangement of the grains.

1. For C = A h⊗h + U(h⊗d + d⊗h) + B P_D with U > 0 and p = U/(√2 B): μ_max = (1−δ)B/2 if 4p + 10δ ≤ 15, where δ is the root in (0,1) of 5δ − 2δ² = 2B(p+δ)²/(A+2B+4pB). The condition holds for all admissible A if U ≤ 3√2 B.
2. μ_max is given by the same quadratic equation in the elastic constants for all uniaxial crystals in a neighbourhood of each crystal in 1 with 4p + 10δ < 15.

These are partial results. Not known: μ_max for other uniaxial crystals, including real hexagonal crystals, and the largest shear modulus at other bulk moduli. For very large U the formula is false (numerical example).

## Contents

| Folder | Content |
|---|---|
| `paper/` | the paper |
| `checks/` | exact computations that belong to the proofs |
| `experiments/` | floating-point experiments (Section 4.2), not part of the proofs |
| `outputs/` | outputs of all programs |
| `log.md` | work log |

## Reproduce

    pip install -r requirements.txt
    sh run_checks.sh              # exact checks, less than a minute
    pip install -r requirements-experiments.txt
    sh run_experiments.sh         # experiments, less than a minute

## AI use and review status

The author started the project and asked for the problem to be pursued further. The mathematics, the programs, the literature search and the text were produced by Claude Opus 5.6 (Anthropic), used through Claude Code. Four new instances of the same model reviewed a first note, the whole paper, and the later changes twice. Gemini Neon (Google, web interface) then examined the paper and the programs, and a fifth new instance the passages changed after that. None of them found an error in the theorems; other errors and missing reasons were corrected, and the last corrections have not been reviewed. The author has not checked the proofs, the programs or the text. The full statement is in the paper. The paper has not been peer reviewed. The author takes responsibility for the content.

## Licence

Code (`checks/`, `experiments/`, scripts): Apache-2.0, see [`LICENSE`](LICENSE). Paper and outputs: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
