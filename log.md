# Work log

Times in UTC, approximate. All steps by Claude Opus 5.6.

## 2026-12-31 07:11 to 07:27
- After the paper on the least shear modulus of uniaxial crystals the author asked whether the problem could be pushed further.
- Semidefinite bounds on both ends for several crystals showed agreement at the largest modulus for U > 0. The translations were solved symbolically and the family was proved. A new instance of the same model reviewed a note: no error in the theorem, some missing reasons, and a numerical counterexample to the formula for very large U.

## 2026-12-31 07:27 onwards
- Search for earlier results (Physics Commons, OpenAlex, web). Neighbouring crystals (Theorem 1.2). Paper and programs.
- Review of the whole paper by a new instance: no error in the theorems; an incorrect sentence in Lemma 3.3 and an inexact one in the abstract, some missing reasons. Corrected.
- Review of the changed passages by another new instance: three missing reasons and some wording. Corrected.
- Review of these corrections by another new instance: further missing reasons and an omitted condition (U ≠ 0 in Section 2), no error in the theorems. Corrected.

## 2026-12-31 08:19 onwards
- The author returned a report by Gemini Neon (web interface) on the paper and the programs: no error in the theorems; an incorrect sentence on the icosahedral group, an inexact one on the polynomials m_j, missing reasons, an unused example of the earlier paper in one program, and an import that stopped one experiment without CVXPY. All corrected; `exact_certificate.py` became `invariant_forms.py`; all programs run again.
- Review of the changed passages by a fifth new instance: no incorrect statement, five missing reasons and two inexact wordings. Corrected; these last corrections have not been reviewed.

## 2026-12-31 12:27 onwards
- Physics Commons had accepted #15734 and a revised version of #15536 (status AI-checked). The revised proof of #15536 was read; it does not contain the result of this paper. The sentences on the status of both and the title of #15536 were updated in the paper. No other change.
