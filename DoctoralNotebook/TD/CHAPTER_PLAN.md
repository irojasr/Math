# Working thesis plan

Based on the advisor meeting of **21 October 2026**, the accompanying whiteboard,
and the current notebook sources. This is a writing plan, not a certification of
the proposed theorems. The transcript's mathematical names and notation are
sometimes garbled; the source references below help resolve them.

Keep the existing Introduction before the advisor's three technical parts:
**background → construction and virtual class → invariants and computation**.
The existing filenames are retained, so chapter1.tex is printed as Chapter 3.
Chapter objectives and section TODOs are recorded as comments in the LaTeX;
section headings appear in the compiled outline without adding invented proofs.

| Printed chapter | Source | Objective and intended outcome |
| --- | --- | --- |
| 1. Introduction | chapters/introduction.tex | Explain the question, motivation, scope, and eventual contribution; finalize the main-result statements after the proofs. |
| 2. Background | chapters/background.tex | Supply the prerequisites actually used by Chapters 3–4. Keep the current category-theory writing; decide the final breadth later. |
| 3. Pseudostable Maps and Their Virtual Class | chapters/chapter1.tex | Define the new moduli problem, establish the required geometric properties, construct its relative perfect obstruction theory (POT), and obtain the relevant virtual fundamental class (VFC). |
| 4. Pseudostable Gromov–Witten Invariants | chapters/chapter2.tex | Define the invariants using that construction, justify localization and the fixed-locus calculation, and conclude with the generating function and stable comparison. |

## Chapter 1: frame the thesis

1. **Motivation and research questions:** explain why the stable multiple-cover
   calculation suggests a pseudostable problem and what additional geometry is
   needed to make the proposed invariants meaningful.
2. **Contributions and scope:** distinguish established background from the
   thesis's construction and computation. State the target, genus, degree, and
   other hypotheses of each eventual main result.
3. **Organization:** explain the dependency of the calculation on the
   construction, rather than presenting the new map stack as background.

Completion criterion: the introduction accurately describes the results
actually proved, including any remaining conditional statements.

## Chapter 2: keep the background provisional

Retain the existing Category Theory section. The new section placeholders cover:

- Schemes and algebraic stacks: families, descent, universal families,
  Cartesian diagrams, Artin/Deligne–Mumford stacks, and open substacks.
- Curves, stability, and pseudostability: markings, nodes/cusps, Gorenstein
  curves, curve-stack conventions, and the hypotheses of cited results.
- Ordinary stable maps and Gromov–Witten theory: the model construction and
  the source-forgetting map.
- Cotangent complexes, duality, and obstruction theories: precisely the tools
  used in the construction chapter, including relative notation and shifts.
- Intersection theory and Hodge classes: virtual classes, psi/lambda classes,
  gluing, projection, and self-/excess-intersection formulas.
- Equivariant theory and virtual localization: the theorem being used and its
  hypotheses, leaving the new fixed-locus analysis to Chapter 4.

Completion criterion: every prerequisite used later is defined or cited at the
right level. As your advisor suggested, settle the final scope after drafting
the research chapters. A broad category-theory treatment is not a prerequisite
for starting the construction chapter now.

## Chapter 3: construct the object before using its invariants

1. **Moduli problem and stability:** specify objects, arrows, and families of
   the proposed \(\overline{\mathcal M}^{\mathrm{ps}}_{g,n}(X,\beta)\).
   Settle allowed sources, markings, degree, map stability, and exceptional
   genus cases. Do not assume that forgetting a stable map leaves a stable
   curve.
2. **Ambient mapping stack and stable locus:** identify the base stack \(B\)
   of allowed curves and the relative mapping stack over it. Formulate and
   prove the needed open-locus statement.
3. **Universal family:** write the source morphism \(q:M\to B\), universal
   curve \(\pi:\mathcal C_M\to M\), and evaluation map \(f:\mathcal C_M\to X\).
   Construct the Cartesian square with
   \(\mathcal C_M=\mathcal C_B\times_B M\). Explain the fixed-source model
   \(C\times M\) separately.
4. **Geometric properties:** establish the algebraicity, finiteness,
   Deligne–Mumford, separatedness, and properness statements needed for the
   chosen theory, in their exact range of validity. Include descent of maps
   through any proposed contractions.
5. **Relative POT:** first work through Behrend–Fantechi's fixed-source model,
   then construct and verify the family version of the desired morphism
   \[
     (R\pi_*f^*T_X)^\vee \longrightarrow L_{M/B}.
   \]
   Prove the obstruction-theory criterion and perfect amplitude, with
   appropriate target, family, and base-change hypotheses.
6. **VFC:** check the base-stack and resolution hypotheses in the chosen
   framework; explain any relative-to-absolute passage, construct the class,
   compute its virtual dimension, and establish the equivariance needed later.
7. **Construction theorem and scope:** collect the results with precise
   hypotheses. State exactly which inputs are available to Chapter 4.

The fixed-source subsection should explicitly resolve the transcript's points
of confusion: \(L_{C\times M/C}\) is a **relative** cotangent complex, not a
restriction to a fiber; the composable arrows are not an asserted exact
sequence; tensoring uses the identity on the dualizing complex; the adjunction
is \(R\pi_*\dashv\pi^!\), with its trace/counit. Track the dualizing **complex**
and its shift (in the usual relative-curve convention, \(\omega_\pi[1]\)).
Smoothness of the base stack must not be confused with smoothness of a universal
curve morphism whose fibers may have nodes or cusps.

Completion criterion: a checked construction with explicit hypotheses and a
usable virtual class, rather than only the expected complex written down.

## Chapter 4: turn the calculation into a geometric result

1. **Definition of the invariants:** state the class, insertions, and degree
   conventions and justify the pushforward to numbers. Separate the projective
   target setup from the local/equivariant setting used for the resolved conifold.
2. **Conifold and stable comparison:** specify the local
   \(\mathcal O_{\mathbb P^1}(-1)\oplus\mathcal O_{\mathbb P^1}(-1)\) geometry,
   action, linearizations, and the relation to the ordinary stable calculation.
3. **Fixed loci and virtual normal contributions:** verify localization's
   applicability, identify all nonzero contributions, and derive the moving,
   smoothing, automorphism, and cusp factors. Prove the proposed graph reduction.
4. **Hodge-integral comparison:** justify the integrated comparison identity,
   including projection and self-/excess-intersection, then evaluate the
   integrals with consistent weight and sign conventions.
5. **Low-genus checks:** derive unstable genus-zero and genus-one cusp
   contributions separately and compare initial coefficients with worked examples.
6. **Generating function:** assemble the graph sum and formal series, establish
   its interpretation as geometric invariants under the proved hypotheses, and
   compare with the stable formula. Agreement with the earlier proposed
   pseudostable calculation is a check; equality with ordinary stable invariants
   is not an assumption.

Completion criterion: the generating function is the culmination of a justified
geometric calculation, with any unresolved inputs still stated explicitly.

## Reuse existing work and track what remains to prove

The active **“Rigorous revision: status, conventions, and conditional result”**
in [My()Theorem.tex](<../DN/MT/My()Theorem.tex>) begins near line 1244. Prefer it
to the earlier exploratory material, which is inside an \iffalse block.
Its existing assumptions give a useful checklist:

| Input in the active revision | Where it is addressed |
| --- | --- |
| A1: map stack, equivariant POT, and applicability of localization | Chapter 3; localization hypotheses checked in Chapter 4's fixed-locus section. |
| A2: completeness of the proposed graph list and cusp-vertex rules | Chapter 4's fixed-locus and low-genus sections. |
| A3: integrated Hodge comparison | Chapter 4's Hodge-integral section; includes the required intersection calculation. |

Reusable source locations in that file are the conditional factorization
(near line 1319), tail evaluation and exceptional genera (1424), generating
functions (1467), final conditional series (1502), and audit of the original
argument (1522). The labels th:conditional-ps-factorization,
eq:correct-Ig-sum, eq:correct-I-generating, and eq:correct-Cps-generating
are useful stable search anchors.

The candidate-stack/POT discussion in
[DoctoralNotebookJIRR.tex](../DN/DoctoralNotebookJIRR.tex), beginning near
line 3191, is also inside a disabled block after its heading. Its internal
“proven” labels are draft annotations, not a reason to bypass verification.
Neither that text nor the calculations have been copied into the thesis by
this organizational change.

For the meeting's construction, consult:

- [Behrend–Fantechi](../Papers/BehrendFantechi/BehrendFantechi.tex):
  “Spaces of Morphisms” (near 2755), Proposition 6.2 (label feot, near 2795),
  and “The Relative Case.” Separate the Gorenstein obstruction-theory
  hypothesis from the curve/smooth-target perfectness hypothesis.
- [Behrend](../Papers/BehrendGWInvarsAG/Behrend.tex):
  the graph-marked curve family (near 857), stable-map open immersion
  (label prop:OpenSubstack, near 891), relative application of BF Proposition 6.2
  (near 909), and the resolution argument (near 938). Resolve the meaning of
  graph-indexed notation from these definitions; it is not a mapping space
  from the moduli stack itself to the target.

“Remove conjectural” is the intended endpoint of this work, once the relevant
inputs are proved. A POT alone does not establish properness or the proposed
fixed-locus and Hodge-comparison formulas.

## Recommended writing order

1. Start in chapter1.tex: fix notation and draw the universal Cartesian
   diagram; write the fixed-source construction in your own notation, then
   list exactly what the passage to families must verify.
2. Draft chapter2.tex from the active conditional calculation while keeping
   A1–A3 visible. This exposes the precise geometric statements it needs.
3. Fill and trim the background to match those needs.
4. Finalize the introduction and main-result statements after the proofs settle.

For the next advisor discussion, confirm the genus/stability conventions and
the role of the opening phrase “elliptic bridges.” The transcript does not
resolve that phrase sufficiently to identify it with the elliptic-tail
contractions in the notebook.

Compile everything with **make thesis**; preview the construction with
**make chapter1** and the invariants chapter with **make chapter2**.
See [BUILDING.md](BUILDING.md) for the complete preview workflow.
