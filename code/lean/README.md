# Higher-Rank D4 Counting in Lean 4

This project accompanies Zhi-Zhen Wang’s *Higher-Rank D4 Counting* (the edition with the main proofs in Section 8). Start with [MainResults.lean](MainResults.lean) for the neutral index and fixed-depth formula, [Charged.lean](Charged.lean) for the sharp energy window, and [Reconstruction.lean](Reconstruction.lean) for the uniqueness argument.

**Scope.** This is a partial formalization. The kernel checks the mathematical implications in the files, including arbitrary-rank inequalities, algebraic identities, and reductions conditional on stated geometric hypotheses. A proof of the entire manuscript for sheaves on an actual Calabi–Yau threefold would also require formal constructions of the geometric inputs below. The tag T in the paper retains its conditional status.

## Building and auditing

From this directory, with the pinned Lean 4.24.0 toolchain available, run

~~~sh
lake build
lake env lean -DwarningAsError=true Audit.lean
~~~

The library uses only the Lean distribution. It has no external Lake packages and does not read the coefficient CSVs. [MSW.lean](MSW.lean) imports the entire library. [Audit.lean](Audit.lean) reports the logical dependencies of all 302 public theorems in this revision. In the checked build the only dependencies reported were Lean’s standard `propext`, `Classical.choice`, and `Quot.sound`. Some theorems use none of these. There are no proof admissions or added axioms.

A theorem’s **hypotheses** are separate from its axiom report. For example, `Charged.fixedFlux` accepts a [certificate](Charged.lean) encoding the numerical information produced by the map test, the two ideals and the genus estimates. It proves a classification of those data. Constructing that certificate from an arbitrary semistable sheaf remains a geometric step.

## Reading Section 8 in Lean

The namespace of a module is `MSW` followed by the file stem. The links go to the statements of the principal proofs.

| Draft | Checked arguments | Geometric inputs and limits |
|---|---|---|
| Theorem 8.1 | [`MainResults.neutralIndex`](MainResults.lean#L88), [`MainResults.degreeFour`](MainResults.lean#L57), [`Neutral.truncate`](Neutral.lean#L36) and [`Neutral.noMulticover`](Neutral.lean#L144). The product truncation, the two signs, the degree exclusion and the occupied-level test yield the integral coefficient. | The two-ideal construction, low-rank exclusions, the smooth pullback formula and the weighted Hilbert-scheme identity are inputs. |
| Lemma 8.2 | [`Neutral.perfect`](Neutral.lean#L204), [`Neutral.residual`](Neutral.lean#L219), [`Neutral.separateMinimal`](Neutral.lean#L247) and [`Neutral.separate`](Neutral.lean#L279). The proof treats the radical, the residual relation and the possibilities for the cut lengths and defect. | The span alternatives, residual complete intersection, curve duality and uniqueness of the contained special scheme enter through the stated hypotheses. |
| Proposition 8.3 | [`MainResults.correctionTypes`](MainResults.lean#L99), [`Incidence.firstCorrection`](Incidence.lean#L49), [`Incidence.ordinaryExcess`](Incidence.lean#L57), [`Incidence.secondCorrection`](Incidence.lean#L65) and [`Incidence.remainder`](Incidence.lean#L81). The second excess simplifies to `3(5e+4)(V-1)`. | The presentation of the strata, their ordinary Euler inputs and the local weights are separate. In particular the second signed formula uses explicit weight hypotheses. |
| Theorem 8.4 | [`Charged.mapReduction`](Charged.lean#L134), [`Charged.fixedFlux`](Charged.lean#L218), [`Charged.strictWindow`](Charged.lean#L237), [`Reconstruction.fixedFluxReduction`](Reconstruction.lean#L83) and [`Charged.endpointStable`](Charged.lean#L260). These cover the forced rank, twist and support, the two degrees and colengths, the duality exclusion, recovery of the curve and the strict slope gap. | The map test, realization by a CM hull, determinant and quotient functoriality, and the construction of the positive-degree subcurve are inputs. |
| Theorem 8.4, sharpness | [`Charged.sharpWitness`](Charged.lean#L387), [`Charged.splitWitness`](Charged.lean#L392), [`Reconstruction.surjection`](Reconstruction.lean#L139), [`Reconstruction.generate`](Reconstruction.lean#L165) and [`Reconstruction.sectionless`](Reconstruction.lean#L174). The extra numerical branch exists, and the local presentation gives the quotient and its kernel. | The numerical examples and local module maps do not construct and glue a global CM sheaf. |
| Corollary 8.5 | [`Charged.energyBound`](Charged.lean#L284), [`Charged.noMulticover`](Charged.lean#L304), [`MainResults.fixedDepthIndex`](MainResults.lean#L112) and [`Incidence.nashSum`](Incidence.lean#L169). These give the divisor exclusion and the decomposition by deficit on a finite stratification. | The common constructible stratification, the fibre normalization, and the Euler-obstruction and Chern–Mather comparison are inputs. |
| Proposition 8.6 | [`Genus.loss_bound`](Genus.lean#L176), [`Genus.genus_bound`](Genus.lean#L241) and [`Genus.genus_proposition`](Genus.lean#L373). The equality and low-deficit cases use the residual and projection estimates. | The hyperplane data, saturation, polynomial identities, primitive and low-degree projection alternatives must be supplied. |
| Lemma 8.7 | [`Genus.vanish_coordinate`](Genus.lean#L558), [`Genus.degree_six_span`](Genus.lean#L626) and [`Genus.short_evaluation`](Genus.lean#L686). | The geometric hypotheses of `Genus.ShortData` include the extension and restriction steps. |
| Lemma 8.8 | [`Genus.composition_zero`](Genus.lean#L475), [`Genus.koszul_complex`](Genus.lean#L481) and [`Genus.cancel_column`](Genus.lean#L489). | These are identities of the deformation matrices. Flatness and the identification of the special and generic fibres remain geometric. |
| Lemma 8.9 | [`Genus.marked_fibres`](Genus.lean#L773) and [`Genus.marking_formula`](Genus.lean#L769). The four fibre counts and the diagonal subtraction yield the stated polynomial. | The evaluation and fibre descriptions are used as inputs. |
| Lemma 8.10 | [`Local.intersection`](Local.lean#L20), [`Local.koszulExact`](Local.lean#L38), [`Genus.alternating_contraction`](Genus.lean#L537), [`Genus.cup_symmetric`](Genus.lean#L521), [`Local.socle`](Local.lean#L97) and [`Local.splitPair`](Local.lean#L128). | Regularity of the sequence is a hypothesis. The spectral-sequence comparison and the identification with the full local potential remain open in this formalization. |

### Conventions

* In `Charged`, the scales are `Q = 4 r² q_*`, `U = 2 r u`, `V = 2 r v` and `energy = 2 r E`. The boundary is `N = r - d - 2`. The proofs apply to arbitrary integers satisfying the positive-rank and residue bounds.
* In `Genus`, the variable `p` is the arithmetic genus less one and `gap` is twice the genus deficit. In `Neutral`, `p j` is the point coefficient in the Euler product. The two meanings are local to their modules.
* The finite Euler integrals use a common refinement on which each weight is constant. They retain the pulled-back sheaf weight even when a stratum is smooth.

## Other sections and appendices

| Draft | File and entry points | Scope |
|---|---|---|
| Sections 2–4 | [Worldsheet.lean](Worldsheet.lean) — [`Worldsheet.gcd_criterion`](Worldsheet.lean#L73), [`Worldsheet.recovers`](Worldsheet.lean#L125), [`Worldsheet.tree_weight`](Worldsheet.lean#L192), [`Worldsheet.variance_formula`](Worldsheet.lean#L273), [`Worldsheet.reconstruction`](Worldsheet.lean#L459) and [`Worldsheet.gv_unique`](Worldsheet.lean#L559) | Charge shifts and multicovers, join and variance identities, the two-response system and triangular uniqueness. The physical trace, orbit functions and wall formula are external. |
| Sections 5–6 | [Genus.lean](Genus.lean) — [`Genus.ground_cost`](Genus.lean#L742), [`Genus.rotating_kernel`](Genus.lean#L416), [`Genus.singular_plane`](Genus.lean#L712) and [`Genus.deletion_shifts`](Genus.lean#L844) | Flux energy, matrix tests, algebraic and numerical parts of the low-rank counts and the connected subtraction. |
| Sections 7 and 9 | [Effects.lean](Effects.lean) — [`Effects.rankFourChannels`](Effects.lean#L28), [`Effects.graphTotalFromRoots`](Effects.lean#L277), [`Effects.quinticConics`](Effects.lean#L241), [`Effects.weightFive`](Effects.lean#L400) and [`Effects.octicOddRows`](Effects.lean#L440) | Matrix and collision corrections, localization sums and selected coefficients, conditional on the described fixed loci, weights and incidence decompositions. |
| Appendices A–D | [Projection.lean](Projection.lean) — [`Projection.plane_penalties`](Projection.lean#L544), [`Projection.cyclic_elimination`](Projection.lean#L572), [`Projection.first_twist`](Projection.lean#L364), [`Projection.extremal_genus`](Projection.lean#L239), [`Projection.quintic_nine_lists`](Projection.lean#L903) and [`Projection.wall_cases`](Projection.lean#L852) | Selected slope, residual, genus and exceptional-list exclusions. Realization of the projected filtrations and the cohomological lifting arguments remain inputs. |
| Appendix E | [Decantic.lean](Decantic.lean) — [`Decantic.threefoldMean`](Decantic.lean#L294), [`Decantic.brillNoetherTarget`](Decantic.lean#L420), [`Decantic.ladderEnergy`](Decantic.lean#L457), [`Decantic.neutralMap`](Decantic.lean#L508), [`Decantic.chargedMap`](Decantic.lean#L780) and [`Decantic.chargedExclusion`](Decantic.lean#L828) | Numerical parts of the supporting-line, Brill–Noether, tilt, two-ideal and end tests. The geometric restrictions, cohomological estimates and complete exceptional-case analysis are outside the formalization. |

The coefficient tables in Appendices F and G are separate data products. This project does not certify every tabulated value. The repository provides the computed MSW ranges in [data/X10](../../data/X10), [data/X5](../../data/X5), [data/X6](../../data/X6) and [data/X8](../../data/X8).
