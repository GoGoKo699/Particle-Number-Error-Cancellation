# Thirty-milestone understanding map

This is one project-intrinsic learning route. Its **12 background/preliminary milestones** build the local notions (basis states, channels, signs, and moments) into a precise correction problem. Its **18 narrative/innovation milestones** connect the construction, lower bounds, comparison of control models, and physical applicability. The final target of each phase integrates the preceding ideas. The [anchor bridge](anchor_bridge.md) gives the verified textbook sections; linked science pages carry the exact theorem statements and proofs.

## Phase I — Background and preliminaries

### M01 — Occupations as quantum basis labels
- **Central question:** How is a fixed particle number represented on $`m`$ qubit sites?
- **Understanding target:** Describe a basis configuration by a size-$`k`$ subset $`x`$ and count the sector dimension $`d=\binom{m}{k}`$; distinguish the sector from the full register.
- **Dependencies and story role:** Starting point; introduces the physical promise before any noise model.
- **Conceptual connection:** The promise changes what coherences later need to be corrected.
- **Sources:** Watrous §§1.1.1, 2.1.1–2.1.2; [model](../science/01-model.md).

### M02 — Coherence within a conserved sector
- **Central question:** Can error occur if the number of particles never changes?
- **Understanding target:** Distinguish diagonal populations from off-diagonal operators $`|x\rangle\langle y|`$, especially when $`x`$ and $`y`$ have the same number.
- **Dependencies and story role:** M01; connects individual basis configurations into a sector density matrix.
- **Conceptual connection:** A number measurement alone does not resolve lost relative phase.
- **Sources:** Watrous §§1.1.2, 2.1.2; [model](../science/01-model.md), [physical meaning](../science/04-physical-meaning.md).

### M03 — Quantum data and an untouched reference
- **Central question:** Why specify correctness on arbitrary sector inputs, including entangled inputs?
- **Understanding target:** Explain why equality of linear maps on all sector matrix units implies equality after tensoring with the identity on a reference.
- **Dependencies and story role:** M01–M02; enlarges the local state discussion into a universal channel promise.
- **Conceptual connection:** Gives the exact scope needed later for a Choi-state test.
- **Sources:** Watrous §§2.1.3, 2.2.1; [model](../science/01-model.md).

### M04 — A physical dephasing channel
- **Central question:** What does a random Pauli $`Z`$ error do to a coherence?
- **Understanding target:** Derive an attenuation factor for a coherence from the positive mixture of identity and diagonal phase conjugation; see why diagonal populations survive.
- **Dependencies and story role:** M02–M03; supplies the elementary noisy operation.
- **Conceptual connection:** The calibrated inverse factor $`t`$ describes attenuation, not a probability to apply a correction.
- **Sources:** Watrous §§2.2.1–2.2.3, 4.1.1; [model](../science/01-model.md).

### M05 — Independent site errors
- **Central question:** Why does the attenuation depend on the difference set of two configurations?
- **Understanding target:** Compute $`t^{-|x\triangle y|}`$ for homogeneous independent dephasing, and relate it to the product of heterogeneous site attenuation factors.
- **Dependencies and story role:** M01, M04; composes local channels into the full sector error.
- **Conceptual connection:** Only sites in $`x\triangle y`$ contribute a nontrivial sign to that matrix unit.
- **Sources:** Watrous §§2.2.1, 2.2.3; [model](../science/01-model.md).

### M06 — Physical channels versus formal inverses
- **Central question:** Why is algebraic inversion not enough to undo dephasing on a device?
- **Understanding target:** Distinguish an invertible linear map from a completely positive and trace-preserving (CPTP) inverse; diagnose a renewed coherence greater than a physical state's bound.
- **Dependencies and story role:** M02, M04–M05; introduces the need for signed correction.
- **Conceptual connection:** The desired inverse acts linearly, but its physical realizations must be sampled indirectly.
- **Sources:** Watrous §§2.2.1–2.2.3; [model](../science/01-model.md), [unrestricted correction](../science/03-unrestricted-correction.md).

### M07 — Signed maps and coefficient norm
- **Central question:** How can signed combinations of valid experiments describe a nonphysical inverse?
- **Understanding target:** Explain why signed coefficients sum to one for trace preservation, why a negative coefficient is not a probability, and why the sum of absolute coefficients is a separate resource.
- **Dependencies and story role:** M06; changes the representation of the inverse into a costed experimental protocol.
- **Conceptual connection:** The objective is minimal total signed weight under an explicitly stated correction interface.
- **Sources:** Watrous §§1.2.1, 2.2.1, 4.1.1; [model](../science/01-model.md).

### M08 — Measurement outcomes and unbiased estimation
- **Central question:** How does a signed map become an estimator when each run has a legitimate physical output?
- **Understanding target:** Derive the mean of the signed-weighted observable outcome and its variance bound for a bounded observable; distinguish the estimator budget from unrestricted sample complexity.
- **Dependencies and story role:** M07; connects mathematical decomposition to measurement data.
- **Conceptual connection:** The full cost of correction appears in sampling, not in a physically negative measurement probability.
- **Sources:** Watrous §§1.2.2, 2.3.1–2.3.2; [model](../science/01-model.md), [anchor illustration](anchor_bridge.md#a-complete-two-site-illustration).

### M09 — Masks, signs, and moments
- **Central question:** How does a collection of local Pauli phases act on a matrix unit?
- **Understanding target:** Represent a Pauli mask by a vector of signs; explain why the induced coherence multiplier is a product and why its signed average is a moment constraint.
- **Dependencies and story role:** M05, M07; converts control choices into an algebraic representation.
- **Conceptual connection:** The mask family is a restricted physical control model, not the entire set of CPTP maps.
- **Sources:** Watrous §§1.2.2, 4.1.1; [Pauli masks](../science/02-pauli-masks.md).

### M10 — Interpolation and extremal-polynomial reasoning
- **Central question:** What does it mean to evaluate a polynomial of bounded degree outside the interval of allowed random biases?
- **Understanding target:** Distinguish interpolation identities from unrestricted extrapolation; explain the role of a polynomial bounded on the interval in constructing a signed-norm lower-bound witness.
- **Dependencies and story role:** M09; introduces the new proof's ordinary mathematical tools after the operational need is clear.
- **Conceptual connection:** The project supplies the Chebyshev and Lagrange details; the textbook's convexity and probability notions explain why signed mass matters.
- **Sources:** Watrous §§1.2.1–1.2.2; [Pauli masks](../science/02-pauli-masks.md).

### M11 — Choi matrices, Schur channels, and trace norms
- **Central question:** What lets one compare all physically allowable correction channels instead of individual Pauli masks?
- **Understanding target:** Recognize the normalized Choi matrix of a CPTP channel as a positive trace-one operator; distinguish entrywise Schur multiplication from ordinary matrix multiplication, and identify the trace norm of a Hermitian matrix as the sum of absolute eigenvalues.
- **Dependencies and story role:** M03, M06–M07; sets up the broad control model in the same language as the restricted one.
- **Conceptual connection:** Choi positivity and the triangle inequality furnish a lower bound without enumerating all physical channels.
- **Sources:** Watrous §§1.1.3, 2.2.2 (Theorem 2.22), 3.3.2, 4.1.3; [unrestricted correction](../science/03-unrestricted-correction.md).

### M12 — The full mitigation contract
- **Central question:** What exactly must a universal particle-number correction accomplish, and what resources are counted?
- **Understanding target:** State the input promise, attenuation model, allowed correction operations, exact inverse condition and signed-norm objective; explain no leakage postselection and no automatic gate-cost or general sample-complexity implication.
- **Dependencies and story role:** M01–M11; synthesizes the background into one definite research question.
- **Conceptual connection:** Connects the physical setting, the probabilistic estimator and both control models before studying the new results.
- **Sources:** Watrous §§2.2–2.3, 3.3, 4.1; [model](../science/01-model.md), [physical meaning](../science/04-physical-meaning.md).

## Phase II — Narrative and innovation

### M13 — From exact inversion to bounded moments
- **Central question:** Which moments does a fixed-number computation actually require?
- **Understanding target:** Explain why the symmetric difference of two $`k`$-subsets has even size at most $`2k`$, and how preserving all such coherence multipliers amounts to solving prescribed Walsh moments.
- **Dependencies and story role:** M04–M05, M09, M12; isolates the mechanism that reduces the ambient-system cost.
- **Conceptual connection:** Even low-order moments rather than every subset moment determine a single-slice sector inverse.
- **Sources:** [model](../science/01-model.md), [Pauli masks](../science/02-pauli-masks.md).

### M14 — A shared random bias
- **Central question:** How can jointly coordinated masks realize many moments without independent signed cancellation of each site?
- **Understanding target:** Distinguish ordinary conditional independence within a shared-bias branch from independence of signed block decompositions across the entire experiment.
- **Dependencies and story role:** M09–M10, M13; introduces the constructive correlation mechanism.
- **Conceptual connection:** Even conditional product moments become powers of the squared bias $`u\in[0,1]`$, a single classical interpolation variable.
- **Sources:** Watrous §1.2.2; [Pauli masks](../science/02-pauli-masks.md).

### M15 — A universal interpolation identity
- **Central question:** How can the prescribed inverse moment $`t^{|S|}`$ come from masks with physical biases between minus one and one?
- **Understanding target:** Explain how interpolating degree-$`k`$ polynomials in the squared bias and evaluating at $`t^2`$ leads to signed Lagrange weights that satisfy every allowed moment at once.
- **Dependencies and story role:** M10, M13–M14; gives the central algebraic construction.
- **Conceptual connection:** One interpolation mechanism supplies an inverse on an entire sector, not merely on one chosen observable.
- **Sources:** [Pauli masks](../science/02-pauli-masks.md).

### M16 — The Chebyshev resource law
- **Central question:** Why does the sum of absolute interpolation weights become a Chebyshev value?
- **Understanding target:** Relate the alternating signs of Lagrange weights at shifted Chebyshev extrema to $`T_k(2t^2-1)=T_{2k}(t)`$, and explain this homogeneous-sector upper bound for one slice.
- **Dependencies and story role:** M15; translates the construction into its claimed norm.
- **Conceptual connection:** For fixed $`k`$ and attenuation, the upper bound is independent of the number of sites.
- **Sources:** [Pauli masks](../science/02-pauli-masks.md).

### M17 — Heterogeneous rates and bounded-hit paths
- **Central question:** What changes if the inverse attenuation varies between site/time generators?
- **Understanding target:** Understand rescaling by the largest inverse factor $`\tau=\max_i t_i`$ so conditional means stay physical; explain the upper bound $`T_{2k}(\tau)`$ for one sector slice and the corresponding bounded-hit path guarantee.
- **Dependencies and story role:** M14–M16; generalizes the construction beyond equal one-slice rates.
- **Conceptual connection:** The global moment method uses the promised hit-degree rather than the total number of possible generators.
- **Sources:** [Pauli masks](../science/02-pauli-masks.md), [physical meaning](../science/04-physical-meaning.md).

### M18 — Sampling without listing all masks
- **Central question:** How is the interpolating signed law implemented without an exponentially large mask table?
- **Understanding target:** Describe first drawing an interpolation branch according to its absolute weight, then drawing conditional local signs and using a signed output multiplier. Count linear mask decisions per run and distinguish this representation's coefficient sum from any smaller marginalized norm.
- **Dependencies and story role:** M08, M14–M17; converts the upper bound into an explicit experiment.
- **Conceptual connection:** The algorithm uses classical shared randomness and local phase insertions, not quantum data-loading oracles or extra entangling correction gates.
- **Sources:** [Pauli masks](../science/02-pauli-masks.md), [physical meaning](../science/04-physical-meaning.md).

### M19 — A dual witness for Pauli-mask lower bounds
- **Central question:** How can one prove that every signed mask law has substantial norm?
- **Understanding target:** Explain why the signed expectation of any real witness bounded by one in absolute value is no larger in magnitude than the sum of absolute masses; connect the constraint moments to that witness. Distinguish a witness checked on a finite sign grid from one proved bounded on an entire continuous phase torus.
- **Dependencies and story role:** M10, M13, M16; turns upper-bound construction into a sharpness question.
- **Conceptual connection:** Provides a lower bound on the restricted universal inverse norm, not on every sampling strategy.
- **Sources:** [Pauli masks](../science/02-pauli-masks.md), [five-site theorem](../science/05-local-phase-optimum.md).

### M20 — Asymptotically sharp cost at fixed particle number
- **Central question:** Why does a Chebyshev polynomial of the mean mask sign recover the same constant in the large-system limit?
- **Understanding target:** Distinguish distinct-index terms in its expansion from repeated-index terms; explain the fixed-$`k`$, fixed-$`t`$ limit and why the collision corrections vanish as $`m`$ grows.
- **Dependencies and story role:** M13, M16, M19; establishes the asymptotic match to the upper bound.
- **Conceptual connection:** Sharpness comes from the available even-degree moments, not from a full-register independent-noise argument.
- **Sources:** [Pauli masks](../science/02-pauli-masks.md).

### M21 — The exact finite one-particle optimum
- **Central question:** Why does having an even or odd number of sites alter the exact real-mask optimum?
- **Understanding target:** Relate the squared mean sign's smallest attainable value to parity, and explain the attaining signed mixture of same-sign and maximally balanced masks and its matching quadratic witness.
- **Dependencies and story role:** M19–M20; gives a finite, nonasymptotic sharpness example.
- **Conceptual connection:** Discreteness of the mask grid affects the finite-system norm even though the fixed-particle limiting constant is simple.
- **Sources:** [Pauli masks](../science/02-pauli-masks.md), [unrestricted correction](../science/03-unrestricted-correction.md).

### M22 — The cost of independent correction blocks
- **Central question:** Why cannot independently chosen signed correction blocks reproduce the same system-size-independent guarantee?
- **Understanding target:** Understand factorization of cross-block pair moments; see how three or more blocks force magnitude-$`t`$ single-site moments and hence exponential total coefficient cost for many fixed-size blocks.
- **Dependencies and story role:** M07, M09, M13–M14, M21; exposes the necessity of coordination under this restricted block model.
- **Conceptual connection:** In the one-excitation sector, correlations among correction choices change the scaling even without additional entangling correction gates.
- **Sources:** [Pauli masks](../science/02-pauli-masks.md), [physical meaning](../science/04-physical-meaning.md).

### M23 — The inverse kernel and its Choi witness
- **Central question:** What is the best signed norm possible if the correction operations are arbitrary CPTP maps on the sector?
- **Understanding target:** Write the inverse Schur kernel $`Q_{xy}=t^{|x\triangle y|}`$; use the maximally entangled input and trace-norm triangle inequality to obtain $`\Gamma_{\mathrm{all}}\geq\|Q\|_1/d`$.
- **Dependencies and story role:** M03, M06–M07, M11, M13; opens the independently meaningful broad-control comparison.
- **Conceptual connection:** The Choi witness applies to all allowed correction channels, including ones not given by Pauli masks.
- **Sources:** Watrous §§2.2.2, 3.3.2, 4.1.3; [unrestricted correction](../science/03-unrestricted-correction.md).

### M24 — When the trace-norm lower bound is attainable
- **Central question:** Why do the positive and negative matrix parts become physical Schur correction channels here?
- **Understanding target:** Explain permutation transitivity, constant diagonals of the two spectral parts, unit-diagonal normalization and complete positivity; assemble the attaining signed combination.
- **Dependencies and story role:** M11, M23; closes the broad-control converse with an explicit mathematical construction.
- **Conceptual connection:** This relies on homogeneous fixed-sector symmetry, not on a claim that arbitrary signed maps have this simple optimal decomposition.
- **Sources:** Watrous §§1.1.3, 2.2.2, 4.1.3; [unrestricted correction](../science/03-unrestricted-correction.md).

### M25 — Why subset-incidence operators diagonalize the kernel
- **Central question:** How does the overlap between $`k`$-subsets lead to a compact spectrum rather than a direct diagonalization of an enormous matrix?
- **Understanding target:** Recognize incidence matrices indexed by subsets and how their products depend on intersections; understand how the up/down operators organize symmetry subspaces and eigenvalue multiplicities.
- **Dependencies and story role:** M13, M24; turns the exact trace-norm expression into a calculable finite formula.
- **Conceptual connection:** The subset combinatorics come from the physical particle-number constraint.
- **Sources:** [unrestricted correction](../science/03-unrestricted-correction.md).

### M26 — Reading the fixed-particle spectral limit
- **Central question:** How do the eigenvalue signs and their multiplicities determine the limiting unrestricted coefficient norm?
- **Understanding target:** Identify why spectral contributions carry absolute values and why the leading fixed-$`k`$ combinatorial terms sum to $`(2t^2-1)^k`$ as $`m`$ increases, with $`t`$ fixed.
- **Dependencies and story role:** M24–M25; establishes a second system-size-independent sharp constant.
- **Conceptual connection:** Compares fixed-number inversion across control models on the same input space and the same noise.
- **Sources:** [unrestricted correction](../science/03-unrestricted-correction.md).

### M27 — Physically interpreting the difference between control models
- **Central question:** When do real Pauli masks lose optimality, and what additional operations can improve them?
- **Understanding target:** Compare the even/odd finite one-particle optima, the one-particle Fourier-phase realization, and the strict asymptotic norm gap for fixed $`k\geq2`$ between real-mask and arbitrary-channel models. For five sites with two excitations, explain how twirling leaves just two real phase moments, why the sharp continuous-phase witness and three matching orbit weights prove an exact intermediate norm, and why the three costs are strictly ordered for every $`t>1`$.
- **Dependencies and story role:** M16, M20–M21, M23–M26; integrates both exact and asymptotic resource comparisons.
- **Conceptual connection:** Better signed norm does not imply a lower implementation cost for a general CPTP correction; the one-particle phase example and the five-site three-orbit sampler each have a local realization but need not attain the same general-channel benchmark.
- **Sources:** [Pauli masks](../science/02-pauli-masks.md), [unrestricted correction](../science/03-unrestricted-correction.md), [physical meaning](../science/04-physical-meaning.md), [five-site theorem](../science/05-local-phase-optimum.md).

### M28 — Number-conserving circuits and spacetime paths
- **Central question:** How can the sector mechanism apply across multiple noise slices of a number-conserving circuit?
- **Understanding target:** Track how matrix-unit paths through ideal number-preserving operations remain in the sector, and explain why each slice contributes at most $`2k`$ differing sites, giving a bounded-hit guarantee for a fixed number $`L`$ of slices, and the resulting upper bound $`T_{2kL}(\tau)`$. Compare this with the separately composed slice budgets rather than assuming joint interpolation always wins.
- **Dependencies and story role:** M12, M13, M17–M18; connects the one-slice theorem to the explicitly promised circuit model.
- **Conceptual connection:** The guarantee is tied to the number of hits on the supported paths, not arbitrary long circuit depth, leakage, or unrestricted noise.
- **Sources:** [model](../science/01-model.md), [Pauli masks](../science/02-pauli-masks.md), [physical meaning](../science/04-physical-meaning.md).

### M29 — Calibration and estimator accounting
- **Central question:** What occurs when physical mask insertion differs from the ideal model?
- **Understanding target:** Explain how signed weighting can amplify a calibration discrepancy, distinguish the norm and standard variance guarantee from arbitrary-estimator lower bounds, and keep calibration, mask implementation and target-run costs separate.
- **Dependencies and story role:** M08, M12, M18, M23–M24, M28; tests the operational assumptions against the resource claim.
- **Conceptual connection:** Known-rate cancellation is a different task from learning noise or proving an end-to-end quantum advantage.
- **Sources:** Watrous §§2.3, 3.3.2–3.3.3; [model](../science/01-model.md), [physical meaning](../science/04-physical-meaning.md).

### M30 — The integrated research story
- **Central question:** What does particle-number error cancellation establish, and what remains outside its guarantees?
- **Understanding target:** Reconstruct the full argument: bounded sector moments, shared-bias mask construction and estimator, restricted lower bounds, exact unrestricted inverse norm, finite and limiting comparisons, the sharp five-site continuous-phase dual and its saturating law, and the role of calibrated noise and conservation promises. Identify independent-block control, full-register cancellation, coordinated real masks, local complex phases, and arbitrary-channel control as distinct comparison models. Explain the exact three-way separation at five sites and why the general finite-width local-phase optimum remains open.
- **Dependencies and story role:** M13–M29 and the background synthesis; combines the local proof components into the project's overall scientific contribution.
- **Conceptual connection:** The new capability is universal correction under a symmetry promise, with explicit achievable signed-norm laws and control-dependent limits. It is not deterministic physical noise reversal or a proof of universal hardware or sample advantage.
- **Sources:** [model](../science/01-model.md), [Pauli masks](../science/02-pauli-masks.md), [unrestricted correction](../science/03-unrestricted-correction.md), [physical meaning](../science/04-physical-meaning.md), [five-site theorem](../science/05-local-phase-optimum.md).
