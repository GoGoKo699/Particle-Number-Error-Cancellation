# Learning route: particle-number error cancellation

How can one correct every coherence in a particle-number-conserving computation without independently cancelling noise at every physical site? Begin with a single excitation spread across several sites. Dephasing cannot change the number of excitations, but it can still diminish interference. A signed, globally coordinated set of local phase masks can restore the ideal expectation values without discarding runs that fail a number check.

The learning route develops the mathematical ingredients, then builds the correction and its sharp cost comparisons. It uses **John Watrous, _The Theory of Quantum Information_ (2018)** as its one educational anchor. The text supplies foundations for channels, measurements, mixed-unitary and Schur maps, Choi matrices, and trace norms. The project's interpolation, continuous-phase moment geometry, and finite-sector analysis are developed separately in its scientific account.

- [Educational anchor and source-to-project bridge](anchor_bridge.md)
- [Thirty milestones](milestones.md): 12 background targets and 18 targets about the scientific contribution.
- [Model and exact task](../science/01-model.md)
- [Pauli-mask construction and bounds](../science/02-pauli-masks.md)
- [Unrestricted correction and sector spectra](../science/03-unrestricted-correction.md)
- [Physical interpretation and limitations](../science/04-physical-meaning.md)
- [Exact five-site local-phase optimum](../science/05-local-phase-optimum.md): symmetric phase moments, the global dual, and an attaining three-orbit construction.

The milestones describe a shared understanding map, not an exhaustive proof syllabus. The scientific pages remain authoritative for theorem statements, assumptions, proofs, and limitations. The anchor bridge identifies which concepts come from the textbook and which require the project's mathematical development.
