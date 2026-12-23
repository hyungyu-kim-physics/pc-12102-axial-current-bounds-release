# PC-12102 · Sharp current bounds in axial-gauge lattice QCD

Hyungyu Kim · Department of Physics, KAIST · Partial result

[Technical note](submission/PC-12102-Final-Technical-Note.pdf) · [Source](submission/PC-12102-Final-Technical-Note.tex) · [Check output](check_output.txt) · [Partial development log](log.md)

For $s=n_f(L+1)$ and $C_0=g^2 n_f^2 L^3(L+1)(L+2)/24$, Theorem 1 bounds the positive operator remainder $D$ of the completed square by $6+16/s\le\lVert D\rVert/C_0\le\min(6+36/s,(40+8\sqrt{10})/3)$. The normalized offset converges to **6**. At finite size the two bounds differ by at most $20/s$ for $s=n_f(L+1)$. The proof uses both Dirichlet end links, lattice units, ordinary products and nonzero coupling. It applies to full Fock space and independent matter singlets per line. The separate dimension estimate concerns an invariant subspace of the corrected Hamiltonian. Continuum observable errors and circuit costs remain open.

## Review by claim

| Claim | Shortest proof route | Cross-check in submission/ |
|---|---|---|
| Leading coefficient 6 | §§3–4. Count intervals, complete the current squares to a Casimir and fill the Slater graph. No pair computation is needed. | extended.py, direct.py |
| Exact local cap | §§1–2. Bound the complement by 20 and diagonalize the two-dimensional block. | spin_check.py, certify.py, certify_fierz.py |
| Uniform one-flavor deficit for every L ≥ 2 | §2 → Appendix A → §3. The loss in a pair is at least $(\mu-20)/32$. Ordered distinct sites carry at least one third of the weight. | quick_check.py, global_check.py |
| Scope of singlet claim | §§9–10. Compare the Haar projection with the site counterexample at L = 4. | singlet.py |
| Exact scalar shift | §9. Bound the conditional mean current, then localize the field. The infimum of the quadratic field term plus the linear coupling is $-6C_0$. | mean_check.py |
| Dimension versus dynamics | §§5–7. Spectral projection commutes with evolution. The cell estimate is static. | extended.py tests example counts only |
| Comparison to earlier work | §§8, 11. Separate the row corollary from our grouped benchmark and the joint estimate. | global_check.py, extended.py |
| Optional sharp finite exception | Appendices B–C. Integer arithmetic and a cyclicity argument. | pairs.py, sturm_audit.py |

<details>
<summary>Why the calculation gives 6 and where the finite-size terms enter</summary>

For an interval containing $k$ copies, the Casimir bound is $6k^2+18k$. The trial state has expectation $6k^2+8k$. The ratio of the first and second interval moments is $2/s$, which gives the corrections $36/s$ and $16/s$. The line projection requires a separate argument because expectation values can change upon projection.

</details>

<details>
<summary>What changes if the constraint or boundary changes?</summary>

For one flavor, independent site singlets kill all cross terms. The ratio then tends to zero. A single end link changes the Green matrix itself. The note makes no identification of the matter subspaces with the full gauge-constrained Hilbert space.

</details>

## Sources and comparison

- [PC-12102](https://openrsi.foundation/openrsi-physics/commons/p/PC-012102/) defines the end-to-end target.
- [Yao v2](https://arxiv.org/pdf/2608.16783v2) supplies the axial Hamiltonian and resource conventions. See Appendix D for equation locations.
- [Huang #4311](https://github.com/OpenRSI-Foundation/physics-commons/issues/4311) and [revision a0ef08b](https://github.com/xiaohuang-6/pc-12102-realtime-qcd-bounds/blob/a0ef08bbf251797a415b5f4417c21c858e10762b/proof.md) §§5.2–5.3 supply the corrected link and earlier bounds. Their row corollary has coefficient $128/3$. The separate-direction comparison $32/3+32/s$ is derived here.

## Reproduction

First run the standard-library arithmetic checks from this directory.

    python -I submission/quick_check.py

This checks constants and finite sums only. For the full suite, use a fresh virtual environment and install the versions in requirements.txt.

    python -m venv ../pc12102-venv
    source ../pc12102-venv/bin/activate
    python -m pip install -r requirements.txt
    sha256sum -c SHA256SUMS.txt
    python -I verify.py

In a POSIX shell use CPython 3.12.16 for the commands above. The verification command runs offline on CPython 3.12.16 with assertions and prints the reference results recorded in check_output.txt. It may take several minutes. Rebuild the note with pdfLaTeX twice from submission/ using the supplied .tex file, TeX Live with amsmath, amssymb, geometry, booktabs, url and hyperref. Font and PDF metadata can vary by installation.

## What the checks do

- quick_check.py checks finite Green sums and the constants in Appendix A.
- mean_check.py checks the Section 9 witness and finite matrix samples numerically.
- sturm_audit.py reads the 196 witnesses from pairs.py and independently checks the root counts by integer Sturm sequences. It does not test the underlying operator construction.
- spin_check.py enumerates spins and checks the exceptional block and boundary alternatives.
- certify.py and certify_fierz.py use two constructions and a shared SymPy polynomial backend. The wrapper compares all factors with multiplicities.
- global_check.py checks inverse matrices by rational elimination, the one-flavor deficit algebra and an aligned Cartan state.
- pairs.py uses arbitrary precision integers for the cyclic tests. Each output row shows two spectator counts, the number of reachable matrix units and the four degrees at t = 0, 1/2, 2/3, 1. The stored polynomials are witnesses, verified from the currents at run time.
- extended.py checks interval moments, finite Casimir samples, simplex counts on toy boxes and the Section 8 examples. The printed ratios are illustrative floating-point evaluations.
- direct.py numerically checks the Slater projector, Gram and escape identities, direct two-copy actions, the free shift and global frame. Eigenvalue residuals and decimal output can depend on the numerical libraries. Only the integer tests certify the pair brackets.

- singlet.py uses exterior minors for off-diagonal Slater matrix elements and a separate total-Casimir polynomial for numerical two-copy singlet projection. It checks rotations with negative and vanishing overlap. The analytic argument is in Section 10.
- The 24 rounded entries in Section 8 are recalculated with 50-digit arithmetic. These sensitivity examples are separate from the operator proofs. The Gaussian example in Section 5 uses the conventional color contraction inside the transverse magnetic square.

These checks accompany the proof. No official checker is supplied. The mathematical arguments remain essential. In particular, the code does not construct the interacting spectral projector or an implementation circuit.
