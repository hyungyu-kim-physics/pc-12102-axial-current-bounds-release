# PC-12102 development record

This partial reconstruction cannot establish priority. A complete timestamped AI discovery trajectory is unavailable. The dates below refer to preserved work stages in Korea, not a replay of every model action.

## 22 December 2026

The initial AI-led local computation suggested the largest eigenvalue. The analytical representation argument followed. A uniform loss relative to a spectral estimate was insufficient for the smaller Green estimate. The AI-assisted two-site calculation in Appendix A recasts a pair as two flavors, splits the projection loss at 1/16 and uses the off-diagonal weight. Later work used particle-hole conversion and a cyclic matrix calculation for a sharper finite-size result. An interval argument with an aligned Slater state gives the leading term independently.

## 23 December 2026

The comparison was updated to Huang's revised sufficient coefficient 16/3. We separated cutoff diagnostics from a spectral dimension bound and a static cell approximation. For the line projection, bounding the trace term on only one branch fails at small diagonal weight. Taking both endpoints in Section 10 resolves the sign change. Independent site singlets give a counterexample. The Gaussian trial supports the two smaller example sizes only.

The final AI-assisted review separated the operator remainder from the conditional mean-current shift and added the argument in Section 9. The numerical witness checks 64 one-body density matrices and 24 field minima. The independent Sturm implementation checks the same 196 polynomials as the integer cyclic test. The original quick check and suite were replayed with the pinned versions. Run the following from the repository root.

    python -I submission/quick_check.py
    python -I submission/mean_check.py
    python -I submission/sturm_audit.py
    python -I verify.py

See check_output.txt for the full run and Appendix D for the division of work. ChatGPT and Codex led computation and drafting. Exact model settings, total cost and the order of first proposals are incompletely recorded.
