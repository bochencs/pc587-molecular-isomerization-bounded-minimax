# PC-587: Bounded Minimax Paths for Molecular Isomerization

Complete mathematical proof, exact symbolic/combinatorial verification script, and Lean 4.35.0 companion formalization for **PC-587** (*Bounded minimax paths for molecular isomerization*, settling Open Problem 3 of M. Lewin for the nonrelativistic neutral Coulomb model).

## Main Result

**Yes.** For any nonrelativistic neutral Coulomb molecule with classical point nuclei of positive integer charges and quantum spin-$\frac{1}{2}$ electrons (with full fermionic antisymmetry and no restriction on electronic ground-state multiplicity, molecular flexibility, or ties between fragment charge allocations), given any two finite collision-free nuclear configurations $R^{(1)}, R^{(2)}$ (in particular any two local minima modulo rigid motions), the minimax transition-state energy
$$c = \inf_{\gamma : R^{(1)} \leadsto R^{(2)}} \max_{t \in [0, 1]} E(\gamma(t))$$
is **attained** by a continuous collision-free nuclear path $\gamma_*$ in the finite configuration space. Taking the constant sequence $\gamma_n = \gamma_*$ therefore approaches (and attains) $c$ with a uniform upper bound on the largest internuclear separation (`PROOF.md` Parts I–VII).

## Proof Architecture & Novelty Scope

Part I states the spectral and analytic inputs with numbered references and derives local path connectedness of finite sublevels. The remaining argument has four steps.

1. **Translation at varying shapes (Part II).** A strictly superharmonic upper support lets one fragment reach a fixed large contact radius inside the starting sublevel. Taking limits at this radius avoids an assumption of uniform fragment spectral gaps as the shapes vary.
2. **Fixed neutral fragments (Parts III–V).** Part III derives the expansion on the full ground space and compares it with [Anapolitanos–Olivieri–Zalczer, Proposition 2.2](https://arxiv.org/pdf/2212.11938v2#page=25). Part IV proves angular connectivity and the weighted matrix estimates. Its §6 illustrates how a grade $(2,2)$ kernel can persist at special frames. Part V §4 rules out a separate attractive region escaping to infinity there. It derives a direction-uniform frame-volume bound, specifies the comparison cylinder and iterates (T4) to obtain $O(t^7)$ against the lower bound in (T3).
3. **Charge allocations (Part VI).** Opposite-charge pairs and the scales $S=d^{3/2}$ and $S=d^2/K$ connect distant pair contacts across charge-allocation ties, including ties with the neutral allocation.
4. **Labels and attainment (Part VII).** A locally constant extension of the finite path-component labels to the compactified closed sublevel yields attainment. The final argument explains why neither endpoint minimality nor a strict initial barrier from [Anapolitanos–Lewin, Conjecture 1.2](https://arxiv.org/pdf/1809.06110v2#page=7) is required.

## Repository Contents & Verification Scope

- [`PROOF.md`](PROOF.md): Mathematical proof with external theorem statements and references (Parts I–VII).
- [`PC587.lean`](PC587.lean): Auxiliary Lean 4.35.0 / Mathlib formalization of 4 supporting theorems (`strict_barrier`, `same_label`, `angular_bound`, `rotation_multiplier`), verified with `-DwarningAsError=true` and standard axioms `[propext, Classical.choice, Quot.sound]` only. (The Lean file formalizes these topological label-separation and finite-dimensional algebraic/Rayleigh deductions; it does not provide a `Solution.lean` comparator matching a registered `Challenge.lean` interface.)
- [`verify_pc587.py`](verify_pc587.py): Pure Python standard-library exact verifier checking 84 Coulomb derivative tensors, projected operator trial expansions, 237 grade-filtration block cases, barrier and heat coefficients, frame-volume and iteration exponents, and 198,303 multi-fragment charge-allocation comparisons.
- [`check_lean.sh`](check_lean.sh), [`lakefile.toml`](lakefile.toml), [`lean-toolchain`](lean-toolchain), [`lake-manifest.json`](lake-manifest.json): Portable Lean 4.35.0 build configuration.
- [`outputs/verification_output.txt`](outputs/verification_output.txt): Recorded verification output.
- [`AI_TRAJECTORY.md`](AI_TRAJECTORY.md) & [`trace/session_trace.jsonl`](trace/session_trace.jsonl): Chronological session overview and redacted UTC event trajectory.
- [`SHA256SUMS.txt`](SHA256SUMS.txt): SHA-256 integrity manifest.

## Offline Reproduction

Use a local Mathlib build in `.lake` or set `MATHLIB_CACHE_DIR` to a project containing that build or to its cache directory. An explicit `MATHLIB_CACHE` takes precedence.

```sh
sh check_lean.sh
python3 -I -B verify_pc587.py
shasum -a 256 -c SHA256SUMS.txt
```
