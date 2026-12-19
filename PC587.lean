import Mathlib.Topology.Separation.Regular
import Mathlib.Topology.Order.Compact
import Mathlib.Topology.Connected.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Algebra.BigOperators.Ring.Finset

/-!
Two parts of the minimax argument. The first separates labels of a compact
sublevel by a strict positive barrier. The second proves the weighted
Laplacian estimate for a minimizing vector, using the upper grade
test. Analytic and physical inputs are proved in the accompanying text.
-/
namespace Reaction

open Set

section Topology
variable {X : Type*} [TopologicalSpace X] [NormalSpace X] [CompactSpace X]

/-- A partition separating the labels at the limiting level forces a
strict energy overshoot on every connected set joining the endpoints. -/
theorem strict_barrier (E : X → ℝ) (cont : Continuous E) (c : ℝ)
    (A B : Set X) (hA : IsClosed A) (hB : IsClosed B) (hd : Disjoint A B)
    (cover : ∀ z, E z ≤ c → z ∈ A ∪ B)
    (x y : X) (hx : x ∈ A) (hy : y ∈ B) :
    ∃ d > c, ∀ s : Set X, IsPreconnected s → x ∈ s → y ∈ s →
      ∃ z ∈ s, d ≤ E z := by
  obtain ⟨U, V, ou, ov, au, bv, dis⟩ := normal_separation hA hB hd
  have meet : ∀ s : Set X, IsPreconnected s → x ∈ s → y ∈ s →
      ∃ z ∈ s, z ∈ (U ∪ V)ᶜ := by
    intro s hs xs ys
    by_contra! hn
    have sub : s ⊆ U ∪ V := by
      intro z hz
      by_contra h
      exact hn z hz h
    obtain ⟨z, _, zu, zv⟩ := hs U V ou ov sub ⟨x, xs, au hx⟩ ⟨y, ys, bv hy⟩
    exact Set.disjoint_left.mp dis zu zv
  by_cases nonempty : (U ∪ V)ᶜ.Nonempty
  · obtain ⟨p, hp, hmin⟩ :=
      (ou.union ov).isClosed_compl.isCompact.exists_isMinOn nonempty cont.continuousOn
    have cp : c < E p := by
      by_contra! h
      exact hp ((Set.union_subset_union au bv) (cover p h))
    refine ⟨E p, cp, ?_⟩
    intro s hs xs ys
    obtain ⟨z, hz, zout⟩ := meet s hs xs ys
    exact ⟨z, hz, hmin zout⟩
  · refine ⟨c+1, by linarith, ?_⟩
    intro s hs xs ys
    obtain ⟨z, _, zout⟩ := meet s hs xs ys
    exact (nonempty ⟨z, zout⟩).elim

/-- Pull the label of x back to a clopen subset of the compactified
sublevel. If arbitrarily good connected competitors exist, y has this label. -/
theorem same_label (E : X → ℝ) (cont : Continuous E) (c : ℝ)
    (x y : {z | E z ≤ c}) (A : Set {z | E z ≤ c}) (ha : IsClopen A) (hx : x ∈ A)
    (approx : ∀ d > c, ∃ s : Set X, IsPreconnected s ∧ x.val ∈ s ∧
      y.val ∈ s ∧ ∀ z ∈ s, E z < d) : y ∈ A := by
  by_contra hy
  have closed : IsClosed {z | E z ≤ c} := isClosed_le cont continuous_const
  have h₁ := closed.isClosedEmbedding_subtypeVal.isClosedMap A ha.isClosed
  have h₂ := closed.isClosedEmbedding_subtypeVal.isClosedMap Aᶜ ha.isOpen.isClosed_compl
  have hd : Disjoint (Subtype.val '' A) (Subtype.val '' Aᶜ) := by
    apply Set.disjoint_left.mpr
    rintro _ ⟨p, hp, rfl⟩ ⟨q, hq, he⟩
    exact hq ((Subtype.ext he : q = p).symm ▸ hp)
  have hcover : ∀ z, E z ≤ c → z ∈ (Subtype.val '' A) ∪ (Subtype.val '' Aᶜ) := by
    intro z hz
    by_cases h : (⟨z, hz⟩ : {z | E z ≤ c}) ∈ A
    · exact Or.inl ⟨⟨z, hz⟩, h, rfl⟩
    · exact Or.inr ⟨⟨z, hz⟩, h, rfl⟩
  obtain ⟨d, cd, overshoot⟩ := strict_barrier E cont c _ _ h₁ h₂ hd hcover
    x.val y.val ⟨x, hx, rfl⟩ ⟨y, hy, rfl⟩
  obtain ⟨s, hs, xs, ys, low⟩ := approx d cd
  obtain ⟨z, hz, dz⟩ := overshoot s hs xs ys
  exact (not_lt.mpr dz) (low z hz)

end Topology

/-- Diagonalizing the grade operator gives weights s and squared norms w.
q is the quadratic form on the grade-weighted minimizing vector.
The Rayleigh bound for q gives the angular comparison constant. -/
theorem angular_bound {ι : Type*} [Fintype ι] (w s : ι → ℝ)
    (K u q : ℝ) (hu : 0 ≤ u) (hw : ∀ i, 0 ≤ w i) (mass : ∑ i, w i = 1)
    (hs : ∀ i, 0 ≤ s i) (cap : ∀ i, 2 * s i ≤ K)
    (rayleigh : -u * (∑ i, s i ^ 2 * w i) ≤ q) :
    2*u*(∑ i, (s i ^ 2 + s i) * w i) - 2*q ≤ K*(K+1)*u := by
  have quad : ∀ i, 2*((s i^2+s i)*w i) + 2*(s i^2*w i) ≤ K*(K+1)*w i := by
    intro i
    have hk : 0 ≤ K := le_trans (mul_nonneg (by norm_num) (hs i)) (cap i)
    have h := mul_nonneg (sub_nonneg.mpr (cap i))
      (show 0 ≤ K + 2*s i + 1 by linarith [hs i])
    nlinarith [mul_nonneg h (hw i)]
  have h := Finset.sum_le_sum (s := Finset.univ) (fun i _ => quad i)
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum,
    ← Finset.mul_sum, mass, mul_one] at h
  nlinarith [mul_le_mul_of_nonneg_left h hu]

theorem rotation_multiplier (a b : ℝ) :
    6*(a+b+1)-18-a*(a+1)-b*(b+1) =
    (a-2)*(3-a)+(b-2)*(3-b) := by ring

end Reaction

#print axioms Reaction.strict_barrier
#print axioms Reaction.same_label
#print axioms Reaction.angular_bound
#print axioms Reaction.rotation_multiplier
