import Mathlib.Tactic

namespace GoldbachEnergyGoodRevised

/-- The scalar Cauchy--Schwarz step in the fourth-power trace bound. -/
theorem energyWeighted {ι : Type*} (s : Finset ι) (r c : ι → ℝ) :
    (∑ i ∈ s, r i * c i^2)^2 ≤
      (∑ i ∈ s, r i^2) * (∑ i ∈ s, c i^4) := by
  have h := Finset.sum_mul_sq_le_sq_mul_sq s r (fun i => c i^2)
  simpa only [← pow_mul, show (2 : ℕ) * 2 = 4 by decide] using h

/-- A sole negative coefficient is compensated by the other two frequencies. -/
theorem threeFrequency {d p x y : ℝ} (hd : 0 ≤ d) (hp : 2*d ≤ p) :
    0 ≤ p*x^2 + p*y^2 - d*(x+y)^2 := by
  have hsplit : p*x^2 + p*y^2 - d*(x+y)^2 =
      (p-2*d)*(x^2+y^2) + d*(x-y)^2 := by ring
  rw [hsplit]
  exact add_nonneg (mul_nonneg (sub_nonneg.mpr hp) (add_nonneg (sq_nonneg _) (sq_nonneg _)))
    (mul_nonneg hd (sq_nonneg _))

theorem annulusInsideOldMinor {α : Type*} (major : ℝ → Set α)
    (hmono : Monotone major) {old p : ℝ} (hcut : old ≤ p/3) :
    major (3*p) \ major (p/3) ⊆ (major old)ᶜ := by
  intro a ha hold
  exact ha.2 (hmono hcut hold)

theorem separatedAnnuli {α : Type*} (major : ℝ → Set α)
    (hmono : Monotone major) {p q : ℝ} (hcut : 3*p ≤ q/3) :
    Disjoint (major (3*p) \ major (p/3)) (major (3*q) \ major (q/3)) := by
  refine Set.disjoint_left.mpr ?_
  intro a ha hb
  exact hb.2 (hmono hcut ha.1)

theorem exceptionalMaskMonotone {α : Type*} (major : ℝ → Set α)
    (hmono : Monotone major) (E : Set α) {old p : ℝ} (hcut : old ≤ p) :
    (major p)ᶜ ∩ E ⊆ (major old)ᶜ ∩ E := by
  intro a ha
  exact ⟨fun hold => ha.1 (hmono hcut hold), ha.2⟩

theorem someBandOfSum {n : ℕ} (hn : 0 < n) (cap : ℝ)
    (e : Fin n → ℝ) (h : ∑ j, e j ≤ cap) :
    ∃ j, e j ≤ cap/n := by
  by_contra! hnone
  have huniv : (Finset.univ : Finset (Fin n)).Nonempty :=
    ⟨⟨0, hn⟩, Finset.mem_univ _⟩
  have hsum := Finset.sum_lt_sum_of_nonempty huniv
    (fun j _ => hnone j)
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at hsum
  have hnR : (n : ℝ) ≠ 0 := by exact_mod_cast (Nat.ne_of_gt hn)
  have hmul : (n : ℝ) * (cap/n) = cap := by field_simp
  rw [hmul] at hsum
  exact (not_lt_of_ge h) hsum

theorem fullCircleConstant :
    (6.7814 * 1.278444 + 0.693147181/0.75 : ℚ) < 9.6 := by norm_num

theorem oldMinorConstant :
    ((6.7814-2) * 1.278444 + 0.693147181/0.75 : ℚ) < 7.1 := by norm_num

theorem fullCircleBandCost :
    ((0.115-0.11293) * (9.6/2048) : ℚ) = 0.000009703125 := by norm_num

theorem finiteReserve {e band μ : ℝ} (he : (0.00060922 : ℝ) < e)
    (hb : band ≤ (0.115-0.11293)*(9.6/2048)) (hm : μ ≤ 0.00213) :
    (0.000007376875 : ℝ) < e-band-0.278*μ := by linarith

theorem mixedFrequencyExponent {κ : ℝ} (hκ : 0.125 ≤ κ) :
    (0.25+max 0 (κ+0.375-0.5)+0.25+(κ-3*0.238275)-2*0.238275)
      = 2*κ-0.816375 := by
  rw [max_eq_right (by linarith)]
  ring

theorem mixedFrequencyMargin :
    ((-0.45 : ℚ) - (2*0.183-0.816375)) = 0.000375 := by norm_num

#print axioms energyWeighted
#print axioms threeFrequency
#print axioms annulusInsideOldMinor
#print axioms separatedAnnuli
#print axioms exceptionalMaskMonotone
#print axioms someBandOfSum
#print axioms fullCircleConstant
#print axioms oldMinorConstant
#print axioms fullCircleBandCost
#print axioms finiteReserve
#print axioms mixedFrequencyExponent
#print axioms mixedFrequencyMargin

end GoldbachEnergyGoodRevised
