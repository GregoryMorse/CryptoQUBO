module
public import CryptoQUBO.Basic
@[expose] public section
namespace CryptoQUBO
theorem nonnegative_sum_zero_iff (p q : Int) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    p + q = 0 ↔ p = 0 ∧ q = 0 := by omega
theorem encodes_sum {X A B : Type} {p : X → A → Int} {q : X → B → Int}
    {r s : X → Prop} (hp : Encodes p r) (hq : Encodes q s) :
    Encodes (fun x (a : A × B) => p x a.1 + q x a.2) (fun x => r x ∧ s x) := by
  refine ⟨?_, ?_⟩
  · intro x a
    change 0 ≤ p x a.1 + q x a.2
    have := hp.nonnegative x a.1
    have := hq.nonnegative x a.2
    omega
  · intro x
    constructor
    · rintro ⟨⟨a,b⟩,h⟩
      have hz := (nonnegative_sum_zero_iff _ _ (hp.nonnegative x a) (hq.nonnegative x b)).mp h
      exact ⟨(hp.zero_iff x).mp ⟨a,hz.1⟩, (hq.zero_iff x).mp ⟨b,hz.2⟩⟩
    · rintro ⟨hr,hs⟩
      obtain ⟨a,ha⟩ := (hp.zero_iff x).mpr hr
      obtain ⟨b,hb⟩ := (hq.zero_iff x).mpr hs
      exact ⟨(a,b), by simp [ha,hb]⟩
theorem encodes_shared_sum {X A : Type} {p q : X → A → Int}
    {r s : X → Prop} {w : X → A}
    (hp : Encodes p r) (hq : Encodes q s)
    (hwp : ∀ x, r x → p x (w x) = 0)
    (hwq : ∀ x, s x → q x (w x) = 0) :
    Encodes (fun x a => p x a + q x a) (fun x => r x ∧ s x) := by
  refine ⟨?_, ?_⟩
  · intro x a
    change 0 ≤ p x a + q x a
    have := hp.nonnegative x a
    have := hq.nonnegative x a
    omega
  · intro x
    constructor
    · rintro ⟨a,h⟩
      have hz := (nonnegative_sum_zero_iff _ _ (hp.nonnegative x a) (hq.nonnegative x a)).mp h
      exact ⟨(hp.zero_iff x).mp ⟨a,hz.1⟩, (hq.zero_iff x).mp ⟨a,hz.2⟩⟩
    · rintro ⟨hr,hs⟩
      exact ⟨w x, by simp [hwp x hr,hwq x hs]⟩
theorem realizesCost_sum {X A B : Type} {p : X → A → Int} {q : X → B → Int}
    {c d : X → Int} (hp : RealizesCost p c) (hq : RealizesCost q d) :
    RealizesCost (fun x (a : A × B) => p x a.1 + q x a.2) (fun x => c x + d x) := by
  refine ⟨?_, ?_⟩
  · intro x a
    change c x + d x ≤ p x a.1 + q x a.2
    have := hp.lower_bound x a.1
    have := hq.lower_bound x a.2
    omega
  · intro x
    obtain ⟨a,ha⟩ := hp.attained x
    obtain ⟨b,hb⟩ := hq.attained x
    exact ⟨(a,b), by simp [ha,hb]⟩
theorem list_sum_nonnegative (values : List Int) :
    (∀ v ∈ values, 0 ≤ v) → 0 ≤ values.sum := by
  induction values with
  | nil => simp
  | cons v vs ih =>
    intro hn
    have hv : 0 ≤ v := hn v (by simp)
    have ht : ∀ x ∈ vs, 0 ≤ x := by
      intro x hx
      exact hn x (by simp [hx])
    have hs := ih ht
    simp only [List.sum_cons]
    omega
theorem list_sum_zero_iff (values : List Int) :
    (∀ v ∈ values, 0 ≤ v) → (values.sum = 0 ↔ ∀ v ∈ values, v = 0) := by
  induction values with
  | nil => simp
  | cons v vs ih =>
    intro hn
    have hv : 0 ≤ v := hn v (by simp)
    have ht : ∀ x ∈ vs, 0 ≤ x := by
      intro x hx
      exact hn x (by simp [hx])
    have hs := list_sum_nonnegative vs ht
    simp only [List.sum_cons, List.mem_cons, forall_eq_or_imp]
    rw [nonnegative_sum_zero_iff v vs.sum hv hs, ih ht]
end CryptoQUBO
