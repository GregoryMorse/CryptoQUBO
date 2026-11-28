module
public import CryptoQUBO.ManuscriptErrata
@[expose] public section
namespace CryptoQUBO

theorem corrected_population_zero_iff (m : Nat) (x : Assignment m) :
    population m x=0 ↔ ∀ i, x i=false := by
  induction m with
  | zero =>
    constructor
    · intro _ i
      exact Fin.elim0 i
    · intro _
      rfl
  | succ m ih =>
    constructor
    · intro hp
      have hx : x 0=false := by
        cases h : x 0 <;> simp [population,natBit,h] at hp ⊢ <;> omega
      have ht : population m (fun i => x i.succ)=0 := by
        simp [population,hx,natBit] at hp
        exact hp
      have hh := (ih (fun i => x i.succ)).mp ht
      intro i
      exact Fin.cases hx hh i
    · intro h
      have ht := (ih (fun i => x i.succ)).mpr (fun i => h i.succ)
      simp [population,h 0,natBit,ht]

theorem corrected_population_complement (m : Nat) (x : Assignment m) :
    population m x+population m (fun i => !(x i))=m := by
  induction m with
  | zero => rfl
  | succ m ih =>
    have ht := ih (fun i => x i.succ)
    cases hx : x 0 <;> simp [population,hx,natBit] <;> omega

theorem corrected_population_one_iff_unique (m : Nat) (x : Assignment m) :
    population m x=1 ↔ ∃ i, x i=true ∧ ∀ j, x j=true → j=i := by
  induction m with
  | zero =>
    constructor
    · intro h
      simp [population] at h
    · rintro ⟨i,_,_⟩
      exact Fin.elim0 i
  | succ m ih =>
    cases hx : x 0
    · constructor
      · intro hp
        have ht : population m (fun i => x i.succ)=1 := by
          simpa [population,hx,natBit] using hp
        obtain ⟨i,hi,hu⟩ := (ih (fun i => x i.succ)).mp ht
        refine ⟨i.succ,hi,?_⟩
        intro j hj
        cases j using Fin.cases with
        | zero => simp [hx] at hj
        | succ j => exact congrArg Fin.succ (hu j hj)
      · rintro ⟨i,hi,hu⟩
        cases i using Fin.cases with
        | zero => simp [hx] at hi
        | succ i =>
          have ht : population m (fun j => x j.succ)=1 := by
            apply (ih (fun i => x i.succ)).mpr
            refine ⟨i,hi,?_⟩
            intro j hj
            have he := congrArg Fin.val (hu j.succ hj)
            simp only [Fin.val_succ] at he
            apply Fin.ext
            omega
          simp [population,hx,natBit,ht]
    · constructor
      · intro hp
        have ht : population m (fun i => x i.succ)=0 := by
          simp [population,hx,natBit] at hp
          omega
        have hz := (corrected_population_zero_iff m (fun i => x i.succ)).mp ht
        refine ⟨0,hx,?_⟩
        intro j hj
        cases j using Fin.cases with
        | zero => rfl
        | succ j => simp [hz j] at hj
      · rintro ⟨i,hi,hu⟩
        have hz : ∀ j : Fin m, x j.succ=false := by
          intro j
          cases hj : x j.succ
          · rfl
          · have he := congrArg Fin.val ((hu j.succ hj).trans (hu 0 hx).symm)
            simp only [Fin.val_succ,Fin.val_zero] at he
            omega
        have ht := (corrected_population_zero_iff m (fun j => x j.succ)).mpr hz
        simp [population,hx,natBit,ht]

theorem corrected_unique_min_term_selector (m : Nat) (k : Assignment m)
    (t g : Fin m → Int) (ht : ∀ i, 0<t i)
    (he : ∀ i, g i=bit (k i)*t i) (hc : population m k+1=m) :
    ∃ i, g i=0 ∧ ∀ j, g j=0 → j=i := by
  have hcomp := corrected_population_complement m k
  have hone : population m (fun i => !(k i))=1 := by omega
  obtain ⟨i,hi,hu⟩ := (corrected_population_one_iff_unique m (fun j => !(k j))).mp hone
  have hk : k i=false := by
    cases h : k i <;> simp [h] at hi ⊢
  refine ⟨i,?_,?_⟩
  · rw [he i]
    exact (corrected_binary_slack_zero_iff (k i) (t i) (ht i)).mpr hk
  · intro j hj
    have hjk : k j=false := by
      apply (corrected_binary_slack_zero_iff (k j) (t j) (ht j)).mp
      simpa only [he j] using hj
    exact hu j (by simp [hjk])

theorem corrected_minimality_criterion {Candidate : Nat → Type}
    (valid : ∀ n, Candidate n → Prop) (n : Nat)
    (candidate : Candidate n) (hc : valid n candidate)
    (excluded : ∀ j, j<n → ∀ q : Candidate j, ¬valid j q) :
    (∃ q : Candidate n, valid n q) ∧
    ∀ j, j<n → ¬∃ q : Candidate j, valid j q := by
  refine ⟨⟨candidate,hc⟩,?_⟩
  intro j hj h
  obtain ⟨q,hq⟩ := h
  exact excluded j hj q hq

end CryptoQUBO
