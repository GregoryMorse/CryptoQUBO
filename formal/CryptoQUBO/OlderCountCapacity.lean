module
public import CryptoQUBO.OlderCovering
@[expose] public section
namespace CryptoQUBO

def olderNonzeroAuxiliaryMaskIndices (m : Nat) : List Nat :=
  (List.range (2^m-1)).map Nat.succ

theorem older_nonzero_auxiliary_mask_count (m : Nat) :
    (olderNonzeroAuxiliaryMaskIndices m).length = 2^m-1 := by
  simp [olderNonzeroAuxiliaryMaskIndices]

theorem older_nonzero_auxiliary_mask_membership (m j : Nat) :
    j ∈ olderNonzeroAuxiliaryMaskIndices m ↔ 0<j ∧ j<2^m := by
  have hp := power_two_positive m
  constructor
  · intro h
    obtain ⟨k,hk,he⟩ := List.mem_map.mp h
    have hkr : k<2^m-1 := List.mem_range.mp hk
    omega
  · rintro ⟨hj,hp'⟩
    apply List.mem_map.mpr
    exact ⟨j-1,List.mem_range.mpr (by omega),by omega⟩

def olderCoveringCountSlots : List Int → List Int
  | [] => []
  | r::rs => r::(r+1)::olderCoveringCountSlots rs

theorem older_covering_count_slots_length (roots : List Int) :
    (olderCoveringCountSlots roots).length = 2*roots.length := by
  induction roots with
  | nil => rfl
  | cons r rs ih => simp [olderCoveringCountSlots,ih]; omega

theorem older_covering_count_slots_membership (roots : List Int) (p : Int) :
    p ∈ olderCoveringCountSlots roots ↔ ∃ r∈roots,p=r ∨ p=r+1 := by
  induction roots with
  | nil => simp [olderCoveringCountSlots]
  | cons r rs ih =>
    simp only [olderCoveringCountSlots,List.mem_cons,ih]
    constructor
    · rintro (h|h|⟨t,ht,he⟩)
      · exact ⟨r,Or.inl rfl,Or.inl h⟩
      · exact ⟨r,Or.inl rfl,Or.inr h⟩
      · exact ⟨t,Or.inr ht,he⟩
    · rintro ⟨t,(ht|ht),he⟩
      · subst t
        rcases he with h|h
        · exact Or.inl h
        · exact Or.inr (Or.inl h)
      · exact Or.inr (Or.inr ⟨t,ht,he⟩)

theorem older_covering_fixed_mask_two_roots (n m : Nat) (w : Fin m → Int)
    (p : Int) (s : Assignment m) :
    olderKSatPopulationEnergy n m w (olderAuxiliaryTerms n m w)
      ((n : Int)*((n : Int)-1)/2) p s=0 ↔
      p=(n : Int)-1-weightedSum m w s ∨
      p=(n : Int)-weightedSum m w s := by
  have he := older_population_energy_twice n m w p s
  have hr := adjacentPenalty_zero_iff p ((n : Int)-1-weightedSum m w s)
  constructor
  · intro hz
    have hpen : adjacentPenalty p ((n : Int)-1-weightedSum m w s)=0 := by omega
    rcases hr.mp hpen with h|h
    · exact Or.inl h
    · exact Or.inr (by omega)
  · intro h
    have hpen : adjacentPenalty p ((n : Int)-1-weightedSum m w s)=0 := by
      apply hr.mpr
      rcases h with h|h
      · exact Or.inl h
      · exact Or.inr (by omega)
    omega

def olderAllCoveringCountSlots (n m : Nat) (w : Fin m → Int) : List Int :=
  olderCoveringCountSlots ((enumBooleanAssignments m).map
    (fun s => (n : Int)-1-weightedSum m w s))

theorem older_all_covering_count_slots_capacity (n m : Nat) (w : Fin m → Int) :
    (olderAllCoveringCountSlots n m w).length=2^(m+1) := by
  simp only [olderAllCoveringCountSlots,older_covering_count_slots_length,
    List.length_map,enum_boolean_assignments_length,Nat.pow_succ]
  omega

theorem older_all_covering_count_slots_zero_iff (n m : Nat) (w : Fin m → Int)
    (p : Int) :
    p∈olderAllCoveringCountSlots n m w ↔
      ∃ s : Assignment m,olderKSatPopulationEnergy n m w
        (olderAuxiliaryTerms n m w) ((n : Int)*((n : Int)-1)/2) p s=0 := by
  rw [olderAllCoveringCountSlots,older_covering_count_slots_membership]
  constructor
  · rintro ⟨r,hr,hp⟩
    obtain ⟨s,_,hs⟩ := List.mem_map.mp hr
    apply Exists.intro s
    apply (older_covering_fixed_mask_two_roots n m w p s).mpr
    rcases hp with hp|hp
    · exact Or.inl (hp.trans hs.symm)
    · exact Or.inr (by omega)
  · rintro ⟨s,hs⟩
    refine ⟨(n : Int)-1-weightedSum m w s,
      List.mem_map.mpr ⟨s,enum_boolean_assignments_complete m s,rfl⟩,?_⟩
    rcases (older_covering_fixed_mask_two_roots n m w p s).mp hs with h|h
    · exact Or.inl h
    · exact Or.inr (by omega)

theorem older_covering_nonzero_pattern_capacity (m : Nat) :
    (olderCoveringCountSlots
      ((olderNonzeroAuxiliaryMaskIndices m).map (fun (j : Nat) => (j : Int)))).length=
      2*(2^m-1) := by
  simp only [older_covering_count_slots_length,List.length_map,
    older_nonzero_auxiliary_mask_count]

theorem older_covering_count_capacity_identity (m : Nat) :
    2*(2^m-1)+2=2^(m+1) := by
  have hp := power_two_positive m
  simp only [Nat.pow_succ]
  omega

end CryptoQUBO
