module
public import CryptoQUBO.CurrentCnfCommonDeleteExecution
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- countKeys is the source reverse dictionary's finite key list. Its order
-- does not affect max; order within each reverse bucket determines pop().
def cnfReverseSupport {K : Type} (countKeys : List Nat) (reverse : Nat → List K) : Prop :=
  ∀ count,count∈countKeys ↔ reverse count≠[]

def cnfCommonPick {K : Type} (countKeys : List Nat) (reverse : Nat → List K) : Option (Nat × K) :=
  countKeys.max?.bind (fun count => (reverse count).getLast?.map (fun key => (count,key)))

theorem current_cnf_common_pick_exact {K : Type} (countKeys : List Nat)
    (reverse : Nat → List K) (count : Nat) (key : K) :
    cnfCommonPick countKeys reverse=some (count,key) ↔
      countKeys.max?=some count ∧ (reverse count).getLast?=some key := by
  cases hm : countKeys.max? with
  | none => simp [cnfCommonPick,hm]
  | some n =>
    cases hk : (reverse n).getLast? with
    | none => simp [cnfCommonPick,hm,hk]; aesop
    | some k => simp [cnfCommonPick,hm,hk]; aesop

theorem current_cnf_common_pick_max_last {K : Type} (countKeys : List Nat)
    (reverse : Nat → List K) (count : Nat) (key : K)
    (h : cnfCommonPick countKeys reverse=some (count,key)) :
    count∈countKeys ∧ (∀ other∈countKeys,other≤count) ∧
      (reverse count).getLast?=some key ∧ key∈reverse count := by
  obtain ⟨hm,hl⟩ := (current_cnf_common_pick_exact countKeys reverse count key).mp h
  obtain ⟨hin,hmax⟩ := List.max?_eq_some_iff.mp hm
  exact ⟨hin,hmax,hl,List.mem_of_getLast? hl⟩

theorem current_cnf_common_pick_none {K : Type} (countKeys : List Nat)
    (reverse : Nat → List K) (hs : cnfReverseSupport countKeys reverse) :
    cnfCommonPick countKeys reverse=none ↔ countKeys=[] := by
  constructor
  · intro hn
    cases hm : countKeys.max? with
    | none => exact List.max?_eq_none_iff.mp hm
    | some count =>
      have hmem := (List.max?_eq_some_iff.mp hm).1
      have hne := (hs count).mp hmem
      cases hk : (reverse count).getLast? with
      | none => exact False.elim (hne (List.getLast?_eq_none_iff.mp hk))
      | some key => simp [cnfCommonPick,hm,hk] at hn
  · intro he; simp [cnfCommonPick,he]

theorem current_cnf_common_pick_exists {K : Type} (countKeys : List Nat)
    (reverse : Nat → List K) (hs : cnfReverseSupport countKeys reverse) (hne : countKeys≠[]) :
    ∃ count key,cnfCommonPick countKeys reverse=some (count,key) := by
  cases h : cnfCommonPick countKeys reverse with
  | none => exact False.elim (hne ((current_cnf_common_pick_none countKeys reverse hs).mp h))
  | some pair => exact ⟨pair.1,pair.2,rfl⟩

theorem current_cnf_common_pick_active {K V : Type}
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (hs : cnfReverseSupport countKeys state.2.2)
    (hi : cnfCommonDeletionInvariant state active) (count : Nat) (key : K)
    (hp : cnfCommonPick countKeys state.2.2=some (count,key)) :
    active key ∧ count=state.2.1 key ∧ 0<count ∧ state.1 key≠[] ∧
      ∀ other,active other → state.2.1 other≤count := by
  obtain ⟨_,hmax,_,hm⟩ := current_cnf_common_pick_max_last countKeys state.2.2 count key hp
  obtain ⟨hc,hv,_,_,hpos⟩ := hi
  obtain ⟨ha,he⟩ := (hv count key).mp hm
  have hpositive := hpos key ha
  refine ⟨ha,he,by omega,?_,?_⟩
  · intro hz; have hh := hc key; simp [hz] at hh; omega
  · intro other ho
    apply hmax
    apply (hs (state.2.1 other)).mpr
    intro hempty
    have hmem := (hv (state.2.1 other) other).mpr ⟨ho,rfl⟩
    simpa [hempty] using hmem

end CryptoQUBO
