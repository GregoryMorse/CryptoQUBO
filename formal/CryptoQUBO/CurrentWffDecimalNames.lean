module
public import CryptoQUBO.CurrentWffOpcodeRows
public import Std.Data.String.ToNat
public import Mathlib.Data.Finset.Card
public import Mathlib.Data.Nat.Find
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Exact source candidates "x"+str(i); the counter increases on BOTH hit and miss.
def currentWffDecimalName (i : Nat) : String := "x" ++ Nat.repr i

theorem current_wff_decimal_name_injective : Function.Injective currentWffDecimalName := by
  intro i j h
  exact Nat.repr_injective ((String.append_right_inj "x").mp h)

theorem current_wff_decimal_available (used : Finset String) (start : Nat) :
    ∃ offset, currentWffDecimalName (start+offset) ∉ used := by
  by_contra hn
  have hall : ∀ offset, currentWffDecimalName (start+offset) ∈ used := by
    simpa only [not_exists,not_not] using hn
  have hi : Function.Injective (fun j => currentWffDecimalName (start+j)) := by
    intro a b h
    have := current_wff_decimal_name_injective h
    omega
  have hs : (Finset.range (used.card+1)).image (fun j => currentWffDecimalName (start+j)) ⊆ used := by
    intro x hx
    obtain ⟨j,_,rfl⟩ := Finset.mem_image.mp hx
    exact hall j
  have hc := Finset.card_le_card hs
  rw [Finset.card_image_of_injective _ hi,Finset.card_range] at hc
  omega

def currentWffDecimalOffset (used : Finset String) (start : Nat) : Nat :=
  Nat.find (current_wff_decimal_available used start)

theorem current_wff_decimal_offset_contract (used : Finset String) (start : Nat) :
    currentWffDecimalName (start+currentWffDecimalOffset used start) ∉ used ∧
    ∀ j < currentWffDecimalOffset used start, currentWffDecimalName (start+j) ∈ used := by
  constructor
  · exact Nat.find_spec (current_wff_decimal_available used start)
  · intro j hj
    exact not_not.mp (Nat.find_min (current_wff_decimal_available used start) hj)

theorem current_wff_decimal_offset_hit (used : Finset String) (start : Nat)
    (hit : currentWffDecimalName start ∈ used) :
    currentWffDecimalOffset used start = currentWffDecimalOffset used (start+1)+1 := by
  have hc := current_wff_decimal_offset_contract used start
  have hn := (current_wff_decimal_offset_contract used (start+1)).1
  have hp : 0 < currentWffDecimalOffset used start := by
    by_contra hz
    have he : currentWffDecimalOffset used start = 0 := by omega
    apply hc.1
    simpa only [he,Nat.add_zero] using hit
  have ha : currentWffDecimalOffset used (start+1) ≤ currentWffDecimalOffset used start-1 := by
    apply Nat.find_min' (current_wff_decimal_available used (start+1))
    have he : start+1+(currentWffDecimalOffset used start-1) = start+currentWffDecimalOffset used start := by omega
    simpa only [he] using hc.1
  have hb : currentWffDecimalOffset used start ≤ currentWffDecimalOffset used (start+1)+1 := by
    apply Nat.find_min' (current_wff_decimal_available used start)
    simpa only [Nat.add_assoc,Nat.add_comm 1] using hn
  omega

theorem current_wff_decimal_offset_miss (used : Finset String) (start : Nat)
    (miss : currentWffDecimalName start ∉ used) : currentWffDecimalOffset used start = 0 := by
  apply Nat.eq_zero_of_le_zero
  apply Nat.find_min' (current_wff_decimal_available used start)
  simpa only [Nat.add_zero] using miss

-- Total source search, no fuel or imposed bound on collisions/counter magnitude.
def currentWffDecimalSearch (used : Finset String) (start : Nat) : String × Nat :=
  if _hit : currentWffDecimalName start ∈ used then currentWffDecimalSearch used (start+1)
  else (currentWffDecimalName start,start+1)
termination_by currentWffDecimalOffset used start
decreasing_by
  have h := current_wff_decimal_offset_hit used start _hit
  omega

theorem current_wff_decimal_search_exact (used : Finset String) (start : Nat) :
    currentWffDecimalSearch used start =
      (currentWffDecimalName (start+currentWffDecimalOffset used start),
        start+currentWffDecimalOffset used start+1) := by
  suffices h : ∀ n, ∀ i, currentWffDecimalOffset used i = n →
      currentWffDecimalSearch used i =
        (currentWffDecimalName (i+currentWffDecimalOffset used i),i+currentWffDecimalOffset used i+1)
      from h _ start rfl
  intro n
  refine Nat.strongRecOn n ?_
  intro n ih i hn
  rw [currentWffDecimalSearch]
  split
  · rename_i hit
    have hs := current_wff_decimal_offset_hit used i hit
    have hw : currentWffDecimalOffset used (i+1) < n := by omega
    rw [ih _ hw (i+1) rfl,hs]
    simp only [Nat.add_assoc,Nat.add_comm 1]
  · rename_i miss
    rw [current_wff_decimal_offset_miss used i miss]
    simp only [Nat.add_zero]

-- State is (next counter,reserved names). Varmap keys remain a separate input.
def currentWffNameAllocate (keys : Finset String) (state : Nat × Finset String) :
    String × (Nat × Finset String) :=
  let result := currentWffDecimalSearch (state.2 ∪ keys) state.1
  (result.1,(result.2,insert result.1 state.2))

theorem current_wff_name_allocate_source_equation (keys : Finset String)
    (state : Nat × Finset String) :
    currentWffNameAllocate keys state =
      if currentWffDecimalName state.1 ∈ state.2 ∨ currentWffDecimalName state.1 ∈ keys
      then currentWffNameAllocate keys (state.1+1,state.2)
      else (currentWffDecimalName state.1,(state.1+1,insert (currentWffDecimalName state.1) state.2)) := by
  unfold currentWffNameAllocate
  rw [currentWffDecimalSearch]
  simp only [Finset.mem_union]
  split <;> rfl

theorem current_wff_name_allocate_contract (keys : Finset String) (state : Nat × Finset String) :
    let result := currentWffNameAllocate keys state
    result.1 ∉ state.2 ∧ result.1 ∉ keys ∧ result.2.1 > state.1 ∧
      result.2.2 = insert result.1 state.2 ∧
      ∃ chosen, state.1 ≤ chosen ∧ result.1 = currentWffDecimalName chosen ∧
        result.2.1 = chosen+1 ∧
        ∀ j, state.1 ≤ j → j < chosen → currentWffDecimalName j ∈ state.2 ∪ keys := by
  have h := current_wff_decimal_offset_contract (state.2 ∪ keys) state.1
  simp only [currentWffNameAllocate,current_wff_decimal_search_exact]
  have hf : currentWffDecimalName (state.1+currentWffDecimalOffset (state.2 ∪ keys) state.1) ∉ state.2 ∧
      currentWffDecimalName (state.1+currentWffDecimalOffset (state.2 ∪ keys) state.1) ∉ keys := by
    simpa only [Finset.mem_union,not_or] using h.1
  refine ⟨hf.1,hf.2,by omega,by trivial,state.1+currentWffDecimalOffset (state.2 ∪ keys) state.1,
    by omega,rfl,rfl,?_⟩
  intro j hj hlt
  have he : j = state.1+(j-state.1) := by omega
  rw [he]
  exact h.2 _ (by omega)

theorem current_wff_name_allocate_key_frame (keys : Finset String) (state : Nat × Finset String)
    (covered : keys ⊆ state.2) :
    keys ⊆ (currentWffNameAllocate keys state).2.2 := by
  have h := current_wff_name_allocate_contract keys state
  rw [h.2.2.2.1]
  exact covered.trans (Finset.subset_insert _ _)

-- Source get_bin_op may allocate several marker outputs eagerly, before varmap
-- insertion. Immediate reservation, not a later dictionary write, ensures uniqueness.
def currentWffNameBlock (keys : Finset String) (state : Nat × Finset String) : Nat →
    List String × (Nat × Finset String)
  | 0 => ([],state)
  | n+1 =>
    let one := currentWffNameAllocate keys state
    let rest := currentWffNameBlock keys one.2 n
    (one.1::rest.1,rest.2)

theorem current_wff_name_block_contract (keys : Finset String) (state : Nat × Finset String)
    (n : Nat) :
    let result := currentWffNameBlock keys state n
    result.1.length = n ∧ result.1.Nodup ∧
      (∀ name ∈ result.1, name ∉ state.2 ∧ name ∉ keys) ∧
      state.2 ⊆ result.2.2 ∧ (∀ name ∈ result.1, name ∈ result.2.2) ∧
      state.1+n ≤ result.2.1 := by
  induction n generalizing state with
  | zero => simp [currentWffNameBlock]
  | succ n ih =>
    have one := current_wff_name_allocate_contract keys state
    have rest := ih (currentWffNameAllocate keys state).2
    simp only [currentWffNameBlock]
    refine ⟨by simpa only [List.length_cons] using congrArg (·+1) rest.1,?_,?_,?_,?_,?_⟩
    · rw [List.nodup_cons]
      refine ⟨?_,rest.2.1⟩
      intro hm
      have bad := (rest.2.2.1 _ hm).1
      rw [one.2.2.2.1] at bad
      exact bad (Finset.mem_insert_self _ _)
    · intro name hm
      rcases List.mem_cons.mp hm with he | ht
      · subst name
        exact ⟨one.1,one.2.1⟩
      · have hr := rest.2.2.1 name ht
        refine ⟨?_,hr.2⟩
        intro hs
        apply hr.1
        rw [one.2.2.2.1]
        exact Finset.mem_insert_of_mem hs
    · have hs : state.2 ⊆ (currentWffNameAllocate keys state).2.2 := by
        rw [one.2.2.2.1]
        exact Finset.subset_insert _ _
      exact hs.trans rest.2.2.2.1
    · intro name hm
      rcases List.mem_cons.mp hm with he | ht
      · subst name
        apply rest.2.2.2.1
        rw [one.2.2.2.1]
        exact Finset.mem_insert_self _ _
      · exact rest.2.2.2.2.1 _ ht
    · have h1 := one.2.2.1
      have h2 := rest.2.2.2.2.2
      omega

end CryptoQUBO
