module
public import CryptoQUBO.CurrentCnfUidInitializedReturn
public import Mathlib.Data.Finset.Fold
public import Mathlib.Data.Nat.Bits
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentXorListParity (names : List String) (value : String → Bool) : Bool :=
  names.foldr (fun name parity => Bool.xor (value name) parity) false

theorem currentXorCommutative : Std.Commutative Bool.xor := ⟨Bool.xor_comm⟩

theorem currentXorAssociative : Std.Associative Bool.xor := ⟨Bool.xor_assoc⟩

def currentXorSetParity (names : Finset String) (value : String → Bool) : Bool :=
  @Finset.fold String Bool Bool.xor currentXorCommutative currentXorAssociative false value names

def currentXorToggle (names : Finset String) (name : String) : Finset String :=
  if name∈names then names.erase name else insert name names

def currentXorOddSupport (names : List String) : Finset String :=
  names.foldl currentXorToggle ∅

theorem current_xor_toggle_parity (names : Finset String) (name : String)
    (value : String → Bool) :
    currentXorSetParity (currentXorToggle names name) value=
      Bool.xor (value name) (currentXorSetParity names value) := by
  have :=  currentXorCommutative
  have :=  currentXorAssociative
  by_cases h : name∈names
  · have he : currentXorSetParity names value=
        Bool.xor (value name) (currentXorSetParity (names.erase name) value) := by
      conv_lhs => rw [← Finset.insert_erase h]
      exact Finset.fold_insert (op := Bool.xor) (Finset.notMem_erase name names)
    rw [currentXorToggle,ite_eq_left h,he]
    cases value name <;> cases currentXorSetParity (names.erase name) value <;> rfl
  · simp only [currentXorToggle,ite_eq_right h,currentXorSetParity,Finset.fold_insert h]

theorem current_xor_support_fold_parity (names : List String) (initial : Finset String)
    (value : String → Bool) :
    currentXorSetParity (names.foldl currentXorToggle initial) value=
      Bool.xor (currentXorSetParity initial value) (currentXorListParity names value) := by
  induction names generalizing initial with
  | nil => simp [currentXorListParity]
  | cons name names ih =>
    simp only [List.foldl_cons,ih,current_xor_toggle_parity,currentXorListParity,List.foldr_cons]
    cases value name <;> cases currentXorSetParity initial value <;>
      cases names.foldr (fun name parity => Bool.xor (value name) parity) false <;> rfl

theorem current_xor_odd_support_parity (names : List String) (value : String → Bool) :
    currentXorSetParity (currentXorOddSupport names) value=currentXorListParity names value := by
  rw [currentXorOddSupport,current_xor_support_fold_parity]
  simp [currentXorSetParity]

theorem current_xor_erase_one_parity (names : List String) (name : String)
    (h : name∈names) (value : String → Bool) :
    Bool.xor (value name) (currentXorListParity (names.erase name) value)=
      currentXorListParity names value := by
  induction names with
  | nil => simp at h
  | cons head tail ih =>
    by_cases he : head=name
    · subst head
      simp [currentXorListParity]
    · have ht : name∈tail := (List.mem_cons.mp h).resolve_left (Ne.symm he)
      simp only [List.erase_cons,beq_iff_eq,he,ite_false]
      change Bool.xor (value name) (Bool.xor (value head) (currentXorListParity (tail.erase name) value)) = Bool.xor (value head) (currentXorListParity tail value)
      rw [← ih ht]
      cases value name <;> cases value head <;>
        cases currentXorListParity (tail.erase name) value <;> rfl

theorem current_xor_normalized_pivot_relation (names : List String) (pivot : String)
    (h : pivot∈currentXorOddSupport names) (parity : Bool) (value : String → Bool) :
    (value pivot=Bool.xor parity
      (currentXorSetParity ((currentXorOddSupport names).erase pivot) value)) ↔
      currentXorListParity names value=parity := by
  have :=  currentXorCommutative
  have :=  currentXorAssociative
  have he : currentXorSetParity (currentXorOddSupport names) value=
      Bool.xor (value pivot)
        (currentXorSetParity ((currentXorOddSupport names).erase pivot) value) := by
    conv_lhs => rw [← Finset.insert_erase h]
    exact Finset.fold_insert (op := Bool.xor) (Finset.notMem_erase pivot _)
  rw [← current_xor_odd_support_parity,he]
  cases value pivot <;> cases parity <;>
    cases currentXorSetParity ((currentXorOddSupport names).erase pivot) value <;> decide

theorem current_xor_empty_support_relation (names : List String)
    (h : currentXorOddSupport names=∅) (parity : Bool) (value : String → Bool) :
    (currentXorListParity names value=parity) ↔ parity=false := by
  rw [← current_xor_odd_support_parity,h]
  simp [currentXorSetParity,eq_comm]

theorem current_xor_nodup_enumeration_parity (names : List String)
    (h : names.Nodup) (value : String → Bool) :
    currentXorSetParity names.toFinset value=currentXorListParity names value := by
  have := currentXorCommutative
  have := currentXorAssociative
  induction names with
  | nil => simp [currentXorSetParity,currentXorListParity]
  | cons name names ih =>
    have hn := List.nodup_cons.mp h
    have hf : name∉names.toFinset := by simpa using hn.1
    simp only [List.toFinset_cons,currentXorSetParity,Finset.fold_insert hf,
      currentXorListParity,List.foldr_cons]
    exact congrArg (Bool.xor (value name)) (ih hn.2)

theorem current_xor_enumerated_pivot_relation (names inputs : List String)
    (pivot : String) (hp : pivot∈currentXorOddSupport names)
    (hn : inputs.Nodup) (hs : inputs.toFinset=(currentXorOddSupport names).erase pivot)
    (parity : Bool) (value : String → Bool) :
    (value pivot=Bool.xor parity (currentXorListParity inputs value)) ↔
      currentXorListParity names value=parity := by
  rw [← current_xor_nodup_enumeration_parity inputs hn value,hs]
  exact current_xor_normalized_pivot_relation names pivot hp parity value

theorem current_xor_empty_support_energy (names : List String)
    (h : currentXorOddSupport names=∅) (parity : Bool) (value : String → Bool) :
    0≤(if parity then (1 : Int) else 0) ∧
      ((if parity then (1 : Int) else 0)=0 ↔ currentXorListParity names value=parity) := by
  rw [current_xor_empty_support_relation names h parity value]
  cases parity <;> decide

def currentParityMaskWeight (mask : Nat) : Nat := mask.bits.count true

theorem current_parity_mask_weight_recurrence (mask : Nat) (h : 0<mask) :
    currentParityMaskWeight mask=mask%2+currentParityMaskWeight (mask/2) := by
  have hz : mask/2=0 → Nat.bodd mask=true := by
    intro he
    have hm : mask=1 := by omega
    subst mask
    rfl
  have hb := Nat.bits_append_bit (mask/2) (Nat.bodd mask) hz
  rw [show Nat.bit (Nat.bodd mask) (mask/2)=mask from Nat.bit_bodd_div2 mask] at hb
  rw [currentParityMaskWeight,hb,Nat.mod_two_of_bodd]
  cases Nat.bodd mask <;> simp [currentParityMaskWeight,Nat.add_comm]

theorem current_parity_mask_weight_step (mask weight : Nat) (h : 0<mask) :
    mask/2<mask ∧
      weight+currentParityMaskWeight mask=
        (weight+mask%2)+currentParityMaskWeight (mask/2) := by
  constructor
  · exact Nat.div_lt_self h (by decide)
  · rw [current_parity_mask_weight_recurrence mask h,Nat.add_assoc]

end CryptoQUBO
