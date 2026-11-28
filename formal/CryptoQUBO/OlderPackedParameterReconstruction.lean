module
public import CryptoQUBO.OlderPackedParameterRows
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Same unrestricted integer parameter / Boolean callback domain as the literal
-- source factories. All masks, invalid indices and extra callbacks are retained.
def olderPackedModeQuadraticEnergy {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (x : Assignment n) (s : Assignment m) : Int :=
  q.eval (olderSynthesisJoin x (olderSynthesisMaskFlip s (olderSynthesisChosen g x)))

def olderPackedModeKnownFunctions {n m : Nat} (f : Assignment n → Bool)
    (subs : Option (List (Assignment n → Bool))) (g : Fin m → Assignment n → Bool) : Prop :=
  match subs with
  | none => ∀ x j,f x=false → g j x=false
  | some ls => ∀ x (j : Fin ls.length),if h : j.val<m then g ⟨j.val,h⟩ x=ls.get j x else ls.get j x=false

def olderPackedModeQuadraticContract {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (q : Quadratic (n+m)) (g : Fin m → Assignment n → Bool) : Prop :=
  OlderSynthesisCoefficientBox C q ∧
  (∀ x,if coeff.isSome || f x then olderPackedModeQuadraticEnergy q g x (fun _=>false)=olderSynthesisViolation f x
    else olderSynthesisViolation f x≤olderPackedModeQuadraticEnergy q g x (fun _=>false)) ∧
  (∀ x s,olderPackedAllowedMask known s=true → if coeff=some 1 then
    olderPackedModeQuadraticEnergy q g x s=olderSynthesisViolation f x else
    olderPackedModeScale coeff*(olderSynthesisViolation f x+bit (olderPackedMaskHits strong s))≤
      olderPackedModeScale coeff*olderPackedModeQuadraticEnergy q g x s) ∧
  olderPackedModeKnownFunctions f subs g

theorem older_packed_mode_bit_injective (a b : Bool) : bit a=bit b ↔ a=b := by
  cases a <;> cases b <;> simp [bit]

theorem older_packed_mode_bit_zero (a : Bool) : bit a=0 ↔ a=false := by
  cases a <;> simp [bit]

theorem older_packed_mode_zero_flip {m : Nat} (s : Assignment m) :
    olderSynthesisMaskFlip (fun _=>false) s=s := by
  funext j
  change Bool.xor false (s j)=s j
  cases s j <;> rfl

theorem older_packed_mode_quadratic_chosen {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (x : Assignment n) :
    olderPackedModeQuadraticEnergy q g x (fun _=>false)=q.eval (olderSynthesisJoin x (olderSynthesisChosen g x)) := by
  rw [olderPackedModeQuadraticEnergy,older_packed_mode_zero_flip]

theorem older_packed_mode_energy_decode {n m : Nat} (C : Int)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (hb : olderPackedRawBounds C (olderPackedRawUnpack v))
    (hp : olderPackedRawProductRows C (olderPackedRawUnpack v)) (x : Assignment n) (s : Assignment m) :
    olderPackedModeEnergy v x s=olderPackedModeQuadraticEnergy
      (olderPackedRawQ (olderPackedRawUnpack v)) (olderPackedRawG (olderPackedRawUnpack v)) x s := by
  have hr := older_packed_raw_bounds_binary C _ hb
  rw [olderPackedModeEnergy,older_packed_raw_vector_reconstruction v hr]
  exact older_packed_semantic_row_energy C _ (older_packed_raw_bounds_q C _ hb) _ _
    ((older_packed_raw_product_rows_decode C _ hr).mp hp) x s

theorem older_packed_mode_energy_construct {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (p : OlderPackedProducts n m)
    (hq : OlderSynthesisCoefficientBox C q) (hp : olderPackedRows C q g p) (x : Assignment n) (s : Assignment m) :
    olderPackedModeEnergy (olderPackedRawPack (olderPackedRawValue q g p)) x s=
      olderPackedModeQuadraticEnergy q g x s := by
  rw [olderPackedModeEnergy,older_packed_raw_pack_list,older_packed_raw_value_list]
  exact older_packed_semantic_row_energy C q hq g p hp x s

theorem older_packed_mode_known_decode {n m : Nat} (C : Int) (f : Assignment n → Bool)
    (subs : Option (List (Assignment n → Bool))) (v : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (hb : olderPackedRawBounds C (olderPackedRawUnpack v)) :
    olderPackedModeKnownContract f subs v ↔ olderPackedModeKnownFunctions f subs (olderPackedRawG (olderPackedRawUnpack v)) := by
  have hr := older_packed_raw_bounds_binary C _ hb
  cases subs with
  | none => exact older_packed_raw_zero_choice_decode f _ hr
  | some ls =>
    unfold olderPackedModeKnownContract olderPackedModeKnownFunctions
    have h (x : Assignment n) (j : Fin ls.length) :
        olderPackedModeTableValue v x j.val=bit (ls.get j x) ↔
          if h : j.val<m then olderPackedRawG (olderPackedRawUnpack v) ⟨j.val,h⟩ x=ls.get j x else ls.get j x=false := by
      unfold olderPackedModeTableValue
      split
      · rw [← older_packed_raw_table_bit _ hr,older_packed_mode_bit_injective]
      · rw [eq_comm,older_packed_mode_bit_zero]
    simp only [h]

theorem older_packed_mode_known_construct {n m : Nat} (f : Assignment n → Bool)
    (subs : Option (List (Assignment n → Bool))) (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (p : OlderPackedProducts n m) :
    olderPackedModeKnownContract f subs (olderPackedRawPack (olderPackedRawValue q g p)) ↔
      olderPackedModeKnownFunctions f subs g := by
  cases subs with
  | none =>
    simp only [olderPackedModeKnownContract,olderPackedModeKnownFunctions,older_packed_raw_unpack_pack]
    exact older_packed_raw_zero_choice_value q f g p
  | some ls =>
    unfold olderPackedModeKnownContract olderPackedModeKnownFunctions
    have h (x : Assignment n) (j : Fin ls.length) :
        olderPackedModeTableValue (olderPackedRawPack (olderPackedRawValue q g p)) x j.val=bit (ls.get j x) ↔
          if h : j.val<m then g ⟨j.val,h⟩ x=ls.get j x else ls.get j x=false := by
      unfold olderPackedModeTableValue
      split
      · simp only [older_packed_raw_unpack_pack,olderPackedRawTable,olderPackedRawValue,older_packed_mode_bit_injective]
      · rw [eq_comm,older_packed_mode_bit_zero]
    simp only [h]

theorem older_packed_mode_program_decode {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) (hv : olderPackedModeFeasible C coeff known strong subs f v) :
    let r := olderPackedRawUnpack v
    olderPackedModeQuadraticContract C coeff known strong subs f (olderPackedRawQ r) (olderPackedRawG r) ∧
      olderPackedRows C (olderPackedRawQ r) (olderPackedRawG r) (olderPackedRawProducts r) ∧
      List.ofFn v=olderPackedSemanticValues (olderPackedRawQ r) (olderPackedRawG r) (olderPackedRawProducts r) := by
  obtain ⟨hb,hp,hbase,hmask,hknown⟩ := (older_packed_mode_program_exact C coeff known strong subs f v).mp hv
  have hr := older_packed_raw_bounds_binary C _ hb
  refine ⟨⟨older_packed_raw_bounds_q C _ hb,?_,?_,(older_packed_mode_known_decode C f subs v hb).mp hknown⟩,
    (older_packed_raw_product_rows_decode C _ hr).mp hp,older_packed_raw_vector_reconstruction v hr⟩
  · simpa only [older_packed_mode_energy_decode C v hb hp] using hbase
  · simpa only [older_packed_mode_energy_decode C v hb hp] using hmask

theorem older_packed_mode_program_construct {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (q : Quadratic (n+m)) (g : Fin m → Assignment n → Bool) (p : OlderPackedProducts n m)
    (hq : olderPackedModeQuadraticContract C coeff known strong subs f q g) (hp : olderPackedRows C q g p) :
    olderPackedModeFeasible C coeff known strong subs f (olderPackedRawPack (olderPackedRawValue q g p)) := by
  apply (older_packed_mode_program_exact C coeff known strong subs f _).mpr
  refine ⟨?_,?_,?_,?_,(older_packed_mode_known_construct f subs q g p).mpr hq.2.2.2⟩
  · rw [older_packed_raw_unpack_pack]
    exact (older_packed_raw_bounds_value C q g p).mpr ⟨hq.1,older_packed_product_rows_bounds C q hq.1 g p hp⟩
  · rw [older_packed_raw_unpack_pack]
    exact (older_packed_raw_product_rows_value C q g p).mpr hp
  · simpa only [older_packed_mode_energy_construct C q g p hq.1 hp] using hq.2.1
  · simpa only [older_packed_mode_energy_construct C q g p hq.1 hp] using hq.2.2.1

theorem older_packed_mode_quadratic_equivalence {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool) :
    (∃ v : Fin (olderPackedPhysicalWidths n m).sum → Int,olderPackedModeFeasible C coeff known strong subs f v) ↔
      ∃ q : Quadratic (n+m),∃ g : Fin m → Assignment n → Bool,olderPackedModeQuadraticContract C coeff known strong subs f q g := by
  constructor
  · rintro ⟨v,hv⟩
    exact ⟨_,_,(older_packed_mode_program_decode C coeff known strong subs f v hv).1⟩
  · rintro ⟨q,g,hq⟩
    exact ⟨_,older_packed_mode_program_construct C coeff known strong subs f q g _ hq
      (older_packed_canonical_rows C q hq.1 g)⟩


theorem older_packed_mode_base_lower {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (q : Quadratic (n+m)) (g : Fin m → Assignment n → Bool)
    (hq : olderPackedModeQuadraticContract C coeff known strong subs f q g) (x : Assignment n) :
    olderSynthesisViolation f x≤olderPackedModeQuadraticEnergy q g x (fun _=>false) := by
  have h := hq.2.1 x
  cases hc : coeff.isSome || f x <;> simp only [hc,Bool.false_eq_true,↓reduceIte] at h
  · exact h
  · exact le_of_eq h.symm

theorem older_packed_mode_chosen_zero {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (q : Quadratic (n+m)) (g : Fin m → Assignment n → Bool)
    (hq : olderPackedModeQuadraticContract C coeff known strong subs f q g) (x : Assignment n) (hf : f x=true) :
    q.eval (olderSynthesisJoin x (olderSynthesisChosen g x))=0 := by
  have h := hq.2.1 x
  simpa [hf,older_packed_mode_quadratic_chosen,olderSynthesisViolation,bit] using h

theorem older_packed_mode_positive_mask_lower {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (q : Quadratic (n+m)) (g : Fin m → Assignment n → Bool)
    (hq : olderPackedModeQuadraticContract C coeff known strong subs f q g)
    (hc : 0<olderPackedModeScale coeff) (x : Assignment n) (s : Assignment m)
    (hs : olderPackedAllowedMask known s=true) :
    olderSynthesisViolation f x≤olderPackedModeQuadraticEnergy q g x s := by
  have h := hq.2.2.1 x s hs
  by_cases hh : coeff=some 1
  · simp only [hh,↓reduceIte] at h
    exact le_of_eq h.symm
  · simp only [hh,↓reduceIte] at h
    have ht := (older_packed_mode_positive_scale _ _ _ hc).mp h
    have hb : 0≤bit (olderPackedMaskHits strong s) := by cases olderPackedMaskHits strong s <;> simp [bit]
    omega

theorem older_packed_mode_positive_all_masks {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (q : Quadratic (n+m)) (g : Fin m → Assignment n → Bool)
    (hq : olderPackedModeQuadraticContract C coeff known strong subs f q g)
    (hc : 0<olderPackedModeScale coeff) (hk : ∀ j : Fin m,(j.val : Int)∉known)
    (x : Assignment n) (s : Assignment m) :
    olderSynthesisViolation f x≤olderPackedModeQuadraticEnergy q g x s := by
  by_cases hs : s=(fun _=>false)
  · subst s
    exact older_packed_mode_base_lower C coeff known strong subs f q g hq x
  · exact older_packed_mode_positive_mask_lower C coeff known strong subs f q g hq hc x s
      ((older_packed_allowed_mask_exact known s).mpr ⟨hs,fun j _=>hk j⟩)

theorem older_packed_mode_positive_encodes {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (q : Quadratic (n+m)) (g : Fin m → Assignment n → Bool)
    (hq : olderPackedModeQuadraticContract C coeff known strong subs f q g)
    (hc : 0<olderPackedModeScale coeff) (hk : ∀ j : Fin m,(j.val : Int)∉known) :
    Encodes (fun x s=>q.eval (olderSynthesisJoin x s)) (fun x=>f x=true) := by
  apply older_synthesis_complete_rows_encode q f g
  apply (older_synthesis_complete_rows_components q f g).mpr
  refine ⟨older_packed_mode_chosen_zero C coeff known strong subs f q g hq,?_⟩
  intro x s
  obtain ⟨mask,hm⟩ := older_synthesis_mask_surjective (olderSynthesisChosen g x) s
  have h := older_packed_mode_positive_all_masks C coeff known strong subs f q g hq hc hk x mask
  simpa only [olderPackedModeQuadraticEnergy,hm] using h

theorem older_packed_mode_positive_feasible_encodes {n m : Nat} (C : Int) (coeff : Option Int) (known strong : List Int)
    (subs : Option (List (Assignment n → Bool))) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) (hv : olderPackedModeFeasible C coeff known strong subs f v)
    (hc : 0<olderPackedModeScale coeff) (hk : ∀ j : Fin m,(j.val : Int)∉known) :
    Encodes (fun x s=>(olderPackedRawQ (olderPackedRawUnpack v)).eval (olderSynthesisJoin x s)) (fun x=>f x=true) :=
  older_packed_mode_positive_encodes C coeff known strong subs f _ _
    (older_packed_mode_program_decode C coeff known strong subs f v hv).1 hc hk


noncomputable def olderPackedModeReturnCode {n m : Nat}
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) (j : Fin m) : Int :=
  ((olderSourceIndexedFrom 0 (olderSourceAssignments n)).map
    (fun p=>olderPackedRawTable (olderPackedRawUnpack v) p.2 j*(2 : Int)^p.1)).sum

theorem older_packed_mode_coefficient_prefix {n m : Nat} (C : Int)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (hb : olderPackedRawBounds C (olderPackedRawUnpack v)) :
    (List.ofFn v).take (olderSynthesisSlotCount (n+m)+1)=
      olderPackedCoefficientList (olderPackedRawQ (olderPackedRawUnpack v)) := by
  rw [older_packed_raw_vector_reconstruction v (older_packed_raw_bounds_binary C _ hb)]
  unfold olderPackedSemanticValues
  simp only [List.append_assoc]
  rw [← older_packed_coefficient_list_length (olderPackedRawQ (olderPackedRawUnpack v)),List.take_left]

theorem older_packed_mode_return_code_exact {n m : Nat} (C : Int)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (hb : olderPackedRawBounds C (olderPackedRawUnpack v)) (j : Fin m) :
    olderPackedModeReturnCode v j=(olderSourceBaseNum (olderPackedRawG (olderPackedRawUnpack v) j) : Int) := by
  have hr := older_packed_raw_bounds_binary C _ hb
  have h (b : Bool) : (natBit b : Int)=bit b := by cases b <;> rfl
  unfold olderPackedModeReturnCode olderSourceBaseNum
  simp only [Nat.cast_list_sum,List.map_map,Function.comp_def,Nat.cast_mul,Nat.cast_pow,Nat.cast_ofNat,h,
    older_packed_raw_table_bit _ hr]

theorem older_packed_mode_return_code_bit {n m : Nat} (C : Int)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (hb : olderPackedRawBounds C (olderPackedRawUnpack v)) (j : Fin m) (x : Assignment n) :
    (olderPackedModeReturnCode v j).toNat.testBit (olderSourceBigValue n x)=
      olderPackedRawG (olderPackedRawUnpack v) j x := by
  rw [older_packed_mode_return_code_exact C v hb j,Int.toNat_natCast]
  exact older_source_basenum_bit_at_big_value _ x

theorem older_packed_mode_return_code_bound {n m : Nat} (C : Int)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (hb : olderPackedRawBounds C (olderPackedRawUnpack v)) (j : Fin m) :
    0≤olderPackedModeReturnCode v j ∧ olderPackedModeReturnCode v j<(2 : Int)^(2^n) := by
  rw [older_packed_mode_return_code_exact C v hb j]
  refine ⟨Int.natCast_nonneg _,?_⟩
  exact_mod_cast older_source_basenum_bound (olderPackedRawG (olderPackedRawUnpack v) j)

end CryptoQUBO
