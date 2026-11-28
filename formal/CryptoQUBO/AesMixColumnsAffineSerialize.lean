module
public import CryptoQUBO.AesMixColumnsAffineRows
public import Mathlib.Data.Nat.Bitwise
public import Mathlib.Data.List.GetD
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped symmDiff

theorem aes_affine_setdefault_key [DecidableEq AesAffineFrozenKey]
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (key : AesAffineFrozenKey) (term : AesAffinePythonValue) :
    key ∈ (aesAffineAtomsSetDefault atoms key term).map Prod.fst := by
  by_cases present : ∃ entry ∈ atoms, entry.1 = key
  · rw [aes_affine_atoms_setdefault_existing atoms key term present]
    exact List.mem_map.mpr present
  · rw [aes_affine_atoms_setdefault_new atoms key term (by intro entry member equal; exact present ⟨entry,member,equal⟩)]
    simp

theorem aes_affine_pending_step_covered [DecidableEq AesAffineFrozenKey]
    (term : AesAffinePythonValue) (flip : Bool) (key : Option AesAffineFrozenKey)
    (state : AesAffinePendingState) (unique : (state.2.map Prod.fst).Nodup)
    (covered : ∀ k ∈ state.1.1, k ∈ state.2.map Prod.fst) :
    ∀ k ∈ (aesAffinePendingStep term flip key state).1.1,
      k ∈ (aesAffinePendingStep term flip key state).2.map Prod.fst := by
  have framePrefix := (aes_affine_pending_step_atoms term flip key state unique).1
  have old : ∀ k ∈ state.2.map Prod.fst,
      k ∈ (aesAffinePendingStep term flip key state).2.map Prod.fst := by
    intro k member
    obtain ⟨entry,inside,rfl⟩ := List.mem_map.mp member
    exact List.mem_map.mpr ⟨entry,framePrefix.subset inside,rfl⟩
  cases key with
  | none => exact fun k member => old k (covered k member)
  | some key =>
    by_cases inside : key ∈ state.1.1
    · intro k member
      have previous : k ∈ state.1.1 := by
        have erased : k ∈ state.1.1.erase key := by
          simpa only [aesAffinePendingStep, aesAffineFrozenToggle, inside, ite_true] using member
        exact Finset.mem_of_mem_erase erased
      exact old k (covered k previous)
    · intro k member
      have alternatives : k = key ∨ k ∈ state.1.1 := by
        simpa only [aesAffinePendingStep, aesAffineFrozenToggle, inside, ite_false,
          Finset.mem_insert] using member
      rcases alternatives with equal | previous
      · subst k
        simpa only [aesAffinePendingStep, inside, ite_false] using
          aes_affine_setdefault_key state.2 key term
      · exact old k (covered k previous)

theorem aes_affine_pending_run_covered [DecidableEq AesAffineFrozenKey]
    (pending : List AesAffinePythonValue) (initial final : AesAffinePendingState)
    (unique : (initial.2.map Prod.fst).Nodup)
    (covered : ∀ key ∈ initial.1.1, key ∈ initial.2.map Prod.fst)
    (success : aesAffinePythonPendingRun pending initial = some final) :
    ∀ key ∈ final.1.1, key ∈ final.2.map Prod.fst := by
  suffices all : ∀ n pending, aesAffinePendingWork pending = n → ∀ initial final,
      (initial.2.map Prod.fst).Nodup →
      (∀ key ∈ initial.1.1, key ∈ initial.2.map Prod.fst) →
      aesAffinePythonPendingRun pending initial = some final →
      ∀ key ∈ final.1.1, key ∈ final.2.map Prod.fst by
    exact all _ pending rfl initial final unique covered success
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro pending measured initial final unique covered success
    cases pending with
    | nil =>
      rw [aesAffinePythonPendingRun] at success
      cases success
      exact covered
    | cons term rest =>
      rw [aesAffinePythonPendingRun] at success
      split at success
      · cases success
      · rename_i flip pushed key plan
        have smaller : aesAffinePendingWork (pushed ++ rest) < n := by
          rw [← measured]
          exact aes_affine_stack_work term rest pushed flip key plan
        exact ih _ smaller (pushed ++ rest) rfl _ final
          (aes_affine_pending_step_atoms term flip key initial unique).2
          (aes_affine_pending_step_covered term flip key initial unique covered) success

theorem aes_affine_inputs_covered [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (initial final : AesAffineInputsState)
    (unique : (initial.2.map Prod.fst).Nodup)
    (covered : ∀ support ∈ initial.1.1, ∀ key ∈ support, key ∈ initial.2.map Prod.fst)
    (success : aesAffinePythonInputs inputs initial = some final) :
    ∀ support ∈ final.1.1, ∀ key ∈ support, key ∈ final.2.map Prod.fst := by
  induction inputs generalizing initial with
  | nil =>
    simp only [aesAffinePythonInputs, Option.some.injEq] at success
    subst final
    exact covered
  | cons input rest ih =>
    simp only [aesAffinePythonInputs] at success
    cases run : aesAffinePythonPendingRun [input] ((∅, false), initial.2) with
    | none => simp [run] at success
    | some result =>
      simp only [run, bind, Option.bind] at success
      have frame := aes_affine_pending_run_atoms [input] ((∅, false), initial.2) result unique run
      have newCovered := aes_affine_pending_run_covered [input] ((∅, false), initial.2) result unique
        (by simp) run
      apply ih _ frame.2 _ success
      intro support member key inside
      change support ∈ initial.1.1 ++ [result.1.1] at member
      rcases List.mem_append.mp member with old | fresh
      · obtain ⟨entry,entryMember,equal⟩ := List.mem_map.mp (covered support old key inside)
        exact List.mem_map.mpr ⟨entry,frame.1.subset entryMember,equal⟩
      · have same : support = result.1.1 := by simpa using fresh
        exact newCovered key (same ▸ inside)

theorem aes_affine_support_getD_covered
    (supports : List (Finset AesAffineFrozenKey)) (keys : List AesAffineFrozenKey)
    (covered : ∀ support ∈ supports, ∀ key ∈ support, key ∈ keys) (index : Nat) :
    ∀ key ∈ supports.getD index ∅, key ∈ keys := by
  by_cases bound : index < supports.length
  · rw [List.getD_eq_getElem _ _ bound]
    exact covered _ (List.getElem_mem bound)
  · simp [List.getD_eq_getElem?_getD, List.getElem?_eq_none (by omega : supports.length ≤ index)]

theorem aes_affine_row_loop_covered [DecidableEq AesAffineFrozenKey]
    (supports : List (Finset AesAffineFrozenKey)) (constants : List Bool) (mask : Nat)
    (indices : List Nat) (initial : Finset AesAffineFrozenKey × Nat)
    (keys : List AesAffineFrozenKey)
    (covered : ∀ support ∈ supports, ∀ key ∈ support, key ∈ keys)
    (initialCovered : ∀ key ∈ initial.1, key ∈ keys) :
    ∀ key ∈ (aesAffinePythonRowLoop supports constants mask indices initial).1, key ∈ keys := by
  induction indices generalizing initial with
  | nil => exact initialCovered
  | cons index rest ih =>
    simp only [aesAffinePythonRowLoop]
    split
    · exact ih initial initialCovered
    · apply ih
      intro key member
      rcases Finset.mem_symmDiff.mp member with old | fresh
      · exact initialCovered key old.1
      · exact aes_affine_support_getD_covered supports keys covered index key fresh.1

theorem aes_affine_flattened_rows_covered [DecidableEq AesAffineFrozenKey]
    (state : AesAffineInputsState) (masks constants : List Nat)
    (covered : ∀ support ∈ state.1.1, ∀ key ∈ support, key ∈ state.2.map Prod.fst) :
    ∀ row ∈ aesAffinePythonFlattenRows state.1.1.length state.1.1 state.1.2 masks constants,
      ∀ key ∈ row.1, key ∈ state.2.map Prod.fst := by
  intro row member
  obtain ⟨sourceRow,_,rfl⟩ := List.mem_map.mp member
  exact aes_affine_row_loop_covered state.1.1 state.1.2 sourceRow.1
    (List.range state.1.1.length) (∅,sourceRow.2) (state.2.map Prod.fst) covered (by simp)

/-- Literal source sum over a support set; repeated positions cannot be
silently replaced by an image sum without the coverage proof below. -/
def aesAffinePythonPositionMask [DecidableEq AesAffineFrozenKey]
    (keys : List AesAffineFrozenKey) (support : Finset AesAffineFrozenKey) : Nat :=
  ∑ key ∈ support, 1 <<< keys.idxOf key

def aesAffinePythonPositionDecode (keys : List AesAffineFrozenKey) (mask : Nat) :
    List AesAffineFrozenKey :=
  ((List.range keys.length).filter (fun index => mask.testBit index)).map
    (fun index => keys.getD index .none)

/-- Unique dictionary keys make the source enumeration agree with idxOf. -/
theorem aes_affine_atom_enumeration [DecidableEq AesAffineFrozenKey]
    (keys : List AesAffineFrozenKey) (unique : keys.Nodup) (index : Fin keys.length) :
    keys.zipIdx[index.val]? = some (keys[index],index.val) ∧ keys.idxOf keys[index] = index.val := by
  constructor
  · simp [index.isLt]
  · exact unique.idxOf_getElem index.val index.isLt

/-- No-carry addition from the existing ordinary bitwise library. -/
theorem aes_affine_disjoint_add_or (a b : Nat) (disjoint : a &&& b = 0) :
    a + b = a ||| b := by
  induction a using Nat.binaryRec generalizing b with
  | zero => simp
  | bit low a ih =>
    cases b using Nat.bitCasesOn with
    | bit other b =>
      rw [Nat.land_bit] at disjoint
      have tails : a &&& b = 0 := by
        cases low <;> cases other <;> simp_all [Nat.bit]
      have sumEq := ih b tails
      rw [Nat.lor_bit]
      cases low <;> cases other <;> simp [Nat.bit] at disjoint ⊢ <;> omega

/-- Every bit of the literal distinct-power SUM; no external cache theorem or
truncated word replaces the full natural number. -/
theorem aes_affine_position_mask_bits [DecidableEq AesAffineFrozenKey]
    (keys : List AesAffineFrozenKey) (support : Finset AesAffineFrozenKey)
    (covered : ∀ key ∈ support, key ∈ keys) (position : Nat) :
    (aesAffinePythonPositionMask keys support).testBit position = true ↔
      position ∈ support.image keys.idxOf := by
  suffices all : ∀ s : Finset AesAffineFrozenKey, (∀ key ∈ s, key ∈ keys) →
      ∀ position, (aesAffinePythonPositionMask keys s).testBit position = true ↔
        position ∈ s.image keys.idxOf by
    exact all support covered position
  intro s
  induction s using Finset.induction_on with
  | empty => intro covered position; simp [aesAffinePythonPositionMask]
  | @insert key rest absent ih =>
    intro covered position
    have tailCovered : ∀ k ∈ rest, k ∈ keys := fun k member => covered k (Finset.mem_insert_of_mem member)
    have missing : keys.idxOf key ∉ rest.image keys.idxOf := by
      intro member
      obtain ⟨other,inside,equal⟩ := Finset.mem_image.mp member
      have same : other = key := (List.idxOf_inj (tailCovered other inside)).mp equal
      exact absent (same ▸ inside)
    have zero : (aesAffinePythonPositionMask keys rest).testBit (keys.idxOf key) = false :=
      Bool.eq_false_iff.mpr (fun bit => missing ((ih tailCovered _).mp bit))
    have disjoint : (1 <<< keys.idxOf key) &&& aesAffinePythonPositionMask keys rest = 0 := by
      apply Nat.eq_of_testBit_eq
      intro index
      by_cases same : keys.idxOf key = index
      · subst index
        simp [Nat.testBit_and, Nat.shiftLeft_eq, zero]
      · simp [Nat.testBit_and, Nat.shiftLeft_eq, same]
    have addition : aesAffinePythonPositionMask keys (insert key rest) =
        (1 <<< keys.idxOf key) ||| aesAffinePythonPositionMask keys rest := by
      rw [aesAffinePythonPositionMask, Finset.sum_insert absent]
      exact aes_affine_disjoint_add_or _ _ disjoint
    rw [addition, Nat.testBit_or]
    simp only [Nat.shiftLeft_eq, Nat.one_mul, Nat.testBit_two_pow, Bool.or_eq_true,
      decide_eq_true_eq, ih tailCovered, Finset.image_insert, Finset.mem_insert]
    exact or_congr_left eq_comm

theorem aes_affine_position_mask_bound [DecidableEq AesAffineFrozenKey]
    (keys : List AesAffineFrozenKey) (support : Finset AesAffineFrozenKey)
    (covered : ∀ key ∈ support, key ∈ keys) :
    aesAffinePythonPositionMask keys support < 2 ^ keys.length := by
  apply Nat.lt_pow_two_of_testBit
  intro index outside
  apply Bool.eq_false_iff.mpr
  intro bit
  have member := (aes_affine_position_mask_bits keys support covered index).mp bit
  obtain ⟨key,inside,rfl⟩ := Finset.mem_image.mp member
  exact (not_lt_of_ge outside) (List.idxOf_lt_length_of_mem (covered key inside))

theorem aes_affine_position_decode_mem [DecidableEq AesAffineFrozenKey]
    (keys : List AesAffineFrozenKey) (unique : keys.Nodup) (mask : Nat) (key : AesAffineFrozenKey) :
    key ∈ aesAffinePythonPositionDecode keys mask ↔ key ∈ keys ∧ mask.testBit (keys.idxOf key) = true := by
  constructor
  · intro member
    obtain ⟨index,inside,equal⟩ := List.mem_map.mp member
    obtain ⟨bound,bit⟩ := List.mem_filter.mp inside
    have bounded := List.mem_range.mp bound
    rw [List.getD_eq_getElem _ _ bounded] at equal
    subst key
    exact ⟨List.getElem_mem bounded,by simpa only [unique.idxOf_getElem index bounded] using bit⟩
  · rintro ⟨member,bit⟩
    refine List.mem_map.mpr ⟨keys.idxOf key,List.mem_filter.mpr
      ⟨List.mem_range.mpr (List.idxOf_lt_length_of_mem member),bit⟩,?_⟩
    rw [List.getD_eq_getElem _ _ (List.idxOf_lt_length_of_mem member)]
    exact List.getElem_idxOf _

theorem aes_affine_position_mask_decode [DecidableEq AesAffineFrozenKey]
    (keys : List AesAffineFrozenKey) (unique : keys.Nodup) (support : Finset AesAffineFrozenKey)
    (covered : ∀ key ∈ support, key ∈ keys) :
    (aesAffinePythonPositionDecode keys (aesAffinePythonPositionMask keys support)).toFinset = support := by
  ext key
  rw [List.mem_toFinset, aes_affine_position_decode_mem keys unique]
  have bits : (aesAffinePythonPositionMask keys support).testBit (keys.idxOf key) = true ↔
      keys.idxOf key ∈ support.image keys.idxOf := by
    exact aes_affine_position_mask_bits keys support covered (keys.idxOf key)
  rw [bits]
  constructor
  · rintro ⟨_,indexed⟩
    obtain ⟨other,inside,equal⟩ := Finset.mem_image.mp indexed
    have same : other = key := (List.idxOf_inj (covered other inside)).mp equal
    simpa only [same] using inside
  · intro member
    exact ⟨covered key member, Finset.mem_image.mpr ⟨key,member,rfl⟩⟩

/-- Both output arrays are generated from the SAME ordered row list. -/
def aesAffinePythonSerializeRows [DecidableEq AesAffineFrozenKey]
    (keys : List AesAffineFrozenKey) (rows : List (Finset AesAffineFrozenKey × Nat)) :
    List Nat × List Nat :=
  (rows.map (fun row => aesAffinePythonPositionMask keys row.1), rows.map Prod.snd)

theorem aes_affine_serialize_rows_exact [DecidableEq AesAffineFrozenKey]
    (keys : List AesAffineFrozenKey) (unique : keys.Nodup)
    (rows : List (Finset AesAffineFrozenKey × Nat))
    (covered : ∀ row ∈ rows, ∀ key ∈ row.1, key ∈ keys) :
    (aesAffinePythonSerializeRows keys rows).1.length = rows.length ∧
    (aesAffinePythonSerializeRows keys rows).2 = rows.map Prod.snd ∧
    ∀ row ∈ rows,
      aesAffinePythonPositionMask keys row.1 < 2 ^ keys.length ∧
      (aesAffinePythonPositionDecode keys (aesAffinePythonPositionMask keys row.1)).toFinset = row.1 := by
  refine ⟨by simp [aesAffinePythonSerializeRows],rfl,?_⟩
  intro row member
  exact ⟨aes_affine_position_mask_bound keys row.1 (covered row member),
    aes_affine_position_mask_decode keys unique row.1 (covered row member)⟩

def aesAffinePythonNatTuple (values : List Nat) : AesAffinePythonValue :=
  .tuple (values.map (fun value => .integer (Int.ofNat value)))

def aesAffinePythonBasisTuple (basis : List (Nat × Option Nat)) : AesAffinePythonValue :=
  .tuple (basis.map (fun row => .tuple [.integer (Int.ofNat row.1),
    match row.2 with | none => .none | some pivot => .integer (Int.ofNat pivot)]))

/-- The shared specification and input list are constructed once. Allocation
IDs are explicit observations, not an assumed fresh-allocation/heap theorem. -/
def aesAffinePythonPackedOutputs (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat) : List AesAffinePythonValue :=
  let specification := AesAffinePythonValue.tuple
    [aesAffinePythonNatTuple masks, aesAffinePythonNatTuple constants, aesAffinePythonBasisTuple basis]
  let inputs := AesAffinePythonValue.list inputsIdentity (atoms.map Prod.snd)
  (List.range masks.length).map (fun index => .list (outputIdentity index)
    [.integer 23, .integer (Int.ofNat index), specification, inputs])

theorem aes_affine_packed_output_exact (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat) (index : Nat) (bound : index < masks.length) :
    (aesAffinePythonPackedOutputs masks constants basis atoms inputsIdentity outputIdentity)[index]? =
      some (.list (outputIdentity index) [.integer 23, .integer (Int.ofNat index),
        .tuple [aesAffinePythonNatTuple masks,aesAffinePythonNatTuple constants,aesAffinePythonBasisTuple basis],
        .list inputsIdentity (atoms.map Prod.snd)]) := by
  simp [aesAffinePythonPackedOutputs, bound]

/-- Successful real input processing supplies all mask-serialization coverage
and uniqueness premises. No caller-supplied coverage/cancellation certificate. -/
theorem aes_affine_inputs_serialize_exact [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (initialAtoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (final : AesAffineInputsState) (masks constants : List Nat)
    (unique : (initialAtoms.map Prod.fst).Nodup)
    (success : aesAffinePythonInputs inputs (([],[]),initialAtoms) = some final) :
    let rows := aesAffinePythonFlattenRows final.1.1.length final.1.1 final.1.2 masks constants
    let keys := final.2.map Prod.fst
    keys.Nodup ∧ (aesAffinePythonSerializeRows keys rows).1.length = min masks.length constants.length ∧
    (aesAffinePythonSerializeRows keys rows).2 = rows.map Prod.snd ∧
    ∀ row ∈ rows, aesAffinePythonPositionMask keys row.1 < 2 ^ keys.length ∧
      (aesAffinePythonPositionDecode keys (aesAffinePythonPositionMask keys row.1)).toFinset = row.1 := by
  have frame := aes_affine_inputs_atoms inputs (([],[]),initialAtoms) final unique success
  have covered := aes_affine_inputs_covered inputs (([],[]),initialAtoms) final unique (by simp) success
  have rowCoverage := aes_affine_flattened_rows_covered final masks constants covered
  have encoded := aes_affine_serialize_rows_exact (final.2.map Prod.fst) frame.2 _ rowCoverage
  refine ⟨frame.2,?_,encoded.2.1,encoded.2.2⟩
  simpa only [aesAffinePythonFlattenRows, List.length_map, List.length_zip] using encoded.1

def aesAffinePythonBooleanInputs (inputs : List AesAffinePythonValue) : Option (List Bool) :=
  inputs.mapM (fun input => match input with | .boolean bit => some bit | _ => none)

/-- Full finite source call: both length guards and the concrete Bool branch
precede symbolic processing. Negative Python integers/exception classes and
physical allocation remain the separately stated source-codec boundaries. -/
def aesAffinePythonFullCall [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (inputsIdentity : Nat) (outputIdentity : Nat → Nat) :
    Option (List AesAffinePythonValue) :=
  if masks.length ≠ constants.length then none
  else if basis.length ≠ masks.length then none
  else match aesAffinePythonBooleanInputs inputs with
    | some bits => (aesPythonAffineBoolCall bits masks constants basis).map (List.map AesAffinePythonValue.boolean)
    | none => do
      let final ← aesAffinePythonInputs inputs (([],[]),[])
      let rows := aesAffinePythonFlattenRows inputs.length final.1.1 final.1.2 masks constants
      let encoded := aesAffinePythonSerializeRows (final.2.map Prod.fst) rows
      pure (aesAffinePythonPackedOutputs encoded.1 encoded.2 basis final.2 inputsIdentity outputIdentity)

theorem aes_affine_boolean_inputs_map (bits : List Bool) :
    aesAffinePythonBooleanInputs (bits.map AesAffinePythonValue.boolean) = some bits := by
  induction bits with
  | nil => rfl
  | cons bit rest ih =>
    simp only [aesAffinePythonBooleanInputs] at ih ⊢
    simp only [List.map_cons, List.mapM_cons]
    rw [ih]
    rfl

theorem aes_affine_full_call_bool [DecidableEq AesAffineFrozenKey]
    (bits : List Bool) (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat) :
    aesAffinePythonFullCall (bits.map AesAffinePythonValue.boolean) masks constants basis
      inputsIdentity outputIdentity =
      (aesPythonAffineBoolCall bits masks constants basis).map (List.map AesAffinePythonValue.boolean) := by
  by_cases same : masks.length = constants.length
  · by_cases width : basis.length = masks.length
    · simp [aesAffinePythonFullCall, same, width, aes_affine_boolean_inputs_map]
    · have wrong : basis.length ≠ constants.length := by omega
      simp [aesAffinePythonFullCall, aesPythonAffineBoolCall, same, wrong]
  · simp [aesAffinePythonFullCall, aesPythonAffineBoolCall, same]

theorem aes_affine_full_call_symbolic [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (final : AesAffineInputsState) (same : masks.length = constants.length)
    (width : basis.length = masks.length) (symbolic : aesAffinePythonBooleanInputs inputs = none)
    (success : aesAffinePythonInputs inputs (([],[]),[]) = some final) :
    let rows := aesAffinePythonFlattenRows final.1.1.length final.1.1 final.1.2 masks constants
    let encoded := aesAffinePythonSerializeRows (final.2.map Prod.fst) rows
    aesAffinePythonFullCall inputs masks constants basis inputsIdentity outputIdentity =
      some (aesAffinePythonPackedOutputs encoded.1 encoded.2 basis final.2 inputsIdentity outputIdentity) ∧
    (final.2.map Prod.fst).Nodup ∧
    ∀ row ∈ rows,
      aesAffinePythonPositionMask (final.2.map Prod.fst) row.1 < 2 ^ (final.2.map Prod.fst).length ∧
      (aesAffinePythonPositionDecode (final.2.map Prod.fst)
        (aesAffinePythonPositionMask (final.2.map Prod.fst) row.1)).toFinset = row.1 := by
  have lengths := aes_affine_inputs_lengths inputs (([],[]),[]) final success
  have length : final.1.1.length = inputs.length := by simpa using lengths.1
  have encoded := aes_affine_inputs_serialize_exact inputs [] final masks constants (by simp) success
  refine ⟨?_,encoded.1,encoded.2.2.2⟩
  simp only [aesAffinePythonFullCall, same, width, ne_eq, not_true_eq_false, ite_false,
    symbolic, success, bind, Option.bind, pure, length]

end CryptoQUBO
