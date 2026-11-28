module
public import CryptoQUBO.AesMixedRetainedSource
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 10000
noncomputable section
namespace CryptoQUBO
open scoped symmDiff

/-- Ordinary MULTIXOR/MULTIXNOR equations enter the SAME sparse system as
affine expansion. Symmetric difference cancels an aliased output/input.
Malformed output tuples are not silently discarded: they stay retained. -/
def aesMixedOrdinaryParityRow (entry : List String × CurrentWffMixedKey) :
    Option (Finset String × Bool) :=
  match entry with
  | ([output],.inl (.inr (.parity _ inputs))) => some ({output} ∆ inputs,false)
  | ([output],.inl (.inr (.negatedParity _ inputs))) => some ({output} ∆ inputs,true)
  | _ => none

/-- Only non-parity ordinary predicates remain protected retained relations.
This does not claim that the internal dependency SET listing is source order. -/
def aesMixedNonparityRelations (log : List (List String × AesMixedCompilerKey)) :
    List CurrentAffineRetainedRelation :=
  ((aesMixedOrdinaryEntries log).filter (fun entry =>
    (aesMixedOrdinaryParityRow entry).isNone)).map aesMixedOrdinaryRelation

/-- A data view of the actual affine packet fields through the existing source
row expansion. The complete log-shape premise below establishes all widths,
Boolean offsets and the actual reverse basis before this view receives credit. -/
def aesMixedAffinePacketRows (entry : List String × AesAffineCompilerKey) :
    List (Finset String × Bool) :=
  currentAffineSourceExpandedRows
    (fun i : Fin entry.1.length => entry.1[i])
    (fun i : Fin entry.2.2.2.2.length => entry.2.2.2.2[i])
    (fun i => entry.2.1.getD i.val 0)
    (fun i => decide (entry.2.2.1.getD i.val 0 ≠ 0))
    (fun i => (entry.2.2.2.1.getD i (0,none)).1)

/-- Preserve the actual mixed allocation-log order: ordinary parity rows and
all affine packet rows are interleaved before ONE sparse projection. -/
def aesMixedJointSourceRows (log : List (List String × AesMixedCompilerKey)) :
    List (Finset String × Bool) :=
  log.flatMap (fun entry => match entry.2 with
    | .inl key => (aesMixedOrdinaryParityRow (entry.1,key)).toList
    | .inr key => aesMixedAffinePacketRows (entry.1,key))

/-- No ordinary parity semantics is supplied as a premise. Both polarities,
empty input support and output/input aliases follow from the actual key. -/
theorem aes_mixed_ordinary_parity_row_truth
    (entry : List String × CurrentWffMixedKey) (row : Finset String × Bool)
    (parsed : aesMixedOrdinaryParityRow entry = some row) (value : String → Bool) :
    currentAffineRowTruth row value ↔
      entry.1.map value = currentWffMixedRecipe.2.2 value entry.2 := by
  rcases entry with ⟨outputs,key⟩
  cases outputs with
  | nil => cases parsed
  | cons output rest =>
    cases rest with
    | cons next rest => cases parsed
    | nil =>
      cases key with
      | inr table => cases parsed
      | inl old =>
        cases old with
        | inl scalar => cases parsed
        | inr logical =>
          cases logical with
          | conjunction payload inputs => cases parsed
          | disjunction payload inputs => cases parsed
          | parity payload inputs | negatedParity payload inputs =>
            simp only [aesMixedOrdinaryParityRow,Option.some.injEq] at parsed
            subst row
            dsimp only [currentAffineRowTruth]
            rw [current_xor_set_symmDiff_parity]
            have singleton : currentXorSetParity ({output} : Finset String) value = value output := by
              have := currentXorCommutative
              have := currentXorAssociative
              simp [currentXorSetParity]
            rw [singleton]
            simp only [currentWffMixedRecipe,
              currentWffScalarLogicalRecipe,currentWffLogicalKeyValue,
              List.map_cons,List.map_nil,List.cons.injEq,and_true]
            cases value output <;> cases currentXorSetParity inputs value <;> decide

/-- The packet view uses the computed masks and offsets verbatim. Its entire
row list equals accepted v6 expansion for every width and all aliases. -/
theorem aes_mixed_affine_packet_rows {m : Nat}
    (outputs : Fin 32 → String) (inputs : Fin m → String)
    (computedMasks : Fin 32 → Nat) (computedConstants : Fin 32 → Bool) :
    aesMixedAffinePacketRows (List.ofFn outputs,
      (List.ofFn computedMasks,List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)),
        aesPythonMixReverseBasisTuple,List.ofFn inputs)) =
      currentAffineSourceExpandedRows outputs inputs computedMasks computedConstants
        aesSourceMixForwardMasks := by
  have bit (b : Bool) : decide (aesPythonBoolToNat b ≠ 0) = b := by
    cases b <;> rfl
  have decode (wires names : List String) (masks constants : List Nat)
      (basis : List (Nat × Option Nat)) :
      aesMixedAffinePacketRows (wires,(masks,constants,basis,names)) =
        currentAffineSourceExpandedRows
          (fun i : Fin wires.length => wires[i]) (fun i : Fin names.length => names[i])
          (fun i => masks.getD i.val 0) (fun i => decide (constants.getD i.val 0 ≠ 0))
          (fun i => (basis.getD i (0,none)).1) := rfl
  rw [decode]
  have reindex {n n' l l' : Nat} (h : n = n') (g : l = l')
      (wires : Fin n → String) (names : Fin l → String)
      (masks : Fin n → Nat) (constants : Fin n → Bool) (selected : Nat → Nat) :
      currentAffineSourceExpandedRows wires names masks constants selected =
        currentAffineSourceExpandedRows
          (fun i => wires (Fin.cast h.symm i)) (fun i => names (Fin.cast g.symm i))
          (fun i => masks (Fin.cast h.symm i)) (fun i => constants (Fin.cast h.symm i))
          selected := by
    cases h
    cases g
    rfl
  rw [reindex (show (List.ofFn outputs).length = 32 from List.length_ofFn)
    (show (List.ofFn inputs).length = m from List.length_ofFn)]
  simp only [Fin.getElem_fin,Fin.val_cast,List.getElem_ofFn]
  unfold currentAffineSourceExpandedRows
  apply congrArg List.ofFn
  funext i
  have basis : (aesPythonMixReverseBasisTuple.getD i.val (0,none)).1 =
      aesSourceMixForwardMasks i.val := by
    rw [aes_python_mix_reverse_basis_global]
    simp only [List.getD_eq_getElem?_getD,List.getElem?_ofFn,dite_eq_left i.isLt,Option.getD_some]
  have masks : (fun j : Fin 32 => (List.ofFn computedMasks).getD j.val 0) = computedMasks := by
    funext j
    simp only [List.getD_eq_getElem?_getD,List.getElem?_ofFn,dite_eq_left j.isLt,Option.getD_some]
  have offsets : (fun j : Fin 32 => decide
      ((List.ofFn (fun l => aesPythonBoolToNat (computedConstants l))).getD j.val 0 ≠ 0)) =
      computedConstants := by
    funext j
    simp only [List.getD_eq_getElem?_getD,List.getElem?_ofFn,dite_eq_left j.isLt,Option.getD_some,bit]
  rw [masks,offsets]
  dsimp only
  rw [basis]

/-- SAME-log partition into retained non-parity predicates and the common
ordinary-parity/affine row system is equivalent to the ENTIRE mixed cache.
All affine packet DATA is explicit; no source traversal or successful cache
valuation is assumed. Scalar, logical and complete fallback entries survive. -/
theorem aes_mixed_joint_source_cache_truth {k : Nat}
    (state : CurrentWffBlockCacheState AesMixedCompilerKey)
    (inputWidth : Fin k → Nat) (outputs : Fin k → Fin 32 → String)
    (inputs : (c : Fin k) → Fin (inputWidth c) → String)
    (computedMasks : Fin k → Fin 32 → Nat)
    (computedConstants : Fin k → Fin 32 → Bool)
    (shape : aesMixedAffineGroups state.1 = List.ofFn (fun c : Fin k =>
      (List.ofFn (outputs c),(List.ofFn (computedMasks c),
        List.ofFn (fun i => aesPythonBoolToNat (computedConstants c i)),
        aesPythonMixReverseBasisTuple,List.ofFn (inputs c)))))
    (value : String → Bool) :
    (currentAffineRetainedTruth (aesMixedNonparityRelations state.1) value ∧
      currentAffineSystemTruth (aesMixedJointSourceRows state.1) value) ↔
      CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe value state := by
  have affine (wires : List String) (key : AesAffineCompilerKey)
      (member : (wires,Sum.inr key) ∈ state.1) :
      currentAffineSystemTruth (aesMixedAffinePacketRows (wires,key)) value ↔
        wires.map value = aesAffineCompilerCacheRecipe.2.2 value key := by
    have group := (aes_mixed_affine_groups_mem state.1 wires key).mpr member
    rw [shape] at group
    obtain ⟨c,equal⟩ := List.mem_ofFn.mp group
    cases equal
    rw [aes_mixed_affine_packet_rows]
    exact ((aes_affine_reverse_source_opcode_stream (outputs c) (inputs c)
      (computedMasks c) (computedConstants c)).2 value).symm.trans
      (aes_affine_reverse_source_stream_cache (outputs c) (inputs c)
        (computedMasks c) (computedConstants c) value)
  constructor
  · rintro ⟨retained,rows⟩ wires key member
    cases key with
    | inl ordinary =>
      cases parsed : aesMixedOrdinaryParityRow (wires,ordinary) with
      | none =>
        apply (aes_mixed_ordinary_relation_truth (wires,ordinary) value).mp
        apply retained
        apply List.mem_map.mpr
        refine ⟨(wires,ordinary),List.mem_filter.mpr ⟨?_,?_⟩,rfl⟩
        · exact (aes_mixed_ordinary_entries_mem state.1 wires ordinary).mpr member
        · simp [parsed]
      | some row =>
        apply (aes_mixed_ordinary_parity_row_truth (wires,ordinary) row parsed value).mp
        apply rows
        exact List.mem_flatMap.mpr ⟨(wires,Sum.inl ordinary),member,by simp [parsed]⟩
    | inr packet =>
      apply (affine wires packet member).mp
      intro row present
      exact rows row (List.mem_flatMap.mpr ⟨(wires,Sum.inr packet),member,present⟩)
  · intro satisfied
    constructor
    · intro relation present
      obtain ⟨entry,member,rfl⟩ := List.mem_map.mp present
      have ordinaryMember := (List.mem_filter.mp member).1
      apply (aes_mixed_ordinary_relation_truth entry value).mpr
      exact satisfied entry.1 (.inl entry.2)
        ((aes_mixed_ordinary_entries_mem state.1 entry.1 entry.2).mp ordinaryMember)
    · intro row present
      obtain ⟨⟨wires,key⟩,member,present⟩ := List.mem_flatMap.mp present
      cases key with
      | inl ordinary =>
        have parsed : aesMixedOrdinaryParityRow (wires,ordinary) = some row := by
          exact Option.mem_toList.mp present
        exact (aes_mixed_ordinary_parity_row_truth (wires,ordinary) row parsed value).mpr
          (satisfied wires (.inl ordinary) member)
      | inr packet =>
        exact (affine wires packet member).mpr
          (satisfied wires (.inr packet) member) row present

/-- ONE total source projector eliminates ordinary parity and affine rows
TOGETHER, preserving only non-parity/extra retained predicates. ONE valuation
reconstructs the ENTIRE original mixed cache and every outside/protected name.
The exact caller's log-shape/reference/protection derivation and QUBO energy
composition remain separate obligations, rather than supplied conclusions. -/
theorem aes_mixed_joint_cache_reverse_projection {k : Nat} {α β : Type}
    [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (state : CurrentWffBlockCacheState AesMixedCompilerKey)
    (inputWidth : Fin k → Nat) (outputs : Fin k → Fin 32 → String)
    (inputs : (c : Fin k) → Fin (inputWidth c) → String)
    (computedMasks : Fin k → Fin 32 → Nat)
    (computedConstants : Fin k → Fin 32 → Bool)
    (shape : aesMixedAffineGroups state.1 = List.ofFn (fun c : Fin k =>
      (List.ofFn (outputs c),(List.ofFn (computedMasks c),
        List.ofFn (fun i => aesPythonBoolToNat (computedConstants c i)),
        aesPythonMixReverseBasisTuple,List.ofFn (inputs c)))))
    (referenced protectedNames : List String)
    (extraRelations : List CurrentAffineRetainedRelation) :
    let relations := aesMixedNonparityRelations state.1 ++ extraRelations
    let before := aesMixedJointSourceRows state.1
    let groups := (aesMixedAffineGroups state.1).map Prod.fst
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset
      (currentAffineSparseInit before)
    ∀ value : String → Bool,
      (currentAffineRetainedTruth relations value ∧
        currentAffineProjectedTruth (currentAffineProjectedReturn order preferences result.2) value) ↔
      ∃ original, (∀ name, name ∉ hidden → original name = value name) ∧
        (∀ name, name ∈ protectedNames → original name = value name) ∧
        currentAffineRetainedTruth extraRelations original ∧
        CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe original state := by
  intro relations before groups hidden result value
  have complete := current_affine_protected_projector_complete variableScore pivotScore order
    preferences groups referenced protectedNames relations before value
  dsimp only at complete
  rw [complete]
  apply exists_congr
  intro original
  have cache := aes_mixed_joint_source_cache_truth state inputWidth outputs inputs
    computedMasks computedConstants shape original
  have retained : currentAffineRetainedTruth relations original ↔
      currentAffineRetainedTruth (aesMixedNonparityRelations state.1) original ∧
      currentAffineRetainedTruth extraRelations original := by
    exact List.forall_mem_append
  rw [retained]
  exact and_congr_right (fun _ => and_congr_right (fun _ => by tauto))

end CryptoQUBO
