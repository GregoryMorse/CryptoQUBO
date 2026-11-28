module
public import CryptoQUBO.AesInverseSourceComputedExtraction
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Literal eight-row payload of AES_SBOX_OUTPUT_BASIS. Pivots remain part
of the packet; the equation support uses the first field of each pair. -/
def aesPythonSboxOutputBasisTuple : List (Nat × Option Nat) :=
  [(3,some 0),(24,some 4),(25,none),(32,none),
    (64,none),(80,none),(144,some 4),(164,none)]

def aesSourceSboxOutputInverseMasks : Nat → Nat :=
  fun i => [6,7,248,50,48,8,16,112].getD i 0

theorem aes_source_sbox_output_basis_inverse :
    currentAffineBasisInverseCheck
      (currentAffineMaskRows 8 aesSourceSboxOutputInverseMasks)
      (currentAffineMaskRows 8 (fun i =>
        (aesPythonSboxOutputBasisTuple.getD i (0,none)).1)) = true := by
  decide

/-- The actual packet row view for ANY output/input width. No reordering,
set enumeration, literal-mask replacement or rank assumption occurs. -/
theorem aes_mixed_affine_packet_rows_any_width {n m : Nat}
    (outputs : Fin n → String) (inputs : Fin m → String)
    (masks : Fin n → Nat) (constants : Fin n → Bool)
    (basis : List (Nat × Option Nat)) :
    aesMixedAffinePacketRows (List.ofFn outputs,
      (List.ofFn masks,List.ofFn (fun i => aesPythonBoolToNat (constants i)),basis,List.ofFn inputs)) =
      currentAffineSourceExpandedRows outputs inputs masks constants
        (fun i => (basis.getD i (0,none)).1) := by
  have bit (b : Bool) : decide (aesPythonBoolToNat b ≠ 0) = b := by
    cases b <;> rfl
  have decode (wires names : List String) (ms cs : List Nat)
      (bs : List (Nat × Option Nat)) :
      aesMixedAffinePacketRows (wires,(ms,cs,bs,names)) =
        currentAffineSourceExpandedRows
          (fun i : Fin wires.length => wires[i]) (fun i : Fin names.length => names[i])
          (fun i => ms.getD i.val 0) (fun i => decide (cs.getD i.val 0 ≠ 0))
          (fun i => (bs.getD i (0,none)).1) := rfl
  rw [decode]
  have reindex {a a' b b' : Nat} (h : a = a') (g : b = b')
      (wires : Fin a → String) (names : Fin b → String)
      (ms : Fin a → Nat) (cs : Fin a → Bool) (selected : Nat → Nat) :
      currentAffineSourceExpandedRows wires names ms cs selected =
        currentAffineSourceExpandedRows
          (fun i => wires (Fin.cast h.symm i)) (fun i => names (Fin.cast g.symm i))
          (fun i => ms (Fin.cast h.symm i)) (fun i => cs (Fin.cast h.symm i)) selected := by
    cases h
    cases g
    rfl
  rw [reindex (show (List.ofFn outputs).length = n from List.length_ofFn)
    (show (List.ofFn inputs).length = m from List.length_ofFn)]
  simp only [Fin.getElem_fin,Fin.val_cast,List.getElem_ofFn]
  have maskData : (fun j : Fin n => (List.ofFn masks).getD j.val 0) = masks := by
    funext j
    simp only [List.getD_eq_getElem?_getD,List.getElem?_ofFn,dite_eq_left j.isLt,Option.getD_some]
  have constantData : (fun j : Fin n => decide
      ((List.ofFn (fun i => aesPythonBoolToNat (constants i))).getD j.val 0 ≠ 0)) = constants := by
    funext j
    simp only [List.getD_eq_getElem?_getD,List.getElem?_ofFn,dite_eq_left j.isLt,Option.getD_some,bit]
  rw [maskData,constantData]

/-- A checked left inverse is DATA about the actual basis, rather than a
supplied cache valuation or semantic provider. Width zero and aliases remain. -/
theorem aes_mixed_affine_packet_rows_basis_cache {n m : Nat}
    (outputs : Fin n → String) (inputs : Fin m → String)
    (masks : Fin n → Nat) (constants : Fin n → Bool)
    (basis : List (Nat × Option Nat)) (inverse : Fin n → List (Fin n))
    (checked : currentAffineBasisInverseCheck inverse
      (currentAffineMaskRows n (fun i => (basis.getD i (0,none)).1)) = true)
    (value : String → Bool) :
    currentAffineSystemTruth (aesMixedAffinePacketRows (List.ofFn outputs,
      (List.ofFn masks,List.ofFn (fun i => aesPythonBoolToNat (constants i)),basis,List.ofFn inputs))) value ↔
      (List.ofFn outputs).map value = aesAffineCompilerCacheRecipe.2.2 value
        (List.ofFn masks,List.ofFn (fun i => aesPythonBoolToNat (constants i)),basis,List.ofFn inputs) := by
  rw [aes_mixed_affine_packet_rows_any_width,current_affine_source_system_basis]
  exact (current_affine_basis_transform_correct _ inverse _ checked value).trans
    (aes_affine_compiler_block_source_rows outputs inputs masks constants basis value).symm

/-- Exact structural/rank evidence for ONE logged packet. This accepts mixed
widths without assuming that every tag23 object is an inverse-MixColumns block.
All actual fields and both ordered name lists must match in full. -/
def AesMixedAffineBasisData (entry : List String × AesAffineCompilerKey) : Prop :=
  ∃ n m,∃ outputs : Fin n → String,∃ inputs : Fin m → String,
    ∃ masks : Fin n → Nat,∃ constants : Fin n → Bool,
      ∃ basis : List (Nat × Option Nat),∃ inverse : Fin n → List (Fin n),
        entry = (List.ofFn outputs,(List.ofFn masks,
          List.ofFn (fun i => aesPythonBoolToNat (constants i)),basis,List.ofFn inputs)) ∧
        basis.length = n ∧ currentAffineBasisInverseCheck inverse
          (currentAffineMaskRows n (fun i => (basis.getD i (0,none)).1)) = true

theorem aes_mixed_sbox_computed_packet_basis_data {m : Nat}
    (outputs : Fin 8 → String) (inputs : Fin m → String)
    (masks : Fin 8 → Nat) (constants : Fin 8 → Bool) :
    AesMixedAffineBasisData (List.ofFn outputs,(List.ofFn masks,
      List.ofFn (fun i => aesPythonBoolToNat (constants i)),
      aesPythonSboxOutputBasisTuple,List.ofFn inputs)) := by
  exact ⟨8,m,outputs,inputs,masks,constants,aesPythonSboxOutputBasisTuple,
    currentAffineMaskRows 8 aesSourceSboxOutputInverseMasks,rfl,rfl,
    aes_source_sbox_output_basis_inverse⟩

theorem aes_mixed_affine_basis_data_cache_truth
    (entry : List String × AesAffineCompilerKey) (data : AesMixedAffineBasisData entry)
    (value : String → Bool) :
    currentAffineSystemTruth (aesMixedAffinePacketRows entry) value ↔
      entry.1.map value = aesAffineCompilerCacheRecipe.2.2 value entry.2 := by
  obtain ⟨n,m,outputs,inputs,masks,constants,basis,inverse,rfl,_,checked⟩ := data
  exact aes_mixed_affine_packet_rows_basis_cache outputs inputs masks constants basis inverse checked value

/-- Complete cache equivalence for an arbitrary interleaving of packet
widths/bases and ordinary scalar/logical/table/parity entries. Only exact
packet fields and checked basis inverses are supplied as structural evidence. -/
theorem aes_mixed_any_width_joint_source_cache_truth
    (state : CurrentWffBlockCacheState AesMixedCompilerKey)
    (data : ∀ outputs key,(outputs,key) ∈ aesMixedAffineGroups state.1 →
      AesMixedAffineBasisData (outputs,key)) (value : String → Bool) :
    (currentAffineRetainedTruth (aesMixedNonparityRelations state.1) value ∧
      currentAffineSystemTruth (aesMixedJointSourceRows state.1) value) ↔
      CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe value state := by
  have affine (wires : List String) (key : AesAffineCompilerKey)
      (member : (wires,Sum.inr key) ∈ state.1) :
      currentAffineSystemTruth (aesMixedAffinePacketRows (wires,key)) value ↔
        wires.map value = aesAffineCompilerCacheRecipe.2.2 value key := by
    exact aes_mixed_affine_basis_data_cache_truth (wires,key)
      (data wires key ((aes_mixed_affine_groups_mem state.1 wires key).mpr member)) value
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

/-- Preserve the entire actual emitted-CNF/deferred/cache relation with mixed
packet widths. The ordinary minimizer contract is retained verbatim. -/
theorem aes_mixed_any_width_emitted_cnf_cache_truth
    (minimize : Nat → List Nat → List (List (List Int)))
    (state : CurrentWffBlockCacheState AesMixedCompilerKey)
    (width : ∀ entry ∈ aesMixedOrdinaryEntries state.1,
      entry.1.length = currentWffMixedRecipe.2.1 entry.2)
    (results : ∀ entry ∈ aesMixedOrdinaryEntries state.1,
      CurrentWffMixedEntryMinimizerResult minimize entry)
    (data : ∀ outputs key,(outputs,key) ∈ aesMixedAffineGroups state.1 →
      AesMixedAffineBasisData (outputs,key)) (value : String → Bool) :
    ((currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries state.1)).all
        (fun row => currentWffNamedClauseTruth row value) = true ∧
      currentAffineSystemTruth (aesMixedJointSourceRows state.1) value) ↔
      CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe value state := by
  have joint := aes_mixed_any_width_joint_source_cache_truth state data value
  constructor
  · rintro ⟨cnf,rows⟩
    apply joint.mp
    refine ⟨?_,rows⟩
    intro relation member
    obtain ⟨entry,filtered,rfl⟩ := List.mem_map.mp member
    obtain ⟨entryMember,notParity⟩ := List.mem_filter.mp filtered
    have deferred : currentWffMixedEntryDeferred entry value = true := by
      rcases entry with ⟨wires,key⟩
      cases key with
      | inr table => rfl
      | inl old =>
        have one : wires.length = 1 := width (wires,.inl old) entryMember
        obtain ⟨out,rfl⟩ := List.length_eq_one_iff.mp one
        cases old with
        | inl scalar => rfl
        | inr logical =>
          cases logical with
          | conjunction payload inputs | disjunction payload inputs => rfl
          | parity payload inputs | negatedParity payload inputs => simp [aesMixedOrdinaryParityRow] at notParity
    apply (aes_mixed_ordinary_relation_truth entry value).mpr
    apply (current_wff_mixed_entry_named_deferred_relation minimize entry
      (width entry entryMember) (results entry entryMember) value).mp
    refine ⟨List.all_eq_true.mpr ?_,deferred⟩
    intro row present
    exact List.all_eq_true.mp cnf row (List.mem_flatMap.mpr ⟨entry,entryMember,present⟩)
  · intro cache
    have cnf := (current_wff_mixed_program_named_deferred_relation minimize
      (aesMixedOrdinaryEntries state.1) width results value).mpr (by
        intro entry member
        exact cache entry.1 (.inl entry.2)
          ((aes_mixed_ordinary_entries_mem state.1 entry.1 entry.2).mp member))
    exact ⟨List.all_eq_true.mpr cnf.1,(joint.mpr cache).2⟩

/-- ONE simultaneous witness for the actual finite source run and its whole
mixed cache, ordinary emitted CNF, and interleaved affine/parity rows. The
remaining source correspondence is explicit: terminating run, reservations,
literal minimizers and exact computed packet fields/basis inverses. -/
theorem aes_mixed_source_run_any_width_full_cnf_witness
    [DecidableEq AesMixedCompilerKey] {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire,original id = .variable wire → wire ∈ reserved)
    (n : Nat) (after : AesMixedSourceState N)
    (run : AesMixedSourceRun original n (aesMixedSourceInitial node reserved) after)
    (minimize : Nat → List Nat → List (List (List Int)))
    (minimizers : ∀ entry ∈ aesMixedOrdinaryEntries after.2.2.2.2.1.1.1,
      CurrentWffMixedEntryMinimizerResult minimize entry)
    (data : ∀ outputs key,(outputs,key) ∈ aesMixedAffineGroups after.2.2.2.2.1.1.1 →
      AesMixedAffineBasisData (outputs,key)) (assignment : String → Bool) :
    ∃ extended : String → Bool,
      (∀ wire ∈ reserved,extended wire = assignment wire) ∧
      CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe extended after.2.2.2.2.1.1 ∧
      (currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries after.2.2.2.2.1.1.1)).all
        (fun row => currentWffNamedClauseTruth row extended) = true ∧
      currentAffineSystemTruth (aesMixedJointSourceRows after.2.2.2.2.1.1.1) extended := by
  obtain ⟨_,invariant,_,extended,frame,ordinary,affine⟩ :=
    aes_mixed_source_run_extracted_groups original node reserved covered n after run assignment
  have cache : CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe extended after.2.2.2.2.1.1 :=
    (aes_mixed_affine_groups_cache_truth _ extended).mpr
      ⟨ordinary,fun outputs key member => (affine outputs key member).2.1⟩
  have width : ∀ entry ∈ aesMixedOrdinaryEntries after.2.2.2.2.1.1.1,
      entry.1.length = currentWffMixedRecipe.2.1 entry.2 := by
    intro entry member
    exact (invariant.1.1 entry.1 (.inl entry.2)
      ((aes_mixed_ordinary_entries_mem _ entry.1 entry.2).mp member)).1
  have emitted := (aes_mixed_any_width_emitted_cnf_cache_truth minimize after.2.2.2.2.1.1
    width minimizers data extended).mpr cache
  exact ⟨extended,frame,cache,emitted.1,emitted.2⟩

/-- Source consistency guards for the SAME mixed-width witness. -/
theorem aes_mixed_source_run_any_width_projected_row_guards [DecidableEq AesMixedCompilerKey] {N : Nat}
    {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (original : Fin N → CurrentWffHeapShape N)
    (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire,original id = .variable wire → wire ∈ reserved)
    (n : Nat) (after : AesMixedSourceState N)
    (run : AesMixedSourceRun original n (aesMixedSourceInitial node reserved) after)
    (minimize : Nat → List Nat → List (List (List Int)))
    (minimizers : ∀ entry ∈ aesMixedOrdinaryEntries after.2.2.2.2.1.1.1,
      CurrentWffMixedEntryMinimizerResult minimize entry)
    (data : ∀ outputs key,(outputs,key) ∈ aesMixedAffineGroups after.2.2.2.2.1.1.1 →
      AesMixedAffineBasisData (outputs,key))
    (hidden : Finset String) (assignment : String → Bool) :
    let before := aesMixedJointSourceRows after.2.2.2.2.1.1.1
    let projected := (currentAffineSparseRun variableScore pivotScore hidden (currentAffineSparseInit before)).2.map Prod.snd
    ∃ extended : String → Bool,
      (∀ wire ∈ reserved,extended wire = assignment wire) ∧
      currentAffineSystemTruth before extended ∧ currentAffineSystemTruth projected extended ∧
      (∀ rows ∈ [before,projected],∀ row ∈ rows,row.1 = ∅ → row.2 = false) ∧
      ∀ rows ∈ [before,projected],∀ left ∈ rows,∀ right ∈ rows,
        left.1 = right.1 → left.2 = right.2 := by
  intro before projected
  obtain ⟨extended,frame,_,_,truth⟩ := aes_mixed_source_run_any_width_full_cnf_witness
    original node reserved covered n after run minimize minimizers data assignment
  have trace := current_affine_sparse_run_complete variableScore pivotScore hidden
    (currentAffineSparseInit before) (current_affine_sparse_init_unique before)
  have projection := current_affine_sparse_trace_projection _ _ _ trace.2.2.2
  have final : currentAffineSystemTruth projected extended := by
    apply (current_affine_projection_trace_correct _ _ _ projection extended).mp
    refine ⟨extended,fun _ _ => rfl,?_⟩
    rwa [current_affine_sparse_init_rows]
  have all (rows : List (Finset String × Bool)) (member : rows ∈ [before,projected]) :
      currentAffineSystemTruth rows extended := by
    rcases List.mem_cons.mp member with rfl | last
    · exact truth
    · have same := List.mem_singleton.mp last
      subst rows
      exact final
  refine ⟨extended,frame,truth,final,?_,?_⟩
  · intro rows member row inside empty
    have exactRow := all rows member row inside
    change currentXorSetParity row.1 extended = row.2 at exactRow
    rw [empty] at exactRow
    exact exactRow.symm
  · intro rows member left leftMember right rightMember same
    have leftTruth := all rows member left leftMember
    have rightTruth := all rows member right rightMember
    change currentXorSetParity left.1 extended = left.2 at leftTruth
    change currentXorSetParity right.1 extended = right.2 at rightTruth
    rw [same] at leftTruth
    exact leftTruth.symm.trans rightTruth

end CryptoQUBO
