module
public import CryptoQUBO.AesMixedComputedCacheReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Exact constructor-computed inverse payload layout. Input names remain the
actual ordered key tuple;ordinary keys are outside this affine layout check. -/
def AesInverseCompilerKeyLayout : AesMixedCompilerKey → Prop
  | .inl _ => True
  | .inr key => ∃ masks : Fin 32 → Nat,∃ constants : Fin 32 → Bool,
      key.1 = List.ofFn masks ∧
      key.2.1 = List.ofFn (fun i => aesPythonBoolToNat (constants i)) ∧
      key.2.2.1 = aesPythonMixReverseBasisTuple

/-- Original finite heap marker correspondence,not a successful cache/provider
oracle. The actual Python-object to finite-heap realization remains explicit. -/
def AesInverseSourceHeapLayout {N : Nat} (original : Fin N → CurrentWffHeapShape N) : Prop :=
  ∀ owner index payload children,original owner = .marker 23 index payload children →
    ∃ masks : Fin 32 → Nat,∃ constants : Fin 32 → Bool,
      payload = aesAffineCompilerPayloadCode (List.ofFn masks,
        List.ofFn (fun i => aesPythonBoolToNat (constants i)),aesPythonMixReverseBasisTuple)

theorem aes_inverse_registered_cache_step_layout [DecidableEq AesMixedCompilerKey]
    (state : CurrentWffRegisteredCacheState AesMixedCompilerKey)
    (prior : ∀ outputs key,(outputs,key) ∈ state.1.1 → AesInverseCompilerKeyLayout key)
    (input : AesMixedCompilerInput)
    (layout : AesInverseCompilerKeyLayout (aesMixedCompilerEvent input).1) :
    ∀ outputs key,(outputs,key) ∈
      (currentWffRegisteredCacheStep aesMixedCompilerRecipe (aesMixedCompilerEvent input) state).2.1.1 →
      AesInverseCompilerKeyLayout key := by
  rw [(current_wff_registered_cache_step_projection aesMixedCompilerRecipe
    (aesMixedCompilerEvent input) state).2]
  cases hit : state.1.2.1 (aesMixedCompilerEvent input).1 with
  | some wires => simpa only [currentWffBlockCacheStep,hit] using prior
  | none =>
    intro outputs key member
    simp only [currentWffBlockCacheStep,hit] at member
    rcases List.mem_append.mp member with old | fresh
    · exact prior outputs key old
    · rcases Prod.mk.inj (List.mem_singleton.mp fresh) with ⟨rfl,rfl⟩
      exact layout

theorem aes_inverse_source_marker_layout
    (code payload : Nat)
    (inverse : code = 23 → ∃ masks : Fin 32 → Nat,∃ constants : Fin 32 → Bool,
      payload = aesAffineCompilerPayloadCode (List.ofFn masks,
        List.ofFn (fun i => aesPythonBoolToNat (constants i)),aesPythonMixReverseBasisTuple))
    (makeInput : List String → AesMixedCompilerInput)
    (decoded : aesMixedMarkerInput code payload = some makeInput) (inputs : List String) :
    AesInverseCompilerKeyLayout (aesMixedCompilerEvent (makeInput inputs)).1 := by
  by_cases affine : code = 23
  · subst code
    obtain ⟨masks,constants,payloadData⟩ := inverse rfl
    have exactDecode := aes_mixed_affine_marker_decode (List.ofFn masks)
      (List.ofFn (fun i => aesPythonBoolToNat (constants i))) aesPythonMixReverseBasisTuple
      (by simp) (by simpa only [List.length_ofFn] using aes_python_mix_caller_lengths.2.2.1)
    have same := Option.some.inj ((((congrArg (aesMixedMarkerInput 23) payloadData).trans
      exactDecode).symm).trans decoded)
    have canonicalFor (ms : Fin 32 → Nat) (cs : Fin 32 → Bool)
        (basis : List (Nat × Option Nat)) (basisSame : basis = aesPythonMixReverseBasisTuple) :
        AesInverseCompilerKeyLayout (.inr (List.ofFn ms,
          List.ofFn (fun i => aesPythonBoolToNat (cs i)),basis,inputs)) := by
      exact ⟨ms,cs,Eq.refl (List.ofFn ms),
        Eq.refl (List.ofFn (fun i => aesPythonBoolToNat (cs i))),basisSame⟩
    have canonical := canonicalFor masks constants aesPythonMixReverseBasisTuple
      (Eq.refl aesPythonMixReverseBasisTuple)
    exact (congrArg (fun make : List String → AesMixedCompilerInput =>
      AesInverseCompilerKeyLayout (aesMixedCompilerEvent (make inputs)).1) same).mp canonical
  · unfold aesMixedMarkerInput at decoded
    rw [ite_eq_right affine] at decoded
    obtain ⟨old,_,same⟩ := Option.map_eq_some_iff.mp decoded
    subst makeInput
    trivial

/-- All real microstep branches preserve affine payload layout,including cache
hits,ordinary gates,stack/token moves and heap clearing. Marker keys are obtained
from the SAME original heap read;no event list is supplied as a provider. -/
theorem aes_inverse_source_microstep_cache_layout [DecidableEq AesMixedCompilerKey] {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (heap : AesInverseSourceHeapLayout original)
    (state next : AesMixedSourceState N)
    (prior : ∀ outputs key,(outputs,key) ∈ state.2.2.2.2.1.1.1 → AesInverseCompilerKeyLayout key)
    (step : aesMixedSourceMicroStep original state = some next) :
    ∀ outputs key,(outputs,key) ∈ next.2.2.2.2.1.1.1 → AesInverseCompilerKeyLayout key := by
  have keep (input : AesMixedCompilerInput) (index : Nat) (wire : String)
      (after : AesMixedSourceState N)
      (run : aesMixedSourceApplyGate input index state = some (wire,after))
      (layout : AesInverseCompilerKeyLayout (aesMixedCompilerEvent input).1) :
      ∀ outputs key,(outputs,key) ∈ after.2.2.2.2.1.1.1 → AesInverseCompilerKeyLayout key := by
    obtain ⟨cache,_⟩ := aes_mixed_source_apply_gate_projection state input index wire after run
    rw [cache]
    exact aes_inverse_registered_cache_step_layout state.2.2.2.2.1 prior input layout
  cases held : state.2.1 with
  | none =>
    cases tasks : state.1 with
    | nil => simp [aesMixedSourceMicroStep,held,tasks] at step
    | cons task rest =>
      simp only [aesMixedSourceMicroStep,held,tasks] at step
      have same := Option.some.inj step
      subst next
      exact prior
  | some token =>
    cases token with
    | constant value =>
      cases gate : aesMixedSourceApplyGate (.inl (.inl (.inl (.constant value)))) 0 state with
      | none => simp [aesMixedSourceMicroStep,held,gate] at step
      | some pair =>
        rcases pair with ⟨wire,after⟩
        simp only [aesMixedSourceMicroStep,held,gate,bind,Option.bind_some,pure] at step
        have same := Option.some.inj step
        subst next
        exact keep _ 0 wire after gate trivial
    | «variable» input =>
      simp only [aesMixedSourceMicroStep,held] at step
      split at step
      · rename_i owner rest stack
        cases gate : aesMixedSourceApplyGate (.inl (.inl (.inl (.negative input)))) 0 state with
        | none => simp [gate] at step
        | some pair =>
          rcases pair with ⟨wire,after⟩
          simp only [gate,bind,Option.bind_some,pure] at step
          have same := Option.some.inj step
          subst next
          exact keep _ 0 wire after gate trivial
      · have same := Option.some.inj step
        subst next
        exact prior
    | rightParen owner =>
      simp only [aesMixedSourceMicroStep,held] at step
      split at step
      · rename_i right code left rest stack
        cases gate : aesMixedSourceApplyGate (.inl (.inl (.inl (.binary code left right)))) 0 state with
        | none => simp [gate] at step
        | some pair =>
          rcases pair with ⟨wire,after⟩
          simp only [gate,bind,Option.bind_some,pure] at step
          have same := Option.some.inj step
          subst next
          exact keep _ 0 wire after gate trivial
      · simp at step
    | marker owner =>
      cases read : currentWffReadHeap original state.2.2.2.1 owner <;>
        try (solve | simp [aesMixedSourceMicroStep,held,read] at step)
      rename_i code index payload children
      have inverse : code = 23 → ∃ masks : Fin 32 → Nat,∃ constants : Fin 32 → Bool,
          payload = aesAffineCompilerPayloadCode (List.ofFn masks,
            List.ofFn (fun i => aesPythonBoolToNat (constants i)),aesPythonMixReverseBasisTuple) := by
        intro affine
        subst code
        cases cleared : state.2.2.2.1 owner with
        | none => exact heap owner index payload children (by simpa only [currentWffReadHeap,cleared] using read)
        | some wire => simp [currentWffReadHeap,cleared] at read
      cases decoded : aesMixedMarkerInput code payload with
      | none => simp [aesMixedSourceMicroStep,held,read,decoded] at step
      | some makeInput =>
        cases pop : currentWffStackPop children.length state.2.2.1 with
        | none => simp [aesMixedSourceMicroStep,held,read,decoded,pop] at step
        | some pair =>
          rcases pair with ⟨inputs,remaining⟩
          simp only [aesMixedSourceMicroStep,held,read,decoded,pop,bind,Option.bind_some] at step
          split at step
          · rename_i _ rest
            cases gate : aesMixedSourceApplyGate (makeInput inputs) index state with
            | none => simp [gate] at step
            | some pair =>
              rcases pair with ⟨wire,after⟩
              simp only [gate,Option.bind_some,pure] at step
              have same := Option.some.inj step
              subst next
              exact keep _ index wire after gate
                (aes_inverse_source_marker_layout code payload inverse makeInput decoded inputs)
          · simp at step
    | negative owner | leftParen | binary code =>
      simp only [aesMixedSourceMicroStep,held] at step
      have same := Option.some.inj step
      subst next
      exact prior

theorem aes_inverse_source_run_cache_layout [DecidableEq AesMixedCompilerKey] {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (heap : AesInverseSourceHeapLayout original)
    (n : Nat) (before after : AesMixedSourceState N)
    (run : AesMixedSourceRun original n before after)
    (prior : ∀ outputs key,(outputs,key) ∈ before.2.2.2.2.1.1.1 → AesInverseCompilerKeyLayout key) :
    ∀ outputs key,(outputs,key) ∈ after.2.2.2.2.1.1.1 → AesInverseCompilerKeyLayout key := by
  induction run with
  | zero => exact prior
  | step n before middle after one tail ih =>
    exact ih (aes_inverse_source_microstep_cache_layout original heap before middle prior one)

/-- Extract ALL groups in their actual cache order. The names come from the
actual output tuple and ordered input tuple,including repeated or aliased names.
No set listing,group permutation,or extraction equality is assumed. -/
theorem aes_inverse_source_log_computed_groups
    (state : CurrentWffRegisteredCacheState AesMixedCompilerKey)
    (invariant : CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps state)
    (layout : ∀ outputs key,(outputs,key) ∈ state.1.1 → AesInverseCompilerKeyLayout key) :
    ∃ groups : List AesComputedInverseGroup,
      aesMixedAffineGroups state.1.1 = groups.map (fun group =>
        (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group)) ∧
      groups.length = (aesMixedAffineGroups state.1.1).length := by
  have represent (entry : List String × AesAffineCompilerKey)
      (member : entry ∈ aesMixedAffineGroups state.1.1) :
      ∃ group : AesComputedInverseGroup,
        (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group) = entry := by
    have logged := (aes_mixed_affine_groups_mem state.1.1 entry.1 entry.2).mp member
    obtain ⟨masks,constants,maskData,constantData,basisData⟩ := layout entry.1 (.inr entry.2) logged
    have count : entry.1.length = 32 := by
      have width := (invariant.1.1 entry.1 (.inr entry.2) logged).1
      change entry.1.length = entry.2.1.length at width
      simpa only [maskData,List.length_ofFn] using width
    let outputs : Fin 32 → String := fun i => entry.1.getD i.val ""
    let inputs : Fin entry.2.2.2.2.length → String := entry.2.2.2.2.get
    have outputData : List.ofFn outputs = entry.1 := by
      apply List.ext_getElem
      · simpa only [List.length_ofFn] using count.symm
      · intro i leftBound rightBound
        simp only [List.getElem_ofFn,outputs,List.getD_eq_getElem _ _ rightBound]
    refine ⟨(outputs,⟨entry.2.2.2.2.length,inputs,masks,constants⟩),?_⟩
    apply Prod.ext
    · exact outputData
    · change (List.ofFn masks,List.ofFn (fun i => aesPythonBoolToNat (constants i)),
          aesPythonMixReverseBasisTuple,List.ofFn inputs) = entry.2
      rw [←maskData,←constantData,←basisData,List.ofFn_get]
      rfl
  have collect (entries : List (List String × AesAffineCompilerKey))
      (all : ∀ entry ∈ entries,∃ group : AesComputedInverseGroup,
        (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group) = entry) :
      ∃ groups : List AesComputedInverseGroup,
        groups.map (fun group => (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group)) = entries := by
    induction entries with
    | nil => exact ⟨[],rfl⟩
    | cons entry entries ih =>
      obtain ⟨group,same⟩ := all entry (by simp)
      obtain ⟨groups,tail⟩ := ih (fun entry member => all entry (List.mem_cons_of_mem _ member))
      exact ⟨group::groups,by simp only [List.map_cons,same,tail]⟩
  obtain ⟨groups,same⟩ := collect (aesMixedAffineGroups state.1.1) represent
  exact ⟨groups,same.symm,by simpa only [List.length_map] using congrArg List.length same⟩

/-- Source microsteps from the genuine empty cache DERIVE registration,history,
and complete structural group extraction. Only the original heap layout and
actual source run remain as source-correspondence premises. -/
theorem aes_inverse_source_run_computed_groups [DecidableEq AesMixedCompilerKey] {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (heap : AesInverseSourceHeapLayout original)
    (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire,original id = .variable wire → wire ∈ reserved)
    (n : Nat) (after : AesMixedSourceState N)
    (run : AesMixedSourceRun original n (aesMixedSourceInitial node reserved) after) :
    AesMixedSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant aesMixedCompilerRecipe aesMixedCompilerDeps after.2.2.2.2.1 ∧
      AesMixedSourceProgramHistory reserved after ∧
      ∃ groups : List AesComputedInverseGroup,
        aesMixedAffineGroups after.2.2.2.2.1.1.1 = groups.map (fun group =>
          (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group)) ∧
        groups.length = (aesMixedAffineGroups after.2.2.2.2.1.1.1).length := by
  obtain ⟨available,invariant,_⟩ := aes_mixed_source_initial_run_available
    original node reserved covered n after run
  have layout := aes_inverse_source_run_cache_layout original heap n _ after run (by
    intro outputs key member
    simp [aesMixedSourceInitial,currentWffRegisteredCacheInitial,currentWffBlockCacheInitial] at member)
  exact ⟨available,invariant,aes_mixed_source_initial_run_program original node reserved covered n after run,
    aes_inverse_source_log_computed_groups after.2.2.2.2.1 invariant layout⟩

/-- Simultaneous ordinary CNF and exact ordered parity/affine row witness from
an actual source run. Complete extraction and cache truth are conclusions. -/
theorem aes_inverse_source_run_full_cnf_witness [DecidableEq AesMixedCompilerKey] {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (heap : AesInverseSourceHeapLayout original)
    (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire,original id = .variable wire → wire ∈ reserved)
    (n : Nat) (after : AesMixedSourceState N)
    (run : AesMixedSourceRun original n (aesMixedSourceInitial node reserved) after)
    (minimize : Nat → List Nat → List (List (List Int)))
    (minimizers : ∀ entry ∈ aesMixedOrdinaryEntries after.2.2.2.2.1.1.1,
      CurrentWffMixedEntryMinimizerResult minimize entry)
    (assignment : String → Bool) :
    ∃ groups : List AesComputedInverseGroup,
      aesMixedAffineGroups after.2.2.2.2.1.1.1 = groups.map (fun group =>
        (aesComputedInverseGroupOutputs group,aesComputedInverseGroupKey group)) ∧
      ∃ extended : String → Bool,
        (∀ wire ∈ reserved,extended wire = assignment wire) ∧
        CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe extended after.2.2.2.2.1.1 ∧
        (currentWffMixedProgramNamedRows minimize (aesMixedOrdinaryEntries after.2.2.2.2.1.1.1)).all
          (fun row => currentWffNamedClauseTruth row extended) = true ∧
        currentAffineSystemTruth (aesMixedJointSourceRows after.2.2.2.2.1.1.1) extended := by
  obtain ⟨_,invariant,_,groups,extracted,_⟩ :=
    aes_inverse_source_run_computed_groups original heap node reserved covered n after run
  obtain ⟨_,_,_,extended,frame,ordinary,affine⟩ :=
    aes_mixed_source_run_extracted_groups original node reserved covered n after run assignment
  have cache : CurrentWffBlockCacheSatisfied aesMixedCompilerRecipe extended after.2.2.2.2.1.1 :=
    (aes_mixed_affine_groups_cache_truth _ extended).mpr
      ⟨ordinary,fun outputs key member => (affine outputs key member).2.1⟩
  have width : ∀ entry ∈ aesMixedOrdinaryEntries after.2.2.2.2.1.1.1,
      entry.1.length = currentWffMixedRecipe.2.1 entry.2 := by
    intro entry member
    exact (invariant.1.1 entry.1 (.inl entry.2)
      ((aes_mixed_ordinary_entries_mem _ entry.1 entry.2).mp member)).1
  have emitted := (aes_mixed_computed_ordered_emitted_cache_truth minimize after.2.2.2.2.1.1
    width minimizers groups extracted extended).mpr cache
  exact ⟨groups,extracted,extended,frame,cache,emitted.1,emitted.2⟩

/-- The SAME source-run witness discharges contradictory-empty and opposite-row
guards before and after arbitrary accepted sparse projection. This does not
claim physical source scheduling or discharge the other runtime/backend guards. -/
theorem aes_inverse_source_run_projected_row_guards [DecidableEq AesMixedCompilerKey] {N : Nat}
    {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (original : Fin N → CurrentWffHeapShape N) (heap : AesInverseSourceHeapLayout original)
    (node : Fin N) (reserved : Finset String)
    (covered : ∀ id wire,original id = .variable wire → wire ∈ reserved)
    (n : Nat) (after : AesMixedSourceState N)
    (run : AesMixedSourceRun original n (aesMixedSourceInitial node reserved) after)
    (minimize : Nat → List Nat → List (List (List Int)))
    (minimizers : ∀ entry ∈ aesMixedOrdinaryEntries after.2.2.2.2.1.1.1,
      CurrentWffMixedEntryMinimizerResult minimize entry)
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
  obtain ⟨_,_,extended,frame,_,_,truth⟩ := aes_inverse_source_run_full_cnf_witness
    original heap node reserved covered n after run minimize minimizers assignment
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
