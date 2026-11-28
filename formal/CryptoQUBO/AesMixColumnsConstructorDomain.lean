module
public import CryptoQUBO.AesMixColumnsKeyedConstructor
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Structural grammar of the accepted pending parser. It mentions no pending
state, result, successful run, heap, key equality, or Boolean value provider.
The children are exactly those expanded by a single source parser step; the
numerical data of atomic markers is not recursively parsed as a formula. -/
inductive AesAffinePendingDomain : AesAffinePythonValue → Prop where
  | parsed : (term : AesAffinePythonValue) → (flip : Bool) →
      (pushed : List AesAffinePythonValue) → (key : Option AesAffineFrozenKey) →
      (step : aesAffinePythonPendingPlan term = some (flip,pushed,key)) →
      (children : ∀ child ∈ pushed, AesAffinePendingDomain child) →
      AesAffinePendingDomain term

theorem aes_affine_domain_boolean (bit : Bool) :
    AesAffinePendingDomain (.boolean bit) := by
  exact .parsed _ bit [] none rfl (by simp)

theorem aes_affine_domain_text (name : String) :
    AesAffinePendingDomain (.text name) := by
  exact .parsed _ false [] (some (aesAffinePythonFreeze (.text name))) rfl (by simp)

theorem aes_affine_domain_integer_excluded (value : Int) :
    ¬ AesAffinePendingDomain (.integer value) := by
  intro parsed
  cases parsed with
  | parsed term flip pushed key step children =>
    simp [aesAffinePythonPendingPlan] at step

theorem aes_affine_domain_none_excluded : ¬ AesAffinePendingDomain .none := by
  intro parsed
  cases parsed with
  | parsed term flip pushed key step children =>
    simp [aesAffinePythonPendingPlan] at step

theorem aes_affine_domain_variable (identity : Nat) (name : String) :
    AesAffinePendingDomain (.list identity [.text name]) ∧
      AesAffinePendingDomain (.tuple [.text name]) := by
  constructor <;> exact .parsed _ false [] (some (aesAffinePythonFreeze _)) rfl (by simp)

theorem aes_affine_domain_negation (identity : Nat) (child : AesAffinePythonValue)
    (proper : AesAffinePendingDomain child) :
    AesAffinePendingDomain (.list identity [.integer 0,child]) ∧
      AesAffinePendingDomain (.tuple [.integer 0,child]) := by
  constructor <;> apply AesAffinePendingDomain.parsed _ true [child] none rfl
  all_goals intro value member; simpa using (List.mem_singleton.mp member ▸ proper)

/-- Every binary opcode is retained. Only15/16 expand; every other opcode is
an atomic source term. This is parser totality, not a validity/meaning claim
for an arbitrary opcode. -/
theorem aes_affine_domain_binary (identity : Nat) (opcode : Int)
    (left right : AesAffinePythonValue)
    (leftProper : AesAffinePendingDomain left) (rightProper : AesAffinePendingDomain right) :
    AesAffinePendingDomain (.list identity [left,.integer opcode,right]) ∧
      AesAffinePendingDomain (.tuple [left,.integer opcode,right]) := by
  by_cases expands : opcode = 16 ∨ opcode = 15
  · constructor
    all_goals
      apply AesAffinePendingDomain.parsed _ (decide (opcode = 15)) [right,left] none
      · simp [aesAffinePythonPendingPlan,aesAffinePythonChildrenPlan,expands]
      · intro value member
        simp only [List.mem_cons,List.not_mem_nil,or_false] at member
        rcases member with rfl | rfl
        · exact rightProper
        · exact leftProper
  · constructor
    · exact .parsed _ false []
        (some (aesAffinePythonFreeze (.list identity [left,.integer opcode,right])))
        (by simp [aesAffinePythonPendingPlan,aesAffinePythonChildrenPlan,expands]) (by simp)
    · exact .parsed _ false []
        (some (aesAffinePythonFreeze (.tuple [left,.integer opcode,right])))
        (by simp [aesAffinePythonPendingPlan,aesAffinePythonChildrenPlan,expands]) (by simp)

/-- Includes the complete raw17/18/19/20/23 payloads, arbitrary selected indices
and numerical/container data. They are atomic to this parser. Their respective
WFF meaning and source allocation contracts remain separate obligations. -/
theorem aes_affine_domain_atomic_marker (identity : Nat) (tag : Int)
    (index specification inputs : AesAffinePythonValue)
    (atomic : ¬ (tag = 21 ∨ tag = 22)) :
    AesAffinePendingDomain (.list identity [.integer tag,index,specification,inputs]) ∧
      AesAffinePendingDomain (.tuple [.integer tag,index,specification,inputs]) := by
  constructor
  · exact .parsed _ false []
      (some (aesAffinePythonFreeze (.list identity [.integer tag,index,specification,inputs])))
      (by simp [aesAffinePythonPendingPlan,aesAffinePythonChildrenPlan,atomic]) (by simp)
  · exact .parsed _ false []
      (some (aesAffinePythonFreeze (.tuple [.integer tag,index,specification,inputs])))
      (by simp [aesAffinePythonPendingPlan,aesAffinePythonChildrenPlan,atomic]) (by simp)

theorem aes_affine_domain_nary (identity : Nat) (tag : Int)
    (first second args : AesAffinePythonValue) (children : List AesAffinePythonValue)
    (parity : tag = 21 ∨ tag = 22)
    (iterable : aesAffinePythonIterable args = some children)
    (proper : ∀ child ∈ children, AesAffinePendingDomain child) :
    AesAffinePendingDomain (.list identity [.integer tag,first,second,args]) ∧
      AesAffinePendingDomain (.tuple [.integer tag,first,second,args]) := by
  constructor
  all_goals
    apply AesAffinePendingDomain.parsed _ (decide (tag = 22)) children.reverse none
    · simp [aesAffinePythonPendingPlan,aesAffinePythonChildrenPlan,parity,iterable]
    · intro value member
      exact proper value (by simpa using member)

/-- Execution existence is derived from structural input syntax. No successful
run, truth-value callback or per-atom certificate is supplied as a premise. -/
theorem aes_affine_keyed_run_total (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    [DecidableEq AesAffineFrozenKey] (pending : List AesAffinePythonValue)
    (proper : ∀ term ∈ pending, AesAffinePendingDomain term) (initial : AesAffinePendingState) :
    ∃ final, aesAffineKeyedRun freeze pending initial = some final := by
  suffices all : ∀ n pending, aesAffinePendingWork pending = n →
      (∀ term ∈ pending, AesAffinePendingDomain term) → ∀ initial,
      ∃ final, aesAffineKeyedRun freeze pending initial = some final by
    exact all _ pending rfl proper initial
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro pending measured proper initial
    cases pending with
    | nil => exact ⟨initial,by rw [aesAffineKeyedRun]⟩
    | cons term rest =>
      obtain ⟨_,flip,pushed,key,step,children⟩ := proper term (by simp)
      have plan : aesAffineKeyedPlan freeze term =
          some (flip,pushed,key.map (fun _ => freeze term)) := by
        simp [aesAffineKeyedPlan,step]
      have smaller : aesAffinePendingWork (pushed ++ rest) < n := by
        rw [← measured]
        exact aes_affine_keyed_stack_work freeze term rest pushed flip _ plan
      have nextProper : ∀ child ∈ pushed ++ rest, AesAffinePendingDomain child := by
        intro child member
        rcases List.mem_append.mp member with expanded | later
        · exact children child expanded
        · exact proper child (by simp [later])
      obtain ⟨final,run⟩ := ih _ smaller (pushed ++ rest) rfl nextProper
        (aesAffinePendingStep term flip (key.map (fun _ => freeze term)) initial)
      exact ⟨final,by rw [aesAffineKeyedRun,plan];exact run⟩

/-- The structural grammar is exact, not an artificially stronger input
precondition hiding an unproved successful-execution premise. -/
theorem aes_affine_keyed_run_domain (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    [DecidableEq AesAffineFrozenKey] (pending : List AesAffinePythonValue)
    (initial final : AesAffinePendingState)
    (success : aesAffineKeyedRun freeze pending initial = some final) :
    ∀ term ∈ pending, AesAffinePendingDomain term := by
  suffices all : ∀ n pending, aesAffinePendingWork pending = n → ∀ initial final,
      aesAffineKeyedRun freeze pending initial = some final →
      ∀ term ∈ pending, AesAffinePendingDomain term by
    exact all _ pending rfl initial final success
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro pending measured initial final success
    cases pending with
    | nil => simp
    | cons term rest =>
      rw [aesAffineKeyedRun] at success
      split at success
      · cases success
      · rename_i flip pushed key plan
        have smaller : aesAffinePendingWork (pushed ++ rest) < n := by
          rw [← measured]
          exact aes_affine_keyed_stack_work freeze term rest pushed flip key plan
        have next := ih _ smaller (pushed ++ rest) rfl _ final success
        obtain ⟨previous,oldPlan,_⟩ := aes_affine_keyed_plan_frame freeze term flip pushed key plan
        have first : AesAffinePendingDomain term :=
          .parsed term flip pushed previous oldPlan (fun child member => next child (by simp [member]))
        intro child member
        rcases List.mem_cons.mp member with rfl | later
        · exact first
        · exact next child (by simp [later])

theorem aes_affine_keyed_run_success_iff (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    [DecidableEq AesAffineFrozenKey] (pending : List AesAffinePythonValue)
    (initial : AesAffinePendingState) :
    (∃ final, aesAffineKeyedRun freeze pending initial = some final) ↔
      ∀ term ∈ pending, AesAffinePendingDomain term := by
  exact ⟨fun ⟨final,success⟩ => aes_affine_keyed_run_domain freeze pending initial final success,
    fun proper => aes_affine_keyed_run_total freeze pending proper initial⟩

theorem aes_affine_keyed_inputs_total (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    [DecidableEq AesAffineFrozenKey] (inputs : List AesAffinePythonValue)
    (proper : ∀ term ∈ inputs, AesAffinePendingDomain term) (initial : AesAffineInputsState) :
    ∃ final, aesAffineKeyedInputs freeze inputs initial = some final := by
  induction inputs generalizing initial with
  | nil => exact ⟨initial,rfl⟩
  | cons input rest ih =>
    obtain ⟨result,run⟩ := aes_affine_keyed_run_total freeze [input]
      (by
        intro term member
        have equal : term = input := by simpa using member
        subst term
        exact proper input (by simp)) ((∅,false),initial.2)
    obtain ⟨final,finished⟩ := ih (fun term member => proper term (by simp [member]))
      ((initial.1.1 ++ [result.1.1],initial.1.2 ++ [result.1.2]),result.2)
    exact ⟨final,by simp only [aesAffineKeyedInputs,run,bind,Option.bind];exact finished⟩

theorem aes_affine_keyed_inputs_domain (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    [DecidableEq AesAffineFrozenKey] (inputs : List AesAffinePythonValue)
    (initial final : AesAffineInputsState)
    (success : aesAffineKeyedInputs freeze inputs initial = some final) :
    ∀ term ∈ inputs, AesAffinePendingDomain term := by
  induction inputs generalizing initial with
  | nil => simp
  | cons input rest ih =>
    simp only [aesAffineKeyedInputs] at success
    cases run : aesAffineKeyedRun freeze [input] ((∅,false),initial.2) with
    | none => simp [run] at success
    | some result =>
      simp only [run,bind,Option.bind] at success
      have first := aes_affine_keyed_run_domain freeze [input] ((∅,false),initial.2) result run
      have later := ih _ success
      intro term member
      rcases List.mem_cons.mp member with rfl | member
      · exact first _ (by simp)
      · exact later term member

theorem aes_affine_keyed_inputs_success_iff (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    [DecidableEq AesAffineFrozenKey] (inputs : List AesAffinePythonValue)
    (initial : AesAffineInputsState) :
    (∃ final, aesAffineKeyedInputs freeze inputs initial = some final) ↔
      ∀ term ∈ inputs, AesAffinePendingDomain term := by
  exact ⟨fun ⟨final,success⟩ => aes_affine_keyed_inputs_domain freeze inputs initial final success,
    fun proper => aes_affine_keyed_inputs_total freeze inputs proper initial⟩

theorem aes_affine_keyed_full_call_total (freeze : AesAffinePythonValue → AesAffineFrozenKey)
    [DecidableEq AesAffineFrozenKey] (inputs : List AesAffinePythonValue)
    (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (proper : ∀ term ∈ inputs, AesAffinePendingDomain term) :
    ∃ outputs, aesAffineKeyedFullCall freeze inputs masks constants basis
      inputsIdentity outputIdentity = some outputs := by
  cases concrete : aesAffinePythonBooleanInputs inputs with
  | some bits =>
    simp only [aesAffineKeyedFullCall,same,width,ne_eq,not_true_eq_false,ite_false,concrete]
    simp [aesPythonAffineBoolCall,same,width]
  | none =>
    obtain ⟨final,run⟩ := aes_affine_keyed_inputs_total freeze inputs proper (([],[]),[])
    simp only [aesAffineKeyedFullCall,same,width,ne_eq,not_true_eq_false,ite_false,concrete,
      run,bind,Option.bind,pure]
    exact ⟨_,rfl⟩

theorem aes_affine_separated_full_call_total [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (proper : ∀ term ∈ inputs, AesAffinePendingDomain term) :
    ∃ outputs, aesAffineSeparatedFullCall inputs masks constants basis inputsIdentity outputIdentity =
      some outputs := by
  exact aes_affine_keyed_full_call_total aesAffineSeparatedFreeze inputs masks constants basis
    inputsIdentity outputIdentity same width proper

/-- Full symbolic structural contract, now with execution DERIVED from input
syntax. The exact serialization and heap/readback consequences are reused.
The heap is still an explicit data observation, not an allocation theorem. -/
theorem aes_affine_separated_symbolic_from_domain [DecidableEq AesAffineFrozenKey]
    (heap : Nat → List AesAffinePythonValue) (inputs : List AesAffinePythonValue)
    (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (symbolic : aesAffinePythonBooleanInputs inputs = none)
    (proper : ∀ term ∈ inputs, AesAffinePendingDomain term)
    (stable : ∀ term ∈ inputs, AesAffineStableHeap heap term) :
    ∃ final : AesAffineInputsState,
      aesAffineKeyedInputs aesAffineSeparatedFreeze inputs (([],[]),[]) = some final ∧
      let rows := aesAffinePythonFlattenRows final.1.1.length final.1.1 final.1.2 masks constants
      let encoded := aesAffinePythonSerializeRows (final.2.map Prod.fst) rows
      aesAffineSeparatedFullCall inputs masks constants basis inputsIdentity outputIdentity =
        some (aesAffinePythonPackedOutputs encoded.1 encoded.2 basis final.2 inputsIdentity outputIdentity) ∧
      (final.2.map Prod.fst).Nodup ∧
      (∀ row ∈ rows,
        aesAffinePythonPositionMask (final.2.map Prod.fst) row.1 < 2 ^ (final.2.map Prod.fst).length ∧
        (aesAffinePythonPositionDecode (final.2.map Prod.fst)
          (aesAffinePythonPositionMask (final.2.map Prod.fst) row.1)).toFinset = row.1) ∧
      (∀ entry ∈ final.2, entry.1 = aesAffineSeparatedFreeze entry.2 ∧
        AesAffineStableHeap heap entry.2 ∧
        aesAffineSeparatedReadback heap entry.1 = some (aesAffineKeyNormal entry.2)) := by
  obtain ⟨final,run⟩ := aes_affine_keyed_inputs_total aesAffineSeparatedFreeze inputs proper (([],[]),[])
  exact ⟨final,run,aes_affine_separated_full_call_symbolic heap inputs masks constants basis
    inputsIdentity outputIdentity final same width symbolic stable run⟩

end CryptoQUBO
