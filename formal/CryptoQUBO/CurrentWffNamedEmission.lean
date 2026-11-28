module
public import CryptoQUBO.CurrentWffVarmap
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Exact source dependency registration, including the six constant/selector rows.
def currentWffScalarRegisteredInputs : CurrentWffScalarKey → List String
  | .constant _ => []
  | .negative wire => [wire]
  | .binary code a b =>
    if code.val < 2 then [] else if code.val < 4 then [a] else if code.val < 6 then [b] else [a,b]

def currentWffSlotNamedLiteral (out a b : String) (literal : Int) : Bool × String :=
  (decide (literal < 0),if literal.natAbs = 1 then out else if literal.natAbs = 2 then a else b)

def currentWffScalarNamedRows (out : String) : CurrentWffScalarKey → List (List (Bool × String))
  | .constant b => [[(!b,out)]]
  | .negative wire => [[(false,out),(false,wire)],[(true,out),(true,wire)]]
  | .binary code a b => (currentWffOpcodeRows code).map (List.map (currentWffSlotNamedLiteral out a b))

theorem current_wff_scalar_named_rows_exact (assignment : String → Bool) (out : String)
    (key : CurrentWffScalarKey) :
    (currentWffScalarNamedRows out key).all (fun row => currentWffNamedClauseTruth row assignment) =
      currentWffScalarCnf assignment out key := by
  cases key with
  | constant b => cases b <;> simp [currentWffScalarNamedRows,currentWffNamedClauseTruth,currentWffScalarCnf]
  | negative wire => simp [currentWffScalarNamedRows,currentWffNamedClauseTruth,currentWffScalarCnf]
  | binary code a b =>
    fin_cases code <;>
      simp [currentWffScalarNamedRows,currentWffNamedClauseTruth,currentWffScalarCnf,
        currentWffOpcodeCnf,currentWffOpcodeRows,currentWffSlotNamedLiteral,currentWffSlotLiteral]

theorem current_wff_scalar_named_rows_inputs (out : String) (key : CurrentWffScalarKey)
    (row : List (Bool × String)) (hr : row ∈ currentWffScalarNamedRows out key)
    (literal : Bool × String) (hl : literal ∈ row) :
    literal.2 = out ∨ literal.2 ∈ currentWffScalarRegisteredInputs key := by
  cases key with
  | constant b =>
    simp [currentWffScalarNamedRows] at hr
    subst row
    exact Or.inl (congrArg Prod.snd (List.mem_singleton.mp hl))
  | negative wire =>
    simp [currentWffScalarNamedRows] at hr
    rcases hr with rfl | rfl <;> simp [currentWffScalarRegisteredInputs] at hl ⊢ <;> aesop
  | binary code a b =>
    fin_cases code <;>
      simp [currentWffScalarNamedRows,currentWffOpcodeRows,currentWffSlotNamedLiteral] at hr <;>
      simp [currentWffScalarRegisteredInputs] at hl ⊢ <;> aesop

-- Whole finite row matrix serialization reuses the exact accepted signed-CNF
-- truth function, retaining clause/literal order, repetitions and aliases.
theorem current_wff_named_rows_numeric (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (rows : List (List (Bool × String)))
    (covered : ∀ row ∈ rows, ∀ literal ∈ row, literal.2 ∈ state.1)
    (assignment : String → Bool) :
    rows.all (fun row => cnfSignedTruth (row.map (currentWffNumericLiteral state.2))
      (currentWffNumericAssignment state.1 assignment)) =
    rows.all (fun row => currentWffNamedClauseTruth row assignment) := by
  apply Bool.eq_iff_iff.mpr
  simp only [List.all_eq_true]
  constructor <;> intro h row hr
  · exact (current_wff_numeric_clause_bridge state hi row (covered row hr) assignment).2.symm.trans (h row hr)
  · exact (current_wff_numeric_clause_bridge state hi row (covered row hr) assignment).2.trans (h row hr)

theorem current_wff_scalar_numeric_emission (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (out : String) (key : CurrentWffScalarKey)
    (hout : out ∈ state.1) (hinputs : ∀ wire ∈ currentWffScalarRegisteredInputs key, wire ∈ state.1)
    (assignment : String → Bool) :
    (currentWffScalarNamedRows out key).all (fun row =>
      cnfSignedTruth (row.map (currentWffNumericLiteral state.2))
        (currentWffNumericAssignment state.1 assignment)) = true ↔
      assignment out = currentWffScalarValue assignment key := by
  have covered : ∀ row ∈ currentWffScalarNamedRows out key, ∀ literal ∈ row, literal.2 ∈ state.1 := by
    intro row hr literal hl
    rcases current_wff_scalar_named_rows_inputs out key row hr literal hl with he | hm
    · exact he ▸ hout
    · exact hinputs literal.2 hm
  rw [current_wff_named_rows_numeric state hi _ covered assignment,current_wff_scalar_named_rows_exact]
  exact current_wff_scalar_cnf_relation assignment out key

-- AND/OR source emitter: input implications in order, followed by ONE long row.
-- Parity is not given fake CNF rows here; its deferred relation is already proved.
def currentWffAndOrNamedRows (disjunction : Bool) (out : String) (inputs : List String) :
    List (List (Bool × String)) :=
  inputs.map (fun wire => [(disjunction,wire),(!disjunction,out)]) ++
    [inputs.map (fun wire => (!disjunction,wire)) ++ [(disjunction,out)]]

theorem current_wff_and_or_named_rows_exact (disjunction : Bool) (out : String)
    (inputs : List String) (assignment : String → Bool) :
    (currentWffAndOrNamedRows disjunction out inputs).all
      (fun row => currentWffNamedClauseTruth row assignment) =
    currentWffLogicalEmittedRelation (if disjunction then .disjunction else .conjunction)
      inputs assignment (assignment out) := by
  cases disjunction <;>
    simp [currentWffAndOrNamedRows,currentWffNamedClauseTruth,List.all_map,List.any_map,
      Function.comp_def,currentWffLogicalEmittedRelation]

theorem current_wff_and_or_named_rows_inputs (disjunction : Bool) (out : String)
    (inputs : List String) (row : List (Bool × String))
    (hr : row ∈ currentWffAndOrNamedRows disjunction out inputs)
    (literal : Bool × String) (hl : literal ∈ row) :
    literal.2 = out ∨ literal.2 ∈ inputs := by
  simp only [currentWffAndOrNamedRows,List.mem_append,List.mem_map,List.mem_singleton] at hr
  rcases hr with ⟨wire,hw,rfl⟩ | rfl
  · simp only [List.mem_cons,List.not_mem_nil,or_false] at hl
    rcases hl with rfl | rfl
    · exact Or.inr hw
    · exact Or.inl rfl
  · rcases List.mem_append.mp hl with hm | hm
    · obtain ⟨wire,hw,rfl⟩ := List.mem_map.mp hm
      exact Or.inr hw
    · exact Or.inl (congrArg Prod.snd (List.mem_singleton.mp hm))

theorem current_wff_and_or_numeric_emission (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (disjunction : Bool) (out : String)
    (inputs : List String) (hout : out ∈ state.1) (hinputs : ∀ wire ∈ inputs, wire ∈ state.1)
    (assignment : String → Bool) :
    (currentWffAndOrNamedRows disjunction out inputs).all (fun row =>
      cnfSignedTruth (row.map (currentWffNumericLiteral state.2))
        (currentWffNumericAssignment state.1 assignment)) = true ↔
    assignment out = currentWffLogicalMetadataValue
      (if disjunction then .disjunction else .conjunction) inputs assignment := by
  have covered : ∀ row ∈ currentWffAndOrNamedRows disjunction out inputs,
      ∀ literal ∈ row, literal.2 ∈ state.1 := by
    intro row hr literal hl
    rcases current_wff_and_or_named_rows_inputs disjunction out inputs row hr literal hl with he | hm
    · exact he ▸ hout
    · exact hinputs literal.2 hm
  rw [current_wff_named_rows_numeric state hi _ covered assignment,current_wff_and_or_named_rows_exact]
  exact current_wff_logical_emitted_relation _ inputs assignment (assignment out)

end CryptoQUBO
