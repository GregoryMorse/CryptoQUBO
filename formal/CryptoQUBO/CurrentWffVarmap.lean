module
public import CryptoQUBO.CurrentWffBlockCache
public import CryptoQUBO.CurrentCnfNumericMapDomain
public import CryptoQUBO.CurrentCnfFormmapRawEntry
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Ordered dictionary keys plus the source String→positive integer map.
def CurrentWffVarmapState := List String × (String → Option Nat)

def currentWffVarmapLookup (names : List String) (wire : String) : Option Nat :=
  if wire ∈ names then some (names.idxOf wire+1) else none

def CurrentWffVarmapInvariant (state : CurrentWffVarmapState) : Prop :=
  state.1.Nodup ∧ ∀ wire, state.2 wire = currentWffVarmapLookup state.1 wire

def currentWffVarmapInitial : CurrentWffVarmapState := ([],fun _ => none)

def currentWffVarmapInsert (state : CurrentWffVarmapState) (wire : String) : CurrentWffVarmapState :=
  match state.2 wire with
  | some _ => state
  | none => (state.1++[wire],Function.update state.2 wire (some (state.1.length+1)))

def currentWffVarmapRegister (state : CurrentWffVarmapState) (wires : List String) : CurrentWffVarmapState :=
  wires.foldl currentWffVarmapInsert state

theorem current_wff_varmap_initial : CurrentWffVarmapInvariant currentWffVarmapInitial := by
  simp [CurrentWffVarmapInvariant,currentWffVarmapInitial,currentWffVarmapLookup]

theorem current_wff_varmap_lookup_bounds (names : List String) (wire : String) (index : Nat)
    (he : currentWffVarmapLookup names wire = some index) :
    wire ∈ names ∧ 0 < index ∧ index ≤ names.length ∧ index = names.idxOf wire+1 := by
  by_cases hm : wire ∈ names
  · simp only [currentWffVarmapLookup,hm,↓reduceIte,Option.some.injEq] at he
    have hl := List.idxOf_lt_length_of_mem hm
    exact ⟨hm,by omega,by omega,he.symm⟩
  · simp [currentWffVarmapLookup,hm] at he

theorem current_wff_varmap_lookup_injective (names : List String) (a b : String) (index : Nat)
    (ha : currentWffVarmapLookup names a = some index)
    (hb : currentWffVarmapLookup names b = some index) : a = b := by
  have h := current_wff_varmap_lookup_bounds names a index ha
  have h' := current_wff_varmap_lookup_bounds names b index hb
  exact (List.idxOf_inj h.1).mp (by omega)

theorem current_wff_varmap_insert_equation (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (wire : String) :
    currentWffVarmapInsert state wire = if wire ∈ state.1 then state else
      (state.1++[wire],Function.update state.2 wire (some (state.1.length+1))) := by
  unfold currentWffVarmapInsert
  rw [hi.2 wire]
  by_cases hm : wire ∈ state.1
  · simp [currentWffVarmapLookup,hm]
  · simp [currentWffVarmapLookup,hm]; rfl

theorem current_wff_varmap_insert_invariant (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (wire : String) :
    CurrentWffVarmapInvariant (currentWffVarmapInsert state wire) := by
  rw [current_wff_varmap_insert_equation state hi wire]
  by_cases hm : wire ∈ state.1
  · simpa only [hm,↓reduceIte] using hi
  · simp only [hm,↓reduceIte]
    refine ⟨?_,?_⟩
    · simp [List.nodup_append,hi.1]
      intro other ho he
      exact hm (he ▸ ho)
    · intro other
      change Function.update state.2 wire (some (state.1.length+1)) other =
        currentWffVarmapLookup (state.1++[wire]) other
      by_cases he : other = wire
      · subst other
        simp [Function.update,currentWffVarmapLookup,List.idxOf_append,hm]
      · rw [show Function.update state.2 wire (some (state.1.length+1)) other = state.2 other by simp [Function.update,he],hi.2 other]
        by_cases ho : other ∈ state.1
        · simp [currentWffVarmapLookup,ho,List.idxOf_append]
        · simp [currentWffVarmapLookup,ho,he]

theorem current_wff_varmap_insert_frame (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (wire old : String) (hm : old ∈ state.1) :
    (currentWffVarmapInsert state wire).2 old = state.2 old := by
  rw [current_wff_varmap_insert_equation state hi wire]
  by_cases hw : wire ∈ state.1
  · simp [hw]
  · have he : old ≠ wire := by intro h; subst old; exact hw hm
    simp [hw,Function.update,he]

theorem current_wff_varmap_insert_domain (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (wire : String) :
    (currentWffVarmapInsert state wire).1.toFinset = insert wire state.1.toFinset := by
  rw [current_wff_varmap_insert_equation state hi wire]
  by_cases hm : wire ∈ state.1
  · have hs : wire ∈ state.1.toFinset := by simpa using hm
    simp [hm,hs]
  · simp [hm,List.toFinset_append]

theorem current_wff_varmap_register_invariant (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (wires : List String) :
    CurrentWffVarmapInvariant (currentWffVarmapRegister state wires) ∧
      (currentWffVarmapRegister state wires).1.toFinset = state.1.toFinset ∪ wires.toFinset ∧
      ∀ old ∈ state.1, (currentWffVarmapRegister state wires).2 old = state.2 old := by
  induction wires generalizing state with
  | nil => exact ⟨hi,by simp [currentWffVarmapRegister],by intro _ _; rfl⟩
  | cons wire wires ih =>
    have hi' := current_wff_varmap_insert_invariant state hi wire
    obtain ⟨last,domain,frame⟩ := ih _ hi'
    have one := current_wff_varmap_insert_domain state hi wire
    refine ⟨last,?_,?_⟩
    · simpa [currentWffVarmapRegister,List.foldl_cons,one,Finset.insert_union] using domain
    · intro old hm
      have ho : old ∈ (currentWffVarmapInsert state wire).1 := by
        apply List.mem_toFinset.mp
        rw [one]
        exact Finset.mem_insert_of_mem (by simpa using hm)
      exact (frame old ho).trans (current_wff_varmap_insert_frame state hi wire old hm)

-- This is the converse dictionary format consumed by the accepted raw CNF entry.
def currentWffVarmapBindings (names : List String) : List (Nat × String) :=
  List.ofFn (fun i : Fin names.length => (i.val+1,names.get i))

theorem current_wff_varmap_bindings_lookup (names : List String) (wire : String) (index : Nat)
    (he : currentWffVarmapLookup names wire = some index) :
    cnfSourceBindingMap (currentWffVarmapBindings names) index = some wire := by
  have hb := current_wff_varmap_lookup_bounds names wire index he
  let i : Fin names.length := ⟨names.idxOf wire,List.idxOf_lt_length_of_mem hb.1⟩
  have hm : (index,wire) ∈ currentWffVarmapBindings names := by
    apply List.mem_ofFn.mpr
    refine ⟨i,?_⟩
    simp [i,hb.2.2.2,List.getElem_idxOf]
  apply current_cnf_numeric_entries_run_lookup (fun _ => none) (currentWffVarmapBindings names) ?_ (index,wire) hm
  simp only [currentWffVarmapBindings,List.map_ofFn,List.nodup_ofFn]
  intro a b he
  apply Fin.ext
  simpa using he

-- Bool polarity is true for a negative literal. The zero default is never used
-- on a covered clause; bounds above prove every actual source index is positive.
def currentWffNumericLiteral (vm : String → Option Nat) (literal : Bool × String) : Int :=
  if literal.1 then -((vm literal.2).getD 0 : Int) else ((vm literal.2).getD 0 : Int)

def currentWffNamedClauseTruth (row : List (Bool × String)) (assignment : String → Bool) : Bool :=
  row.any (fun literal => Bool.xor (assignment literal.2) literal.1)

def currentWffNumericAssignment (names : List String) (assignment : String → Bool) : Nat → Bool :=
  fun index => assignment ((cnfSourceBindingMap (currentWffVarmapBindings names) index).getD "")

theorem current_wff_varmap_numeric_assignment (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (wire : String) (index : Nat)
    (he : state.2 wire = some index) (assignment : String → Bool) :
    currentWffNumericAssignment state.1 assignment index = assignment wire := by
  have hc := current_wff_varmap_bindings_lookup state.1 wire index ((hi.2 wire).symm.trans he)
  simp [currentWffNumericAssignment,hc]

theorem current_wff_numeric_literal_bridge (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (literal : Bool × String)
    (covered : literal.2 ∈ state.1) (assignment : String → Bool) :
    currentWffNumericLiteral state.2 literal ≠ 0 ∧
      Bool.xor (currentWffNumericAssignment state.1 assignment (currentWffNumericLiteral state.2 literal).natAbs)
        (decide (currentWffNumericLiteral state.2 literal < 0)) =
      Bool.xor (assignment literal.2) literal.1 := by
  obtain ⟨negative,wire⟩ := literal
  have he : state.2 wire = some (state.1.idxOf wire+1) := by
    rw [hi.2 wire]
    simp [currentWffVarmapLookup] at covered ⊢
    exact covered
  have hv := current_wff_varmap_numeric_assignment state hi wire _ he assignment
  generalize hn : state.1.idxOf wire+1 = index at he hv
  have hp : 0 < index := by omega
  cases negative with
  | false => simp [currentWffNumericLiteral,he,hv,Nat.ne_of_gt hp,
      not_lt_of_ge (Int.natCast_nonneg index)]
  | true => simp [currentWffNumericLiteral,he,hv,hp,Nat.ne_of_gt hp]

theorem current_wff_numeric_clause_bridge (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (row : List (Bool × String))
    (covered : ∀ literal ∈ row, literal.2 ∈ state.1) (assignment : String → Bool) :
    (∀ literal ∈ row.map (currentWffNumericLiteral state.2), literal ≠ 0) ∧
      cnfSignedTruth (row.map (currentWffNumericLiteral state.2))
        (currentWffNumericAssignment state.1 assignment) = currentWffNamedClauseTruth row assignment := by
  constructor
  · intro encoded hm
    obtain ⟨literal,hl,rfl⟩ := List.mem_map.mp hm
    exact (current_wff_numeric_literal_bridge state hi literal (covered literal hl) assignment).1
  · apply Bool.eq_iff_iff.mpr
    simp only [cnfSignedTruth,List.any_map,currentWffNamedClauseTruth,List.any_eq_true,Function.comp_apply]
    constructor
    · intro ⟨literal,hm,hv⟩
      exact ⟨literal,hm,(current_wff_numeric_literal_bridge state hi literal (covered literal hm) assignment).2.symm.trans hv⟩
    · intro ⟨literal,hm,hv⟩
      exact ⟨literal,hm,(current_wff_numeric_literal_bridge state hi literal (covered literal hm) assignment).2.trans hv⟩

-- Reverse direction ranges over EVERY numeric assignment, not only the specific
-- extension constructed from a named valuation.
theorem current_wff_numeric_literal_lift (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (literal : Bool × String)
    (covered : literal.2 ∈ state.1) (numeric : Nat → Bool) :
    Bool.xor (numeric (currentWffNumericLiteral state.2 literal).natAbs)
      (decide (currentWffNumericLiteral state.2 literal < 0)) =
    Bool.xor (numeric ((state.2 literal.2).getD 0)) literal.1 := by
  obtain ⟨negative,wire⟩ := literal
  have he : state.2 wire = some (state.1.idxOf wire+1) := by
    rw [hi.2 wire]
    simp [currentWffVarmapLookup] at covered ⊢
    exact covered
  generalize hn : state.1.idxOf wire+1 = index at he
  have hp : 0 < index := by omega
  cases negative with
  | false => simp [currentWffNumericLiteral,he,not_lt_of_ge (Int.natCast_nonneg index)]
  | true => simp [currentWffNumericLiteral,he,hp]

theorem current_wff_numeric_clause_lift (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (row : List (Bool × String))
    (covered : ∀ literal ∈ row, literal.2 ∈ state.1) (numeric : Nat → Bool) :
    cnfSignedTruth (row.map (currentWffNumericLiteral state.2)) numeric =
      currentWffNamedClauseTruth row (fun wire => numeric ((state.2 wire).getD 0)) := by
  apply Bool.eq_iff_iff.mpr
  simp only [cnfSignedTruth,List.any_map,currentWffNamedClauseTruth,List.any_eq_true,Function.comp_apply]
  constructor
  · intro ⟨literal,hm,hv⟩
    exact ⟨literal,hm,(current_wff_numeric_literal_lift state hi literal (covered literal hm) numeric).symm.trans hv⟩
  · intro ⟨literal,hm,hv⟩
    exact ⟨literal,hm,(current_wff_numeric_literal_lift state hi literal (covered literal hm) numeric).trans hv⟩

-- Original names deliberately omitted by a constant/selector remain free. The
-- numeric side constrains only registered originals; the named side preserves
-- ALL originals, extending omitted names directly from their given values.
theorem current_wff_numeric_cnf_original_projection (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (rows : List (List (Bool × String)))
    (covered : ∀ row ∈ rows, ∀ literal ∈ row, literal.2 ∈ state.1)
    (originals : Finset String) (original : String → Bool) :
    (∃ numeric : Nat → Bool,
      (∀ wire ∈ originals, wire ∈ state.1 → numeric ((state.2 wire).getD 0) = original wire) ∧
      ∀ row ∈ rows, cnfSignedTruth (row.map (currentWffNumericLiteral state.2)) numeric = true) ↔
    (∃ named : String → Bool,
      (∀ wire ∈ originals, named wire = original wire) ∧
      ∀ row ∈ rows, currentWffNamedClauseTruth row named = true) := by
  constructor
  · intro ⟨numeric,frame,truth⟩
    let named := fun wire => if wire ∈ state.1 then numeric ((state.2 wire).getD 0) else original wire
    refine ⟨named,?_,?_⟩
    · intro wire hw
      by_cases hm : wire ∈ state.1
      · exact (ite_eq_left hm).trans (frame wire hw hm)
      · exact ite_eq_right hm
    · intro row hr
      have hlift : currentWffNamedClauseTruth row (fun wire => numeric ((state.2 wire).getD 0)) = true :=
        (current_wff_numeric_clause_lift state hi row (covered row hr) numeric).symm.trans (truth row hr)
      obtain ⟨literal,hl,hv⟩ := List.any_eq_true.mp hlift
      apply List.any_eq_true.mpr
      refine ⟨literal,hl,?_⟩
      simpa [named,covered row hr literal hl] using hv
  · intro ⟨named,frame,truth⟩
    refine ⟨currentWffNumericAssignment state.1 named,?_,?_⟩
    · intro wire hw hm
      have he : state.2 wire = some (state.1.idxOf wire+1) := by
        rw [hi.2 wire]; simp [currentWffVarmapLookup,hm]
      simpa [he] using (current_wff_varmap_numeric_assignment state hi wire _ he named).trans (frame wire hw)
    · intro row hr
      exact (current_wff_numeric_clause_bridge state hi row (covered row hr) named).2.trans (truth row hr)

end CryptoQUBO
