module
public import CryptoQUBO.CappedParityQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem capped_values_of_fn {P k : Nat} (wire : Fin k → Fin P) (x : Assignment P) :
    cappedSignedValues (List.ofFn (fun i => (⟨wire i,false⟩ : IndexedClauseLiteral P))) x =
      List.ofFn (fun i => x (wire i)) := by
  simp [cappedSignedValues,List.map_ofFn,Function.comp_def]

theorem capped_population_of_fn {k : Nat} (x : Assignment k) :
    pesSplitPopulation (List.ofFn x)=population k x := by
  rw [population_sum]
  simp [pesSplitPopulation,List.map_ofFn,Function.comp_def]

def cappedUniformAssertion (limit : Nat) (valid : 3≤limit) (g : BooleanGateKind) (k : Nat) :
    CompiledConstraint k :=
  match g with
  | .xorGate => cappedParityConstraint limit valid (List.ofFn (fun i => ⟨i,false⟩))
  | _ => booleanAssertionConstraint g k

theorem capped_uniform_assertion_relation (limit : Nat) (valid : 3≤limit)
    (g : BooleanGateKind) (k : Nat) (x : Assignment k) :
    (cappedUniformAssertion limit valid g k).relation x ↔
      (booleanAssertionConstraint g k).relation x := by
  cases g with
  | orGate => rfl
  | andGate => rfl
  | xorGate =>
    change (cappedParityConstraint limit valid _).relation x ↔ parity k x=true
    rw [capped_parity_relation,capped_values_of_fn,capped_population_of_fn,population_mod_two]
    cases parity k x <;> simp [natBit]

def cappedUniformGate (limit : Nat) (valid : 3≤limit) (g : BooleanGateKind) (k : Nat) :
    CompiledConstraint (k+1) :=
  match g with
  | .xorGate => cappedParityConstraint limit valid
      (⟨0,true⟩::List.ofFn (fun i : Fin k => ⟨i.succ,false⟩))
  | _ => booleanGateConstraint g k

theorem capped_uniform_gate_relation (limit : Nat) (valid : 3≤limit)
    (g : BooleanGateKind) (k : Nat) (x : Assignment (k+1)) :
    (cappedUniformGate limit valid g k).relation x ↔ (booleanGateConstraint g k).relation x := by
  cases g with
  | orGate => rfl
  | andGate => rfl
  | xorGate =>
    change (cappedParityConstraint limit valid _).relation x ↔ x 0=parity k (fun i => x i.succ)
    rw [capped_parity_relation]
    have hv : cappedSignedValues
        ((⟨0,true⟩ : IndexedClauseLiteral (k+1))::List.ofFn (fun i : Fin k => ⟨i.succ,false⟩)) x =
        pesSplitFirstRow (List.ofFn (fun i : Fin k => x i.succ)) (x 0) := by
      change (x 0 ^^ true)::cappedSignedValues (List.ofFn (fun i : Fin k => ⟨i.succ,false⟩)) x = _
      rw [Bool.xor_true,capped_values_of_fn]
      rfl
    rw [hv,current_pes_split_witness_value,capped_population_of_fn,population_mod_two]
    cases parity k (fun i => x i.succ) <;> simp [natBit]

def cappedNormalFormRow {n k : Nat} (limit : Nat) (valid : 3≤limit) (inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (i : Fin k) : CompiledConstraint (n+k) :=
  pullbackCompiledConstraint (normalFormRowMap rows i)
    (flipCompiledConstraint (normalFormRowFlags rows i)
      (cappedUniformGate limit valid inner (rows i).length))

def cappedNormalFormOuter (n k limit : Nat) (valid : 3≤limit) (outer : BooleanGateKind) :
    CompiledConstraint (n+k) :=
  pullbackCompiledConstraint (auxIndex n k) (cappedUniformAssertion limit valid outer k)

def cappedNormalFormConstraints {n k : Nat} (limit : Nat) (valid : 3≤limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) :
    List (CompiledConstraint (n+k)) :=
  cappedNormalFormOuter n k limit valid outer :: List.ofFn (cappedNormalFormRow limit valid inner rows)

theorem capped_normal_form_constraints_relation {n k : Nat} (limit : Nat) (valid : 3≤limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) (z : Assignment (n+k)) :
    (∀ c∈cappedNormalFormConstraints limit valid outer inner rows,c.relation z) ↔
      ∀ c∈normalFormConstraints outer inner rows,c.relation z := by
  change (∀ c∈cappedNormalFormOuter n k limit valid outer :: List.ofFn (cappedNormalFormRow limit valid inner rows),c.relation z) ↔ _
  rw [List.forall_mem_cons]
  change _ ↔ (∀ c∈normalFormOuterConstraint n k outer :: List.ofFn (normalFormRowConstraint inner rows),c.relation z)
  rw [List.forall_mem_cons,constraint_family_of_fn_relation,constraint_family_of_fn_relation]
  apply and_congr
  · exact capped_uniform_assertion_relation limit valid outer k (fun i => z (auxIndex n k i))
  · apply forall_congr'
    intro i
    exact capped_uniform_gate_relation limit valid inner (rows i).length
      (clauseLiteralAssignment (normalFormRowFlags rows i) (fun j => z (normalFormRowMap rows i j)))

theorem capped_normal_form_existential_relation {n k : Nat} (limit : Nat) (valid : 3≤limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) :
    (∃ r : Assignment k,∀ c∈cappedNormalFormConstraints limit valid outer inner rows,
      c.relation (joinAssignment x r)) ↔ normalFormValue outer inner rows x=true := by
  calc
    _ ↔ ∃ r : Assignment k,∀ c∈normalFormConstraints outer inner rows,c.relation (joinAssignment x r) :=
      exists_congr (fun r => capped_normal_form_constraints_relation limit valid outer inner rows (joinAssignment x r))
    _ ↔ _ := normal_form_existential_relation outer inner rows x

/-- The actual capped CNF/DNF/ANF/PES family, with one common valuation of
    all row outputs and all split markers. No preservation premise is supplied. -/
def cappedNormalFormConstraint {n k : Nat} (limit : Nat) (valid : 3≤limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) : CompiledConstraint n where
  auxiliaryCount := k+constraintFamilyAuxiliaryCount (cappedNormalFormConstraints limit valid outer inner rows)
  qubo := existentialPrimaryQubo n k _ (constraintFamilyQubo (cappedNormalFormConstraints limit valid outer inner rows))
  relation := fun x => normalFormValue outer inner rows x=true
  certificate := by
    have he := existential_primary_encodes n k _ _ _
      (constraint_family_encodes (cappedNormalFormConstraints limit valid outer inner rows))
    exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans
      (capped_normal_form_existential_relation limit valid outer inner rows x)⟩

theorem capped_normal_form_qubo_encodes {n k : Nat} (limit : Nat) (valid : 3≤limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) :
    Encodes (fun (x : Assignment n)
      (s : Assignment (cappedNormalFormConstraint limit valid outer inner rows).auxiliaryCount) =>
      (cappedNormalFormConstraint limit valid outer inner rows).qubo.eval (joinAssignment x s))
      (fun x => normalFormValue outer inner rows x=true) :=
  (cappedNormalFormConstraint limit valid outer inner rows).certificate

/-- Exact control-flow width profile: first row includes its marker, and the
    residual includes the same marker. This is weight -> weight-limit+2. -/
def cappedParityWidths (limit : Nat) (valid : 3≤limit) (weight : Nat) : List Nat :=
  if active : limit<weight then limit::cappedParityWidths limit valid (weight-limit+2) else [weight]
termination_by weight
decreasing_by omega

theorem capped_symbolic_split_lengths (limit : Nat) (valid : 3≤limit) {P : Nat}
    (cs : List (IndexedClauseLiteral P)) (active : limit<cs.length) :
    ((⟨auxIndex P 1 0,true⟩ : IndexedClauseLiteral (P+1))::cappedLiftLiterals (cs.take (limit-1))).length=limit ∧
      (cappedLiftLiterals (cs.drop (limit-1))++[(⟨auxIndex P 1 0,false⟩ : IndexedClauseLiteral (P+1))]).length=cs.length-limit+2 := by
  simp only [List.length_cons,cappedLiftLiterals,List.length_map,List.length_take,
    List.length_append,List.length_nil,List.length_drop]
  omega

theorem capped_parity_widths_legacy (limit : Nat) (valid : 3≤limit) (C : List Bool) :
    (pesSplitRows limit valid C).map List.length=cappedParityWidths limit valid C.length := by
  induction C using pesSplitRows.induct limit valid with
  | case1 C active front eq ih =>
    rw [pesSplitRows,cappedParityWidths]
    simp only [dite_eq_left active,List.map_cons]
    have hf := current_pes_split_valid_first_length C limit (by omega) active (!eq)
    have ht : (pesSplitResidualRow (pesSplitPythonTail C (limit : Int)) eq).length=C.length-limit+2 := by
      rw [pesSplitResidualRow,current_pes_split_python_residual_length,
        current_pes_split_positive_cut C.length limit (by omega) active]
      omega
    have first_length : (pesSplitFirstRow front eq).length=limit := by
      simpa only [pesSplitFirstRow] using hf
    rw [first_length,ih,ht]
  | case2 C stop =>
    rw [pesSplitRows,cappedParityWidths]
    simp only [dite_eq_right stop,List.map_singleton]

theorem capped_parity_widths_bounded (limit : Nat) (valid : 3≤limit) (weight : Nat) :
    ∀ width∈cappedParityWidths limit valid weight,width≤limit := by
  have he := capped_parity_widths_legacy limit valid (List.replicate weight false)
  rw [List.length_replicate] at he
  rw [← he]
  intro width hw
  obtain ⟨row,hr,rfl⟩ := List.mem_map.mp hw
  exact current_pes_split_all_rows_bounded limit valid _ row hr

end CryptoQUBO
