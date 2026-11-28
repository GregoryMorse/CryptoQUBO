module
public import CryptoQUBO.CurrentPesSparseStore
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Assert each signed XOR directly; independent registers avoid requiring a
    result wire for every row and a separate outer assertion. -/
def pesDirectRowConstraint {n r : Nat} (rows : Fin r → List (IndexedClauseLiteral n))
    (i : Fin r) : CompiledConstraint n :=
  pullbackCompiledConstraint (fun j=>(rows i).get j |>.input)
    (flipCompiledConstraint (indexedClauseFlags (rows i))
      (booleanAssertionConstraint .xorGate (rows i).length))

def pesDirectConstraints {n r : Nat} (rows : Fin r → List (IndexedClauseLiteral n)) : List (CompiledConstraint n) :=
  List.ofFn (pesDirectRowConstraint rows)

abbrev pesDirectAuxiliaryCount {n r : Nat} (rows : Fin r → List (IndexedClauseLiteral n)) : Nat :=
  constraintFamilyAuxiliaryCount (pesDirectConstraints rows)

def pesDirectQubo {n r : Nat} (rows : Fin r → List (IndexedClauseLiteral n)) :
    Quadratic (n+pesDirectAuxiliaryCount rows) := constraintFamilyQubo (pesDirectConstraints rows)

theorem current_pes_direct_row_relation {n r : Nat} (rows : Fin r → List (IndexedClauseLiteral n))
    (i : Fin r) (x : Assignment n) :
    (pesDirectRowConstraint rows i).relation x ↔
      parity (rows i).length
        (clauseLiteralAssignment (indexedClauseFlags (rows i)) (indexedClauseInput (rows i) x))=true := Iff.rfl

theorem current_pes_direct_encodes {n r : Nat} (rows : Fin r → List (IndexedClauseLiteral n)) :
    Encodes (fun x a=>(pesDirectQubo rows).eval (joinAssignment x a))
      (fun x=>∀ i, parity (rows i).length
        (clauseLiteralAssignment (indexedClauseFlags (rows i)) (indexedClauseInput (rows i) x))=true) := by
  have h:=constraint_family_encodes (pesDirectConstraints rows)
  refine ⟨h.nonnegative,fun x=>?_⟩
  rw [pesDirectQubo,h.zero_iff,pesDirectConstraints,constraint_family_of_fn_relation]
  exact forall_congr' (fun i=>current_pes_direct_row_relation rows i x)

theorem current_pes_direct_auxiliary_count {n r : Nat} (rows : Fin r → List (IndexedClauseLiteral n)) :
    pesDirectAuxiliaryCount rows =
      ∑ i, registerWidth (((rows i).length-1)/2) := by
  rw [pesDirectAuxiliaryCount,constraint_family_auxiliary_count]
  simp [pesDirectConstraints,pesDirectRowConstraint,pullbackCompiledConstraint,flipCompiledConstraint,
    booleanAssertionConstraint,booleanAssertionAuxiliaryCount,List.map_ofFn,List.sum_ofFn]

theorem current_pes_direct_register_monotone {a b : Nat} (h : a≤b) :
    registerWidth a≤registerWidth b := registerWidth_least a (registerWidth b) (by
  have hb:=registerWidth_capacity b; omega)

theorem current_pes_direct_saves_row_wires {n r : Nat} (rows : Fin r → List (IndexedClauseLiteral n)) :
    pesDirectAuxiliaryCount rows+r ≤ normalFormAuxiliaryCount .andGate .xorGate rows := by
  rw [current_pes_direct_auxiliary_count,pes_reifier_auxiliary_count,List.sum_ofFn]
  have h : (∑ i, registerWidth (((rows i).length-1)/2))≤
      ∑ i, registerWidth ((rows i).length/2) :=
    Finset.sum_le_sum (fun i _=>current_pes_direct_register_monotone (by omega))
  omega

theorem current_pes_direct_strict_saving {n r : Nat} (rows : Fin r → List (IndexedClauseLiteral n))
    (hr : 0<r) : pesDirectAuxiliaryCount rows < normalFormAuxiliaryCount .andGate .xorGate rows := by
  have h:=current_pes_direct_saves_row_wires rows; omega

theorem current_pes_direct_reified_zero_sets {n r : Nat} (rows : Fin r → List (IndexedClauseLiteral n))
    (x : Assignment n) :
    (∃ a, (pesDirectQubo rows).eval (joinAssignment x a)=0) ↔
      ∃ a, (normalFormQubo .andGate .xorGate rows).eval (joinAssignment x a)=0 :=
  (current_pes_direct_encodes rows).zero_iff x |>.trans ((current_intro_pes_qubo_all_witnesses rows).zero_iff x).symm

theorem current_pes_direct_sparse_store_correspondence {n r : Nat}
    (rows : Fin r → List (IndexedClauseLiteral n)) (x : Assignment n)
    (a : Assignment (pesDirectAuxiliaryCount rows)) :
    pesSparseStateEnergy
      (pesSparseEmit (pesSparseEmpty (n+pesDirectAuxiliaryCount rows))
        (constraintFamilyTerms (pesDirectConstraints rows))) (joinAssignment x a) =
      (pesDirectQubo rows).eval (joinAssignment x a) :=
  current_pes_sparse_compiled_correspondence _ _

end CryptoQUBO
