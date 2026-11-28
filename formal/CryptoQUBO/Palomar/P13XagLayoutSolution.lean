module
public import CryptoQUBO.XagCompiler
public import PalomarOlderCircuitCountsDataSolution

/-! The generic XAG compiler's ordered output as dependent quadratic data. -/
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
noncomputable section

/-- Concatenate the coefficient terms of successive constraints in disjoint
auxiliary blocks, keeping each primary position shared. -/
def xagDataFamily {n : Nat} (cs : List (CircuitConstraintData n)) :
    Σ a : Nat, List (QTerm (n+a)) :=
  cs.foldr (fun c tail =>
    ⟨c.auxiliaryCount + tail.1,
      reindexTerms (familyLeftWires n c.auxiliaryCount tail.1) (quadraticTermList c.qubo) ++
      reindexTerms (familyTailWires n c.auxiliaryCount tail.1) tail.2⟩) ⟨0, []⟩

private theorem xag_data_family_matches {n : Nat} (cs : List (CompiledConstraint n)) :
    xagDataFamily (cs.map compiledConstraintData) =
      ⟨constraintFamilyAuxiliaryCount cs, constraintFamilyTerms cs⟩ := by
  induction cs with
  | nil => rfl
  | cons c cs ih =>
    simp only [List.map_cons, xagDataFamily, List.foldr_cons] at ih ⊢
    rw [ih]
    rfl

/-- Put observed outputs immediately after inputs and move the internal trace
wires into the auxiliary block. -/
def xagDataObserve (n internal observed primary : Nat)
    (reorder : Fin primary → Fin ((n+observed)+internal))
    (cs : List (CircuitConstraintData primary)) :
    Σ a : Nat, Quadratic ((n+observed)+a) :=
  let family := xagDataFamily cs
  ⟨internal + family.1, existentialPrimaryQubo (n+observed) internal family.1
    (pullbackPrimaryQubo ((n+observed)+internal) primary family.1 reorder (termsCompile family.2))⟩

/-- One multiplication node uses two parity supports and a binary AND, with
the last wire exposed as the output. -/
def xagNodeData {n : Nat} (g : XagSupportGate n) : CircuitConstraintData (n+1) :=
  let packed := xagDataObserve n 2 1 (n+(2+1)) (tailCircuitReorderWires n 2 1)
    (compiledCircuitData (xagSupportNodeCircuit g))
  ⟨packed.1, packed.2, fun z => z (Fin.last n) = xagSupportGateValue g (circuitPrefixAssignment z)⟩

private theorem xag_node_data_matches {n : Nat} (g : XagSupportGate n) :
    xagNodeData g = compiledConstraintData (xagSupportNodeConstraint g) := by
  rw [xagNodeData, xagDataObserve, compiled_circuit_data_matches, xag_data_family_matches]
  rfl

/-- Constraints for successive nodes, with earlier equations pulled back
along the prefix wire embedding. -/
def xagStateData {n : Nat} : {k : Nat} → XagSupportCircuit n k → List (CircuitConstraintData (n+k))
  | _, .empty => []
  | _, .append prior g => xagNodeData g :: (xagStateData prior).map (pullbackCircuitData Fin.castSucc)

private theorem xag_state_data_matches {n k : Nat} (c : XagSupportCircuit n k) :
    xagStateData c = (xagConstraints c).map compiledConstraintData := by
  induction c with
  | empty => rfl
  | append prior g ih =>
    rw [xagStateData, xagConstraints, List.map_cons, xag_node_data_matches, ih, List.map_map, List.map_map]
    rfl

def xagObservableData (n k m : Nat) (i : Fin m) (support : List (Fin (n+k))) :
    CircuitConstraintData ((n+k)+m) :=
  circuitGateData (auxIndex (n+k) m i)
    { kind := .xorGate, arity := support.length,
      inputWires := fun j => inputIndex (n+k) m (support.get j), negations := fun _ => false }

private theorem xag_observable_data_matches (n k m : Nat) (i : Fin m) (support : List (Fin (n+k))) :
    xagObservableData n k m i support = compiledConstraintData (xagOutputConstraint n k m i support) := rfl

/-- The ordered constraints of the circuit followed by each observable XOR
row. The support lists retain their order and repeated wires. -/
def xagOutputDataConstraints {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) : List (CircuitConstraintData ((n+k)+m)) :=
  (xagStateData c).map (pullbackCircuitData (inputIndex (n+k) m)) ++
    List.ofFn (fun i => xagObservableData n k m i (outputs i))

theorem xag_output_data_constraints_match {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) :
    xagOutputDataConstraints c outputs = (xagOutputConstraints c outputs).map compiledConstraintData := by
  simp only [xagOutputDataConstraints, xagOutputConstraints, xag_state_data_matches,
    List.map_append, List.map_map, List.map_ofFn, Function.comp_def, xag_observable_data_matches]
  rfl

/-- The projected QUBO paired with its dependent auxiliary count. -/
def xagOutputData {n k m : Nat} (c : XagSupportCircuit n k) (outputs : Fin m → List (Fin (n+k))) :
    Σ a : Nat, Quadratic ((n+m)+a) :=
  xagDataObserve n k m ((n+k)+m) (reorderCircuitObservableWires n k m) (xagOutputDataConstraints c outputs)

theorem xag_output_data_matches {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) :
    xagOutputData c outputs = ⟨xagOutputAuxiliaryCount c outputs, xagOutputQubo c outputs⟩ := by
  rw [xagOutputData, xagDataObserve, xag_output_data_constraints_match, xag_data_family_matches]
  rfl

/-- Substitute the prescribed output bits, keeping the same auxiliary block. -/
def fixedXagOutputData {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (target : Assignment m) :
    Σ a : Nat, Quadratic (n+a) :=
  let q := xagOutputData c outputs
  ⟨q.1, restrictPrimaryQubo n m q.1 target q.2⟩

theorem fixed_xag_output_data_matches {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (target : Assignment m) :
    fixedXagOutputData c outputs target =
      ⟨xagOutputAuxiliaryCount c outputs, fixedXagOutputQubo c outputs target⟩ := by
  rw [fixedXagOutputData, xag_output_data_matches]
  rfl

end
end CryptoQUBO
