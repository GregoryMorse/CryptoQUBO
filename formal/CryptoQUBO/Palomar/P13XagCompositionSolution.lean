module
public import CryptoQUBO.Palomar.P13XagLayoutSolution
public import CryptoQUBO.Palomar.P13XagGatesSolution

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
noncomputable section

def xagNodeRows {n : Nat} (g : XagSupportGate n) : List (CircuitConstraintData (n+(2+1))) :=
  [xagAndPort (Fin.last (n+2)) (Fin.last n).castSucc.castSucc (Fin.last (n+1)).castSucc,
   pullbackCircuitData Fin.castSucc (xagXorPort (Fin.last (n+1))
     (fun i => (g.rightSupport.get i).castSucc.castSucc)),
   pullbackCircuitData Fin.castSucc (pullbackCircuitData Fin.castSucc
     (xagXorPort (Fin.last n) (fun i => (g.leftSupport.get i).castSucc)))]

def xagLocalNodeData {n : Nat} (g : XagSupportGate n) : CircuitConstraintData (n+1) :=
  let packed := xagDataObserve n 2 1 (n+(2+1)) (tailCircuitReorderWires n 2 1) (xagNodeRows g)
  ⟨packed.1, packed.2, fun z => z (Fin.last n) = xagSupportGateValue g (circuitPrefixAssignment z)⟩

def xagLocalStateData {n : Nat} : {k : Nat} → XagSupportCircuit n k → List (CircuitConstraintData (n+k))
  | _, .empty => []
  | _, .append prior g => xagLocalNodeData g ::
      (xagLocalStateData prior).map (pullbackCircuitData Fin.castSucc)

def xagLocalObservableData (n k m : Nat) (i : Fin m) (support : List (Fin (n+k))) :
    CircuitConstraintData ((n+k)+m) :=
  xagXorPort (auxIndex (n+k) m i) (fun j => inputIndex (n+k) m (support.get j))

def xagLocalOutputDataConstraints {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) : List (CircuitConstraintData ((n+k)+m)) :=
  (xagLocalStateData c).map (pullbackCircuitData (inputIndex (n+k) m)) ++
    List.ofFn (fun i => xagLocalObservableData n k m i (outputs i))

def xagLocalOutputData {n k m : Nat} (c : XagSupportCircuit n k) (outputs : Fin m → List (Fin (n+k))) :
    Σ a : Nat, Quadratic ((n+m)+a) :=
  xagDataObserve n k m ((n+k)+m) (reorderCircuitObservableWires n k m) (xagLocalOutputDataConstraints c outputs)

def fixedLocalXagOutputData {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (target : Assignment m) :
    Σ a : Nat, Quadratic (n+a) :=
  let q := xagLocalOutputData c outputs
  ⟨q.1, restrictPrimaryQubo n m q.1 target q.2⟩

private theorem xag_node_rows_match {n : Nat} (g : XagSupportGate n) :
    xagNodeRows g = compiledCircuitData (xagSupportNodeCircuit g) := by
  have hand : liftCircuitGate (xagBinaryAndCircuitGate n) =
      (⟨.andGate, 2, Fin.cases (Fin.last n).castSucc.castSucc
        (fun _ => (Fin.last (n+1)).castSucc), fun _ => false⟩ : CircuitGate (n+(2+1))) := by
    unfold liftCircuitGate xagBinaryAndCircuitGate
    congr 1
    funext i
    exact Fin.cases rfl (fun _ => rfl) i
  simp only [xagNodeRows,compiledCircuitData,xagSupportNodeCircuit,
    hand,List.map_cons,List.map_nil]
  rfl

private theorem xag_local_node_data_matches {n : Nat} (g : XagSupportGate n) :
    xagLocalNodeData g = xagNodeData g := by
  rw [xagLocalNodeData,xagNodeData,xag_node_rows_match]

private theorem xag_local_state_data_matches {n k : Nat} (c : XagSupportCircuit n k) :
    xagLocalStateData c = xagStateData c := by
  induction c with
  | empty => rfl
  | append prior g ih =>
    rw [xagLocalStateData,xagStateData,xag_local_node_data_matches,ih]

theorem xag_local_output_data_matches {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) :
    xagLocalOutputData c outputs = ⟨xagOutputAuxiliaryCount c outputs, xagOutputQubo c outputs⟩ := by
  rw [← xag_output_data_matches]
  simp only [xagLocalOutputData,xagOutputData,xagLocalOutputDataConstraints,xagOutputDataConstraints,
    xag_local_state_data_matches]
  rfl

theorem fixed_local_xag_output_data_matches {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (target : Assignment m) :
    fixedLocalXagOutputData c outputs target =
      ⟨xagOutputAuxiliaryCount c outputs, fixedXagOutputQubo c outputs target⟩ := by
  rw [fixedLocalXagOutputData,xag_local_output_data_matches]
  rfl

theorem xag_local_output_data_encodes {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) :
    Encodes (fun (xy : Assignment n × Assignment m) (s : Assignment (xagLocalOutputData c outputs).1) =>
      (xagLocalOutputData c outputs).2.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => ∀ i, xy.2 i = xagSupportParity (outputs i) (xagEvaluation c xy.1)) := by
  rw [xag_local_output_data_matches]
  exact xag_output_qubo_encodes_pairs c outputs

theorem fixed_local_xag_output_data_encodes {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (target : Assignment m) :
    Encodes (fun (x : Assignment n) (s : Assignment (fixedLocalXagOutputData c outputs target).1) =>
      (fixedLocalXagOutputData c outputs target).2.eval (joinAssignment x s))
      (fun x => ∀ i, target i = xagSupportParity (outputs i) (xagEvaluation c x)) := by
  rw [fixed_local_xag_output_data_matches]
  exact fixed_xag_output_encodes c outputs target

end
end CryptoQUBO
