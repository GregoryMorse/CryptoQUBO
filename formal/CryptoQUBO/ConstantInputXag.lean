module
public import CryptoQUBO.XagCompiler
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def xagConstantInputWires (n m : Nat) : Fin ((n+1)+m) → Fin ((n+m)+1) :=
  fun i => if h : i.val<n then ⟨i.val,by omega⟩
    else if i.val=n then Fin.last (n+m)
    else ⟨i.val-1,by have hi := i.isLt; omega⟩

theorem xag_constant_input_assignment (n m : Nat) (x : Assignment n)
    (y : Assignment m) :
    (fun i => joinAssignment (joinAssignment x y) (fun _ : Fin 1 => true)
      (xagConstantInputWires n m i)) =
      joinAssignment (joinAssignment x (fun _ : Fin 1 => true)) y := by
  funext i
  by_cases hi : i.val<n
  · have ha : i.val<n+m := by omega
    have hb : i.val<n+1 := by omega
    simp [xagConstantInputWires,joinAssignment,hi,ha,hb]
  · by_cases he : i.val=n
    · simp [xagConstantInputWires,joinAssignment,he]
    · have hb : ¬ i.val<n+1 := by omega
      have hc : i.val-1<n+m := by have hk := i.isLt; omega
      have hd : ¬ i.val-1<n := by omega
      simp only [xagConstantInputWires,hi,he,dite_false,ite_false,joinAssignment,
        hc,hd,hb,Fin.val_mk]
      apply congrArg y
      apply Fin.ext
      change i.val-1-n = i.val-(n+1)
      omega

def constantInputXagQubo {n k m : Nat} (c : XagSupportCircuit (n+1) k)
    (outputs : Fin m → List (Fin ((n+1)+k))) :
    Quadratic ((n+m)+xagOutputAuxiliaryCount c outputs) :=
  restrictPrimaryQubo (n+m) 1 (xagOutputAuxiliaryCount c outputs)
    (fun _ => true)
    (pullbackPrimaryQubo ((n+m)+1) ((n+1)+m)
      (xagOutputAuxiliaryCount c outputs) (xagConstantInputWires n m)
      (xagOutputQubo c outputs))

theorem constant_input_xag_qubo_eval {n k m : Nat} (c : XagSupportCircuit (n+1) k)
    (outputs : Fin m → List (Fin ((n+1)+k))) (x : Assignment n)
    (y : Assignment m) (a : Assignment (xagOutputAuxiliaryCount c outputs)) :
    (constantInputXagQubo c outputs).eval (joinAssignment (joinAssignment x y) a) =
      (xagOutputQubo c outputs).eval
        (joinAssignment (joinAssignment (joinAssignment x (fun _ : Fin 1 => true)) y) a) := by
  rw [constantInputXagQubo,restrict_primary_qubo_eval,pullback_primary_qubo_eval,
    xag_constant_input_assignment]

theorem constant_input_xag_qubo_encodes {n k m : Nat} (c : XagSupportCircuit (n+1) k)
    (outputs : Fin m → List (Fin ((n+1)+k))) :
    Encodes
      (fun (xy : Assignment n × Assignment m)
        (a : Assignment (xagOutputAuxiliaryCount c outputs)) =>
        (constantInputXagQubo c outputs).eval
          (joinAssignment (joinAssignment xy.1 xy.2) a))
      (fun xy => ∀ i, xy.2 i = xagSupportParity (outputs i)
        (xagEvaluation c (joinAssignment xy.1 (fun _ : Fin 1 => true)))) := by
  have he := xag_output_qubo_encodes_pairs c outputs
  refine ⟨?_,?_⟩
  · intro xy a
    change 0 ≤ (constantInputXagQubo c outputs).eval _
    rw [constant_input_xag_qubo_eval]
    exact he.nonnegative (joinAssignment xy.1 (fun _ : Fin 1 => true),xy.2) a
  · intro xy
    simp only [constant_input_xag_qubo_eval]
    exact he.zero_iff (joinAssignment xy.1 (fun _ : Fin 1 => true),xy.2)

end CryptoQUBO
