module
public import CryptoQUBO.XagNode
public import CryptoQUBO.ObservedCircuit
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def xagConstraints {n : Nat} :
    {k : Nat} → XagSupportCircuit n k → List (CompiledConstraint (n+k))
  | _,.empty => []
  | _,.append prior g =>
    xagSupportNodeConstraint g ::
      (xagConstraints prior).map (pullbackCompiledConstraint Fin.castSucc)

theorem xag_constraints_relation {n k : Nat} (c : XagSupportCircuit n k)
    (z : Assignment (n+k)) :
    (∀ q ∈ xagConstraints c, q.relation z) ↔ XagCircuitRelation c z := by
  induction c with
  | empty => simp [xagConstraints,XagCircuitRelation]
  | @append k prior g ih =>
    rw [xagConstraints,List.forall_mem_cons]
    have ht := lifted_constraint_family_relation (xagConstraints prior) z
    have hi := ih (circuitPrefixAssignment z)
    constructor
    · rintro ⟨hg,hp⟩
      exact ⟨hi.mp (ht.mp hp),hg⟩
    · rintro ⟨hp,hg⟩
      exact ⟨hg,ht.mpr (hi.mpr hp)⟩

abbrev xagStateAuxiliaryCount {n k : Nat} (c : XagSupportCircuit n k) :=
  constraintFamilyAuxiliaryCount (xagConstraints c)

def xagStateQubo {n k : Nat} (c : XagSupportCircuit n k) :
    Quadratic ((n+k)+xagStateAuxiliaryCount c) :=
  constraintFamilyQubo (xagConstraints c)

theorem xag_state_qubo_encodes {n k : Nat} (c : XagSupportCircuit n k) :
    Encodes
      (fun (z : Assignment (n+k)) (s : Assignment (xagStateAuxiliaryCount c)) =>
        (xagStateQubo c).eval (joinAssignment z s))
      (fun z => z = xagEvaluation c (circuitInitialAssignment n k z)) := by
  have he := constraint_family_encodes (xagConstraints c)
  refine ⟨he.nonnegative,?_⟩
  intro z
  exact (he.zero_iff z).trans
    ((xag_constraints_relation c z).trans (xag_relation_iff_evaluation c z))

def xagOutputConstraint (n k m : Nat) (i : Fin m) (support : List (Fin (n+k))) :
    CompiledConstraint ((n+k)+m) :=
  circuitGateConstraint (auxIndex (n+k) m i)
    { kind:=.xorGate, arity:=support.length,
      inputWires:=fun j => inputIndex (n+k) m (support.get j),
      negations:=fun _ => false }

theorem xag_output_constraint_relation (n k m : Nat) (i : Fin m)
    (support : List (Fin (n+k))) (z : Assignment (n+k)) (y : Assignment m) :
    (xagOutputConstraint n k m i support).relation (joinAssignment z y) ↔
      y i = xagSupportParity support z := by
  rw [xagOutputConstraint,circuit_gate_constraint_relation]
  simp only [joinAssignment_aux]
  have he : circuitGateValue
      { kind:=.xorGate,arity:=support.length,
        inputWires:=fun j => inputIndex (n+k) m (support.get j),
        negations:=fun _ => false } (joinAssignment z y) =
      circuitGateValue (xagParityCircuitGate support) z := by
    simp only [circuitGateValue,joinAssignment_input,xagParityCircuitGate]
  rw [he,xag_parity_circuit_gate_value]

def xagOutputConstraints {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) : List (CompiledConstraint ((n+k)+m)) :=
  (xagConstraints c).map (pullbackCompiledConstraint (inputIndex (n+k) m)) ++
    List.ofFn (fun i => xagOutputConstraint n k m i (outputs i))

theorem xag_output_constraints_relation {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (z : Assignment (n+k)) (y : Assignment m) :
    (∀ q ∈ xagOutputConstraints c outputs, q.relation (joinAssignment z y)) ↔
      XagCircuitRelation c z ∧ ∀ i, y i = xagSupportParity (outputs i) z := by
  rw [xagOutputConstraints,List.forall_mem_append,pullback_constraint_list_relation,
    constraint_family_of_fn_relation]
  simp only [joinAssignment_input,xag_output_constraint_relation]
  rw [xag_constraints_relation]

def xagOutputStateQubo {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) :
    Quadratic (((n+m)+k)+constraintFamilyAuxiliaryCount (xagOutputConstraints c outputs)) :=
  pullbackPrimaryQubo ((n+m)+k) ((n+k)+m)
    (constraintFamilyAuxiliaryCount (xagOutputConstraints c outputs))
    (reorderCircuitObservableWires n k m)
    (constraintFamilyQubo (xagOutputConstraints c outputs))

theorem xag_output_state_qubo_eval {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (x : Assignment n)
    (r : Assignment k) (y : Assignment m)
    (s : Assignment (constraintFamilyAuxiliaryCount (xagOutputConstraints c outputs))) :
    (xagOutputStateQubo c outputs).eval
      (joinAssignment (joinAssignment (joinAssignment x y) r) s) =
      (constraintFamilyQubo (xagOutputConstraints c outputs)).eval
        (joinAssignment (joinAssignment (joinAssignment x r) y) s) := by
  rw [xagOutputStateQubo,pullback_primary_qubo_eval,
    reorder_circuit_observable_assignment]

abbrev xagOutputAuxiliaryCount {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) :=
  k+constraintFamilyAuxiliaryCount (xagOutputConstraints c outputs)

def xagOutputQubo {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) :
    Quadratic ((n+m)+xagOutputAuxiliaryCount c outputs) :=
  existentialPrimaryQubo (n+m) k
    (constraintFamilyAuxiliaryCount (xagOutputConstraints c outputs))
    (xagOutputStateQubo c outputs)

theorem xag_output_zero_projection {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (x : Assignment n) (y : Assignment m) :
    (∃ r : Assignment k, ∀ q ∈ xagOutputConstraints c outputs,
      q.relation (joinAssignment (joinAssignment x r) y)) ↔
      ∀ i, y i = xagSupportParity (outputs i) (xagEvaluation c x) := by
  constructor
  · rintro ⟨r,hr⟩
    obtain ⟨hc,ho⟩ := (xag_output_constraints_relation c outputs _ _).mp hr
    have hinit : circuitInitialAssignment n k (joinAssignment x r) = x := by
      funext i
      exact joinAssignment_input x r i
    have he := (xag_relation_iff_evaluation c _).mp hc
    rw [hinit] at he
    simpa only [he] using ho
  · intro hy
    let r : Assignment k := fun i => xagEvaluation c x (auxIndex n k i)
    have he : joinAssignment x r = xagEvaluation c x := by
      have hs := join_assignment_split n k (xagEvaluation c x)
      have hi := xag_evaluation_initial c x
      change (fun i => xagEvaluation c x (inputIndex n k i)) = x at hi
      rw [hi] at hs
      exact hs
    refine ⟨r,?_⟩
    apply (xag_output_constraints_relation c outputs _ _).mpr
    rw [he]
    exact ⟨xag_evaluation_relation c x,hy⟩

theorem xag_output_qubo_encodes_pairs {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) :
    Encodes
      (fun (xy : Assignment n × Assignment m)
        (a : Assignment (xagOutputAuxiliaryCount c outputs)) =>
        (xagOutputQubo c outputs).eval (joinAssignment (joinAssignment xy.1 xy.2) a))
      (fun xy => ∀ i, xy.2 i = xagSupportParity (outputs i) (xagEvaluation c xy.1)) := by
  have he := constraint_family_encodes (xagOutputConstraints c outputs)
  refine ⟨?_,?_⟩
  · intro xy a
    change 0 ≤ (xagOutputQubo c outputs).eval (joinAssignment (joinAssignment xy.1 xy.2) a)
    let r : Assignment k := fun i =>
      a (inputIndex k (constraintFamilyAuxiliaryCount (xagOutputConstraints c outputs)) i)
    let s : Assignment (constraintFamilyAuxiliaryCount (xagOutputConstraints c outputs)) :=
      fun i => a (auxIndex k (constraintFamilyAuxiliaryCount (xagOutputConstraints c outputs)) i)
    have ha : joinAssignment r s = a := join_assignment_split _ _ a
    rw [← ha,xagOutputQubo,existential_primary_qubo_eval,xag_output_state_qubo_eval]
    exact he.nonnegative (joinAssignment (joinAssignment xy.1 r) xy.2) s
  · intro xy
    constructor
    · rintro ⟨a,ha⟩
      let r : Assignment k := fun i =>
        a (inputIndex k (constraintFamilyAuxiliaryCount (xagOutputConstraints c outputs)) i)
      let s : Assignment (constraintFamilyAuxiliaryCount (xagOutputConstraints c outputs)) :=
        fun i => a (auxIndex k (constraintFamilyAuxiliaryCount (xagOutputConstraints c outputs)) i)
      have hb : joinAssignment r s = a := join_assignment_split _ _ a
      rw [← hb,xagOutputQubo,existential_primary_qubo_eval,xag_output_state_qubo_eval] at ha
      have hr := (he.zero_iff _).mp ⟨s,ha⟩
      exact (xag_output_zero_projection c outputs xy.1 xy.2).mp ⟨r,hr⟩
    · intro hy
      obtain ⟨r,hr⟩ := (xag_output_zero_projection c outputs xy.1 xy.2).mpr hy
      obtain ⟨s,hs⟩ := (he.zero_iff _).mpr hr
      exact ⟨joinAssignment r s,by
        rw [xagOutputQubo,existential_primary_qubo_eval,xag_output_state_qubo_eval]
        exact hs⟩


theorem xag_output_qubo_encodes_assignments {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) :
    Encodes
      (fun (z : Assignment (n+m)) (a : Assignment (xagOutputAuxiliaryCount c outputs)) =>
        (xagOutputQubo c outputs).eval (joinAssignment z a))
      (fun z => ∀ i, z (auxIndex n m i) =
        xagSupportParity (outputs i)
          (xagEvaluation c (fun j => z (inputIndex n m j)))) := by
  have he := xag_output_qubo_encodes_pairs c outputs
  refine ⟨?_,?_⟩
  · intro z a
    have hn := he.nonnegative
      (fun i => z (inputIndex n m i),fun i => z (auxIndex n m i)) a
    change 0 ≤ (xagOutputQubo c outputs).eval
      (joinAssignment (joinAssignment (fun i => z (inputIndex n m i))
        (fun i => z (auxIndex n m i))) a) at hn
    rw [join_assignment_split] at hn
    exact hn
  · intro z
    have hz := he.zero_iff
      (fun i => z (inputIndex n m i),fun i => z (auxIndex n m i))
    change (∃ a, (xagOutputQubo c outputs).eval
      (joinAssignment (joinAssignment (fun i => z (inputIndex n m i))
        (fun i => z (auxIndex n m i))) a) = 0) ↔ _ at hz
    rw [join_assignment_split] at hz
    exact hz

def fixedXagOutputQubo {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (target : Assignment m) :
    Quadratic (n+xagOutputAuxiliaryCount c outputs) :=
  restrictPrimaryQubo n m (xagOutputAuxiliaryCount c outputs) target
    (xagOutputQubo c outputs)

theorem fixed_xag_output_encodes {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (target : Assignment m) :
    Encodes
      (fun (x : Assignment n) (a : Assignment (xagOutputAuxiliaryCount c outputs)) =>
        (fixedXagOutputQubo c outputs target).eval (joinAssignment x a))
      (fun x => ∀ i, target i = xagSupportParity (outputs i) (xagEvaluation c x)) := by
  have he := restrict_primary_encodes n m (xagOutputAuxiliaryCount c outputs) target
    (xagOutputQubo c outputs) _
    (xag_output_qubo_encodes_assignments c outputs)
  simpa only [fixedXagOutputQubo,joinAssignment_input,joinAssignment_aux] using he

theorem circuit_gate_auxiliary_count {n : Nat} (output : Fin n) (g : CircuitGate n) :
    (circuitGateConstraint output g).auxiliaryCount =
      (circuitLocalGateConstraint g.kind g.arity).auxiliaryCount := by rfl

theorem circuit_auxiliary_count_append {n k : Nat} (c : BooleanCircuit n k)
    (g : CircuitGate (n+k)) :
    circuitAuxiliaryCount (c.append g) =
      (circuitLocalGateConstraint g.kind g.arity).auxiliaryCount+circuitAuxiliaryCount c := by
  change (circuitGateConstraint (Fin.last _) (liftCircuitGate g)).auxiliaryCount +
    constraintFamilyAuxiliaryCount
      ((circuitConstraints c).map (pullbackCompiledConstraint Fin.castSucc)) = _
  rw [circuit_gate_auxiliary_count,pullback_constraint_auxiliary_count]
  rfl

theorem circuit_local_xor_auxiliary_count (k : Nat) :
    (circuitLocalGateConstraint .xorGate k).auxiliaryCount = registerWidth (k/2) := by
  cases k with
  | zero => rfl
  | succ k =>
    cases k with
    | zero => rfl
    | succ k =>
      cases k <;> rfl

theorem xag_support_node_auxiliary_count {n : Nat} (g : XagSupportGate n) :
    (xagSupportNodeConstraint g).auxiliaryCount =
      2+registerWidth (g.leftSupport.length/2)+registerWidth (g.rightSupport.length/2) := by
  change 2+circuitAuxiliaryCount (xagSupportNodeCircuit g) = _
  rw [xagSupportNodeCircuit,circuit_auxiliary_count_append,
    circuit_auxiliary_count_append,circuit_auxiliary_count_append]
  simp only [liftCircuitGate,xagParityCircuitGate,xagBinaryAndCircuitGate,
    circuit_local_binary_and_count,circuit_local_xor_auxiliary_count,
    circuitAuxiliaryCount,circuitConstraints,constraintFamilyAuxiliaryCount]
  omega

def xagRegisterCount {n : Nat} : {k : Nat} → XagSupportCircuit n k → Nat
  | _,.empty => 0
  | _,.append prior g =>
    registerWidth (g.leftSupport.length/2)+registerWidth (g.rightSupport.length/2) +
      xagRegisterCount prior

theorem xag_state_auxiliary_count {n k : Nat} (c : XagSupportCircuit n k) :
    xagStateAuxiliaryCount c = 2*k+xagRegisterCount c := by
  induction c with
  | empty => rfl
  | @append k prior g ih =>
    change (xagSupportNodeConstraint g).auxiliaryCount +
      constraintFamilyAuxiliaryCount
        ((xagConstraints prior).map (pullbackCompiledConstraint Fin.castSucc)) = _
    rw [xag_support_node_auxiliary_count,pullback_constraint_auxiliary_count]
    change _ + xagStateAuxiliaryCount prior = _
    rw [ih,xagRegisterCount]
    omega

theorem constraint_auxiliary_count_of_fn {n m : Nat} (f : Fin m → CompiledConstraint n) :
    constraintFamilyAuxiliaryCount (List.ofFn f) =
      (List.ofFn (fun i => (f i).auxiliaryCount)).sum := by
  rw [constraint_family_auxiliary_count,List.map_ofFn]
  rfl

theorem xag_output_constraint_auxiliary_count (n k m : Nat) (i : Fin m)
    (support : List (Fin (n+k))) :
    (xagOutputConstraint n k m i support).auxiliaryCount =
      registerWidth (support.length/2) := by
  rw [xagOutputConstraint,circuit_gate_auxiliary_count]
  exact circuit_local_xor_auxiliary_count _

theorem xag_output_auxiliary_count {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) :
    xagOutputAuxiliaryCount c outputs =
      3*k+xagRegisterCount c+
        (List.ofFn (fun i => registerWidth ((outputs i).length/2))).sum := by
  change k+constraintFamilyAuxiliaryCount
    ((xagConstraints c).map (pullbackCompiledConstraint (inputIndex (n+k) m)) ++
      List.ofFn (fun i => xagOutputConstraint n k m i (outputs i))) = _
  rw [constraint_auxiliary_count_append,pullback_constraint_auxiliary_count,
    constraint_auxiliary_count_of_fn]
  simp only [xag_output_constraint_auxiliary_count]
  change k+(xagStateAuxiliaryCount c+_) = _
  rw [xag_state_auxiliary_count]
  omega

end CryptoQUBO
