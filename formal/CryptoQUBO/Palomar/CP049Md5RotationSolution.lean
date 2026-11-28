module
public import CryptoQUBO.Md5WordFunctionQubo

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- The two-wire polynomial for the unary XOR equality. -/
def md5RotationUnarySeed : Quadratic 2 :=
  ⟨0, fun _ => 1, fun i j => if i.val < j.val then -2 else 0⟩

theorem md5_rotation_seed_encodes :
    Encodes (fun (x : Assignment 2) (s : Assignment 0) =>
      md5RotationUnarySeed.eval (joinAssignment x s)) (fun x => x 0 = x 1) := by
  have energy (x : Assignment 2) (s : Assignment 0) :
      md5RotationUnarySeed.eval (joinAssignment x s) =
        (if x 0 = x 1 then 0 else 1) := by
    rw [join_zero_assignment]
    cases h0 : x 0 <;> cases h1 : x 1 <;>
      simp [md5RotationUnarySeed, Quadratic.eval, List.ofFn_succ, bit, h0, h1]
  refine ⟨?_, ?_⟩
  · intro x s
    change 0 ≤ md5RotationUnarySeed.eval (joinAssignment x s)
    rw [energy]
    split <;> decide
  · intro x
    constructor
    · rintro ⟨s, h⟩
      rw [energy] at h
      split at h <;> simp_all
    · intro h
      exact ⟨Fin.elim0, by simp only [energy, ite_eq_left h]⟩

def md5RotationUnaryConstraint {P : Nat} (output input : Fin P) : CompiledConstraint P where
  auxiliaryCount := 0
  qubo := pullbackPrimaryQubo P 2 0 (Fin.cases output (fun _ : Fin 1 => input)) md5RotationUnarySeed
  relation := fun z => z output = z input
  certificate := by
    let wires : Fin 2 → Fin P := Fin.cases output (fun _ : Fin 1 => input)
    have first : wires 0 = output := rfl
    have second : wires 1 = input := rfl
    have enc := pullback_primary_encodes P 2 0 wires md5RotationUnarySeed
      (fun z => z 0 = z 1) md5_rotation_seed_encodes
    simpa only [first, second] using enc

theorem md5_rotation_unary_constraint_exact {P : Nat} (output input : Fin P) :
    circuitEqualityConstraint output input = md5RotationUnaryConstraint output input := by
  let raw : Quadratic 2 :=
    flipInputQubo 2 0 (Fin.cases false (fun _ : Fin 1 => false)) (xorOutputQubo 1)
  have coefficients : raw.constant = md5RotationUnarySeed.constant ∧
      (∀ i, raw.linear i = md5RotationUnarySeed.linear i) ∧
      (∀ i j, raw.pair i j = md5RotationUnarySeed.pair i j) := by
    unfold raw
    decide
  have seedFields (a b : Quadratic 2) (hc : a.constant = b.constant)
      (hl : a.linear = b.linear) (hp : a.pair = b.pair) : a = b := by
    cases a; cases b; simp_all
  have seed : raw = md5RotationUnarySeed :=
    seedFields _ _ coefficients.1 (funext coefficients.2.1)
      (funext fun i => funext (coefficients.2.2 i))
  have fields (a b : CompiledConstraint P) (ha : a.auxiliaryCount = b.auxiliaryCount)
      (hq : HEq a.qubo b.qubo) (hr : a.relation = b.relation) : a = b := by
    cases a; cases b
    cases ha; cases eq_of_heq hq; cases hr
    rfl
  refine fields _ _ (circuit_equality_auxiliary_count output input) ?_ ?_
  · let wires : Fin 2 → Fin P := Fin.cases output (fun _ : Fin 1 => input)
    have compiler : circuitEqualityConstraint output input =
        pullbackCompiledConstraint wires
          (flipCompiledConstraint (Fin.cases false (fun _ : Fin 1 => false)) {
            auxiliaryCount := xorOutputAuxiliaryCount 1
            qubo := xorOutputQubo 1
            relation := fun z => z 0 = parity 1 (fun i => z i.succ)
            certificate := xor_output_encodes_assignments 1
          }) := by rfl
    rw [compiler]
    unfold pullbackCompiledConstraint flipCompiledConstraint md5RotationUnaryConstraint
    change HEq (pullbackPrimaryQubo P 2 0 wires raw)
      (pullbackPrimaryQubo P 2 0 wires md5RotationUnarySeed)
    exact heq_of_eq (congrArg (pullbackPrimaryQubo P 2 0 wires) seed)
  · funext z
    exact propext (circuit_equality_constraint_relation _ _ z)

theorem md5_rotation_constraints_exact {P : Nat} (s : Nat) (hs : s < 32)
    (input out : Fin 32 → Fin P) :
    md5RotationConstraints s hs input out =
      List.ofFn (fun i : Fin 32 =>
        md5RotationUnaryConstraint (out i) (input (hashRotateBitIndex 32 s hs i))) := by
  simp only [md5RotationConstraints, md5_rotation_unary_constraint_exact]

theorem md5_rotation_word_layout {P : Nat} (s : Nat) (hs : s < 32)
    (input out : Fin 32 → Fin P) :
    (md5RotationWordConstraint s hs input out).auxiliaryCount = 0 ∧
    HEq (md5RotationWordConstraint s hs input out).qubo
      (constraintFamilyQubo (List.ofFn (fun i : Fin 32 =>
        md5RotationUnaryConstraint (out i) (input (hashRotateBitIndex 32 s hs i))))) ∧
    ∀ x, (md5RotationWordConstraint s hs input out).relation x ↔
      hashFlatWord 32 (fun i => x (out i)) =
        (hashFlatWord 32 (fun i => x (input i))).rotateLeft s := by
  refine ⟨?_, ?_, fun _ => Iff.rfl⟩
  · exact observed_equality_block_auxiliary_count P 32 out
      (fun i => input (hashRotateBitIndex 32 s hs i))
  · have ofRows {cs ds : List (CompiledConstraint P)} (h : cs = ds) :
        HEq (constraintFamilyQubo cs) (constraintFamilyQubo ds) := by
      cases h
      rfl
    exact ofRows (md5_rotation_constraints_exact s hs input out)

end CryptoQUBO
