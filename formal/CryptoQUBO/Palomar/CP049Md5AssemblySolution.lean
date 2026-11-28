module
public import CryptoQUBO.Md5OperationQubo

@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Compiled word components and their exact relations at arbitrary primary wire maps.
    The full records supply the polynomials and their zero-witness certificates. -/
structure Md5OperationComponents where
  wordFunction : {P : Nat} → Md5Kind → (Fin 32 → Fin P) → (Fin 32 → Fin P) →
    (Fin 32 → Fin P) → (Fin 32 → Fin P) → CompiledConstraint P
  wordAddition : {P : Nat} → Bool → (m k : Nat) → 0 < m → m ≤ 2^k →
    (Fin m → Fin 32 → Fin P) → (Fin 32 → Fin P) → CompiledConstraint P
  wordRotation : {P : Nat} → (s : Nat) → s < 32 →
    (Fin 32 → Fin P) → (Fin 32 → Fin P) → CompiledConstraint P
  function_relation : ∀ {P : Nat} (kind : Md5Kind) (b c d out : Fin 32 → Fin P)
      (x : Assignment P),
    (wordFunction kind b c d out).relation x ↔
      hashFlatWord 32 (fun i => x (out i)) =
        md5ReferenceFunction kind (hashFlatWord 32 (fun i => x (b i)))
          (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
  addition_relation : ∀ {P : Nat} (b6 : Bool) (m k : Nat)
      (hm : 0 < m) (hk : m ≤ 2^k) (a : Fin m → Fin 32 → Fin P)
      (out : Fin 32 → Fin P) (x : Assignment P),
    (wordAddition b6 m k hm hk a out).relation x ↔
      hashWordSum 32 m (fun j => hashFlatWord 32 (fun i => x (a j i))) =
        hashFlatWord 32 (fun i => x (out i))
  rotation_relation : ∀ {P : Nat} (s : Nat) (hs : s < 32) (input out : Fin 32 → Fin P)
      (x : Assignment P),
    (wordRotation s hs input out).relation x ↔
      hashFlatWord 32 (fun i => x (out i)) = (hashFlatWord 32 (fun i => x (input i))).rotateLeft s

def md5OperationConstraintsWith (parts : Md5OperationComponents) {P : Nat}
    (b6 : Bool) (op : Md5Operation) (hs : op.shift < 32)
    (a b c d message out : Fin 32 → Fin P) : List (CompiledConstraint ((P+96)+32)) :=
  [parts.wordFunction op.kind (md5LiftExternal b) (md5LiftExternal c)
      (md5LiftExternal d) (md5LiftInternal P 0),
   parts.wordAddition b6 4 2 (by omega) (by decide)
      (md5FourWords (md5LiftInternal P 0) (md5LiftExternal a)
        (auxIndex (P+96) 32) (md5LiftExternal message)) (md5LiftInternal P 1),
   parts.wordRotation op.shift hs (md5LiftInternal P 1) (md5LiftInternal P 2),
   parts.wordAddition b6 2 1 (by omega) (by decide)
      (Fin.cases (md5LiftExternal b) (fun _ => md5LiftInternal P 2)) (md5LiftExternal out)]

theorem md5_operation_constraints_relation_with (parts : Md5OperationComponents) {P : Nat} (b6 : Bool)
    (op : Md5Operation) (hs : op.shift < 32) (a b c d message out : Fin 32 → Fin P)
    (x : Assignment P) (r : Assignment 96) :
    (∀ q ∈ md5OperationConstraintsWith parts b6 op hs a b c d message out,
      q.relation (joinAssignment (joinAssignment x r)
        (hashWordBits 32 (BitVec.ofNat 32 op.addConstant)))) ↔
      md5OperationWordsRelation op a b c d message out x
        (md5OperationWord r 0) (md5OperationWord r 1) (md5OperationWord r 2) := by
  have h0 : ∀ (f a k m : Fin 32 → Fin ((P+96)+32)), md5FourWords f a k m 0 = f := fun _ _ _ _ => rfl
  have h1 : ∀ (f a k m : Fin 32 → Fin ((P+96)+32)), md5FourWords f a k m 1 = a := fun _ _ _ _ => rfl
  have h2 : ∀ (f a k m : Fin 32 → Fin ((P+96)+32)), md5FourWords f a k m 2 = k := fun _ _ _ _ => rfl
  have h3 : ∀ (f a k m : Fin 32 → Fin ((P+96)+32)), md5FourWords f a k m 3 = m := fun _ _ _ _ => rfl
  have ht : ∀ (b r : Fin 32 → Fin ((P+96)+32)),
      Fin.cases b (fun _ : Fin 1 => r) (1 : Fin 2) = r := fun _ _ => rfl
  simp only [md5OperationConstraintsWith, List.forall_mem_cons,
    parts.addition_relation, parts.function_relation,
    parts.rotation_relation, hash_word_sum_four, hash_word_sum_two,
    h0, h1, h2, h3, ht, Fin.cases_zero]
  simp only [md5LiftExternal, md5LiftInternal, joinAssignment_input,
    joinAssignment_aux, hash_word_bits_flat_word]
  constructor
  · rintro ⟨hf, hsum, hrot, hout, _⟩
    exact ⟨hf, hsum, hrot, hout⟩
  · rintro ⟨hf, hsum, hrot, hout⟩
    exact ⟨hf, hsum, hrot, hout, List.forall_mem_nil _⟩

def md5OperationAuxiliaryCountWith (parts : Md5OperationComponents) {P : Nat}
    (b6 : Bool) (op : Md5Operation) (hs : op.shift < 32)
    (a b c d message out : Fin 32 → Fin P) : Nat :=
  96 + constraintFamilyAuxiliaryCount (md5OperationConstraintsWith parts b6 op hs a b c d message out)

def md5OperationQuboWith (parts : Md5OperationComponents) {P : Nat}
    (b6 : Bool) (op : Md5Operation) (hs : op.shift < 32)
    (a b c d message out : Fin 32 → Fin P) :
    Quadratic (P + md5OperationAuxiliaryCountWith parts b6 op hs a b c d message out) :=
  existentialPrimaryQubo P 96 _
    (restrictPrimaryQubo (P+96) 32 _ (hashWordBits 32 (BitVec.ofNat 32 op.addConstant))
      (constraintFamilyQubo (md5OperationConstraintsWith parts b6 op hs a b c d message out)))

theorem md5_operation_qubo_encodes_with (parts : Md5OperationComponents) {P : Nat} (b6 : Bool) (op : Md5Operation)
    (hs : op.shift < 32) (a b c d message out : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (md5OperationAuxiliaryCountWith parts b6 op hs a b c d message out)) =>
        (md5OperationQuboWith parts b6 op hs a b c d message out).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (out i)) = md5ReferenceUpdate op
        (hashFlatWord 32 (fun i => x (a i))) (hashFlatWord 32 (fun i => x (b i)))
        (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
        (hashFlatWord 32 (fun i => x (message i)))) := by
  have family := constraint_family_encodes (md5OperationConstraintsWith parts b6 op hs a b c d message out)
  have restricted := restrict_primary_encodes (P+96) 32 _
    (hashWordBits 32 (BitVec.ofNat 32 op.addConstant)) _ _ family
  have hidden := existential_primary_encodes P 96 _ _ _ restricted
  refine ⟨hidden.nonnegative, ?_⟩
  intro x
  have relation := exists_congr
    (fun r => md5_operation_constraints_relation_with parts b6 op hs a b c d message out x r)
  exact (hidden.zero_iff x).trans
    (relation.trans (md5_operation_internal_witnesses op a b c d message out x))

theorem md5_operation_qubo_source_encodes_with (parts : Md5OperationComponents) {P : Nat} (b6 : Bool) (op : Md5Operation)
    (hs : op.shift < 32) (a b c d message out : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (md5OperationAuxiliaryCountWith parts b6 op hs a b c d message out)) =>
        (md5OperationQuboWith parts b6 op hs a b c d message out).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (out i)) = md5SourceUpdate op
        (hashFlatWord 32 (fun i => x (a i))) (hashFlatWord 32 (fun i => x (b i)))
        (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
        (hashFlatWord 32 (fun i => x (message i)))) := by
  simpa only [md5_source_update op hs] using md5_operation_qubo_encodes_with parts b6 op hs a b c d message out

/-- The exact paper constructors, with the relation parts supplied by the existing proofs. -/
def md5OperationPaperComponents : Md5OperationComponents where
  wordFunction := @md5FunctionWordConstraint
  wordAddition := @md5WordAdditionConstraint
  wordRotation := @md5RotationWordConstraint
  function_relation := fun _ _ _ _ _ _ => Iff.rfl
  addition_relation := @md5_word_addition_relation
  rotation_relation := fun _ _ _ _ _ => Iff.rfl

theorem md5_operation_constraint_list_reassembled {P : Nat} (b6 : Bool) (op : Md5Operation)
    (hs : op.shift < 32) (a b c d message out : Fin 32 → Fin P) :
    md5OperationConstraintsWith md5OperationPaperComponents b6 op hs a b c d message out =
      md5OperationConstraints b6 op hs a b c d message out := rfl

theorem md5_operation_qubo_reassembled {P : Nat} (b6 : Bool) (op : Md5Operation)
    (hs : op.shift < 32) (a b c d message out : Fin 32 → Fin P) :
    HEq (md5OperationQuboWith md5OperationPaperComponents b6 op hs a b c d message out)
      (md5OperationQubo b6 op hs a b c d message out) := HEq.rfl

theorem md5_operation_constraints_relation_reassembled {P : Nat} (b6 : Bool)
    (op : Md5Operation) (hs : op.shift < 32) (a b c d message out : Fin 32 → Fin P)
    (x : Assignment P) (r : Assignment 96) :
    (∀ q ∈ md5OperationConstraints b6 op hs a b c d message out,
      q.relation (joinAssignment (joinAssignment x r)
        (hashWordBits 32 (BitVec.ofNat 32 op.addConstant)))) ↔
      md5OperationWordsRelation op a b c d message out x
        (md5OperationWord r 0) (md5OperationWord r 1) (md5OperationWord r 2) := by
  exact md5_operation_constraints_relation_with md5OperationPaperComponents b6 op hs a b c d message out x r

theorem md5_operation_qubo_source_encodes_reassembled {P : Nat} (b6 : Bool) (op : Md5Operation)
    (hs : op.shift < 32) (a b c d message out : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (md5OperationAuxiliaryCount b6 op hs a b c d message out)) =>
        (md5OperationQubo b6 op hs a b c d message out).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (out i)) = md5SourceUpdate op
        (hashFlatWord 32 (fun i => x (a i))) (hashFlatWord 32 (fun i => x (b i)))
        (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
        (hashFlatWord 32 (fun i => x (message i)))) := by
  exact md5_operation_qubo_source_encodes_with md5OperationPaperComponents b6 op hs a b c d message out

end CryptoQUBO
