module
public import CryptoQUBO.Md5OperationQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- A real QUBO family, retaining disjoint auxiliary allocation and all offsets. -/
def md5RunFamilyConstraint {P : Nat} (cs : List (CompiledConstraint P)) : CompiledConstraint P where
  auxiliaryCount := constraintFamilyAuxiliaryCount cs
  qubo := constraintFamilyQubo cs
  relation := fun x => ∀ c ∈ cs, c.relation x
  certificate := constraint_family_encodes cs

/-- One fresh intermediate word is existentially hidden with the family witnesses. -/
def md5RunHideWordConstraint {P : Nat} (cs : List (CompiledConstraint (P+32))) : CompiledConstraint P where
  auxiliaryCount := 32 + constraintFamilyAuxiliaryCount cs
  qubo := existentialPrimaryQubo P 32 _ (constraintFamilyQubo cs)
  relation := fun x => ∃ r : Assignment 32, ∀ c ∈ cs, c.relation (joinAssignment x r)
  certificate := existential_primary_encodes P 32 _ _ _ (constraint_family_encodes cs)

def md5RunRegisters {P : Nat} (x : Assignment P) (a b c d : Fin 32 → Fin P) : Md5Registers :=
  ⟨hashFlatWord 32 (fun i => x (a i)), hashFlatWord 32 (fun i => x (b i)),
   hashFlatWord 32 (fun i => x (c i)), hashFlatWord 32 (fun i => x (d i))⟩

def md5RunMessage {P : Nat} (x : Assignment P) (message : Fin 16 → Fin 32 → Fin P) : Md5Block :=
  fun j => hashFlatWord 32 (fun i => x (message j i))

def md5RunWordEquality {P : Nat} (input out : Fin 32 → Fin P) : CompiledConstraint P :=
  md5RunFamilyConstraint (List.ofFn (fun i : Fin 32 => circuitEqualityConstraint (out i) (input i)))

theorem md5_run_word_equality_relation {P : Nat} (input out : Fin 32 → Fin P) (x : Assignment P) :
    (md5RunWordEquality input out).relation x ↔
      hashFlatWord 32 (fun i => x (out i)) = hashFlatWord 32 (fun i => x (input i)) := by
  change (∀ q ∈ List.ofFn (fun i : Fin 32 => circuitEqualityConstraint (out i) (input i)), q.relation x) ↔ _
  rw [constraint_family_of_fn_relation]
  have flatbit : ∀ (bits : Assignment 32) (i : Fin 32),
      (hashFlatWord 32 bits).getLsbD i.val = bits i :=
    fun bits i => congrFun (hash_flat_word_bits 32 bits) i
  constructor
  · intro hx
    apply BitVec.eq_of_getLsbD_eq_iff.mpr
    intro i hi
    rw [flatbit _ ⟨i, hi⟩, flatbit _ ⟨i, hi⟩]
    exact (circuit_equality_constraint_relation _ _ x).mp (hx ⟨i, hi⟩)
  · intro hx i
    apply (circuit_equality_constraint_relation _ _ x).mpr
    have h := congrArg (fun word : Md5Word => word.getLsbD i.val) hx
    simpa only [flatbit] using h

def md5RunEndConstraint {P : Nat} (a b c d oa ob oc od : Fin 32 → Fin P) : CompiledConstraint P :=
  md5RunFamilyConstraint [md5RunWordEquality a oa, md5RunWordEquality b ob,
    md5RunWordEquality c oc, md5RunWordEquality d od]

theorem md5_run_end_relation {P : Nat} (a b c d oa ob oc od : Fin 32 → Fin P) (x : Assignment P) :
    (md5RunEndConstraint a b c d oa ob oc od).relation x ↔
      md5RunRegisters x oa ob oc od = md5RunRegisters x a b c d := by
  change (∀ q ∈ [md5RunWordEquality a oa, md5RunWordEquality b ob,
    md5RunWordEquality c oc, md5RunWordEquality d od], q.relation x) ↔ _
  simp only [List.forall_mem_cons, md5_run_word_equality_relation]
  constructor
  · rintro ⟨ha, hb, hc, hd, _⟩
    unfold md5RunRegisters
    rw [ha, hb, hc, hd]
  · intro h
    dsimp only [md5RunRegisters] at h
    have ha := congrArg Md5Registers.a h
    have hb := congrArg Md5Registers.b h
    have hc := congrArg Md5Registers.c h
    have hd := congrArg Md5Registers.d h
    dsimp only at ha hb hc hd
    exact ⟨ha, hb, hc, hd, List.forall_mem_nil _⟩

def md5RunOperationConstraint {P : Nat} (b6 : Bool) (op : Md5Operation) (hs : op.shift < 32)
    (a b c d message out : Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := md5OperationAuxiliaryCount b6 op hs a b c d message out
  qubo := md5OperationQubo b6 op hs a b c d message out
  relation := fun x => hashFlatWord 32 (fun i => x (out i)) = md5SourceUpdate op
    (hashFlatWord 32 (fun i => x (a i))) (hashFlatWord 32 (fun i => x (b i)))
    (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
    (hashFlatWord 32 (fun i => x (message i)))
  certificate := md5_operation_qubo_source_encodes b6 op hs a b c d message out

/-- Actual finite run compiler. Each step allocates exactly one new result word;
all other register updates are wire renamings,not fresh unconstrained copies. -/
def md5RunConstraint (b6 : Bool) (ops : List Md5Operation)
    (hs : ∀ op ∈ ops, op.shift < 32) {P : Nat}
    (a b c d : Fin 32 → Fin P) (message : Fin 16 → Fin 32 → Fin P)
    (oa ob oc od : Fin 32 → Fin P) : CompiledConstraint P :=
  match ops with
  | [] => md5RunEndConstraint a b c d oa ob oc od
  | op::ops =>
    let lift := inputIndex P 32
    let step := md5RunOperationConstraint b6 op (hs op (by simp))
      (fun i => lift (a i)) (fun i => lift (b i)) (fun i => lift (c i)) (fun i => lift (d i))
      (fun i => lift (message op.word i)) (auxIndex P 32)
    let tail := md5RunConstraint b6 ops (fun q hq => hs q (by simp [hq]))
      (fun i => lift (d i)) (auxIndex P 32) (fun i => lift (b i)) (fun i => lift (c i))
      (fun j i => lift (message j i))
      (fun i => lift (oa i)) (fun i => lift (ob i)) (fun i => lift (oc i)) (fun i => lift (od i))
    md5RunHideWordConstraint [step, tail]

/-- Complete run witnesses are derived recursively for every input and output.
No assumed model-exactness,reverse implication or existing preimage is needed. -/
theorem md5_run_constraint_relation (b6 : Bool) (ops : List Md5Operation)
    (hs : ∀ op ∈ ops, op.shift < 32) {P : Nat}
    (a b c d : Fin 32 → Fin P) (message : Fin 16 → Fin 32 → Fin P)
    (oa ob oc od : Fin 32 → Fin P) (x : Assignment P) :
    (md5RunConstraint b6 ops hs a b c d message oa ob oc od).relation x ↔
      md5RunRegisters x oa ob oc od = md5SourceRun (md5RunMessage x message) ops (md5RunRegisters x a b c d) := by
  induction ops generalizing P with
  | nil => exact md5_run_end_relation a b c d oa ob oc od x
  | cons op ops ih =>
    rw [md5RunConstraint]
    simp only [md5RunHideWordConstraint, List.forall_mem_cons, md5RunOperationConstraint, ih]
    have hmsg : ∀ r : Assignment 32,
        md5RunMessage (joinAssignment x r) (fun j i => inputIndex P 32 (message j i)) =
          md5RunMessage x message := by
      intro r
      funext j
      change hashFlatWord 32 (fun i => joinAssignment x r (inputIndex P 32 (message j i))) =
        hashFlatWord 32 (fun i => x (message j i))
      simp only [joinAssignment_input]
    simp only [hmsg, md5RunRegisters, joinAssignment_input, joinAssignment_aux]
    constructor
    · rintro ⟨r, hword, htail, _⟩
      rw [hword] at htail
      exact htail
    · intro hrun
      let word := md5SourceUpdate op (hashFlatWord 32 (fun i => x (a i)))
        (hashFlatWord 32 (fun i => x (b i))) (hashFlatWord 32 (fun i => x (c i)))
        (hashFlatWord 32 (fun i => x (d i))) (hashFlatWord 32 (fun i => x (message op.word i)))
      refine ⟨hashWordBits 32 word, hash_word_bits_flat_word 32 word, ?_, List.forall_mem_nil _⟩
      simpa only [hash_word_bits_flat_word, md5SourceRun, md5SourceStep, md5RunMessage, word] using hrun

theorem md5_run_qubo_encodes (b6 : Bool) (ops : List Md5Operation)
    (hs : ∀ op ∈ ops, op.shift < 32) {P : Nat}
    (a b c d : Fin 32 → Fin P) (message : Fin 16 → Fin 32 → Fin P)
    (oa ob oc od : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (md5RunConstraint b6 ops hs a b c d message oa ob oc od).auxiliaryCount) =>
        (md5RunConstraint b6 ops hs a b c d message oa ob oc od).qubo.eval (joinAssignment x s))
      (fun x => md5RunRegisters x oa ob oc od =
        md5SourceRun (md5RunMessage x message) ops (md5RunRegisters x a b c d)) := by
  have he := (md5RunConstraint b6 ops hs a b c d message oa ob oc od).certificate
  exact ⟨he.nonnegative, fun x => (he.zero_iff x).trans
    (md5_run_constraint_relation b6 ops hs a b c d message oa ob oc od x)⟩

/-- Reuse the accepted register-phase simulation for the independent reference. -/
theorem md5_run_qubo_reference_zero (b6 : Bool) (ops : List Md5Operation)
    (hs : ∀ op ∈ ops, op.shift < 32) (hp : md5PhaseCorrect .abcd ops) {P : Nat}
    (a b c d : Fin 32 → Fin P) (message : Fin 16 → Fin 32 → Fin P)
    (oa ob oc od : Fin 32 → Fin P) (x : Assignment P) :
    (∃ s : Assignment (md5RunConstraint b6 ops hs a b c d message oa ob oc od).auxiliaryCount,
      (md5RunConstraint b6 ops hs a b c d message oa ob oc od).qubo.eval (joinAssignment x s) = 0) ↔
      md5RunRegisters x oa ob oc od = md5Normalize (md5PhaseEnd .abcd ops)
        (md5ReferenceRun (md5RunMessage x message) ops (md5RunRegisters x a b c d)) := by
  have href := md5_source_run_phase (md5RunMessage x message) ops .abcd hp (md5RunRegisters x a b c d)
  change md5SourceRun (md5RunMessage x message) ops (md5RunRegisters x a b c d) = _ at href
  exact ((md5_run_qubo_encodes b6 ops hs a b c d message oa ob oc od).zero_iff x).trans (by rw [href])

end CryptoQUBO
