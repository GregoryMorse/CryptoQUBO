module
public import CryptoQUBO.IndexedFamily
@[expose] public section
namespace CryptoQUBO

structure CompiledConstraint (n : Nat) where
  auxiliaryCount : Nat
  qubo : Quadratic (n+auxiliaryCount)
  relation : Assignment n → Prop
  certificate : Encodes
    (fun (x : Assignment n) (s : Assignment auxiliaryCount) =>
      qubo.eval (joinAssignment x s)) relation

abbrev constraintFamilyAuxiliaryCount {n : Nat} :
    List (CompiledConstraint n) → Nat
  | [] => 0
  | c::cs => c.auxiliaryCount + constraintFamilyAuxiliaryCount cs

def constraintFamilyTerms {n : Nat} :
    (cs : List (CompiledConstraint n)) →
      List (QTerm (n+constraintFamilyAuxiliaryCount cs))
  | [] => []
  | c::cs =>
    reindexTerms
      (familyLeftWires n c.auxiliaryCount (constraintFamilyAuxiliaryCount cs))
      (quadraticTermList c.qubo) ++
    reindexTerms
      (familyTailWires n c.auxiliaryCount (constraintFamilyAuxiliaryCount cs))
      (constraintFamilyTerms cs)

def constraintFamilyQubo {n : Nat} (cs : List (CompiledConstraint n)) :
    Quadratic (n+constraintFamilyAuxiliaryCount cs) :=
  termsCompile (constraintFamilyTerms cs)

theorem constraint_family_qubo_join {n : Nat} (c : CompiledConstraint n)
    (cs : List (CompiledConstraint n)) (x : Assignment n)
    (s : Assignment c.auxiliaryCount)
    (t : Assignment (constraintFamilyAuxiliaryCount cs)) :
    (constraintFamilyQubo (c::cs)).eval
        (joinAssignment x (joinAssignment s t)) =
      c.qubo.eval (joinAssignment x s) +
      (constraintFamilyQubo cs).eval (joinAssignment x t) := by
  simp only [constraintFamilyQubo,termsCompile_correct]
  rw [constraintFamilyTerms,termsEval_append,reindex_terms_eval,reindex_terms_eval,
    family_left_wires_assignment,family_tail_wires_assignment,
    quadratic_term_list_eval]

theorem constraint_family_encodes {n : Nat} (cs : List (CompiledConstraint n)) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (constraintFamilyAuxiliaryCount cs)) =>
        (constraintFamilyQubo cs).eval (joinAssignment x s))
      (fun x => ∀ c ∈ cs, c.relation x) := by
  induction cs with
  | nil =>
    refine ⟨?_,?_⟩
    · intro x s
      simp [constraintFamilyQubo,constraintFamilyTerms,termsCompile_correct,termsEval]
    · intro x
      constructor
      · intro _ c hc
        cases hc
      · intro _
        exact ⟨fun _ => false,by
          simp [constraintFamilyQubo,constraintFamilyTerms,termsCompile_correct,termsEval]⟩
  | cons c cs ih =>
    refine ⟨?_,?_⟩
    · intro x s
      change 0 ≤ (constraintFamilyQubo (c::cs)).eval (joinAssignment x s)
      let a : Assignment c.auxiliaryCount :=
        fun i => s (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
      let b : Assignment (constraintFamilyAuxiliaryCount cs) :=
        fun i => s (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
      have hs : joinAssignment a b = s := join_assignment_split _ _ s
      have ha := c.certificate.nonnegative x a
      have hb := ih.nonnegative x b
      rw [← hs,constraint_family_qubo_join]
      omega
    · intro x
      constructor
      · rintro ⟨s,hs⟩
        let a : Assignment c.auxiliaryCount :=
          fun i => s (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
        let b : Assignment (constraintFamilyAuxiliaryCount cs) :=
          fun i => s (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
        have hs' : joinAssignment a b = s := join_assignment_split _ _ s
        rw [← hs',constraint_family_qubo_join] at hs
        have ha := c.certificate.nonnegative x a
        have hb := ih.nonnegative x b
        have hca := (c.certificate.zero_iff x).mp ⟨a,by omega⟩
        have hcb := (ih.zero_iff x).mp ⟨b,by omega⟩
        intro d hd
        rcases List.mem_cons.mp hd with he | ht
        · subst d; exact hca
        · exact hcb d ht
      · intro hx
        obtain ⟨a,ha⟩ := (c.certificate.zero_iff x).mpr (hx c (by simp))
        obtain ⟨b,hb⟩ := (ih.zero_iff x).mpr
          (by intro d hd; exact hx d (by simp [hd]))
        exact ⟨joinAssignment a b,by rw [constraint_family_qubo_join,ha,hb]; rfl⟩

theorem constraint_family_auxiliary_count {n : Nat} (cs : List (CompiledConstraint n)) :
    constraintFamilyAuxiliaryCount cs = (cs.map (fun c => c.auxiliaryCount)).sum := by
  induction cs with
  | nil => rfl
  | cons c cs ih => simp [constraintFamilyAuxiliaryCount,ih]

def reassociatePrimaryWires (n k m : Nat) : Fin ((n+k)+m) → Fin (n+(k+m)) :=
  fun i => ⟨i.val,by have hi := i.isLt; omega⟩

theorem reassociate_primary_assignment (n k m : Nat) (x : Assignment n)
    (r : Assignment k) (s : Assignment m) :
    (fun i => joinAssignment x (joinAssignment r s) (reassociatePrimaryWires n k m i)) =
      joinAssignment (joinAssignment x r) s := by
  funext i
  by_cases hn : i.val < n
  · have hnk : i.val < n+k := by omega
    simp [reassociatePrimaryWires,joinAssignment,hn,hnk]
  · by_cases hnk : i.val < n+k
    · have hk : i.val-n < k := by omega
      simp [reassociatePrimaryWires,joinAssignment,hn,hnk,hk]
    · have hk : ¬ i.val-n < k := by omega
      simp [reassociatePrimaryWires,joinAssignment,hn,hnk,hk]
      apply congrArg s
      apply Fin.ext
      change i.val-n-k = i.val-(n+k)
      omega

def existentialPrimaryQubo (n k m : Nat) (q : Quadratic ((n+k)+m)) :
    Quadratic (n+(k+m)) :=
  termsCompile (reindexTerms (reassociatePrimaryWires n k m) (quadraticTermList q))

theorem existential_primary_qubo_eval (n k m : Nat) (q : Quadratic ((n+k)+m))
    (x : Assignment n) (r : Assignment k) (s : Assignment m) :
    (existentialPrimaryQubo n k m q).eval
      (joinAssignment x (joinAssignment r s)) =
      q.eval (joinAssignment (joinAssignment x r) s) := by
  rw [existentialPrimaryQubo,termsCompile_correct,reindex_terms_eval,
    reassociate_primary_assignment,quadratic_term_list_eval]

theorem existential_primary_encodes (n k m : Nat)
    (q : Quadratic ((n+k)+m)) (relation : Assignment (n+k) → Prop)
    (he : Encodes
      (fun (z : Assignment (n+k)) (s : Assignment m) =>
        q.eval (joinAssignment z s)) relation) :
    Encodes
      (fun (x : Assignment n) (a : Assignment (k+m)) =>
        (existentialPrimaryQubo n k m q).eval (joinAssignment x a))
      (fun x => ∃ r : Assignment k, relation (joinAssignment x r)) := by
  refine ⟨?_,?_⟩
  · intro x a
    change 0 ≤ (existentialPrimaryQubo n k m q).eval (joinAssignment x a)
    let r : Assignment k := fun i => a (inputIndex k m i)
    let s : Assignment m := fun i => a (auxIndex k m i)
    have ha : joinAssignment r s = a := join_assignment_split _ _ a
    rw [← ha,existential_primary_qubo_eval]
    exact he.nonnegative (joinAssignment x r) s
  · intro x
    constructor
    · rintro ⟨a,ha⟩
      let r : Assignment k := fun i => a (inputIndex k m i)
      let s : Assignment m := fun i => a (auxIndex k m i)
      have heq : joinAssignment r s = a := join_assignment_split _ _ a
      rw [← heq,existential_primary_qubo_eval] at ha
      exact ⟨r,(he.zero_iff (joinAssignment x r)).mp ⟨s,ha⟩⟩
    · rintro ⟨r,hr⟩
      obtain ⟨s,hs⟩ := (he.zero_iff (joinAssignment x r)).mpr hr
      exact ⟨joinAssignment r s,by rw [existential_primary_qubo_eval]; exact hs⟩


def pullbackPrimaryWires (n k m : Nat) (w : Fin k → Fin n) :
    Fin (k+m) → Fin (n+m) :=
  fun i => if h : i.val < k then inputIndex n m (w ⟨i.val,h⟩)
    else auxIndex n m ⟨i.val-k,by have hi := i.isLt; omega⟩

theorem pullback_primary_assignment (n k m : Nat) (w : Fin k → Fin n)
    (x : Assignment n) (s : Assignment m) :
    (fun i => joinAssignment x s (pullbackPrimaryWires n k m w i)) =
      joinAssignment (fun i => x (w i)) s := by
  funext i
  by_cases hi : i.val < k
  · simp [pullbackPrimaryWires,hi,joinAssignment,inputIndex]
  · have hn : ¬ n+(i.val-k) < n := by omega
    simp [pullbackPrimaryWires,hi,joinAssignment,auxIndex,hn]

def pullbackPrimaryQubo (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) : Quadratic (n+m) :=
  termsCompile (reindexTerms (pullbackPrimaryWires n k m w) (quadraticTermList q))

theorem pullback_primary_qubo_eval (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (x : Assignment n) (s : Assignment m) :
    (pullbackPrimaryQubo n k m w q).eval (joinAssignment x s) =
      q.eval (joinAssignment (fun i => x (w i)) s) := by
  rw [pullbackPrimaryQubo,termsCompile_correct,reindex_terms_eval,
    pullback_primary_assignment,quadratic_term_list_eval]

theorem pullback_primary_encodes (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (relation : Assignment k → Prop)
    (he : Encodes (fun (z : Assignment k) (s : Assignment m) =>
      q.eval (joinAssignment z s)) relation) :
    Encodes (fun (x : Assignment n) (s : Assignment m) =>
      (pullbackPrimaryQubo n k m w q).eval (joinAssignment x s))
      (fun x => relation (fun i => x (w i))) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (pullbackPrimaryQubo n k m w q).eval (joinAssignment x s)
    rw [pullback_primary_qubo_eval]
    exact he.nonnegative (fun i => x (w i)) s
  · intro x
    simp only [pullback_primary_qubo_eval]
    exact he.zero_iff (fun i => x (w i))


def pullbackCompiledConstraint {n k : Nat} (w : Fin k → Fin n)
    (c : CompiledConstraint k) : CompiledConstraint n where
  auxiliaryCount := c.auxiliaryCount
  qubo := pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo
  relation := fun x => c.relation (fun i => x (w i))
  certificate := pullback_primary_encodes n k c.auxiliaryCount w c.qubo
    c.relation c.certificate

def flipCompiledConstraint {n : Nat} (flags : Assignment n)
    (c : CompiledConstraint n) : CompiledConstraint n where
  auxiliaryCount := c.auxiliaryCount
  qubo := flipInputQubo n c.auxiliaryCount flags c.qubo
  relation := fun x => c.relation (clauseLiteralAssignment flags x)
  certificate := flip_input_encodes n c.auxiliaryCount flags c.qubo
    c.relation c.certificate

theorem constraint_family_of_fn_relation {n k : Nat}
    (cs : Fin k → CompiledConstraint n) (x : Assignment n) :
    (∀ c ∈ List.ofFn cs, c.relation x) ↔ ∀ i, (cs i).relation x := by
  constructor
  · intro h i
    exact h (cs i) (List.mem_ofFn.mpr ⟨i,rfl⟩)
  · intro h c hc
    obtain ⟨i,hi⟩ := List.mem_ofFn.mp hc
    subst c
    exact h i

end CryptoQUBO
