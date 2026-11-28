module
public import CryptoQUBO.IndexedFamily
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def quboLiftWires {n k a : Nat} (wire : Fin k → Fin n) :
    Fin (k+a) → Fin (n+a) :=
  fun i => if hi : i.val<k then inputIndex n a (wire ⟨i.val,hi⟩)
    else auxIndex n a ⟨i.val-k,by have h := i.isLt; omega⟩

theorem qubo_lift_wires_join {n k a : Nat} (wire : Fin k → Fin n)
    (x : Assignment n) (s : Assignment a) :
    (fun i => joinAssignment x s (quboLiftWires wire i))=
      joinAssignment (fun i => x (wire i)) s := by
  funext i
  by_cases hi : i.val<k
  · simp only [quboLiftWires,dite_eq_left hi]
    rw [joinAssignment_input]
    simp only [joinAssignment,dite_eq_left hi]
  · simp only [quboLiftWires,dite_eq_right hi]
    rw [joinAssignment_aux]
    simp only [joinAssignment,dite_eq_right hi]

def quboLiftQubo {n k a : Nat} (wire : Fin k → Fin n) (q : Quadratic (k+a)) :
    Quadratic (n+a) :=
  termsCompile (reindexTerms (quboLiftWires wire) (quadraticTermList q))

theorem qubo_lift_qubo_eval {n k a : Nat} (wire : Fin k → Fin n)
    (q : Quadratic (k+a)) (x : Assignment n) (s : Assignment a) :
    (quboLiftQubo wire q).eval (joinAssignment x s)=
      q.eval (joinAssignment (fun i => x (wire i)) s) := by
  rw [quboLiftQubo,termsCompile_correct,reindex_terms_eval,
    qubo_lift_wires_join,quadratic_term_list_eval]

theorem qubo_lift_qubo_encodes {n k a : Nat} (wire : Fin k → Fin n)
    (q : Quadratic (k+a)) (relation : Assignment k → Prop)
    (he : Encodes (fun (x : Assignment k) (s : Assignment a) => q.eval (joinAssignment x s))
      relation) :
    Encodes (fun (x : Assignment n) (s : Assignment a) =>
      (quboLiftQubo wire q).eval (joinAssignment x s))
      (fun x => relation (fun i => x (wire i))) := by
  refine ⟨?_,?_⟩
  · intro x s
    dsimp only
    rw [qubo_lift_qubo_eval]
    exact he.nonnegative _ _
  · intro x
    simpa only [qubo_lift_qubo_eval] using he.zero_iff (fun i => x (wire i))

theorem qubo_lift_qubo_global_nonnegative {n k a : Nat}
    (wire : Fin k → Fin n) (q : Quadratic (k+a)) (hn : ∀ z, 0≤q.eval z)
    (z : Assignment (n+a)) : 0≤(quboLiftQubo wire q).eval z := by
  rw [quboLiftQubo,termsCompile_correct,reindex_terms_eval,quadratic_term_list_eval]
  exact hn _

def quboSharedPair {n a b : Nat} (p : Quadratic (n+a)) (q : Quadratic (n+b)) :
    Quadratic (n+(a+b)) :=
  termsCompile (reindexTerms (familyLeftWires n a b) (quadraticTermList p) ++
    reindexTerms (familyTailWires n a b) (quadraticTermList q))

theorem qubo_shared_pair_eval {n a b : Nat}
    (p : Quadratic (n+a)) (q : Quadratic (n+b))
    (x : Assignment n) (s : Assignment a) (t : Assignment b) :
    (quboSharedPair p q).eval (joinAssignment x (joinAssignment s t))=
      p.eval (joinAssignment x s)+q.eval (joinAssignment x t) := by
  rw [quboSharedPair,termsCompile_correct,append_terms_eval,
    reindex_terms_eval,reindex_terms_eval,family_left_wires_assignment,
    family_tail_wires_assignment,quadratic_term_list_eval,quadratic_term_list_eval]

theorem qubo_shared_pair_nonnegative {n a b : Nat}
    (p : Quadratic (n+a)) (q : Quadratic (n+b))
    (hp : ∀ x s, 0≤p.eval (joinAssignment x s))
    (hq : ∀ x t, 0≤q.eval (joinAssignment x t))
    (x : Assignment n) (s : Assignment (a+b)) :
    0≤(quboSharedPair p q).eval (joinAssignment x s) := by
  have hs := join_assignment_split a b s
  rw [←hs,qubo_shared_pair_eval]
  have hn := hp x (fun i => s (inputIndex a b i))
  have hm := hq x (fun i => s (auxIndex a b i))
  omega

theorem qubo_shared_pair_zero_iff {n a b : Nat}
    (p : Quadratic (n+a)) (q : Quadratic (n+b))
    (hp : ∀ x s, 0≤p.eval (joinAssignment x s))
    (hq : ∀ x t, 0≤q.eval (joinAssignment x t))
    (x : Assignment n) (s : Assignment a) (t : Assignment b) :
    (quboSharedPair p q).eval (joinAssignment x (joinAssignment s t))=0 ↔
      p.eval (joinAssignment x s)=0 ∧ q.eval (joinAssignment x t)=0 := by
  rw [qubo_shared_pair_eval]
  exact nonnegative_sum_zero_iff _ _ (hp x s) (hq x t)

theorem qubo_shared_pair_encodes {n a b : Nat}
    (p : Quadratic (n+a)) (q : Quadratic (n+b))
    (r s : Assignment n → Prop)
    (hp : Encodes (fun (x : Assignment n) (u : Assignment a) => p.eval (joinAssignment x u)) r)
    (hq : Encodes (fun (x : Assignment n) (v : Assignment b) => q.eval (joinAssignment x v)) s) :
    Encodes
      (fun (x : Assignment n) (uv : Assignment (a+b)) =>
        (quboSharedPair p q).eval (joinAssignment x uv))
      (fun x => r x ∧ s x) := by
  refine ⟨qubo_shared_pair_nonnegative p q hp.nonnegative hq.nonnegative,?_⟩
  intro x
  constructor
  · rintro ⟨uv,hz⟩
    let u : Assignment a := fun i => uv (inputIndex a b i)
    let v : Assignment b := fun i => uv (auxIndex a b i)
    have huv : joinAssignment u v=uv := join_assignment_split a b uv
    rw [←huv] at hz
    have hb := (qubo_shared_pair_zero_iff p q hp.nonnegative hq.nonnegative x u v).mp hz
    exact ⟨(hp.zero_iff x).mp ⟨u,hb.1⟩,(hq.zero_iff x).mp ⟨v,hb.2⟩⟩
  · rintro ⟨hr,hs⟩
    obtain ⟨u,hu⟩ := (hp.zero_iff x).mpr hr
    obtain ⟨v,hv⟩ := (hq.zero_iff x).mpr hs
    refine ⟨joinAssignment u v,?_⟩
    rw [qubo_shared_pair_eval,hu,hv]
    rfl

theorem qubo_shared_pair_global_nonnegative {n a b : Nat}
    (p : Quadratic (n+a)) (q : Quadratic (n+b))
    (hp : ∀ z, 0≤p.eval z) (hq : ∀ z, 0≤q.eval z)
    (z : Assignment (n+(a+b))) : 0≤(quboSharedPair p q).eval z := by
  have hz := join_assignment_split n (a+b) z
  rw [←hz]
  exact qubo_shared_pair_nonnegative p q (fun _ _ => hp _) (fun _ _ => hq _) _ _

end CryptoQUBO
