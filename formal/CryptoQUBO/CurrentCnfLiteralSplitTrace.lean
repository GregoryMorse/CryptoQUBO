module
public import CryptoQUBO.CurrentCnfImplicationEmission
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- cnf_linalg_solve uses (n-1).bit_length()-1, on its n>=2 domain.
def cnfSourceAuxWidth (n : Nat) : Nat := (n-1).log2

def cnfSourceNfUsed (used : List String) (counter : Int) (C : List (Bool × String))
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) : List String :=
  used++List.ofFn (pesFreshAuxLabels used (nfCandidate C.length counter))

def cnfSourceNfCounter (counter : Int) (C : List (Bool × String)) : Int :=
  counter+(cnfSourceAuxWidth C.length : Int)

def cnfSourceSplitUsed (used : List String) (counter : Int) (C : List (Bool × String))
    (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) : List String :=
  cnfSourceNfUsed (pesFreshName used (eqCandidate counter)::used) (counter+1)
    ((true,pesFreshName used (eqCandidate counter))::C.take (limit-1)) nfCandidate

def cnfSourceSplitCounter (counter : Int) (C : List (Bool × String)) (limit : Nat) : Int :=
  counter+1+(cnfSourceAuxWidth ((C.take (limit-1)).length+1) : Int)

def cnfSourceSplitResidual (used : List String) (counter : Int) (C : List (Bool × String))
    (limit : Nat) (eqCandidate : Int → String) : List (Bool × String) :=
  C.drop (limit-1)++[(false,pesFreshName used (eqCandidate counter))]

-- This is the finite source clause/allocation trace. NF coefficient generation
-- and dictionary insertion remain separate refinements; neither is assumed here.
inductive CnfLiteralSplitTrace (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) :
    List String → Int → List (Bool × String) → List (List (Bool × String)) →
      List String → Int → Prop where
  | stop (used : List String) (counter : Int) (C : List (Bool × String))
      (hstop : C.length≤limit) :
      CnfLiteralSplitTrace limit eqCandidate nfCandidate used counter C [C]
        (cnfSourceNfUsed used counter C nfCandidate) (cnfSourceNfCounter counter C)
  | split (used : List String) (counter : Int) (C : List (Bool × String))
      (rows : List (List (Bool × String))) (finalUsed : List String) (finalCounter : Int)
      (hloop : limit<C.length)
      (tail : CnfLiteralSplitTrace limit eqCandidate nfCandidate
        (cnfSourceSplitUsed used counter C limit eqCandidate nfCandidate)
        (cnfSourceSplitCounter counter C limit)
        (cnfSourceSplitResidual used counter C limit eqCandidate) rows finalUsed finalCounter) :
      CnfLiteralSplitTrace limit eqCandidate nfCandidate used counter C
        (cnfSourceSplitRows (C.take (limit-1)) (pesFreshName used (eqCandidate counter))++rows)
        finalUsed finalCounter

theorem current_cnf_source_head_reserved (front : List (Bool × String)) (eqname : String)
    (used : List String) (hi : ∀ p∈front,p.2∈used) :
    ∀ row∈cnfSourceSplitRows front eqname,∀ p∈row,p.2∈eqname::used := by
  intro row hr p hp
  rcases List.mem_append.mp hr with implication | nf
  · obtain ⟨q,hq,rfl⟩ := List.mem_map.mp implication
    rcases List.mem_cons.mp hp with rfl | second
    · exact List.mem_cons_self
    · have he : p=(!q.1,q.2) := by simpa [cnfSourceImplicationRow] using second
      subst p
      exact List.mem_cons_of_mem _ (hi q hq)
  · have he : row=(true,eqname)::front := by simpa using nf
    subst row
    rcases List.mem_cons.mp hp with rfl | old
    · exact List.mem_cons_self
    · exact List.mem_cons_of_mem _ (hi p old)

theorem current_cnf_source_split_used_mono (used : List String) (counter : Int)
    (C : List (Bool × String)) (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) :
    ∀ name∈pesFreshName used (eqCandidate counter)::used,
      name∈cnfSourceSplitUsed used counter C limit eqCandidate nfCandidate := by
  intro name hn
  exact List.mem_append_left _ hn

theorem current_cnf_source_trace_used_mono (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    {used : List String} {counter : Int} {C : List (Bool × String)}
    {rows : List (List (Bool × String))} {finalUsed : List String} {finalCounter : Int}
    (trace : CnfLiteralSplitTrace limit eqCandidate nfCandidate used counter C rows finalUsed finalCounter) :
    ∀ name∈used,name∈finalUsed := by
  induction trace with
  | stop used counter C hstop => intro name hn;exact List.mem_append_left _ hn
  | split used counter C rows finalUsed finalCounter hloop tail ih =>
    intro name hn
    exact ih name (current_cnf_source_split_used_mono used counter C limit eqCandidate nfCandidate
      name (List.mem_cons_of_mem _ hn))

theorem current_cnf_source_trace_exists (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (used : List String) (counter : Int) (C : List (Bool × String)) :
    ∃ rows finalUsed finalCounter,
      CnfLiteralSplitTrace limit eqCandidate nfCandidate used counter C rows finalUsed finalCounter := by
  have build : ∀ n,∀ used counter C,C.length=n →
      ∃ rows finalUsed finalCounter,
        CnfLiteralSplitTrace limit eqCandidate nfCandidate used counter C rows finalUsed finalCounter := by
    intro n
    induction n using Nat.strong_induction_on with
    | h n ih =>
      intro used counter C hn
      by_cases hloop : limit<C.length
      · have hd : (cnfSourceSplitResidual used counter C limit eqCandidate).length<n := by
          simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
          omega
        obtain ⟨rows,finalUsed,finalCounter,ht⟩ := ih _ hd
          (cnfSourceSplitUsed used counter C limit eqCandidate nfCandidate)
          (cnfSourceSplitCounter counter C limit) _ rfl
        exact ⟨_,_,_,.split used counter C rows finalUsed finalCounter hloop ht⟩
      · exact ⟨_,_,_,.stop used counter C (by omega)⟩
  exact build C.length used counter C rfl

theorem current_cnf_source_trace_sound (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    {used : List String} {counter : Int} {C : List (Bool × String)}
    {rows : List (List (Bool × String))} {finalUsed : List String} {finalCounter : Int}
    (trace : CnfLiteralSplitTrace limit eqCandidate nfCandidate used counter C rows finalUsed finalCounter)
    (x : String → Bool) (hr : ∀ row∈rows,CnfSourceClause row x) : CnfSourceClause C x := by
  induction trace with
  | stop used counter C hstop => exact hr C (List.mem_cons_self)
  | split used counter C rows finalUsed finalCounter hloop tail ih =>
    have he := (current_cnf_source_split_rows _ _ x).mp
      (fun row hm => hr row (List.mem_append_left _ hm))
    have ht := ih (fun row hm => hr row (List.mem_append_right _ hm))
    have hs := (current_cnf_source_split_residual _ _ _ x he).mp ht
    simpa only [List.take_append_drop] using hs

theorem current_cnf_source_trace_complete (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    {used : List String} {counter : Int} {C : List (Bool × String)}
    {rows : List (List (Bool × String))} {finalUsed : List String} {finalCounter : Int}
    (trace : CnfLiteralSplitTrace limit eqCandidate nfCandidate used counter C rows finalUsed finalCounter)
    (original : String → Bool) (hi : ∀ p∈C,p.2∈used) (ho : CnfSourceClause C original) :
    ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      ∀ row∈rows,CnfSourceClause row x := by
  induction trace generalizing original with
  | stop used counter C hstop =>
    exact ⟨original,fun _ _ => rfl,fun row hr => (show row=C from by simpa using hr) ▸ ho⟩
  | split used counter C rows finalUsed finalCounter hloop tail ih =>
    let middle := cnfSourceEqualitySolution C limit used (eqCandidate counter) original
    have hm := current_cnf_source_solution_frame C limit used (eqCandidate counter) original
    have hh := current_cnf_source_solution_head C limit used (eqCandidate counter) original hi
    have hr : CnfSourceClause (cnfSourceSplitResidual used counter C limit eqCandidate) middle :=
      (current_cnf_source_solution_residual C limit used (eqCandidate counter) original hi).mpr ho
    have hi' : ∀ p∈cnfSourceSplitResidual used counter C limit eqCandidate,
        p.2∈cnfSourceSplitUsed used counter C limit eqCandidate nfCandidate := by
      intro p hp
      apply current_cnf_source_split_used_mono
      rcases List.mem_append.mp hp with old | fresh
      · exact List.mem_cons_of_mem _ (hi p (List.mem_of_mem_drop old))
      · have he : p=(false,pesFreshName used (eqCandidate counter)) := by simpa using fresh
        subst p;exact List.mem_cons_self
    obtain ⟨x,hx,ht⟩ := ih middle hi' hr
    refine ⟨x,?_,?_⟩
    · intro name hn
      exact (hx name (current_cnf_source_split_used_mono used counter C limit eqCandidate nfCandidate
        name (List.mem_cons_of_mem _ hn))).trans (hm name hn)
    · intro row hrow
      rcases List.mem_append.mp hrow with before | after
      · unfold CnfSourceClause
        rw [current_pes_split_signed_frame row x middle (fun p hp => hx p.2
          (current_cnf_source_split_used_mono used counter C limit eqCandidate nfCandidate p.2
            (current_cnf_source_head_reserved _ _ used
              (fun p hp => hi p (List.mem_of_mem_take hp)) row before p hp)))]
        exact hh row before
      · exact ht row after

theorem current_cnf_source_trace_projected (limit : Nat) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    {used : List String} {counter : Int} {C : List (Bool × String)}
    {rows : List (List (Bool × String))} {finalUsed : List String} {finalCounter : Int}
    (trace : CnfLiteralSplitTrace limit eqCandidate nfCandidate used counter C rows finalUsed finalCounter)
    (original : String → Bool) (base : Finset String)
    (hb : ∀ name∈base,name∈used) (hi : ∀ p∈C,p.2∈base) :
    (∃ x : String → Bool,(∀ name∈base,x name=original name) ∧
      ∀ row∈rows,CnfSourceClause row x) ↔ CnfSourceClause C original := by
  constructor
  · rintro ⟨x,hx,hr⟩
    have hs := current_cnf_source_trace_sound limit eqCandidate nfCandidate trace x hr
    unfold CnfSourceClause at hs ⊢
    rw [current_pes_split_signed_frame C x original (fun p hp => hx p.2 (hi p hp))] at hs
    exact hs
  · intro ho
    obtain ⟨x,hx,hr⟩ := current_cnf_source_trace_complete limit eqCandidate nfCandidate trace original
      (fun p hp => hb p.2 (hi p hp)) ho
    exact ⟨x,fun name hn => hx name (hb name hn),hr⟩

theorem current_cnf_source_trace_clause_arity (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    {used : List String} {counter : Int} {C : List (Bool × String)}
    {rows : List (List (Bool × String))} {finalUsed : List String} {finalCounter : Int}
    (trace : CnfLiteralSplitTrace limit eqCandidate nfCandidate used counter C rows finalUsed finalCounter)
    (hn : 2≤C.length) : ∀ row∈rows,2≤row.length := by
  induction trace with
  | stop used counter C hstop => intro row hr;simpa using (show row=C from by simpa using hr) ▸ hn
  | split used counter C rows finalUsed finalCounter hloop tail ih =>
    have hr : 2≤(cnfSourceSplitResidual used counter C limit eqCandidate).length := by
      simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
      omega
    intro row hrow
    rcases List.mem_append.mp hrow with before | after
    · rcases List.mem_append.mp before with implication | nf
      · obtain ⟨p,hp,rfl⟩ := List.mem_map.mp implication
        simp [cnfSourceImplicationRow]
      · have he : row=(true,pesFreshName used (eqCandidate counter))::C.take (limit-1) := by
          simpa using nf
        rw [he,List.length_cons,List.length_take]
        omega
    · exact ih hr row after

end CryptoQUBO
