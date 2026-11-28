module
public import CryptoQUBO.CurrentCnfOrderedSparseWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_literal_execution_keys_reserved (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used) :
    ∀ key∈(cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.dictionary.keys,
      key∈(cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.used := by
  rw [cnfLiteralExecute]
  split_ifs with hloop
  · exact current_cnf_literal_execution_keys_reserved limit hl eqCandidate nfCandidate
      (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate)
      (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate)
      (current_cnf_literal_head_keys_reserved cursor C limit eqCandidate nfCandidate hk)
  · exact current_cnf_nf_keys_reserved _ _ _ _ hk
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_literal_penalty_frame (limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (x y : String → Bool) (hi : ∀ p∈C,p.2∈cursor.1.used)
    (hf : ∀ name∈(cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C).1.used,x name=y name) :
    cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C x=
      cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C y := by
  rw [cnfLiteralExecute] at hf
  rw [cnfLiteralPenalty]
  conv_rhs => rw [cnfLiteralPenalty]
  split_ifs at hf ⊢ with hloop
  · let next := cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate
    let residual := cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate
    have hh : ∀ name∈next.1.used,x name=y name := by
      intro name hn
      exact hf name (current_cnf_literal_execution_used_mono limit hl eqCandidate nfCandidate next residual name hn)
    have hr : ∀ p∈residual,p.2∈next.1.used := by
      intro p hp
      rw [current_cnf_literal_head_used]
      apply current_cnf_source_split_used_mono
      rcases List.mem_append.mp hp with old | fresh
      · exact List.mem_cons_of_mem _ (hi p (List.mem_of_mem_drop old))
      · have he : p=(false,pesFreshName cursor.1.used (eqCandidate cursor.1.counter)) := by simpa using fresh
        subst p;exact List.mem_cons_self
    exact congrArg₂ (fun a b : Int => a+b)
      (current_cnf_literal_head_penalty_frame cursor C limit eqCandidate nfCandidate x y hi hh)
      (current_cnf_literal_penalty_frame limit hl eqCandidate nfCandidate next residual x y hr hf)
  · exact current_cnf_literal_nf_penalty_frame cursor C nfCandidate x y hi hf
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

def cnfFamilyExecute (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) :
    (PesTaggedCallerState × PesNamedSparseState String) → List (List (Bool × String)) →
      PesTaggedCallerState × PesNamedSparseState String
  | cursor,[] => cursor
  | cursor,C::rest => cnfFamilyExecute limit hl eqCandidate nfCandidate
      (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C) rest

def cnfFamilyPenalty (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) :
    (PesTaggedCallerState × PesNamedSparseState String) → List (List (Bool × String)) → (String → Bool) → Int
  | _,[],_ => 0
  | cursor,C::rest,x => cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C x+
      cnfFamilyPenalty limit hl eqCandidate nfCandidate
        (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C) rest x

theorem current_cnf_family_used_mono (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String))) :
    ∀ name∈cursor.1.used,name∈(cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.used := by
  induction rows generalizing cursor with
  | nil => intro name hn;exact hn
  | cons C rest ih =>
    intro name hn
    exact ih _ name (current_cnf_literal_execution_used_mono limit hl eqCandidate nfCandidate cursor C name hn)

theorem current_cnf_family_keys_reserved (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hk : ∀ key∈cursor.1.dictionary.keys,key∈cursor.1.used) :
    ∀ key∈(cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.dictionary.keys,
      key∈(cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.used := by
  induction rows generalizing cursor with
  | nil => exact hk
  | cons C rest ih => exact ih _ (current_cnf_literal_execution_keys_reserved limit hl eqCandidate nfCandidate cursor C hk)

theorem current_cnf_family_penalty_nonnegative (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (x : String → Bool) (hn : ∀ C∈rows,2≤C.length) :
    0≤cnfFamilyPenalty limit hl eqCandidate nfCandidate cursor rows x := by
  induction rows generalizing cursor with
  | nil => exact le_refl 0
  | cons C rest ih =>
    exact add_nonneg (current_cnf_literal_penalty_nonnegative limit hl eqCandidate nfCandidate cursor C x (hn C List.mem_cons_self))
      (ih _ (fun row hr => hn row (List.mem_cons_of_mem _ hr)))

theorem current_cnf_family_penalty_sound (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (x : String → Bool) (hn : ∀ C∈rows,2≤C.length)
    (hz : cnfFamilyPenalty limit hl eqCandidate nfCandidate cursor rows x=0) :
    ∀ C∈rows,CnfSourceClause C x := by
  induction rows generalizing cursor with
  | nil => simp
  | cons C rest ih =>
    have hc := current_cnf_literal_penalty_nonnegative limit hl eqCandidate nfCandidate cursor C x (hn C List.mem_cons_self)
    have ht := current_cnf_family_penalty_nonnegative limit hl eqCandidate nfCandidate
      (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C) rest x (fun row hr => hn row (List.mem_cons_of_mem _ hr))
    change cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C x+_=0 at hz
    have hcz : cnfLiteralPenalty limit hl eqCandidate nfCandidate cursor C x=0 := by omega
    have htz : cnfFamilyPenalty limit hl eqCandidate nfCandidate
        (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C) rest x=0 := by omega
    intro row hr
    rcases List.mem_cons.mp hr with he | tail
    · subst row;exact current_cnf_literal_penalty_sound limit hl eqCandidate nfCandidate cursor C x (hn C List.mem_cons_self) hcz
    · exact ih _ (fun row hr => hn row (List.mem_cons_of_mem _ hr)) htz row tail

end CryptoQUBO
