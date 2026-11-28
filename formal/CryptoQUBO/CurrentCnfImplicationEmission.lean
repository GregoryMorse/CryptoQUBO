module
public import CryptoQUBO.CurrentCnfSplitLogic
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Exact max_two_sat_qubo([e,-literal]) update order when the allocated numeric
-- equality id is positive and the source literal id is nonzero.
def cnfSourceImplicationTerms {N : Nat} (eq input : Fin N) (negative : Bool) : List (QTerm N) :=
  if negative then [.product 1 eq input,.linear (-1) eq,.linear (-1) input,.constant 1]
  else [.product (-1) eq input,.linear 1 input]

def cnfSourceImplicationEvents {α : Type} (eq input : α) (negative : Bool) :
    List (PesNamedEmissionEvent α) :=
  if negative then [.inr (1,eq,input),.inr (-1,eq,eq),.inr (-1,input,input),.inl 1]
  else [.inr (-1,eq,input),.inr (1,input,input)]

-- All original branches, including the source's no-update zero-id fallthrough.
def cnfSourceTwoSatEvents {α : Type} (i j : Int) (a b : α) :
    List (PesNamedEmissionEvent α) :=
  if 0<i ∧ 0<j then [.inr (1,a,b),.inr (-1,a,a),.inr (-1,b,b),.inl 1]
  else if i<0 ∧ j<0 then [.inr (1,a,b)]
  else if i<0 then [.inr (-1,a,b),.inr (1,a,a)]
  else if j<0 then [.inr (-1,a,b),.inr (1,b,b)] else []

theorem current_cnf_source_two_sat_implication {α : Type} (i literal : Int)
    (a b : α) (hi : 0<i) (hl : literal≠0) :
    cnfSourceTwoSatEvents i (-literal) a b=
      cnfSourceImplicationEvents a b (decide (literal<0)) := by
  have hni : ¬i<0 := by omega
  by_cases hn : literal<0
  · have hj : 0 < -literal := by omega
    simp [cnfSourceTwoSatEvents,cnfSourceImplicationEvents,hi,hj,hn]
  · have hj : -literal<0 := by omega
    have hnj : ¬0 < -literal := by omega
    have hpos : 0<literal := by omega
    simp [cnfSourceTwoSatEvents,cnfSourceImplicationEvents,hi,hni,hj,hnj,hn,hpos]

def cnfSourceImplicationPenalty (eq input negative : Bool) : Int :=
  bit (Bool.xor input negative)*(1-bit eq)

theorem current_cnf_source_implication_event_map {α : Type} {N : Nat}
    (names : Fin N → α) (eq input : Fin N) (negative : Bool) :
    (cnfSourceImplicationTerms eq input negative).map (pesNamedEmissionEvent names)=
      cnfSourceImplicationEvents (names eq) (names input) negative := by
  cases negative <;> rfl

theorem current_cnf_source_implication_store {α : Type} [LinearOrder α] {N : Nat}
    (names : Fin N → α) (eq input : Fin N) (negative : Bool) (initial : PesNamedSparseState α) :
    pesNamedEmissionEventRun initial (cnfSourceImplicationEvents (names eq) (names input) negative)=
      pesNamedEmit names initial (cnfSourceImplicationTerms eq input negative) := by
  rw [←current_cnf_source_implication_event_map,current_pes_named_events_emit]

theorem current_cnf_source_implication_terms_energy {N : Nat} (eq input : Fin N)
    (negative : Bool) (x : Assignment N) :
    termsEval (cnfSourceImplicationTerms eq input negative) x=
      cnfSourceImplicationPenalty (x eq) (x input) negative := by
  cases negative <;> cases he : x eq <;> cases hi : x input <;>
    simp [cnfSourceImplicationTerms,termsEval,termEval,cnfSourceImplicationPenalty,he,hi,bit]

theorem current_cnf_source_implication_sparse_energy {N : Nat} (names : Fin N ↪o String)
    (eq input : Fin N) (negative : Bool) (initial : PesNamedSparseState String)
    (x : String → Bool) :
    pesNamedFiniteEnergy names
      (pesNamedEmissionEventRun initial (cnfSourceImplicationEvents (names eq) (names input) negative)) x=
      pesNamedFiniteEnergy names initial x+
        cnfSourceImplicationPenalty (x (names eq)) (x (names input)) negative := by
  rw [current_cnf_source_implication_store,current_pes_named_energy_pullback,
    current_pes_named_emit_transport,current_pes_sparse_emit_energy,
    current_cnf_source_implication_terms_energy]
  rfl

theorem current_cnf_source_implication_nonnegative (eq input negative : Bool) :
    0≤cnfSourceImplicationPenalty eq input negative := by
  cases eq <;> cases input <;> cases negative <;> decide

theorem current_cnf_source_implication_zero (eq input negative : Bool) :
    cnfSourceImplicationPenalty eq input negative=0 ↔
      (Bool.xor input negative=true → eq=true) := by
  cases eq <;> cases input <;> cases negative <;> decide

theorem current_cnf_source_implication_penalty_clause (eqname : String) (p : Bool × String)
    (x : String → Bool) :
    cnfSourceImplicationPenalty (x eqname) (x p.2) p.1=0 ↔
      CnfSourceClause (cnfSourceImplicationRow eqname p) x := by
  rw [current_cnf_source_implication_zero,current_cnf_source_implication]

end CryptoQUBO
