module
public import CryptoQUBO.CurrentCnfNussleinLongSquare
public import CryptoQUBO.CurrentPesNamedEmissionEvents
public import Mathlib.Algebra.BigOperators.Ring.List
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinLongPairEvent {α : Type} (a b : Int × Option α) : PesNamedEmissionEvent α :=
  match a.2,b.2 with
  | none,none => .inl (a.1*b.1)
  | none,some v => .inr (a.1*b.1,v,v)
  | some u,none => .inr (a.1*b.1,u,u)
  | some u,some v => .inr (a.1*b.1,u,v)

def cnfNussleinLongSquareEvents {α : Type} (terms : List (Int × Option α)) :
    List (PesNamedEmissionEvent α) :=
  (terms.map (fun a => terms.map (cnfNussleinLongPairEvent a))).flatten

def cnfNussleinLongPairTerm {N : Nat} (a b : Int × Option (Fin N)) : QTerm N :=
  match a.2,b.2 with
  | none,none => .constant (a.1*b.1)
  | none,some v => .linear (a.1*b.1) v
  | some u,none => .linear (a.1*b.1) u
  | some u,some v => .product (a.1*b.1) u v

theorem current_cnf_nusslein_long_pair_event_map {N : Nat} (names : Fin N → String)
    (a b : Int × Option (Fin N)) :
    pesNamedEmissionEvent names (cnfNussleinLongPairTerm a b)=
      cnfNussleinLongPairEvent (a.1,a.2.map names) (b.1,b.2.map names) := by
  rcases a with ⟨a,oa⟩;rcases b with ⟨b,ob⟩
  cases oa <;> cases ob <;> rfl

theorem current_cnf_nusslein_long_pair_term_energy {N : Nat} (names : Fin N → String)
    (a b : Int × Option (Fin N)) (x : String → Bool) :
    termEval (x ∘ names) (cnfNussleinLongPairTerm a b)=
      cnfNussleinLongPairValue (a.1,a.2.map names) (b.1,b.2.map names) x := by
  rcases a with ⟨a,oa⟩;rcases b with ⟨b,ob⟩
  cases oa <;> cases ob <;> rfl

theorem current_cnf_nusslein_long_square_events_map {N : Nat} (names : Fin N → String)
    (terms : List (Int × Option (Fin N))) :
    (((terms.map (fun a => terms.map (cnfNussleinLongPairTerm a))).flatten).map
      (pesNamedEmissionEvent names))=
      cnfNussleinLongSquareEvents (terms.map (fun a => (a.1,a.2.map names))) := by
  simp only [List.map_flatten,List.map_map,cnfNussleinLongSquareEvents]
  congr 1
  apply List.map_congr_left
  intro a ha
  simp only [Function.comp_def,List.map_map]
  apply List.map_congr_left
  intro b hb
  exact current_cnf_nusslein_long_pair_event_map names a b

theorem current_cnf_nusslein_long_sparse_square {N : Nat} (names : Fin N ↪o String)
    (terms : List (Int × Option (Fin N))) (initial : PesNamedSparseState String) (x : String → Bool) :
    let named := terms.map (fun a => (a.1,a.2.map names))
    pesNamedFiniteEnergy names (pesNamedEmissionEventRun initial (cnfNussleinLongSquareEvents named)) x=
      pesNamedFiniteEnergy names initial x+
        ((named.map (fun a => cnfNussleinLongTermValue a x)).sum)^2 := by
  intro named
  rw [←current_cnf_nusslein_long_square_events_map,current_pes_named_events_emit,
    current_pes_named_energy_pullback,current_pes_named_emit_transport,current_pes_sparse_emit_energy]
  change pesNamedFiniteEnergy names initial x+_= _
  congr 1
  simp only [termsEval,List.map_flatten,List.sum_flatten,List.map_map]
  have h : (terms.map (fun a => (terms.map (fun b =>
      cnfNussleinLongPairValue (a.1,a.2.map names) (b.1,b.2.map names) x)).sum)).sum=
      ((named.map (fun a => cnfNussleinLongTermValue a x)).sum)^2 := by
    simp only [current_cnf_nusslein_long_pair_value,named,List.map_map,Function.comp_def]
    simp only [List.sum_map_mul_left,List.sum_map_mul_right,pow_two]
  simp only [Function.comp_def,List.map_map] at *
  change (terms.map (fun a => (terms.map (fun b => termEval (x ∘ names) (cnfNussleinLongPairTerm a b))).sum)).sum=_
  simpa only [current_cnf_nusslein_long_pair_term_energy] using h

end CryptoQUBO
