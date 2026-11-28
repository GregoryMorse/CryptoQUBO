module
public import CryptoQUBO.CurrentCnfImplicationEmission
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfShortUnaryTerms {N : Nat} (a : Fin N) (negative : Bool) : List (QTerm N) :=
  if negative then [.linear 1 a] else [.linear (-1) a,.constant 1]

def cnfShortUnaryEvents {α : Type} (i : Int) (a : α) : List (PesNamedEmissionEvent α) :=
  if 0<i then [.inr (-1,a,a),.inl 1] else [.inr (1,a,a)]

def cnfShortBinaryTerms {N : Nat} (a b : Fin N) (na nb : Bool) : List (QTerm N) :=
  if !na && !nb then [.product 1 a b,.linear (-1) a,.linear (-1) b,.constant 1]
  else if na && nb then [.product 1 a b]
  else if na then [.product (-1) a b,.linear 1 a]
  else [.product (-1) a b,.linear 1 b]

def cnfShortBinaryEvents {α : Type} (a b : α) (na nb : Bool) : List (PesNamedEmissionEvent α) :=
  if !na && !nb then [.inr (1,a,b),.inr (-1,a,a),.inr (-1,b,b),.inl 1]
  else if na && nb then [.inr (1,a,b)]
  else if na then [.inr (-1,a,b),.inr (1,a,a)]
  else [.inr (-1,a,b),.inr (1,b,b)]

theorem current_cnf_short_unary_source {α : Type} (i : Int) (a : α) (hi : i≠0) :
    cnfShortUnaryEvents i a=
      if decide (i<0) then [.inr (1,a,a)] else [.inr (-1,a,a),.inl 1] := by
  by_cases h : i<0
  · have : ¬0<i := by omega
    simp [cnfShortUnaryEvents,h,this]
  · have : 0<i := by omega
    simp [cnfShortUnaryEvents,h,this]

theorem current_cnf_short_binary_source {α : Type} (i j : Int) (a b : α)
    (hi : i≠0) (hj : j≠0) :
    cnfSourceTwoSatEvents i j a b=
      cnfShortBinaryEvents a b (decide (i<0)) (decide (j<0)) := by
  by_cases ha : i<0 <;> by_cases hb : j<0
  all_goals have hia : (0<i) = (¬i<0) := propext (by omega)
  all_goals have hjb : (0<j) = (¬j<0) := propext (by omega)
  all_goals simp [cnfSourceTwoSatEvents,cnfShortBinaryEvents,hia,hjb,ha,hb]

theorem current_cnf_short_unary_map {α : Type} {N : Nat} (names : Fin N → α)
    (a : Fin N) (negative : Bool) :
    (cnfShortUnaryTerms a negative).map (pesNamedEmissionEvent names)=
      if negative then [.inr (1,names a,names a)] else [.inr (-1,names a,names a),.inl 1] := by
  cases negative <;> rfl

theorem current_cnf_short_binary_map {α : Type} {N : Nat} (names : Fin N → α)
    (a b : Fin N) (na nb : Bool) :
    (cnfShortBinaryTerms a b na nb).map (pesNamedEmissionEvent names)=
      cnfShortBinaryEvents (names a) (names b) na nb := by
  cases na <;> cases nb <;> rfl

theorem current_cnf_short_unary_energy {N : Nat} (a : Fin N) (negative : Bool)
    (x : Assignment N) :
    termsEval (cnfShortUnaryTerms a negative) x=1-bit (Bool.xor (x a) negative) := by
  cases negative <;> cases h : x a <;>
    simp [cnfShortUnaryTerms,termsEval,termEval,bit,h]

theorem current_cnf_short_binary_energy {N : Nat} (a b : Fin N) (na nb : Bool)
    (x : Assignment N) :
    termsEval (cnfShortBinaryTerms a b na nb) x=
      (1-bit (Bool.xor (x a) na))*(1-bit (Bool.xor (x b) nb)) := by
  cases na <;> cases nb <;> cases ha : x a <;> cases hb : x b <;>
    simp [cnfShortBinaryTerms,termsEval,termEval,bit,ha,hb]

end CryptoQUBO
