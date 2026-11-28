module
public import CryptoQUBO.CurrentCnfNumericMapDomain
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNumericPhysicalLiteral (vm : Nat → Option String) (lit : Int) : Bool × String :=
  (decide (lit<0),(vm lit.natAbs).getD "")
def cnfNumericPhysicalRow (vm : Nat → Option String) (C : List Int) : List (Bool × String) :=
  C.map (cnfNumericPhysicalLiteral vm)
def cnfNumericEqualityKey (base : Nat) (cursor : PesTaggedCallerState × PesNamedSparseState String) : Nat :=
  base+cursor.1.counter.toNat+1
def cnfNumericEqualityMap (base : Nat) (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (vm : Nat → Option String) (eqCandidate : Int → String) : Nat → Option String :=
  Function.update vm (cnfNumericEqualityKey base cursor) (some (pesFreshName cursor.1.used (eqCandidate cursor.1.counter)))

theorem current_cnf_numeric_physical_length (vm : Nat → Option String) (C : List Int) :
    (cnfNumericPhysicalRow vm C).length=C.length := List.length_map _

theorem current_cnf_numeric_physical_frame (vm next : Nat → Option String) (C : List Int)
    (hf : ∀ lit∈C,next lit.natAbs=vm lit.natAbs) :
    cnfNumericPhysicalRow next C=cnfNumericPhysicalRow vm C := by
  apply List.map_congr_left
  intro lit hl
  simp only [cnfNumericPhysicalLiteral,hf lit hl]

theorem current_cnf_numeric_equality_map_frame (base : Nat)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (eqCandidate : Int → String) (key : Nat) (hk : key≤base+cursor.1.counter.toNat) :
    cnfNumericEqualityMap base cursor vm eqCandidate key=vm key := by
  exact Function.update_of_ne (by unfold cnfNumericEqualityKey;omega) _ _

theorem current_cnf_numeric_equality_physical_frame (base : Nat)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (eqCandidate : Int → String) (C : List Int)
    (hb : ∀ lit∈C,lit.natAbs≤base+cursor.1.counter.toNat) :
    cnfNumericPhysicalRow (cnfNumericEqualityMap base cursor vm eqCandidate) C=cnfNumericPhysicalRow vm C := by
  exact current_cnf_numeric_physical_frame vm _ C
    (fun lit hl => current_cnf_numeric_equality_map_frame base cursor vm eqCandidate lit.natAbs (hb lit hl))

theorem current_cnf_numeric_equality_positive (base : Nat)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (eqCandidate : Int → String) :
    cnfNumericPhysicalLiteral (cnfNumericEqualityMap base cursor vm eqCandidate)
      (cnfNumericEqualityKey base cursor : Int)=
      (false,pesFreshName cursor.1.used (eqCandidate cursor.1.counter)) := by
  let key := cnfNumericEqualityKey base cursor
  have hn : ¬((key : Int)<0) := by omega
  change (decide ((key : Int)<0),(Function.update vm key
    (some (pesFreshName cursor.1.used (eqCandidate cursor.1.counter))) (key : Int).natAbs).getD "")=_
  simp only [hn,decide_false,Int.natAbs_natCast,Function.update_self,Option.getD_some]

theorem current_cnf_numeric_equality_negative (base : Nat)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (eqCandidate : Int → String) :
    cnfNumericPhysicalLiteral (cnfNumericEqualityMap base cursor vm eqCandidate)
      (-(cnfNumericEqualityKey base cursor : Int))=
      (true,pesFreshName cursor.1.used (eqCandidate cursor.1.counter)) := by
  let key := cnfNumericEqualityKey base cursor
  have hk : 0<key := by unfold key cnfNumericEqualityKey;omega
  have hn : -(key : Int)<0 := by omega
  change (decide (-(key : Int)<0),(Function.update vm key
    (some (pesFreshName cursor.1.used (eqCandidate cursor.1.counter))) (-(key : Int)).natAbs).getD "")=_
  simp only [hn,decide_true,Int.natAbs_neg,Int.natAbs_natCast,Function.update_self,Option.getD_some]

theorem current_cnf_numeric_physical_negate (vm : Nat → Option String) (lit : Int) (hn : lit≠0) :
    cnfNumericPhysicalLiteral vm (-lit)=(!(cnfNumericPhysicalLiteral vm lit).1,(cnfNumericPhysicalLiteral vm lit).2) := by
  by_cases h : lit<0
  · simp [cnfNumericPhysicalLiteral,h,show lit≤0 by omega]
  · simp [cnfNumericPhysicalLiteral,h,show 0<lit by omega]

theorem current_cnf_numeric_split_residual_decode (base limit : Nat)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (eqCandidate : Int → String) (C : List Int)
    (hb : ∀ lit∈C,lit.natAbs≤base+cursor.1.counter.toNat) :
    cnfNumericPhysicalRow (cnfNumericEqualityMap base cursor vm eqCandidate)
      (C.drop (limit-1)++[(cnfNumericEqualityKey base cursor : Int)])=
      cnfSourceSplitResidual cursor.1.used cursor.1.counter (cnfNumericPhysicalRow vm C) limit eqCandidate := by
  have hf := current_cnf_numeric_equality_physical_frame base cursor vm eqCandidate C hb
  simp only [cnfNumericPhysicalRow,List.map_append,List.map_cons,List.map_nil,
    current_cnf_numeric_equality_positive,List.map_drop] at hf ⊢
  rw [hf]
  rfl

theorem current_cnf_numeric_split_head_decode (base limit : Nat)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (eqCandidate : Int → String) (C : List Int)
    (hb : ∀ lit∈C,lit.natAbs≤base+cursor.1.counter.toNat) :
    cnfNumericPhysicalRow (cnfNumericEqualityMap base cursor vm eqCandidate)
      (-(cnfNumericEqualityKey base cursor : Int)::C.take (limit-1))=
      (true,pesFreshName cursor.1.used (eqCandidate cursor.1.counter))::
        (cnfNumericPhysicalRow vm C).take (limit-1) := by
  have hf := current_cnf_numeric_equality_physical_frame base cursor vm eqCandidate C hb
  simp only [cnfNumericPhysicalRow,List.map_cons,current_cnf_numeric_equality_negative,List.map_take] at hf ⊢
  rw [hf]

theorem current_cnf_numeric_implication_decode (base : Nat)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (eqCandidate : Int → String) (lit : Int) (hn : lit≠0)
    (hb : lit.natAbs≤base+cursor.1.counter.toNat) :
    cnfNumericPhysicalRow (cnfNumericEqualityMap base cursor vm eqCandidate)
      [(cnfNumericEqualityKey base cursor : Int),-lit]=
      [(false,pesFreshName cursor.1.used (eqCandidate cursor.1.counter)),
        (!(cnfNumericPhysicalLiteral vm lit).1,(cnfNumericPhysicalLiteral vm lit).2)] := by
  simp only [cnfNumericPhysicalRow,List.map_cons,List.map_nil,current_cnf_numeric_equality_positive,
    current_cnf_numeric_physical_negate _ lit hn]
  simp only [cnfNumericPhysicalLiteral,current_cnf_numeric_equality_map_frame base cursor vm eqCandidate lit.natAbs hb]

end CryptoQUBO
