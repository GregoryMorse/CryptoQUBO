module
public import CryptoQUBO.CurrentCnfNussleinLongStep
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinLongTerms {n : Nat} (flags : Assignment n) (inputs : Fin n → String)
    (aux : Fin (cnfNussleinLongWidth n) → String) : List (Int × Option String) :=
  [(∑ i,bit (flags i),none)]++
  List.ofFn (fun i : Fin n => (if flags i then -1 else 1,some (inputs i)))++
  List.ofFn (fun j : Fin (cnfNussleinLongWidth n) => (-(2 : Int)^j.val,some (aux j)))

def cnfNussleinLongTermValue (term : Int × Option String) (x : String → Bool) : Int :=
  term.1*(match term.2 with | none => 1 | some name => bit (x name))

-- Source nested square loop: four branches, retaining both constant cross terms.
def cnfNussleinLongPairValue (a b : Int × Option String) (x : String → Bool) : Int :=
  match a.2,b.2 with
  | none,none => a.1*b.1
  | none,some v => a.1*b.1*bit (x v)
  | some u,none => a.1*b.1*bit (x u)
  | some u,some v => a.1*b.1*bit (x u)*bit (x v)

theorem current_cnf_nusslein_long_pair_value (a b : Int × Option String) (x : String → Bool) :
    cnfNussleinLongPairValue a b x=cnfNussleinLongTermValue a x*cnfNussleinLongTermValue b x := by
  rcases a with ⟨a,oa⟩
  rcases b with ⟨b,ob⟩
  cases oa <;> cases ob <;> simp [cnfNussleinLongPairValue,cnfNussleinLongTermValue] <;> ring

theorem current_cnf_nusslein_long_terms_value {n : Nat} (flags : Assignment n)
    (inputs : Fin n → String) (aux : Fin (cnfNussleinLongWidth n) → String) (x : String → Bool) :
    ((cnfNussleinLongTerms flags inputs aux).map (fun term => cnfNussleinLongTermValue term x)).sum=
      (population n (fun i => Bool.xor (x (inputs i)) (flags i)) : Int)-
        (binaryValue (cnfNussleinLongWidth n) (x ∘ aux) : Int) := by
  have hp : (population n (fun i => Bool.xor (x (inputs i)) (flags i)) : Int)=
      ∑ i : Fin n,bit (Bool.xor (x (inputs i)) (flags i)) := by
    rw [manuscript_population_finset_sum]
    simp only [Nat.cast_sum,natBit_cast]
  have hb : (binaryValue (cnfNussleinLongWidth n) (x ∘ aux) : Int)=
      ∑ j : Fin (cnfNussleinLongWidth n),(2 : Int)^j.val*bit (x (aux j)) := by
    rw [manuscript_binary_value_weighted_sum]
    simp only [Nat.cast_sum,Nat.cast_mul,Nat.cast_pow,Nat.cast_ofNat,natBit_cast,Function.comp_apply]
  have hl (i : Fin n) : bit (Bool.xor (x (inputs i)) (flags i))=
      bit (flags i)+(if flags i then -1 else 1)*bit (x (inputs i)) := by
    cases flags i <;> cases x (inputs i) <;> norm_num [bit]
  rw [hp,hb]
  simp only [hl,Finset.sum_add_distrib,cnfNussleinLongTerms,List.map_append,List.sum_append,
    List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,List.map_ofFn,List.sum_ofFn,
    Function.comp_apply,cnfNussleinLongTermValue,mul_one,add_zero,neg_mul,Finset.sum_neg_distrib]
  ring

theorem current_cnf_nusslein_long_double_square (terms : List (Int × Option String)) (x : String → Bool) :
    (∑ i : Fin terms.length,∑ j : Fin terms.length,
      cnfNussleinLongPairValue (terms.get i) (terms.get j) x)=
        ((terms.map (fun term => cnfNussleinLongTermValue term x)).sum)^2 := by
  simp only [current_cnf_nusslein_long_pair_value,←Finset.mul_sum,←Finset.sum_mul]
  have he : (∑ i : Fin terms.length,cnfNussleinLongTermValue (terms.get i) x)=
      (terms.map (fun term => cnfNussleinLongTermValue term x)).sum := by
    rw [←List.sum_ofFn]
    change (List.ofFn ((fun term => cnfNussleinLongTermValue term x) ∘ terms.get)).sum=_
    rw [←List.map_ofFn,List.ofFn_get]
  rw [he,pow_two]

theorem current_cnf_nusslein_long_source_square {n : Nat} (flags : Assignment n)
    (inputs : Fin n → String) (aux : Fin (cnfNussleinLongWidth n) → String) (x : String → Bool) :
    let terms := cnfNussleinLongTerms flags inputs aux
    (∑ i : Fin terms.length,∑ j : Fin terms.length,cnfNussleinLongPairValue (terms.get i) (terms.get j) x)=
      cnfNussleinLongSquare (fun i => Bool.xor (x (inputs i)) (flags i)) (x ∘ aux) := by
  intro terms
  rw [current_cnf_nusslein_long_double_square,current_cnf_nusslein_long_terms_value]
  rfl

end CryptoQUBO
