module
public import CryptoQUBO.CurrentIlpAllsubsProvider
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

def ilpOneAuxInputFeatures {n : Nat} (u : Assignment n) : List Int :=
  (ilpPackedInputBlock n 1).map (ilpPackedFeature u (fun _ => false))

def ilpOneAuxVector {n : Nat} (input : List Int) (cross : Fin n → Int)
    (aux offset : Int) : List Int := input++List.ofFn cross++[aux,offset]

def ilpOneAuxLinearized {n : Nat} (input : List Int) (offset : Int)
    (u : Assignment n) (crossProduct : Fin n → Int) (auxProduct : Int) : Int :=
  ilpPackedDot input (ilpOneAuxInputFeatures u)+
    (∑ i : Fin n,if u i then crossProduct i else 0)+auxProduct+offset

def ilpOneAuxFlipped {n : Nat} (input : List Int) (cross : Fin n → Int)
    (aux offset : Int) (u : Assignment n) (crossProduct : Fin n → Int)
    (auxProduct : Int) : Int :=
  ilpPackedDot input (ilpOneAuxInputFeatures u)+
    (∑ i : Fin n,if u i then cross i-crossProduct i else 0)+(aux-auxProduct)+offset

theorem current_ilp_dot_append_equal (xs ys as bs : List Int) (h : xs.length=as.length) :
    ilpPackedDot (xs++ys) (as++bs)=ilpPackedDot xs as+ilpPackedDot ys bs := by
  induction xs generalizing as with
  | nil => cases as <;> simp_all [ilpPackedDot]
  | cons x xs ih =>
    cases as with
    | nil => simp at h
    | cons a as =>
      have ht : xs.length=as.length := by simpa using h
      simpa [ilpPackedDot,List.zipWith_cons_cons,List.sum_cons,add_assoc] using
        congrArg (fun v => x*a+v) (ih as ht)

theorem current_ilp_one_aux_slots (n : Nat) :
    ilpPackedSlots n 1=ilpPackedInputBlock n 1++
      List.ofFn (fun i : Fin n => IlpPackedSlot.cross (0 : Fin 1) i)++
      [.auxLinear (0 : Fin 1),.offset] := by
  rw [current_ilp_packed_blocks]
  simp [ilpPackedAuxBlock,List.ofFn_succ]

theorem current_ilp_one_aux_input_features {n : Nat} (u : Assignment n)
    (z : Assignment 1) :
    (ilpPackedInputBlock n 1).map (ilpPackedFeature u z)=ilpOneAuxInputFeatures u := by
  simp [ilpPackedInputBlock,ilpOneAuxInputFeatures,ilpPackedFeature,List.map_flatten,
    List.map_ofFn,Function.comp_def,apply_ite]

theorem current_ilp_one_aux_vector_length {n : Nat} (input : List Int)
    (cross : Fin n → Int) (aux offset : Int) (hi : input.length=n*(n+1)/2) :
    (ilpOneAuxVector input cross aux offset).length=(n+1)*(n+2)/2+1 := by
  have hs := congrArg List.length (current_ilp_one_aux_slots n)
  simp only [List.length_append,List.length_ofFn,List.length_cons,List.length_nil,
    current_ilp_packed_source_dimension,current_ilp_packed_input_block_length] at hs
  simp only [show n+1+1=n+2 by omega] at hs
  simp only [ilpOneAuxVector,List.length_append,List.length_ofFn,
    List.length_cons,List.length_nil]
  omega

theorem current_ilp_one_aux_packed_energy {n : Nat} (input : List Int)
    (cross : Fin n → Int) (aux offset : Int) (hi : input.length=n*(n+1)/2)
    (u : Assignment n) (z : Assignment 1) :
    ilpPackedDot (ilpOneAuxVector input cross aux offset)
      ((ilpPackedSlots n 1).map (ilpPackedFeature u z))=
      ilpPackedDot input (ilpOneAuxInputFeatures u)+
        (∑ i : Fin n,cross i*bit (u i)*bit (z 0))+aux*bit (z 0)+offset := by
  rw [current_ilp_one_aux_slots,List.map_append,List.map_append,
    current_ilp_one_aux_input_features]
  have hl : input.length=(ilpOneAuxInputFeatures u).length := by
    simp [ilpOneAuxInputFeatures,current_ilp_packed_input_block_length,hi]
  unfold ilpOneAuxVector
  simp only [List.append_assoc]
  rw [current_ilp_dot_append_equal _ _ _ _ hl]
  rw [current_ilp_dot_append_equal _ _ _ _ (by simp)]
  simp only [List.map_ofFn,Function.comp_def,ilpPackedFeature]
  rw [show ilpPackedDot (List.ofFn cross)
      (List.ofFn fun i => bit (u i)*bit (z 0))=
      ∑ i : Fin n,cross i*(bit (u i)*bit (z 0)) by
        simpa [List.map_ofFn,List.sum_ofFn] using
          current_ilp_packed_same_slots (List.ofFn id) cross (fun i => bit (u i)*bit (z 0))]
  simp [ilpPackedDot,ilpPackedFeature,mul_assoc,add_assoc]

theorem current_ilp_one_aux_linearization_exact {n : Nat} (input : List Int)
    (cross : Fin n → Int) (aux offset C : Int) (hi : input.length=n*(n+1)/2)
    (u : Assignment n) (s : Bool) (products : Fin n → Int) (paux : Int)
    (hb : ∀ i,-C≤cross i ∧ cross i≤C) (ha : -C≤aux ∧ aux≤C)
    (hc : ∀ i,u i=true →
      -products i-C*bit s≤0 ∧ -products i+C*bit s+cross i≤C ∧
        products i-C*bit s≤0 ∧ products i+C*bit s-cross i≤C)
    (hp : -paux-C*bit s≤0 ∧ -paux+C*bit s+aux≤C ∧
      paux-C*bit s≤0 ∧ paux+C*bit s-aux≤C) :
    ilpOneAuxLinearized input offset u products paux=
      ilpPackedDot (ilpOneAuxVector input cross aux offset)
        ((ilpPackedSlots n 1).map (ilpPackedFeature u (fun _ => s))) ∧
    ilpOneAuxFlipped input cross aux offset u products paux=
      ilpPackedDot (ilpOneAuxVector input cross aux offset)
        ((ilpPackedSlots n 1).map (ilpPackedFeature u (fun _ => !s))) := by
  have hprod (i : Fin n) (hui : u i=true) : products i=cross i*bit s :=
    (older_synthesis_mccormick_exact s (cross i) (products i) C (hb i).1 (hb i).2).mp (hc i hui)
  have haux : paux=aux*bit s :=
    (older_synthesis_mccormick_exact s aux paux C ha.1 ha.2).mp hp
  have hs : (∑ i : Fin n,if u i then products i else 0)=
      ∑ i : Fin n,cross i*bit (u i)*bit s := by
    apply Finset.sum_congr rfl
    intro i _
    cases hui : u i <;> simp [hui,bit,hprod i]
  have hf : (∑ i : Fin n,if u i then cross i-products i else 0)=
      ∑ i : Fin n,cross i*bit (u i)*bit (!s) := by
    apply Finset.sum_congr rfl
    intro i _
    cases hui : u i
    · simp [bit]
    · rw [hprod i hui]
      cases s <;> simp [bit]
  constructor
  · rw [current_ilp_one_aux_packed_energy input cross aux offset hi]
    simp only [ilpOneAuxLinearized,hs,haux]
  · rw [current_ilp_one_aux_packed_energy input cross aux offset hi]
    unfold ilpOneAuxFlipped
    rw [hf,haux]
    cases s <;> simp [bit]

end CryptoQUBO
