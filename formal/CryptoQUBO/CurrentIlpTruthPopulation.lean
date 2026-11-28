module
public import CryptoQUBO.CurrentIlpCompressedProductMask
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

def ilpTruthEncode (n : Nat) (u : Assignment n) : Fin (2^n) :=
  ⟨cnfNaryTruthIndex n u,current_cnf_nary_truth_index_bound n u⟩

theorem current_ilp_truth_encode_bijective (n : Nat) :
    Function.Bijective (ilpTruthEncode n) := by
  apply (Fintype.bijective_iff_injective_and_card _).mpr
  constructor
  · intro u v h
    have he := congrArg (fun i : Fin (2^n) => cnfNaryTruthDecode n i.val) h
    simpa only [ilpTruthEncode,current_cnf_nary_truth_decode_index] using he
  · simp [Assignment]

def ilpTruthPopulationTotal (n : Nat) : Nat :=
  ∑ u : Assignment n,∑ i : Fin n,natBit (u i)

theorem current_ilp_truth_population_step (n : Nat) :
    ilpTruthPopulationTotal (n+1)=2*ilpTruthPopulationTotal n+2^n := by
  let e := Fin.consEquiv (fun _ : Fin (n+1) => Bool)
  have h := Fintype.sum_equiv e
    (fun p : Bool × Assignment n => ∑ i : Fin (n+1),natBit ((Fin.cons p.1 p.2 : Assignment (n+1)) i))
    (fun u : Assignment (n+1) => ∑ i : Fin (n+1),natBit (u i)) (by intro p; rfl)
  unfold ilpTruthPopulationTotal
  rw [←h]
  simp only [Fintype.sum_prod_type,Fintype.sum_bool,Fin.sum_univ_succ,
    Fin.cons_zero,Fin.cons_succ,Finset.sum_add_distrib]
  simp [natBit,Assignment,two_mul,add_comm]

theorem current_ilp_truth_population_total (n : Nat) :
    ilpTruthPopulationTotal n=(2^n)/2*n := by
  induction n with
  | zero => simp [ilpTruthPopulationTotal]
  | succ n ih =>
    rw [current_ilp_truth_population_step,ih]
    cases n with
    | zero => simp
    | succ n =>
      have hd (k : Nat) : k*2/2=k := by omega
      simp only [pow_succ,hd]
      ring

theorem current_ilp_decoded_population_total (n : Nat) :
    (∑ row : Fin (2^n),∑ i : Fin n,natBit (cnfNaryTruthDecode n row.val i))=
      (2^n)/2*n := by
  have h := Fintype.sum_bijective (ilpTruthEncode n) (current_ilp_truth_encode_bijective n)
    (fun u : Assignment n => ∑ i : Fin n,natBit (u i))
    (fun row : Fin (2^n) => ∑ i : Fin n,natBit (cnfNaryTruthDecode n row.val i))
    (fun u => by simp only [ilpTruthEncode,current_cnf_nary_truth_decode_index])
  rw [←h]
  exact current_ilp_truth_population_total n

theorem current_ilp_decoded_product_capacity {α : Type} (n : Nat)
    (products : Fin (2^n) → Fin n → α) :
    (ilpAllsubsProductRows n (fun row => cnfNaryTruthDecode n row.val) products).flatten.length=
      (2^n)/2*n := by
  simpa only [ilpAllsubsProductRows,List.length_flatten,List.map_ofFn,List.sum_ofFn,
    Function.comp_def,current_ilp_active_length] using current_ilp_decoded_population_total n

end CryptoQUBO
