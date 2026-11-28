module
public import CryptoQUBO.CurrentPesEmission
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

abbrev PesSparseStore (N : Nat) := (Fin N × Fin N) → Option Int

def pesSparseKey {N : Nat} (i j : Fin N) : Fin N × Fin N :=
  if i≤j then (i,j) else (j,i)

/-- Literal add_bqm: sort the key, initialize missing to zero, add and delete
    precisely when the resulting coefficient is zero. -/
def pesSparseAdd {N : Nat} (store : PesSparseStore N) (i j : Fin N) (v : Int) : PesSparseStore N :=
  let key := pesSparseKey i j
  let value := (store key).getD 0 + v
  Function.update store key (if value=0 then none else some value)

def pesSparseEnergy {N : Nat} (store : PesSparseStore N) (x : Assignment N) : Int :=
  ∑ k : Fin N × Fin N, (store k).getD 0 * bit (x k.1) * bit (x k.2)

structure PesSparseState (N : Nat) where
  offset : Int
  entries : PesSparseStore N

def pesSparseStateEnergy {N : Nat} (state : PesSparseState N) (x : Assignment N) : Int :=
  state.offset + pesSparseEnergy state.entries x

def pesSparseEmitTerm {N : Nat} (state : PesSparseState N) : QTerm N → PesSparseState N
  | .constant v => ⟨state.offset+v,state.entries⟩
  | .linear v i => ⟨state.offset,pesSparseAdd state.entries i i v⟩
  | .product v i j => ⟨state.offset,pesSparseAdd state.entries i j v⟩

def pesSparseEmit {N : Nat} (state : PesSparseState N) (terms : List (QTerm N)) : PesSparseState N :=
  terms.foldl pesSparseEmitTerm state

def pesSparseEmpty (N : Nat) : PesSparseState N := ⟨0,fun _=>none⟩

theorem current_pes_sparse_key_product {N : Nat} (i j : Fin N) (x : Assignment N) :
    bit (x (pesSparseKey i j).1)*bit (x (pesSparseKey i j).2)=bit (x i)*bit (x j) := by
  by_cases h : i≤j <;> simp [pesSparseKey,h,Int.mul_comm]

theorem current_pes_sparse_add_lookup {N : Nat} (store : PesSparseStore N)
    (i j : Fin N) (v : Int) (k : Fin N × Fin N) :
    (pesSparseAdd store i j v k).getD 0 =
      (store k).getD 0 + (if k=pesSparseKey i j then v else 0) := by
  by_cases hk : k=pesSparseKey i j
  · subst k
    by_cases hv : (store (pesSparseKey i j)).getD 0+v=0
    · simp [pesSparseAdd,hv]
    · simp [pesSparseAdd,hv]
  · simp [pesSparseAdd,hk]

theorem current_pes_sparse_add_zero_deletion {N : Nat} (store : PesSparseStore N)
    (i j : Fin N) (v : Int) :
    pesSparseAdd store i j v (pesSparseKey i j)=none ↔
      (store (pesSparseKey i j)).getD 0+v=0 := by
  simp [pesSparseAdd]

theorem current_pes_sparse_add_unrelated {N : Nat} (store : PesSparseStore N)
    (i j : Fin N) (v : Int) (k : Fin N × Fin N) (h : k≠pesSparseKey i j) :
    pesSparseAdd store i j v k=store k := by
  simp [pesSparseAdd,h]

theorem current_pes_sparse_add_energy {N : Nat} (store : PesSparseStore N)
    (i j : Fin N) (v : Int) (x : Assignment N) :
    pesSparseEnergy (pesSparseAdd store i j v) x =
      pesSparseEnergy store x + v*bit (x i)*bit (x j) := by
  unfold pesSparseEnergy
  simp_rw [current_pes_sparse_add_lookup,Int.add_mul]
  rw [Finset.sum_add_distrib]
  have h : ∀ k : Fin N × Fin N,
      (if k=pesSparseKey i j then v else 0)*bit (x k.1)*bit (x k.2)=
      if k=pesSparseKey i j then v*bit (x (pesSparseKey i j).1)*bit (x (pesSparseKey i j).2) else 0 := by
    intro k; by_cases hk : k=pesSparseKey i j <;> simp [hk]
  simp only [h]
  simp only [Finset.sum_ite_eq',Finset.mem_univ,↓reduceIte]
  rw [Int.mul_assoc,current_pes_sparse_key_product,← Int.mul_assoc]

theorem current_pes_sparse_emit_term_energy {N : Nat} (state : PesSparseState N)
    (term : QTerm N) (x : Assignment N) :
    pesSparseStateEnergy (pesSparseEmitTerm state term) x =
      pesSparseStateEnergy state x + termEval x term := by
  cases term with
  | constant v => simp [pesSparseEmitTerm,pesSparseStateEnergy,termEval]; ring
  | linear v i =>
    simp only [pesSparseEmitTerm,pesSparseStateEnergy,current_pes_sparse_add_energy,termEval]
    rw [Int.mul_assoc,bit_idempotent]; ring
  | product v i j =>
    simp only [pesSparseEmitTerm,pesSparseStateEnergy,current_pes_sparse_add_energy,termEval]
    ring

theorem current_pes_sparse_emit_energy {N : Nat} (state : PesSparseState N)
    (terms : List (QTerm N)) (x : Assignment N) :
    pesSparseStateEnergy (pesSparseEmit state terms) x =
      pesSparseStateEnergy state x + termsEval terms x := by
  induction terms generalizing state with
  | nil => simp [pesSparseEmit,termsEval]
  | cons t ts ih =>
    simp only [pesSparseEmit,List.foldl_cons]
    rw [show ts.foldl pesSparseEmitTerm (pesSparseEmitTerm state t)=
      pesSparseEmit (pesSparseEmitTerm state t) ts from rfl,ih,current_pes_sparse_emit_term_energy]
    simp [termsEval]; ring

theorem current_pes_sparse_empty_energy (N : Nat) (x : Assignment N) :
    pesSparseStateEnergy (pesSparseEmpty N) x=0 := by
  simp [pesSparseEmpty,pesSparseStateEnergy,pesSparseEnergy]

theorem current_pes_sparse_compiled_correspondence {N : Nat}
    (terms : List (QTerm N)) (x : Assignment N) :
    pesSparseStateEnergy (pesSparseEmit (pesSparseEmpty N) terms) x =
      (termsCompile terms).eval x := by
  rw [current_pes_sparse_emit_energy,current_pes_sparse_empty_energy,termsCompile_correct,zero_add]

theorem current_pes_sparse_nf_source_energy {n m N : Nat} (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (inputs : Fin n → Fin N) (aux : Fin m → Fin N)
    (initial : PesSparseState N) (x : Assignment N) :
    pesSparseStateEnergy (pesSparseEmit initial (pesEmissionTerms c flags inputs aux)) x =
      pesSparseStateEnergy initial x +
      pesEmissionPolynomial c (fun i=>Bool.xor (x (inputs i)) (flags i)) (fun j=>x (aux j)) := by
  rw [current_pes_sparse_emit_energy,current_pes_emission_signed_polynomial]

end CryptoQUBO
