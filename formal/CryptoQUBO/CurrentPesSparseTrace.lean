module
public import CryptoQUBO.CurrentPesCallerState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_pes_sparse_add_full_lookup {N : Nat} (store : PesSparseStore N)
    (i j : Fin N) (v : Int) (key : Fin N × Fin N) :
    pesSparseAdd store i j v key =
      if key = pesSparseKey i j then
        if (store key).getD 0 + v = 0 then none else some ((store key).getD 0 + v)
      else store key := by
  by_cases hk : key = pesSparseKey i j
  · subst key; simp [pesSparseAdd]
  · simp [pesSparseAdd, hk]

theorem current_pes_sparse_add_commutes {N : Nat} (store : PesSparseStore N)
    (i j p q : Fin N) (v w : Int) :
    pesSparseAdd (pesSparseAdd store i j v) p q w =
      pesSparseAdd (pesSparseAdd store p q w) i j v := by
  funext key
  rw [current_pes_sparse_add_full_lookup (pesSparseAdd store i j v) p q w key,
    current_pes_sparse_add_full_lookup (pesSparseAdd store p q w) i j v key]
  simp only [current_pes_sparse_add_lookup]
  simp only [current_pes_sparse_add_full_lookup]
  by_cases h1 : key = pesSparseKey i j <;>
    by_cases h2 : key = pesSparseKey p q <;>
    simp_all [Int.add_right_comm]

theorem current_pes_sparse_term_commutes {N : Nat} (state : PesSparseState N)
    (a b : QTerm N) :
    pesSparseEmitTerm (pesSparseEmitTerm state a) b =
      pesSparseEmitTerm (pesSparseEmitTerm state b) a := by
  cases a <;> cases b <;> simp only [pesSparseEmitTerm]
  all_goals congr 1
  all_goals first | rfl | omega | apply current_pes_sparse_add_commutes

theorem current_pes_sparse_emit_permutation {N : Nat} (state : PesSparseState N)
    (left right : List (QTerm N)) (h : left.Perm right) :
    pesSparseEmit state left = pesSparseEmit state right := by
  induction h generalizing state with
  | nil => rfl
  | cons a h ih =>
    simp only [pesSparseEmit, List.foldl_cons]
    exact ih (pesSparseEmitTerm state a)
  | swap a b rest =>
    simp only [pesSparseEmit, List.foldl_cons]
    rw [current_pes_sparse_term_commutes]
  | trans h1 h2 ih1 ih2 => exact (ih1 state).trans (ih2 state)

theorem current_pes_sparse_emit_append {N : Nat} (state : PesSparseState N)
    (left right : List (QTerm N)) :
    pesSparseEmit state (left ++ right) = pesSparseEmit (pesSparseEmit state left) right := by
  exact List.foldl_append

theorem current_pes_sparse_permuted_source_energy {n m N : Nat}
    (c : PesEmissionCoefficients n m) (flags : Assignment n)
    (inputs : Fin n → Fin N) (aux : Fin m → Fin N) (initial : PesSparseState N)
    (events : List (QTerm N)) (h : events.Perm (pesEmissionTerms c flags inputs aux))
    (x : Assignment N) :
    pesSparseStateEnergy (pesSparseEmit initial events) x =
      pesSparseStateEnergy initial x +
        pesEmissionPolynomial c (fun i => Bool.xor (x (inputs i)) (flags i)) (fun j => x (aux j)) := by
  rw [current_pes_sparse_emit_permutation initial _ _ h]
  exact current_pes_sparse_nf_source_energy c flags inputs aux initial x

def pesSparseRowLoop {N : Nat} (initial : PesSparseState N)
    (rows : List (List (QTerm N))) : PesSparseState N :=
  rows.foldl (fun state events => pesSparseEmit state events) initial

theorem current_pes_sparse_row_loop_flatten {N : Nat} (initial : PesSparseState N)
    (rows : List (List (QTerm N))) :
    pesSparseRowLoop initial rows = pesSparseEmit initial rows.flatten := by
  induction rows generalizing initial with
  | nil => rfl
  | cons row rest ih =>
    simp only [pesSparseRowLoop, List.foldl_cons, List.flatten_cons]
    rw [current_pes_sparse_emit_append]
    exact ih _

def pesSparseNFSourceLoop {n m N : Nat} (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (inputs : Fin n → Fin N) (aux : Fin m → Fin N)
    (initial : PesSparseState N) : PesSparseState N :=
  let start := pesSparseEmitTerm initial (.constant c.constant)
  let positive := pesSparseRowLoop start (List.ofFn (pesEmissionPositiveInputRow c inputs aux))
  let auxiliary := pesSparseRowLoop positive (List.ofFn (pesEmissionAuxiliaryRow c aux))
  pesSparseRowLoop auxiliary (List.ofFn (pesEmissionNegativeInputRow c flags inputs aux))

theorem current_pes_sparse_source_loop_full_state {n m N : Nat}
    (c : PesEmissionCoefficients n m) (flags : Assignment n)
    (inputs : Fin n → Fin N) (aux : Fin m → Fin N) (initial : PesSparseState N) :
    pesSparseNFSourceLoop c flags inputs aux initial =
      pesSparseEmit initial (pesEmissionTerms c flags inputs aux) := by
  simp only [pesSparseNFSourceLoop, current_pes_sparse_row_loop_flatten,
    pesEmissionTerms, current_pes_sparse_emit_append]
  rfl

theorem current_pes_sparse_source_loop_energy {n m N : Nat}
    (c : PesEmissionCoefficients n m) (flags : Assignment n)
    (inputs : Fin n → Fin N) (aux : Fin m → Fin N) (initial : PesSparseState N)
    (x : Assignment N) :
    pesSparseStateEnergy (pesSparseNFSourceLoop c flags inputs aux initial) x =
      pesSparseStateEnergy initial x +
        pesEmissionPolynomial c (fun i => Bool.xor (x (inputs i)) (flags i)) (fun j => x (aux j)) := by
  rw [current_pes_sparse_source_loop_full_state]
  exact current_pes_sparse_nf_source_energy c flags inputs aux initial x

end CryptoQUBO
