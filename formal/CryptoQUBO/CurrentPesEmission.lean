module
public import CryptoQUBO.CurrentNormalFormDefinitions
public import CryptoQUBO.CurrentPatternIntroduction
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Coefficients returned to nf_to_bqm. Auxiliary pairs follow the source's
    lexicographic i<j stream; this interface does not certify their producer. -/
structure PesEmissionCoefficients (n m : Nat) where
  constant : Int
  inputLinear : Int
  inputPair : Int
  inputAuxiliary : Fin m → Int
  auxiliaryLinear : Fin m → Int
  auxiliaryPair : Fin m → Fin m → Int

def pesEmissionUpperPairs (m : Nat) : List (Fin m × Fin m) :=
  (List.ofFn fun i : Fin m =>
    (List.ofFn fun j : Fin m => if i<j then [(i,j)] else []).flatten).flatten

theorem current_pes_emission_pair_stream {m N : Nat} (value : Fin m → Fin m → Int)
    (aux : Fin m → Fin N) :
    (pesEmissionUpperPairs m).map (fun p=>QTerm.product (value p.1 p.2) (aux p.1) (aux p.2)) =
      (List.ofFn fun i : Fin m =>
        (List.ofFn fun j : Fin m => if i<j then [.product (value i j) (aux i) (aux j)] else []).flatten).flatten := by
  simp [pesEmissionUpperPairs,List.map_flatten,List.map_ofFn,Function.comp_def,apply_ite]

def pesEmissionPositiveInputRow {n m N : Nat} (c : PesEmissionCoefficients n m)
    (inputs : Fin n → Fin N) (aux : Fin m → Fin N) (i : Fin n) : List (QTerm N) :=
  [.linear c.inputLinear (inputs i)] ++
  (List.ofFn fun j : Fin n => if i<j then [.product c.inputPair (inputs i) (inputs j)] else []).flatten ++
  List.ofFn (fun j : Fin m => .product (c.inputAuxiliary j) (inputs i) (aux j))

def pesEmissionAuxiliaryRow {n m N : Nat} (c : PesEmissionCoefficients n m)
    (aux : Fin m → Fin N) (i : Fin m) : List (QTerm N) :=
  [.linear (c.auxiliaryLinear i) (aux i)] ++
  (List.ofFn fun j : Fin m => if i<j then [.product (c.auxiliaryPair i j) (aux i) (aux j)] else []).flatten

def pesEmissionNegativePair {n m N : Nat} (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (inputs : Fin n → Fin N) (i j : Fin n) : List (QTerm N) :=
  if i=j then [] else
    if flags j then
      if i<j then [.linear (-c.inputPair) (inputs i), .linear (-c.inputPair) (inputs j), .constant c.inputPair]
      else []
    else [.product (-2*c.inputPair) (inputs i) (inputs j), .linear c.inputPair (inputs j)]

def pesEmissionNegativeInputRow {n m N : Nat} (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (inputs : Fin n → Fin N) (aux : Fin m → Fin N)
    (i : Fin n) : List (QTerm N) :=
  if flags i then
    [.linear (-2*c.inputLinear) (inputs i), .constant c.inputLinear] ++
    (List.ofFn (pesEmissionNegativePair c flags inputs i)).flatten ++
    (List.ofFn fun j : Fin m =>
      [.product (-2*c.inputAuxiliary j) (inputs i) (aux j), .linear (c.inputAuxiliary j) (aux j)]).flatten
  else []

/-- The three literal source phases, retaining their loop and append order. -/
def pesEmissionTerms {n m N : Nat} (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (inputs : Fin n → Fin N) (aux : Fin m → Fin N) : List (QTerm N) :=
  [.constant c.constant] ++
  (List.ofFn (pesEmissionPositiveInputRow c inputs aux)).flatten ++
  (List.ofFn (pesEmissionAuxiliaryRow c aux)).flatten ++
  (List.ofFn (pesEmissionNegativeInputRow c flags inputs aux)).flatten

def pesEmissionPolynomial {n m : Nat} (c : PesEmissionCoefficients n m)
    (x : Assignment n) (s : Assignment m) : Int :=
  c.constant + (∑ i, c.inputLinear * bit (x i)) +
    (∑ i, ∑ j, if i<j then c.inputPair * bit (x i) * bit (x j) else 0) +
    (∑ i, ∑ j, c.inputAuxiliary j * bit (x i) * bit (s j)) +
    (∑ j, c.auxiliaryLinear j * bit (s j)) +
    (∑ i, ∑ j, if i<j then c.auxiliaryPair i j * bit (s i) * bit (s j) else 0)

theorem current_pes_emission_flatten_energy {n k : Nat} (ts : Fin k → List (QTerm n))
    (x : Assignment n) : termsEval (List.ofFn ts).flatten x = ∑ i, termsEval (ts i) x := by
  have h := flatmap_terms_eval (fun t : List (QTerm n) => t) (List.ofFn ts) x
  simpa [List.flatMap_id, List.map_ofFn, List.sum_ofFn] using h

theorem current_pes_emission_positive_row {n m N : Nat} (c : PesEmissionCoefficients n m)
    (inputs : Fin n → Fin N) (aux : Fin m → Fin N) (i : Fin n) (x : Assignment N) :
    termsEval (pesEmissionPositiveInputRow c inputs aux i) x =
      c.inputLinear*bit (x (inputs i)) +
      (∑ j, if i<j then c.inputPair*bit (x (inputs i))*bit (x (inputs j)) else 0) +
      ∑ j, c.inputAuxiliary j*bit (x (inputs i))*bit (x (aux j)) := by
  simp only [pesEmissionPositiveInputRow,append_terms_eval,current_pes_emission_flatten_energy]
  simp [termsEval,termEval,List.map_ofFn,List.sum_ofFn,apply_ite]

theorem current_pes_emission_auxiliary_row {n m N : Nat} (c : PesEmissionCoefficients n m)
    (aux : Fin m → Fin N) (i : Fin m) (x : Assignment N) :
    termsEval (pesEmissionAuxiliaryRow c aux i) x =
      c.auxiliaryLinear i*bit (x (aux i)) +
      ∑ j, if i<j then c.auxiliaryPair i j*bit (x (aux i))*bit (x (aux j)) else 0 := by
  simp only [pesEmissionAuxiliaryRow,append_terms_eval,current_pes_emission_flatten_energy]
  simp [termsEval,termEval,List.map_ofFn,List.sum_ofFn,apply_ite]

def pesEmissionPairDelta {n : Nat} (v : Int) (flags : Assignment n)
    (x : Assignment n) (i j : Fin n) : Int :=
  if flags i then
    if flags j then v-v*bit (x i)-v*bit (x j)
    else v*bit (x j)-2*v*bit (x i)*bit (x j)
  else if flags j then v*bit (x i)-2*v*bit (x i)*bit (x j) else 0

theorem current_pes_emission_pair_delta (v : Int) (fi fj xi xj : Bool) :
    v*bit xi*bit xj +
      (if fi then if fj then v-v*bit xi-v*bit xj else v*bit xj-2*v*bit xi*bit xj
       else if fj then v*bit xi-2*v*bit xi*bit xj else 0) =
    v*bit (Bool.xor xi fi)*bit (Bool.xor xj fj) := by
  cases fi <;> cases fj <;> cases xi <;> cases xj <;> simp [bit] <;> ring

theorem current_pes_emission_negative_pair_energy {n m N : Nat}
    (c : PesEmissionCoefficients n m) (flags : Assignment n)
    (inputs : Fin n → Fin N) (i j : Fin n) (x : Assignment N) :
    termsEval (pesEmissionNegativePair c flags inputs i j) x =
      if i=j then 0 else if flags j then
        if i<j then c.inputPair-c.inputPair*bit (x (inputs i))-c.inputPair*bit (x (inputs j)) else 0
      else c.inputPair*bit (x (inputs j))-2*c.inputPair*bit (x (inputs i))*bit (x (inputs j)) := by
  by_cases he : i=j <;> cases hf : flags j <;> by_cases hl : i<j <;>
    simp [pesEmissionNegativePair,termsEval,termEval,he,hf,hl] <;> ring

theorem current_pes_emission_negative_pair_sum {n m N : Nat}
    (c : PesEmissionCoefficients n m) (flags : Assignment n)
    (inputs : Fin n → Fin N) (x : Assignment N) :
    (∑ i, if flags i then ∑ j, termsEval (pesEmissionNegativePair c flags inputs i j) x else 0) =
    ∑ i, ∑ j, if i<j then pesEmissionPairDelta c.inputPair flags (fun k=>x (inputs k)) i j else 0 := by
  let F : Fin n → Fin n → Int := fun i j =>
    if i<j then if flags i then
      if flags j then c.inputPair-c.inputPair*bit (x (inputs i))-c.inputPair*bit (x (inputs j))
      else c.inputPair*bit (x (inputs j))-2*c.inputPair*bit (x (inputs i))*bit (x (inputs j))
    else 0 else 0
  let G : Fin n → Fin n → Int := fun i j =>
    if i<j then if flags j && !(flags i) then
      c.inputPair*bit (x (inputs i))-2*c.inputPair*bit (x (inputs i))*bit (x (inputs j))
    else 0 else 0
  have point : ∀ i j, (if flags i then termsEval (pesEmissionNegativePair c flags inputs i j) x else 0) = F i j + G j i := by
    intro i j
    rw [current_pes_emission_negative_pair_energy]
    by_cases he : i=j
    · subst j; simp [F,G]
    · by_cases hl : i<j
      · have hr : ¬j<i := by omega
        cases hi : flags i <;> cases hj : flags j <;> simp [F,G,he,hi,hj,hl,hr] <;> ring
      · have hr : j<i := by omega
        cases hi : flags i <;> cases hj : flags j <;> simp [F,G,he,hi,hj,hl,hr] <;> ring
  have total : ∀ i j, F i j + G i j =
      if i<j then pesEmissionPairDelta c.inputPair flags (fun k=>x (inputs k)) i j else 0 := by
    intro i j; cases hi : flags i <;> cases hj : flags j <;> by_cases h : i<j <;>
      simp [F,G,pesEmissionPairDelta,hi,hj,h]
  have outer : ∀ i, (if flags i then ∑ j, termsEval (pesEmissionNegativePair c flags inputs i j) x else 0) =
      ∑ j, if flags i then termsEval (pesEmissionNegativePair c flags inputs i j) x else 0 := by
    intro i; cases h : flags i <;> simp [h]
  simp_rw [outer,point,Finset.sum_add_distrib]
  rw [Finset.sum_comm (f:=fun i j=>G j i)]
  rw [← Finset.sum_add_distrib]
  congr 1; funext i
  rw [← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl (fun j _=>total i j)

theorem current_pes_emission_negative_row {n m N : Nat} (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (inputs : Fin n → Fin N) (aux : Fin m → Fin N)
    (i : Fin n) (x : Assignment N) :
    termsEval (pesEmissionNegativeInputRow c flags inputs aux i) x =
      (if flags i then c.inputLinear-2*c.inputLinear*bit (x (inputs i)) else 0) +
      (if flags i then ∑ j, termsEval (pesEmissionNegativePair c flags inputs i j) x else 0) +
      ∑ j, if flags i then c.inputAuxiliary j*bit (x (aux j))-
        2*c.inputAuxiliary j*bit (x (inputs i))*bit (x (aux j)) else 0 := by
  cases hf : flags i
  · simp [pesEmissionNegativeInputRow,hf,termsEval]
  · simp only [pesEmissionNegativeInputRow,hf,↓reduceIte,append_terms_eval,current_pes_emission_flatten_energy]
    simp [termsEval,termEval,Finset.sum_sub_distrib,Finset.sum_neg_distrib,Finset.sum_add_distrib]; ring

theorem current_pes_emission_linear_delta (v : Int) (f b : Bool) :
    v*bit b+(if f then v-2*v*bit b else 0)=v*bit (Bool.xor b f) := by
  cases f <;> cases b <;> simp [bit] <;> ring

theorem current_pes_emission_product_delta (v : Int) (f b a : Bool) :
    v*bit b*bit a+(if f then v*bit a-2*v*bit b*bit a else 0)=
      v*bit (Bool.xor b f)*bit a := by
  cases f <;> cases b <;> cases a <;> simp [bit] <;> ring

theorem current_pes_emission_signed_polynomial {n m N : Nat} (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (inputs : Fin n → Fin N) (aux : Fin m → Fin N)
    (x : Assignment N) :
    termsEval (pesEmissionTerms c flags inputs aux) x =
      pesEmissionPolynomial c (fun i=>Bool.xor (x (inputs i)) (flags i)) (fun j=>x (aux j)) := by
  simp only [pesEmissionTerms,append_terms_eval,current_pes_emission_flatten_energy,
    current_pes_emission_positive_row,current_pes_emission_auxiliary_row,current_pes_emission_negative_row,
    Finset.sum_add_distrib]
  rw [current_pes_emission_negative_pair_sum]
  simp only [termsEval,termEval,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,add_zero]
  unfold pesEmissionPolynomial
  have hlinear : (∑ i, c.inputLinear*bit (x (inputs i)))+
      (∑ i, if flags i then c.inputLinear-2*c.inputLinear*bit (x (inputs i)) else 0) =
      ∑ i, c.inputLinear*bit (Bool.xor (x (inputs i)) (flags i)) := by
    rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl (fun i _=>current_pes_emission_linear_delta _ _ _)
  have hpair : (∑ i, ∑ j, if i<j then c.inputPair*bit (x (inputs i))*bit (x (inputs j)) else 0)+
      (∑ i, ∑ j, if i<j then pesEmissionPairDelta c.inputPair flags (fun k=>x (inputs k)) i j else 0) =
      ∑ i, ∑ j, if i<j then c.inputPair*bit (Bool.xor (x (inputs i)) (flags i))*bit (Bool.xor (x (inputs j)) (flags j)) else 0 := by
    rw [← Finset.sum_add_distrib]; apply Finset.sum_congr rfl; intro i _
    rw [← Finset.sum_add_distrib]; apply Finset.sum_congr rfl; intro j _
    by_cases h : i<j
    · simp only [h,↓reduceIte,pesEmissionPairDelta]; exact current_pes_emission_pair_delta _ _ _ _ _
    · simp [h]
  have haux : (∑ i, ∑ j, c.inputAuxiliary j*bit (x (inputs i))*bit (x (aux j)))+
      (∑ i, ∑ j, if flags i then c.inputAuxiliary j*bit (x (aux j))-2*c.inputAuxiliary j*bit (x (inputs i))*bit (x (aux j)) else 0) =
      ∑ i, ∑ j, c.inputAuxiliary j*bit (Bool.xor (x (inputs i)) (flags i))*bit (x (aux j)) := by
    rw [← Finset.sum_add_distrib]; apply Finset.sum_congr rfl; intro i _
    rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl (fun j _=>current_pes_emission_product_delta _ _ _ _)
  dsimp only at *
  omega

theorem current_pes_emission_compiled_all_aliases {n m N : Nat} (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (inputs : Fin n → Fin N) (aux : Fin m → Fin N)
    (x : Assignment N) :
    (termsCompile (pesEmissionTerms c flags inputs aux)).eval x =
      pesEmissionPolynomial c (fun i=>Bool.xor (x (inputs i)) (flags i)) (fun j=>x (aux j)) := by
  rw [termsCompile_correct,current_pes_emission_signed_polynomial]

theorem current_pes_emission_preserves_encoding {n m : Nat} (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (relation : Assignment n → Prop)
    (h : Encodes (pesEmissionPolynomial c) relation) :
    Encodes (fun x a=>(termsCompile (pesEmissionTerms c flags (inputIndex n m) (auxIndex n m))).eval (joinAssignment x a))
      (fun x=>relation (clauseLiteralAssignment flags x)) := by
  have he : ∀ x a, (termsCompile (pesEmissionTerms c flags (inputIndex n m) (auxIndex n m))).eval (joinAssignment x a) =
      pesEmissionPolynomial c (clauseLiteralAssignment flags x) a := by
    intro x a; rw [current_pes_emission_compiled_all_aliases]
    simp only [joinAssignment_input,joinAssignment_aux,clauseLiteralAssignment]
    rfl
  exact ⟨fun x a=>by rw [he]; exact h.nonnegative _ _,fun x=>by simp only [he]; exact h.zero_iff _⟩

end CryptoQUBO
