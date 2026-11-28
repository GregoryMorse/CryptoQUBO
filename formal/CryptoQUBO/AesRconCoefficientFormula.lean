module
public import CryptoQUBO.AesKeyWordCoefficientComposition
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

def complementCoefficientSign (b : Bool) : Int := if b then -1 else 1

/-- The exact linear contribution after complementing the variables of one monomial. -/
def complementedTermLinear {n : Nat} (f : Assignment n) (i : Fin n) : QTerm n → Int
  | .constant _ => 0
  | .linear v u => if i=u then complementCoefficientSign (f i)*v else 0
  | .product v u w =>
    if u=w then (if i=u then complementCoefficientSign (f i)*v else 0)
    else (if i=u then complementCoefficientSign (f i)*v*bit (f w) else 0)+
      (if i=w then complementCoefficientSign (f i)*v*bit (f u) else 0)

theorem terms_compile_linear_sum {n : Nat} (ts : List (QTerm n)) (i : Fin n) :
    (termsCompile ts).linear i=(ts.map (fun t => (termCompile t).linear i)).sum := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    simp only [termsCompile,quadAdd,List.map_cons,List.sum_cons]
    rw [ih]

theorem terms_compile_pair_sum {n : Nat} (ts : List (QTerm n)) (i j : Fin n) :
    (termsCompile ts).pair i j=(ts.map (fun t => (termCompile t).pair i j)).sum := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    simp only [termsCompile,quadAdd,List.map_cons,List.sum_cons]
    rw [ih]

theorem terms_compile_linear_append {n : Nat} (ts us : List (QTerm n)) (i : Fin n) :
    (termsCompile (ts++us)).linear i=(termsCompile ts).linear i+(termsCompile us).linear i := by
  simp only [terms_compile_linear_sum,List.map_append,List.sum_append]

theorem terms_compile_pair_append {n : Nat} (ts us : List (QTerm n)) (i j : Fin n) :
    (termsCompile (ts++us)).pair i j=(termsCompile ts).pair i j+(termsCompile us).pair i j := by
  simp only [terms_compile_pair_sum,List.map_append,List.sum_append]

theorem complement_term_linear_coefficient {n : Nat} (f : Assignment n) (i : Fin n)
    (t : QTerm n) :
    (termsCompile (complementTerm f t)).linear i=complementedTermLinear f i t := by
  cases t with
  | constant v => rfl
  | linear v u =>
    by_cases h : i=u
    · subst i
      cases hf : f u <;> simp [complementTerm,complementedTermLinear,complementCoefficientSign,
        termsCompile,termCompile,quadAdd,quadZero,quadConstant,quadLinear,hf]
    · cases hf : f u <;> simp [complementTerm,complementedTermLinear,
        termsCompile,termCompile,quadAdd,quadZero,quadConstant,quadLinear,hf,h]
  | product v u w =>
    by_cases huw : u=w
    · subst w
      by_cases hi : i=u
      · subst i
        cases hf : f u <;> simp [complementTerm,complementedTermLinear,complementCoefficientSign,
          termsCompile,termCompile,quadAdd,quadZero,quadConstant,quadLinear,hf]
        all_goals omega
      · cases hf : f u <;> simp [complementTerm,complementedTermLinear,
          termsCompile,termCompile,quadAdd,quadZero,quadConstant,quadLinear,hf,hi]
    · by_cases hi : i=u <;> by_cases hj : i=w <;>
        cases hf : f u <;> cases hg : f w <;>
        simp [complementTerm,complementedTermLinear,complementCoefficientSign,bit,
          termsCompile,termCompile,quadAdd,quadZero,quadConstant,quadLinear,quadPair,hf,hg,huw,hi,hj]
      all_goals split_ifs <;> simp_all

theorem complement_terms_linear_coefficient {n : Nat} (f : Assignment n)
    (ts : List (QTerm n)) (i : Fin n) :
    (termsCompile (complementTerms f ts)).linear i=(ts.map (complementedTermLinear f i)).sum := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    simp only [complementTerms,List.flatMap_cons,terms_compile_linear_append,
      complement_term_linear_coefficient,List.map_cons,List.sum_cons] at *
    rw [ih]

/-- Every off-diagonal coefficient changes only by the signs of its endpoints. -/
theorem complement_term_pair_coefficient {n : Nat} (f : Assignment n)
    (t : QTerm n) (i j : Fin n) :
    (termsCompile (complementTerm f t)).pair i j=
      complementCoefficientSign (f i)*complementCoefficientSign (f j)*(termCompile t).pair i j := by
  cases t with
  | constant v => simp [complementTerm,termsCompile,termCompile,quadAdd,quadZero,quadConstant]
  | linear v u =>
    cases hf : f u <;> simp [complementTerm,termsCompile,termCompile,quadAdd,quadZero,quadConstant,quadLinear,hf]
  | product v u w =>
    by_cases huw : u=w
    · subst w
      cases hf : f u <;> simp [complementTerm,termsCompile,termCompile,quadAdd,quadZero,quadConstant,quadLinear,hf]
    · cases hf : f u <;> cases hg : f w <;>
        simp only [complementTerm,hf,hg,↓reduceIte,termsCompile,quadAdd,termCompile,huw,
          quadZero,quadConstant,quadLinear,quadPair]
      all_goals
        split_ifs <;> simp_all [complementCoefficientSign,termsCompile,termCompile,quadAdd,quadZero,quadLinear,quadPair]
      all_goals split_ifs <;> simp_all
      all_goals omega

theorem complement_terms_pair_coefficient {n : Nat} (f : Assignment n)
    (ts : List (QTerm n)) (i j : Fin n) :
    (termsCompile (complementTerms f ts)).pair i j=
      complementCoefficientSign (f i)*complementCoefficientSign (f j)*(termsCompile ts).pair i j := by
  induction ts with
  | nil => simp [complementTerms,termsCompile,quadZero]
  | cons t ts ih =>
    simp only [complementTerms,List.flatMap_cons,terms_compile_pair_append,
      complement_term_pair_coefficient,termsCompile,quadAdd] at *
    rw [ih,Int.mul_add]

/-- This row-incidence formula includes diagonal-folded zero terms of the canonical list. -/
theorem flip_input_linear_exact (n m : Nat) (f : Assignment n)
    (q : Quadratic (n+m)) (i : Fin (n+m)) :
    (flipInputQubo n m f q).linear i=
      ((quadraticTermList q).map
        (complementedTermLinear (joinAssignment f (coefficientZeroAssignment m)) i)).sum := by
  exact complement_terms_linear_coefficient _ _ _

theorem flip_input_pair_exact (n m : Nat) (f : Assignment n)
    (q : Quadratic (n+m)) (i j : Fin (n+m)) (hij : i.val<j.val) :
    (flipInputQubo n m f q).pair i j=
      complementCoefficientSign (joinAssignment f (coefficientZeroAssignment m) i)*
      complementCoefficientSign (joinAssignment f (coefficientZeroAssignment m) j)*q.pair i j := by
  rw [flipInputQubo,complement_terms_pair_coefficient]
  have h := (quadratic_eval_coefficient_transport (termsCompile (quadraticTermList q)) q
    (fun z => by rw [termsCompile_correct,quadratic_term_list_eval])).2.2 i j hij
  rw [h]
  rfl

def complementedIncidentSum {n : Nat} (f : Assignment n) (q : Quadratic n) (i : Fin n) : Int :=
  sumFn n (fun u => sumFn n (fun v => if u.val<v.val then
    (if i=u then complementCoefficientSign (f i)*q.pair u v*bit (f v) else 0)+
    (if i=v then complementCoefficientSign (f i)*q.pair u v*bit (f u) else 0) else 0))

theorem complemented_canonical_product_linear {n : Nat} (f : Assignment n)
    (q : Quadratic n) (i u v : Fin n) :
    complementedTermLinear f i (.product (if u.val<v.val then q.pair u v else 0) u v)=
      if u.val<v.val then
        (if i=u then complementCoefficientSign (f i)*q.pair u v*bit (f v) else 0)+
        (if i=v then complementCoefficientSign (f i)*q.pair u v*bit (f u) else 0) else 0 := by
  by_cases h : u.val<v.val
  · have hne : u≠v := by intro he; subst v; omega
    simp only [complementedTermLinear,h,hne,↓reduceIte]
  · simp only [complementedTermLinear,h,↓reduceIte,Int.mul_zero,Int.zero_mul]
    split_ifs <;> rfl

theorem complemented_canonical_linear_sum {n : Nat} (f : Assignment n)
    (q : Quadratic n) (i : Fin n) :
    ((quadraticTermList q).map (complementedTermLinear f i)).sum=
      complementCoefficientSign (f i)*q.linear i+complementedIncidentSum f q i := by
  have hlinear (u : Fin n) : complementedTermLinear f i (.linear (q.linear u) u)=
      if u=i then complementCoefficientSign (f i)*q.linear i else 0 := by
    by_cases h : u=i
    · subst u; simp only [complementedTermLinear,↓reduceIte]
    · have hi : i≠u := Ne.symm h
      simp only [complementedTermLinear,h,hi,↓reduceIte]
  have hflat {α β : Type} (ls : List α) (fn : α → List β) (g : β → Int) :
      ((ls.flatMap fn).map g).sum=(ls.map (fun u => ((fn u).map g).sum)).sum := by
    induction ls with
    | nil => rfl
    | cons u us ih => simp only [List.flatMap_cons,List.map_append,List.sum_append,
        List.map_cons,List.sum_cons,ih]
  simp only [quadraticTermList,List.map_append,List.sum_append,List.map_cons,List.map_nil,
    List.sum_cons,List.sum_nil,complementedTermLinear,Int.zero_add]
  rw [hflat]
  simp only [List.map_ofFn,Function.comp_def]
  change sumFn n (fun u => complementedTermLinear f i (.linear (q.linear u) u))+
    sumFn n (fun u => sumFn n (fun v =>
      complementedTermLinear f i (.product (if u.val<v.val then q.pair u v else 0) u v)))=_
  rw [sumFn_congr _ _ _ hlinear,sumFn_single]
  simp only [complemented_canonical_product_linear,complementedIncidentSum]

theorem flip_input_linear_incidence (n m : Nat) (f : Assignment n)
    (q : Quadratic (n+m)) (i : Fin (n+m)) :
    (flipInputQubo n m f q).linear i=
      complementCoefficientSign (joinAssignment f (coefficientZeroAssignment m) i)*q.linear i+
      complementedIncidentSum (joinAssignment f (coefficientZeroAssignment m)) q i := by
  rw [flip_input_linear_exact,complemented_canonical_linear_sum]

theorem complement_coefficient_sign_natAbs (b : Bool) :
    (complementCoefficientSign b).natAbs=1 := by cases b <;> rfl

theorem flip_input_pair_magnitude (n m : Nat) (f : Assignment n)
    (q : Quadratic (n+m)) (i j : Fin (n+m)) (hij : i.val<j.val) :
    ((flipInputQubo n m f q).pair i j).natAbs=(q.pair i j).natAbs := by
  rw [flip_input_pair_exact _ _ _ _ _ _ hij,Int.natAbs_mul,Int.natAbs_mul,
    complement_coefficient_sign_natAbs,complement_coefficient_sign_natAbs,Nat.one_mul]

theorem aes_rcon_word_linear_incidence {a : Nat} (q : Quadratic (64+a))
    (c : Assignment 32) (i : Fin (64+a)) :
    (aesWordOutputFlipQubo q c).linear i=
      complementCoefficientSign (joinAssignment (aesWordOutputFlipFlags c)
        (coefficientZeroAssignment a) i)*q.linear i+
      complementedIncidentSum (joinAssignment (aesWordOutputFlipFlags c)
        (coefficientZeroAssignment a)) q i :=
  flip_input_linear_incidence 64 a (aesWordOutputFlipFlags c) q i

theorem aes_rcon_word_pair_magnitude {a : Nat} (q : Quadratic (64+a))
    (c : Assignment 32) (i j : Fin (64+a)) (hij : i.val<j.val) :
    ((aesWordOutputFlipQubo q c).pair i j).natAbs=(q.pair i j).natAbs :=
  flip_input_pair_magnitude 64 a (aesWordOutputFlipFlags c) q i j hij

theorem aes_rot_sub_rcon_pair_magnitude {a : Nat} (q : Quadratic (16+a))
    (c : Assignment 32) (i j : Fin (64+a*4)) (hij : i.val<j.val) :
    ((aesRotSubConstantQubo q c).pair i j).natAbs=
      ((aesRotWordSboxQubo q).pair i j).natAbs :=
  aes_rcon_word_pair_magnitude _ c i j hij


/-- Auxiliary signs stay positive, but flipped outputs still contribute incident terms. -/
theorem aes_rcon_word_auxiliary_linear {a : Nat} (q : Quadratic (64+a))
    (c : Assignment 32) (i : Fin a) :
    (aesWordOutputFlipQubo q c).linear (auxIndex 64 a i)=q.linear (auxIndex 64 a i)+
      complementedIncidentSum (joinAssignment (aesWordOutputFlipFlags c)
        (coefficientZeroAssignment a)) q (auxIndex 64 a i) := by
  rw [aes_rcon_word_linear_incidence,joinAssignment_aux]
  simp only [coefficientZeroAssignment,complementCoefficientSign,Bool.false_eq_true,↓reduceIte,Int.one_mul]

theorem aes_rcon_word_pair_zero_iff {a : Nat} (q : Quadratic (64+a))
    (c : Assignment 32) (i j : Fin (64+a)) (hij : i.val<j.val) :
    (aesWordOutputFlipQubo q c).pair i j=0 ↔ q.pair i j=0 := by
  have h := congrArg (fun v : Nat => v=0) (aes_rcon_word_pair_magnitude q c i j hij)
  exact Iff.of_eq (by simpa only [Int.natAbs_eq_zero] using h)

/-- The actual Rcon word passed into the flattened key gadget includes its incident correction. -/
theorem aes_rot_sub_rcon_flat_temporary_diagonal {a : Nat} (q : Quadratic (16+a))
    (c : Assignment 32) (i : Fin 32) :
    (aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).linear
      (auxIndex 96 (32+(a*4+32)) (inputIndex 32 (a*4+32) i))=
      complementCoefficientSign (joinAssignment (aesWordOutputFlipFlags c)
        (coefficientZeroAssignment (a*4)) (inputIndex 64 (a*4) (auxIndex 32 32 i)))*
        (aesRotWordSboxQubo q).linear (inputIndex 64 (a*4) (auxIndex 32 32 i))+
      complementedIncidentSum (joinAssignment (aesWordOutputFlipFlags c)
        (coefficientZeroAssignment (a*4))) (aesRotWordSboxQubo q)
          (inputIndex 64 (a*4) (auxIndex 32 32 i))+1 := by
  rw [aes_key_word_flat_temporary_diagonal]
  change (aesWordOutputFlipQubo (aesRotWordSboxQubo q) c).linear
    (inputIndex 64 (a*4) (auxIndex 32 32 i))+1=_
  rw [aes_rcon_word_linear_incidence]

end CryptoQUBO
