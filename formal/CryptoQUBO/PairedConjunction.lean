module
public import CryptoQUBO.IndexedFamily
@[expose] public section
namespace CryptoQUBO

theorem conjunction_true_iff_all (n : Nat) (x : Assignment n) :
    conjunction n x = true ↔ ∀ i, x i = true := by
  induction n with
  | zero =>
    constructor
    · intro _ i; exact Fin.elim0 i
    · intro _; rfl
  | succ n ih =>
    rw [conjunction,Bool.and_eq_true,ih]
    constructor
    · rintro ⟨h0,ht⟩ i
      exact Fin.cases h0 ht i
    · intro h
      exact ⟨h 0,fun i => h i.succ⟩

def conjunctionPairEven (p : Nat) (i : Fin p) : Fin (2*p) :=
  ⟨2*i.val,by have hi := i.isLt; omega⟩

def conjunctionPairOdd (p : Nat) (i : Fin p) : Fin (2*p) :=
  ⟨2*i.val+1,by have hi := i.isLt; omega⟩

theorem conjunction_pair_covers (p : Nat) (x : Assignment (2*p)) :
    (∀ i, x (conjunctionPairEven p i) = true ∧ x (conjunctionPairOdd p i) = true) ↔
      ∀ j, x j = true := by
  constructor
  · intro h j
    let i : Fin p := ⟨j.val/2,by have hj := j.isLt; omega⟩
    by_cases hm : j.val%2 = 0
    · have he : conjunctionPairEven p i = j := by
        apply Fin.ext
        simp only [conjunctionPairEven,i]
        omega
      rw [← he]
      exact (h i).1
    · have he : conjunctionPairOdd p i = j := by
        apply Fin.ext
        simp only [conjunctionPairOdd,i]
        omega
      rw [← he]
      exact (h i).2
  · intro h i
    exact ⟨h _,h _⟩

def pairedConjunctionPenalty (p : Nat) (x : Assignment (2*p)) : Int :=
  sumFn p (fun i => 1-bit (x (conjunctionPairEven p i))*bit (x (conjunctionPairOdd p i)))

theorem paired_conjunction_penalty_nonnegative (p : Nat) (x : Assignment (2*p)) :
    0 ≤ pairedConjunctionPenalty p x := by
  apply list_sum_nonnegative
  intro v hv
  obtain ⟨i,hi⟩ := List.mem_ofFn.mp hv
  rw [← hi]
  cases x (conjunctionPairEven p i) <;> cases x (conjunctionPairOdd p i) <;>
    decide

theorem paired_conjunction_penalty_zero_iff (p : Nat) (x : Assignment (2*p)) :
    pairedConjunctionPenalty p x = 0 ↔ conjunction (2*p) x = true := by
  have hn : ∀ v ∈ List.ofFn (fun i =>
      1-bit (x (conjunctionPairEven p i))*bit (x (conjunctionPairOdd p i))), 0 ≤ v := by
    intro v hv
    obtain ⟨i,hi⟩ := List.mem_ofFn.mp hv
    rw [← hi]
    cases x (conjunctionPairEven p i) <;> cases x (conjunctionPairOdd p i) <;> decide
  have hz := list_sum_zero_iff _ hn
  rw [conjunction_true_iff_all,← conjunction_pair_covers]
  rw [pairedConjunctionPenalty,sumFn,hz]
  constructor
  · intro h i
    have he := h _ (List.mem_ofFn.mpr ⟨i,rfl⟩)
    cases h0 : x (conjunctionPairEven p i) <;>
      cases h1 : x (conjunctionPairOdd p i) <;> simp [bit,h0,h1] at he ⊢
  · intro h v hv
    obtain ⟨i,hi⟩ := List.mem_ofFn.mp hv
    rw [← hi,(h i).1,(h i).2]
    rfl

theorem sumFn_integer_sub (n : Nat) (f g : Fin n → Int) :
    sumFn n (fun i => f i-g i) = sumFn n f-sumFn n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumFn,List.ofFn_succ,List.sum_cons]
    have ht := ih (fun i => f i.succ) (fun i => g i.succ)
    unfold sumFn at ht
    rw [ht]
    omega

theorem sumFn_ones (n : Nat) : sumFn n (fun _ => 1) = (n : Int) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumFn,List.ofFn_succ,List.sum_cons] at ih ⊢
    simp only [Int.natCast_add,Int.natCast_one]
    omega

theorem paired_conjunction_penalty_literal (p : Nat) (x : Assignment (2*p)) :
    pairedConjunctionPenalty p x =
      (p : Int)-sumFn p (fun i =>
        bit (x (conjunctionPairOdd p i))*bit (x (conjunctionPairEven p i))) := by
  rw [pairedConjunctionPenalty,sumFn_integer_sub,sumFn_ones]
  congr 1
  apply sumFn_congr
  intro i
  exact Int.mul_comm _ _

def pairedConjunctionTerms (p : Nat) : List (QTerm (2*p)) :=
  (List.ofFn (fun i : Fin p => i)).flatMap (fun i =>
    [.constant 1,.product (-1) (conjunctionPairEven p i) (conjunctionPairOdd p i)])

def pairedConjunctionQubo (p : Nat) : Quadratic (2*p+0) :=
  termsCompile (pairedConjunctionTerms p)

theorem paired_conjunction_qubo_eval (p : Nat) (x : Assignment (2*p))
    (s : Assignment 0) :
    (pairedConjunctionQubo p).eval (joinAssignment x s) = pairedConjunctionPenalty p x := by
  have hx : joinAssignment x s = x := by
    funext i
    exact joinAssignment_input x s i
  rw [pairedConjunctionQubo,hx,termsCompile_correct,pairedConjunctionTerms,flatmap_terms_eval]
  simp [termsEval,termEval,List.map_ofFn,pairedConjunctionPenalty,sumFn,
    Function.comp_def,Int.sub_eq_add_neg,Int.neg_mul]

theorem paired_conjunction_qubo_encodes (p : Nat) :
    Encodes
      (fun (x : Assignment (2*p)) (s : Assignment 0) =>
        (pairedConjunctionQubo p).eval (joinAssignment x s))
      (fun x => conjunction (2*p) x = true) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (pairedConjunctionQubo p).eval (joinAssignment x s)
    rw [paired_conjunction_qubo_eval]
    exact paired_conjunction_penalty_nonnegative p x
  · intro x
    simp only [paired_conjunction_qubo_eval]
    constructor
    · rintro ⟨_,h⟩
      exact (paired_conjunction_penalty_zero_iff p x).mp h
    · intro h
      exact ⟨fun _ => false,(paired_conjunction_penalty_zero_iff p x).mpr h⟩

theorem paired_conjunction_source_formula (p : Nat) (x : Assignment (2*p))
    (s : Assignment 0) :
    (pairedConjunctionQubo p).eval (joinAssignment x s) =
      (p : Int)-sumFn p (fun i =>
        bit (x (conjunctionPairOdd p i))*bit (x (conjunctionPairEven p i))) := by
  rw [paired_conjunction_qubo_eval,paired_conjunction_penalty_literal]


theorem join_zero_assignment (n : Nat) (x : Assignment n) (s : Assignment 0) :
    joinAssignment x s = x := by
  funext i
  exact joinAssignment_input x s i

theorem paired_conjunction_terms_eval (p : Nat) (x : Assignment (2*p)) :
    termsEval (pairedConjunctionTerms p) x = pairedConjunctionPenalty p x := by
  have he := paired_conjunction_qubo_eval p x (fun _ => false)
  simpa only [pairedConjunctionQubo,join_zero_assignment,termsCompile_correct] using he

def oddPairedConjunctionTerms (p : Nat) : List (QTerm (2*p+1)) :=
  reindexTerms (inputIndex (2*p) 1) (pairedConjunctionTerms p) ++
    [.constant 1,.linear (-1) (auxIndex (2*p) 1 0)]

def oddPairedConjunctionQubo (p : Nat) : Quadratic ((2*p+1)+0) :=
  termsCompile (oddPairedConjunctionTerms p)

theorem odd_paired_conjunction_qubo_eval (p : Nat) (x : Assignment (2*p+1))
    (s : Assignment 0) :
    (oddPairedConjunctionQubo p).eval (joinAssignment x s) =
      pairedConjunctionPenalty p (fun i => x (inputIndex (2*p) 1 i)) +
        (1-bit (x (auxIndex (2*p) 1 0))) := by
  rw [oddPairedConjunctionQubo,join_zero_assignment,termsCompile_correct,
    oddPairedConjunctionTerms,termsEval_append,reindex_terms_eval,paired_conjunction_terms_eval]
  simp [termsEval,termEval,Int.sub_eq_add_neg]

theorem conjunction_prefix_and_last (p : Nat) (x : Assignment (2*p+1)) :
    conjunction (2*p+1) x = true ↔
      conjunction (2*p) (fun i => x (inputIndex (2*p) 1 i)) = true ∧
      x (auxIndex (2*p) 1 0) = true := by
  simp only [conjunction_true_iff_all]
  constructor
  · intro h
    exact ⟨fun i => h _,h _⟩
  · rintro ⟨hp,hl⟩ j
    by_cases hj : j.val < 2*p
    · have he : inputIndex (2*p) 1 ⟨j.val,hj⟩ = j := by
        apply Fin.ext; rfl
      rw [← he]
      exact hp _
    · have he : auxIndex (2*p) 1 0 = j := by
        apply Fin.ext
        have hi := j.isLt
        simp only [auxIndex]
        omega
      rw [← he]
      exact hl

theorem odd_paired_conjunction_nonnegative (p : Nat) (x : Assignment (2*p+1))
    (s : Assignment 0) :
    0 ≤ (oddPairedConjunctionQubo p).eval (joinAssignment x s) := by
  rw [odd_paired_conjunction_qubo_eval]
  have hn := paired_conjunction_penalty_nonnegative p
    (fun i => x (inputIndex (2*p) 1 i))
  cases hx : x (auxIndex (2*p) 1 0) <;> simp [bit] <;> omega

theorem odd_paired_conjunction_zero_iff (p : Nat) (x : Assignment (2*p+1))
    (s : Assignment 0) :
    (oddPairedConjunctionQubo p).eval (joinAssignment x s) = 0 ↔
      conjunction (2*p+1) x = true := by
  rw [odd_paired_conjunction_qubo_eval,conjunction_prefix_and_last]
  have hn := paired_conjunction_penalty_nonnegative p
    (fun i => x (inputIndex (2*p) 1 i))
  have hz := paired_conjunction_penalty_zero_iff p
    (fun i => x (inputIndex (2*p) 1 i))
  cases hx : x (auxIndex (2*p) 1 0) <;> simp [bit] <;> omega

theorem odd_paired_conjunction_encodes (p : Nat) :
    Encodes
      (fun (x : Assignment (2*p+1)) (s : Assignment 0) =>
        (oddPairedConjunctionQubo p).eval (joinAssignment x s))
      (fun x => conjunction (2*p+1) x = true) := by
  refine ⟨odd_paired_conjunction_nonnegative p,?_⟩
  intro x
  constructor
  · rintro ⟨s,hs⟩
    exact (odd_paired_conjunction_zero_iff p x s).mp hs
  · intro hx
    exact ⟨fun _ => false,(odd_paired_conjunction_zero_iff p x _).mpr hx⟩

theorem odd_paired_conjunction_source_formula (p : Nat) (x : Assignment (2*p+1))
    (s : Assignment 0) :
    (oddPairedConjunctionQubo p).eval (joinAssignment x s) =
      (p+1 : Int)-sumFn p (fun i =>
        bit (x (inputIndex (2*p) 1 (conjunctionPairOdd p i))) *
          bit (x (inputIndex (2*p) 1 (conjunctionPairEven p i)))) -
        bit (x (auxIndex (2*p) 1 0)) := by
  rw [odd_paired_conjunction_qubo_eval,paired_conjunction_penalty_literal]
  omega


theorem dependent_function_heq {A : Type} {B : A → Type}
    (f : (a : A) → B a) {a b : A} (h : a=b) : HEq (f a) (f b) := by
  cases h
  rfl

def allPairedConjunctionQubo (n : Nat) : Quadratic (n+0) :=
  if h : n%2 = 0 then
    cast (congrArg (fun k => Quadratic (k+0)) (by omega : 2*(n/2)=n))
      (pairedConjunctionQubo (n/2))
  else
    cast (congrArg (fun k => Quadratic (k+0)) (by omega : 2*(n/2)+1=n))
      (oddPairedConjunctionQubo (n/2))

theorem all_paired_conjunction_even (p : Nat) :
    allPairedConjunctionQubo (2*p) = pairedConjunctionQubo p := by
  have hd : (2*p)/2=p := by omega
  have hm : (2*p)%2=0 := by omega
  rw [allPairedConjunctionQubo,dite_eq_left hm]
  apply eq_of_heq
  exact (cast_heq _ _).trans (dependent_function_heq pairedConjunctionQubo hd)

theorem all_paired_conjunction_odd (p : Nat) :
    allPairedConjunctionQubo (2*p+1) = oddPairedConjunctionQubo p := by
  have hd : (2*p+1)/2=p := by omega
  have hm : (2*p+1)%2=1 := by omega
  rw [allPairedConjunctionQubo,dite_eq_right (by omega : ¬ (2*p+1)%2=0)]
  apply eq_of_heq
  exact (cast_heq _ _).trans (dependent_function_heq oddPairedConjunctionQubo hd)

theorem all_paired_conjunction_encodes (n : Nat) :
    Encodes
      (fun (x : Assignment n) (s : Assignment 0) =>
        (allPairedConjunctionQubo n).eval (joinAssignment x s))
      (fun x => conjunction n x = true) := by
  obtain ⟨p,hp⟩ : ∃ p, n=2*p ∨ n=2*p+1 := ⟨n/2,by omega⟩
  rcases hp with hp | hp
  · subst n
    rw [all_paired_conjunction_even]
    exact paired_conjunction_qubo_encodes p
  · subst n
    rw [all_paired_conjunction_odd]
    exact odd_paired_conjunction_encodes p

end CryptoQUBO

