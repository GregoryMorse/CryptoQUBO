module
public import CryptoQUBO.PairedConjunction
public import CryptoQUBO.AffineSquareCoefficients
@[expose] public section
namespace CryptoQUBO

def currentConjunctionSquare (n : Nat) : Quadratic n := parityBitsQubo n 0 (n : Int)

theorem current_conjunction_one_minterm (n : Nat) (x : Assignment n) :
    conjunction n x=true ↔ x=(fun _ => true) := by
  rw [conjunction_true_iff_all]
  constructor
  · intro h; exact funext h
  · intro h i; rw [h]

theorem current_conjunction_population_literal (n : Nat) (x : Assignment n) :
    (population n x : Int)=sumFn n (fun i => bit (x i)) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [population,Int.natCast_add,natBit_cast,sumFn,List.ofFn_succ,List.sum_cons]
    exact congrArg (fun z => bit (x 0)+z) (ih (fun i => x i.succ))

theorem current_conjunction_population_zero (n : Nat) :
    (population n (coefficientZeroAssignment n) : Int)=0 := by
  rw [current_conjunction_population_literal]
  change sumFn n (fun _ => 0)=0
  exact sumFn_zero n

theorem current_conjunction_population_one (n : Nat) (i : Fin n) :
    (population n (coefficientOneAssignment i) : Int)=1 := by
  rw [current_conjunction_population_literal]
  have h (j : Fin n) : bit (coefficientOneAssignment i j)=if j=i then 1 else 0 := by
    by_cases he : j=i <;> simp [coefficientOneAssignment,bit,he]
  change sumFn n (fun j => bit (coefficientOneAssignment i j))=1
  simp only [h,sumFn_single]

theorem current_conjunction_population_two (n : Nat) (i j : Fin n) (hne : i≠j) :
    (population n (coefficientTwoAssignment i j) : Int)=2 := by
  rw [current_conjunction_population_literal]
  have h (k : Fin n) : bit (coefficientTwoAssignment i j k)=
      (if k=i then 1 else 0)+(if k=j then 1 else 0) := by
    by_cases hi : k=i <;> by_cases hj : k=j <;>
      simp_all [coefficientTwoAssignment,bit]
  change sumFn n (fun k => bit (coefficientTwoAssignment i j k))=2
  simp [h,sumFn_add,sumFn_single]

theorem current_conjunction_square_literal (n : Nat) (x : Assignment n) :
    (currentConjunctionSquare n).eval x=
      ((n : Int)-(population n x : Int))*((n : Int)-(population n x : Int)) := by
  have h:=conjunctionQubo_literal n x (fun _ => false)
  rw [join_zero_assignment] at h
  simpa only [currentConjunctionSquare,squarePenalty,Int.pow_succ,Int.pow_zero,Int.mul_one,Int.one_mul] using h

theorem current_conjunction_square_constant (n : Nat) :
    (currentConjunctionSquare n).constant=(n : Int)*(n : Int) := by
  have h:=current_conjunction_square_literal n (coefficientZeroAssignment n)
  rw [quadratic_coefficient_zero_eval,current_conjunction_population_zero] at h
  simpa using h

theorem current_conjunction_square_linear (n : Nat) (i : Fin n) :
    (currentConjunctionSquare n).linear i=1-2*(n : Int) := by
  have h:=current_conjunction_square_literal n (coefficientOneAssignment i)
  rw [quadratic_coefficient_one_eval,current_conjunction_population_one,
    current_conjunction_square_constant] at h
  simp only [Int.sub_mul,Int.mul_sub,Int.mul_one,Int.one_mul] at h
  omega

theorem current_conjunction_square_pair (n : Nat) (i j : Fin n) (hij : i.val<j.val) :
    (currentConjunctionSquare n).pair i j=2 := by
  have hn : i≠j := by intro h; subst j; omega
  have h:=current_conjunction_square_literal n (coefficientTwoAssignment i j)
  rw [quadratic_coefficient_two_eval _ _ _ hij,current_conjunction_population_two _ _ _ hn,
    current_conjunction_square_constant,current_conjunction_square_linear,
    current_conjunction_square_linear] at h
  simp only [Int.sub_mul,Int.mul_sub] at h
  omega

theorem current_conjunction_pair_distinct (p : Nat) (i : Fin p) :
    conjunctionPairEven p i ≠ conjunctionPairOdd p i := by
  intro h
  have he:=congrArg Fin.val h
  simp only [conjunctionPairEven,conjunctionPairOdd] at he
  omega

theorem current_conjunction_pair_zero (p : Nat) :
    pairedConjunctionPenalty p (coefficientZeroAssignment (2*p))=(p : Int) := by
  rw [paired_conjunction_penalty_literal]
  simp [coefficientZeroAssignment,bit,sumFn_zero]

theorem current_conjunction_pair_one (p : Nat) (i : Fin (2*p)) :
    pairedConjunctionPenalty p (coefficientOneAssignment i)=(p : Int) := by
  rw [paired_conjunction_penalty_literal]
  have h (k : Fin p) :
      bit (coefficientOneAssignment i (conjunctionPairOdd p k))*
        bit (coefficientOneAssignment i (conjunctionPairEven p k))=0 := by
    have hd:=current_conjunction_pair_distinct p k
    by_cases he : conjunctionPairEven p k=i <;> by_cases ho : conjunctionPairOdd p k=i <;>
      simp_all [coefficientOneAssignment,bit]
  simp only [h,sumFn_zero,Int.sub_zero]

theorem current_conjunction_pair_two (p : Nat) (i j : Fin (2*p)) (hij : i.val<j.val) :
    pairedConjunctionPenalty p (coefficientTwoAssignment i j)=
      (p : Int)-(if i.val%2=0 ∧ j.val=i.val+1 then 1 else 0) := by
  rw [paired_conjunction_penalty_literal]
  by_cases hm : i.val%2=0 ∧ j.val=i.val+1
  · let k : Fin p := ⟨i.val/2,by have hi:=i.isLt; omega⟩
    have h (l : Fin p) :
        bit (coefficientTwoAssignment i j (conjunctionPairOdd p l))*
          bit (coefficientTwoAssignment i j (conjunctionPairEven p l))=
          if l=k then 1 else 0 := by
      have ht : ((conjunctionPairOdd p l=i ∨ conjunctionPairOdd p l=j) ∧
          (conjunctionPairEven p l=i ∨ conjunctionPairEven p l=j)) ↔ l=k := by
        simp only [Fin.ext_iff,conjunctionPairOdd,conjunctionPairEven,k]
        omega
      have he : bit (coefficientTwoAssignment i j (conjunctionPairOdd p l))*
          bit (coefficientTwoAssignment i j (conjunctionPairEven p l))=
          if (conjunctionPairOdd p l=i ∨ conjunctionPairOdd p l=j) ∧
            (conjunctionPairEven p l=i ∨ conjunctionPairEven p l=j) then 1 else 0 := by
        by_cases ho : conjunctionPairOdd p l=i ∨ conjunctionPairOdd p l=j <;>
          by_cases hv : conjunctionPairEven p l=i ∨ conjunctionPairEven p l=j <;>
          simp [coefficientTwoAssignment,bit,ho,hv]
      rw [he]
      simp only [ht]
    simp [h,sumFn_single,hm]
  · have h (l : Fin p) :
        bit (coefficientTwoAssignment i j (conjunctionPairOdd p l))*
          bit (coefficientTwoAssignment i j (conjunctionPairEven p l))=0 := by
      have ht : ¬((conjunctionPairOdd p l=i ∨ conjunctionPairOdd p l=j) ∧
          (conjunctionPairEven p l=i ∨ conjunctionPairEven p l=j)) := by
        simp only [Fin.ext_iff,conjunctionPairOdd,conjunctionPairEven]
        omega
      by_cases ho : conjunctionPairOdd p l=i ∨ conjunctionPairOdd p l=j <;>
        by_cases hv : conjunctionPairEven p l=i ∨ conjunctionPairEven p l=j <;>
        simp [coefficientTwoAssignment,bit,ho,hv] <;> exact False.elim (ht ⟨ho,hv⟩)
    simp [h,sumFn_zero,hm]

theorem current_conjunction_even_constant (p : Nat) :
    (pairedConjunctionQubo p).constant=(p : Int) := by
  have h:=paired_conjunction_qubo_eval p (coefficientZeroAssignment (2*p)) (fun _ => false)
  rw [join_zero_assignment,current_conjunction_pair_zero] at h
  exact (quadratic_coefficient_zero_eval (pairedConjunctionQubo p)).symm.trans h

theorem current_conjunction_even_linear (p : Nat) (i : Fin (2*p)) :
    (pairedConjunctionQubo p).linear i=0 := by
  have h:=paired_conjunction_qubo_eval p (coefficientOneAssignment i) (fun _ => false)
  rw [join_zero_assignment,quadratic_coefficient_one_eval,current_conjunction_pair_one,
    current_conjunction_even_constant] at h
  omega

theorem current_conjunction_even_pair (p : Nat) (i j : Fin (2*p)) (hij : i.val<j.val) :
    (pairedConjunctionQubo p).pair i j=
      if i.val%2=0 ∧ j.val=i.val+1 then -1 else 0 := by
  have h:=paired_conjunction_qubo_eval p (coefficientTwoAssignment i j) (fun _ => false)
  rw [join_zero_assignment,quadratic_coefficient_two_eval _ _ _ hij,
    current_conjunction_pair_two _ _ _ hij,current_conjunction_even_constant,
    current_conjunction_even_linear,current_conjunction_even_linear] at h
  split <;> simp_all <;> omega

theorem current_conjunction_even_coefficient_bound (p : Nat) :
    (∀ i, -1≤(pairedConjunctionQubo p).linear i ∧ (pairedConjunctionQubo p).linear i≤1) ∧
      (∀ i j, i.val<j.val → -1≤(pairedConjunctionQubo p).pair i j ∧
        (pairedConjunctionQubo p).pair i j≤1) := by
  constructor
  · intro i; rw [current_conjunction_even_linear]; decide
  · intro i j h; rw [current_conjunction_even_pair _ _ _ h]; split <;> decide

theorem current_conjunction_even_strict_reduction (p : Nat) (positive : 0<p)
    (i : Fin (2*p)) :
    (∀ u, -1≤(pairedConjunctionQubo p).linear u ∧ (pairedConjunctionQubo p).linear u≤1) ∧
      (∀ u v, u.val<v.val → -1≤(pairedConjunctionQubo p).pair u v ∧
        (pairedConjunctionQubo p).pair u v≤1) ∧
      (currentConjunctionSquare (2*p)).linear i < -1 := by
  refine ⟨(current_conjunction_even_coefficient_bound p).1,
    (current_conjunction_even_coefficient_bound p).2,?_⟩
  rw [current_conjunction_square_linear]
  omega


theorem current_conjunction_prefix_one (p : Nat) (i : Fin (2*p+1)) (hi : i.val<2*p) :
    (fun k => coefficientOneAssignment i (inputIndex (2*p) 1 k))=
      coefficientOneAssignment (⟨i.val,hi⟩ : Fin (2*p)) := by
  funext k
  simp only [coefficientOneAssignment,inputIndex,Fin.ext_iff]

theorem current_conjunction_prefix_last (p : Nat) :
    (fun k => coefficientOneAssignment (auxIndex (2*p) 1 0) (inputIndex (2*p) 1 k))=
      coefficientZeroAssignment (2*p) := by
  funext k
  have hk:=k.isLt
  simp only [coefficientOneAssignment,coefficientZeroAssignment,inputIndex,auxIndex,Fin.ext_iff]
  have hn : ¬k.val=2*p := by omega
  simp [hn]

theorem current_conjunction_odd_constant (p : Nat) :
    (oddPairedConjunctionQubo p).constant=(p : Int)+1 := by
  have h:=odd_paired_conjunction_qubo_eval p (coefficientZeroAssignment (2*p+1)) (fun _ => false)
  rw [join_zero_assignment] at h
  have hp : (fun i => coefficientZeroAssignment (2*p+1) (inputIndex (2*p) 1 i))=
      coefficientZeroAssignment (2*p) := rfl
  rw [hp,current_conjunction_pair_zero] at h
  simp only [coefficientZeroAssignment,bit,Bool.false_eq_true,↓reduceIte,Int.sub_zero] at h
  exact (quadratic_coefficient_zero_eval (oddPairedConjunctionQubo p)).symm.trans h

theorem current_conjunction_odd_linear (p : Nat) (i : Fin (2*p+1)) :
    (oddPairedConjunctionQubo p).linear i=if i.val=2*p then -1 else 0 := by
  have h:=odd_paired_conjunction_qubo_eval p (coefficientOneAssignment i) (fun _ => false)
  rw [join_zero_assignment,quadratic_coefficient_one_eval,current_conjunction_odd_constant] at h
  by_cases hi : i.val<2*p
  · rw [current_conjunction_prefix_one p i hi,current_conjunction_pair_one] at h
    have hn : auxIndex (2*p) 1 0 ≠ i := by
      intro he
      have hv:=congrArg Fin.val he
      change 2*p=i.val at hv
      omega
    simp [coefficientOneAssignment,bit,hn] at h
    have hne : i.val≠2*p := by omega
    simp only [hne,↓reduceIte]; omega
  · have he : i=auxIndex (2*p) 1 0 := by
      apply Fin.ext; simp only [auxIndex]; have hb:=i.isLt; omega
    subst i
    rw [current_conjunction_prefix_last,current_conjunction_pair_zero] at h
    have hb : bit (coefficientOneAssignment (auxIndex (2*p) 1 0) (auxIndex (2*p) 1 0))=1 := by
      simp [coefficientOneAssignment,bit]
    rw [hb] at h
    have hl : (auxIndex (2*p) 1 0).val=2*p := by change 2*p+0=2*p; omega
    rw [hl,if_pos rfl]
    omega

theorem current_conjunction_odd_pair (p : Nat) (i j : Fin (2*p+1)) (hij : i.val<j.val) :
    (oddPairedConjunctionQubo p).pair i j=
      if i.val%2=0 ∧ j.val=i.val+1 then -1 else 0 := by
  have h:=odd_paired_conjunction_qubo_eval p (coefficientTwoAssignment i j) (fun _ => false)
  rw [join_zero_assignment,quadratic_coefficient_two_eval _ _ _ hij,
    current_conjunction_odd_constant,current_conjunction_odd_linear,
    current_conjunction_odd_linear] at h
  by_cases hj : j.val<2*p
  · have hi : i.val<2*p := by omega
    have hp : (fun k => coefficientTwoAssignment i j (inputIndex (2*p) 1 k))=
        coefficientTwoAssignment (⟨i.val,hi⟩ : Fin (2*p)) ⟨j.val,hj⟩ := by
      funext k; simp only [coefficientTwoAssignment,inputIndex,Fin.ext_iff]
    have hn : ¬(auxIndex (2*p) 1 0=i ∨ auxIndex (2*p) 1 0=j) := by
      simp only [Fin.ext_iff,auxIndex]; omega
    rw [hp,current_conjunction_pair_two _ _ _ hij] at h
    simp [coefficientTwoAssignment,bit,hn] at h
    have hi0 : i.val≠2*p := by omega
    have hj0 : j.val≠2*p := by omega
    simp only [hi0,hj0,↓reduceIte] at h
    split <;> simp_all <;> omega
  · have hi : i.val<2*p := by have hb:=j.isLt; omega
    have hj0 : j.val=2*p := by have hb:=j.isLt; omega
    have hp : (fun k => coefficientTwoAssignment i j (inputIndex (2*p) 1 k))=
        coefficientOneAssignment (⟨i.val,hi⟩ : Fin (2*p)) := by
      funext k
      have hk:=k.isLt
      have hn : k.val≠j.val := by omega
      simp [coefficientTwoAssignment,coefficientOneAssignment,inputIndex,Fin.ext_iff,hn]
    have hn : auxIndex (2*p) 1 0=j := Fin.ext (by simp only [auxIndex]; omega)
    rw [hp,current_conjunction_pair_one] at h
    simp [coefficientTwoAssignment,bit,hn] at h
    have hi0 : i.val≠2*p := by omega
    have hpair : ¬(i.val%2=0 ∧ j.val=i.val+1) := by omega
    simp only [hi0,hj0,↓reduceIte] at h
    simp only [hpair,↓reduceIte]; omega

theorem current_conjunction_odd_coefficient_bound (p : Nat) :
    (∀ i, -1≤(oddPairedConjunctionQubo p).linear i ∧ (oddPairedConjunctionQubo p).linear i≤1) ∧
      (∀ i j, i.val<j.val → -1≤(oddPairedConjunctionQubo p).pair i j ∧
        (oddPairedConjunctionQubo p).pair i j≤1) := by
  constructor
  · intro i; rw [current_conjunction_odd_linear]; split <;> decide
  · intro i j h; rw [current_conjunction_odd_pair _ _ _ h]; split <;> decide

theorem current_conjunction_all_coefficient_bound (n : Nat) :
    (∀ i, -1≤(allPairedConjunctionQubo n).linear i ∧ (allPairedConjunctionQubo n).linear i≤1) ∧
      (∀ i j, i.val<j.val → -1≤(allPairedConjunctionQubo n).pair i j ∧
        (allPairedConjunctionQubo n).pair i j≤1) := by
  obtain ⟨p,hp⟩ : ∃ p, n=2*p ∨ n=2*p+1 := ⟨n/2,by omega⟩
  rcases hp with hp | hp <;> subst n
  · rw [all_paired_conjunction_even]; exact current_conjunction_even_coefficient_bound p
  · rw [all_paired_conjunction_odd]; exact current_conjunction_odd_coefficient_bound p

theorem current_conjunction_strict_reduction (n : Nat) (hn : 2≤n) (i : Fin n) :
    (∀ u, -1≤(allPairedConjunctionQubo n).linear u ∧ (allPairedConjunctionQubo n).linear u≤1) ∧
      (∀ u v, u.val<v.val → -1≤(allPairedConjunctionQubo n).pair u v ∧
        (allPairedConjunctionQubo n).pair u v≤1) ∧
      (currentConjunctionSquare n).linear i < -1 := by
  refine ⟨(current_conjunction_all_coefficient_bound n).1,
    (current_conjunction_all_coefficient_bound n).2,?_⟩
  rw [current_conjunction_square_linear]; omega

theorem current_conjunction_empty_boundary (x : Assignment 0) (s : Assignment 0) :
    conjunction 0 x=true ∧ (currentConjunctionSquare 0).eval x=0 ∧
      (allPairedConjunctionQubo 0).eval (joinAssignment x s)=0 := by
  constructor
  · rfl
  constructor
  · rw [current_conjunction_square_literal]; rfl
  · have h:=paired_conjunction_qubo_eval 0 x s
    rw [all_paired_conjunction_even 0]
    exact h

theorem current_conjunction_unit_boundary (x : Assignment 1) (s : Assignment 0) :
    (currentConjunctionSquare 1).eval x=1-bit (x 0) ∧
      (allPairedConjunctionQubo 1).eval (joinAssignment x s)=1-bit (x 0) := by
  constructor
  · rw [current_conjunction_square_literal]
    cases hx : x 0 <;> simp [population,natBit,bit,hx]
  · rw [all_paired_conjunction_odd 0,odd_paired_conjunction_qubo_eval]
    have hi : auxIndex (2*0) 1 0=(0 : Fin 1) := by apply Fin.ext; rfl
    rw [hi]
    simp [pairedConjunctionPenalty,sumFn]

def currentConjunctionPrintedOddCharitable (p : Nat) (x : Assignment (2*p+1)) : Int :=
  pairedConjunctionPenalty p (fun i => x (inputIndex (2*p) 1 i)) + 1 +
    (bit (x (auxIndex (2*p) 1 0))-1)

theorem current_conjunction_printed_odd_failure (p : Nat) :
    currentConjunctionPrintedOddCharitable p (fun _ => true)=1 ∧
      (oddPairedConjunctionQubo p).eval (joinAssignment (fun _ => true) (fun _ => false))=0 := by
  have hz : pairedConjunctionPenalty p (fun _ => true)=0 :=
    (paired_conjunction_penalty_zero_iff p _).mpr
      ((current_conjunction_one_minterm (2*p) _).mpr rfl)
  constructor
  · simp [currentConjunctionPrintedOddCharitable,hz,bit]
  · rw [odd_paired_conjunction_qubo_eval,hz]; rfl

theorem current_conjunction_printed_unit_false_zero :
    currentConjunctionPrintedOddCharitable 0 (fun _ => false)=0 ∧
      conjunction 1 (fun _ => false)=false := by decide

end CryptoQUBO
