module
public import CryptoQUBO.SignedGeneralClause
@[expose] public section
namespace CryptoQUBO

def unsignedCubeSum (n : Nat) (f : Assignment n → Int) : Int :=
  ((enumBooleanAssignments n).map f).sum

theorem unsigned_cube_sum_succ (n : Nat) (f : Assignment (n+1) → Int) :
    unsignedCubeSum (n+1) f =
      unsignedCubeSum n (fun x => f (Fin.cases false x)) +
      unsignedCubeSum n (fun x => f (Fin.cases true x)) := by
  simp [unsignedCubeSum,enumBooleanAssignments,List.map_append,List.sum_append,
    List.map_map,Function.comp_def]

theorem integer_list_sum_nonnegative (xs : List Int)
    (hx : ∀ x ∈ xs, 0 ≤ x) : 0 ≤ xs.sum := by
  induction xs with
  | nil => decide
  | cons x xs ih =>
    have h0 := hx x (by simp)
    have ht := ih (fun t ht => hx t (by simp [ht]))
    simp only [List.sum_cons]
    omega

theorem integer_list_member_le_sum (xs : List Int)
    (hx : ∀ x ∈ xs, 0 ≤ x) (e : Int) (he : e ∈ xs) : e ≤ xs.sum := by
  induction xs with
  | nil => simp at he
  | cons x xs ih =>
    have h0 := hx x (by simp)
    have htail : ∀ t ∈ xs, 0 ≤ t := fun t ht => hx t (by simp [ht])
    simp only [List.mem_cons] at he
    rcases he with he | he
    · have ht := integer_list_sum_nonnegative xs htail
      simp only [List.sum_cons]
      omega
    · have ht := ih htail he
      simp only [List.sum_cons]
      omega

theorem unsigned_cube_sum_positive (n : Nat) (f : Assignment n → Int)
    (hf : ∀ x, 0 ≤ f x) (w : Assignment n) (hw : 0 < f w) :
    0 < unsignedCubeSum n f := by
  have hbound := integer_list_member_le_sum
    ((enumBooleanAssignments n).map f)
    (by intro e he; obtain ⟨x,hx,he⟩ := List.mem_map.mp he; subst e; exact hf x)
    (f w) (List.mem_map.mpr ⟨w,enum_boolean_assignments_complete n w,rfl⟩)
  unfold unsignedCubeSum
  omega

theorem alternating_cube_parity_support (n : Nat) (target : Bool)
    (f : Assignment n → Int)
    (h : ∀ x, parity n x ≠ target → f x = 0) :
    alternatingCubeSum n f =
      if target then -unsignedCubeSum n f else unsignedCubeSum n f := by
  induction n generalizing target with
  | zero =>
    cases target
    · simp [alternatingCubeSum,unsignedCubeSum,enumBooleanAssignments]
    · have he := h Fin.elim0 (by decide)
      simp [alternatingCubeSum,unsignedCubeSum,enumBooleanAssignments,he]
  | succ n ih =>
    have hfalse : ∀ x : Assignment n, parity n x ≠ target →
        f (Fin.cases false x) = 0 := by
      intro x hx
      apply h
      simpa [parity] using hx
    have htrue : ∀ x : Assignment n, parity n x ≠ !target →
        f (Fin.cases true x) = 0 := by
      intro x hx
      apply h
      simp only [parity,Fin.cases_zero,Fin.cases_succ]
      cases ht : target <;> cases hp : parity n x <;>
        simp [ht,hp] at hx ⊢
    rw [alternatingCubeSum,unsigned_cube_sum_succ,
      ih target (fun x => f (Fin.cases false x)) hfalse,
      ih (!target) (fun x => f (Fin.cases true x)) htrue]
    cases target <;> simp <;> omega

theorem integer_list_product_nonnegative (xs : List Int)
    (hx : ∀ x ∈ xs, 0 ≤ x) : 0 ≤ xs.prod := by
  induction xs with
  | nil => decide
  | cons x xs ih =>
    have h0 := hx x (by simp)
    have ht := ih (fun t ht => hx t (by simp [ht]))
    exact Int.mul_nonneg h0 ht

theorem integer_list_product_positive (xs : List Int)
    (hx : ∀ x ∈ xs, 0 < x) : 0 < xs.prod := by
  induction xs with
  | nil => decide
  | cons x xs ih =>
    have h0 := hx x (by simp)
    have ht := ih (fun t ht => hx t (by simp [ht]))
    exact Int.mul_pos h0 ht

theorem parity_all_false (n : Nat) : parity n (fun _ => false) = false := by
  induction n with
  | zero => rfl
  | succ n ih => simp [parity,ih]

theorem parity_unsatisfying_assignment (n : Nat) (target : Bool) (hn : 0 < n) :
    ∃ x : Assignment n, parity n x ≠ target := by
  cases n with
  | zero => omega
  | succ n =>
    refine ⟨Fin.cases (!target) (fun _ => false),?_⟩
    simp only [parity,Fin.cases_zero,Fin.cases_succ,parity_all_false]
    cases target <;> decide

theorem parity_auxiliary_product_support (n m : Nat) (target : Bool)
    (q : Quadratic (n+m))
    (he : Encodes (fun (x : Assignment n) (s : Assignment m) =>
      q.eval (joinAssignment x s)) (fun x => parity n x = target)) :
    ∀ x : Assignment n, parity n x ≠ !target →
      BooleanPolynomial.eval (quadraticAuxiliaryProduct q) x = 0 := by
  intro x hx
  have hp : parity n x = target := by
    cases ht : target <;> cases hv : parity n x <;> simp [ht,hv] at hx ⊢
  obtain ⟨s,hs⟩ := (he.zero_iff x).mpr hp
  rw [quadratic_auxiliary_product_eval]
  apply integer_list_product_zero
  exact List.mem_map.mpr ⟨s,enum_boolean_assignments_complete m s,hs⟩

theorem parity_auxiliary_product_nonnegative (n m : Nat) (target : Bool)
    (q : Quadratic (n+m))
    (he : Encodes (fun (x : Assignment n) (s : Assignment m) =>
      q.eval (joinAssignment x s)) (fun x => parity n x = target))
    (x : Assignment n) :
    0 ≤ BooleanPolynomial.eval (quadraticAuxiliaryProduct q) x := by
  rw [quadratic_auxiliary_product_eval]
  apply integer_list_product_nonnegative
  intro e he'
  obtain ⟨s,hs,he'⟩ := List.mem_map.mp he'
  subst e
  exact he.nonnegative x s

theorem parity_auxiliary_product_positive (n m : Nat) (target : Bool)
    (q : Quadratic (n+m))
    (he : Encodes (fun (x : Assignment n) (s : Assignment m) =>
      q.eval (joinAssignment x s)) (fun x => parity n x = target))
    (x : Assignment n) (hx : parity n x ≠ target) :
    0 < BooleanPolynomial.eval (quadraticAuxiliaryProduct q) x := by
  rw [quadratic_auxiliary_product_eval]
  apply integer_list_product_positive
  intro e he'
  obtain ⟨s,hs,he'⟩ := List.mem_map.mp he'
  subst e
  have h0 := he.nonnegative x s
  have hne : q.eval (joinAssignment x s) ≠ 0 := by
    intro hz
    exact hx ((he.zero_iff x).mp ⟨s,hz⟩)
  omega

theorem parity_auxiliary_lower_bound (n m : Nat) (target : Bool)
    (q : Quadratic (n+m))
    (he : Encodes (fun (x : Assignment n) (s : Assignment m) =>
      q.eval (joinAssignment x s)) (fun x => parity n x = target)) :
    n ≤ 2*2^m := by
  by_cases hb : n ≤ 2*2^m
  · exact hb
  · have hd : 2*2^m < n := by omega
    have hz := alternating_cube_polynomial_short n (2*2^m)
      (quadraticAuxiliaryProduct q) (quadratic_auxiliary_product_degree q) hd
    have hs := alternating_cube_parity_support n (!target)
      (fun x => BooleanPolynomial.eval (quadraticAuxiliaryProduct q) x)
      (parity_auxiliary_product_support n m target q he)
    obtain ⟨w,hw⟩ := parity_unsatisfying_assignment n target (by omega)
    have hp := unsigned_cube_sum_positive n
      (fun x => BooleanPolynomial.eval (quadraticAuxiliaryProduct q) x)
      (parity_auxiliary_product_nonnegative n m target q he) w
      (parity_auxiliary_product_positive n m target q he w hw)
    rw [hz] at hs
    cases target <;> simp at hs <;> omega

theorem parity_auxiliary_log_lower_bound (n m : Nat) (target : Bool) (hn : 2 ≤ n)
    (q : Quadratic (n+m))
    (he : Encodes (fun (x : Assignment n) (s : Assignment m) =>
      q.eval (joinAssignment x s)) (fun x => parity n x = target)) :
    (n-1).log2 ≤ m := by
  have hb := parity_auxiliary_lower_bound n m target q he
  obtain ⟨hl,_⟩ := log2_power_bracket (n-1) (by omega)
  by_cases hm : (n-1).log2 ≤ m
  · exact hm
  · have hm' : m+1 ≤ (n-1).log2 := by omega
    have hp := power_two_monotone (m+1) (n-1).log2 hm'
    simp only [Nat.pow_succ] at hp
    omega


theorem odd_register_minimum_width (n : Nat) (hn : 2 ≤ n) :
    registerWidth ((n-1)/2) = (n-1).log2 := by
  by_cases hc : (n-1)/2 = 0
  · have he : n = 2 := by omega
    subst n
    decide
  · have htwo : 2 ≤ n-1 := by omega
    rw [registerWidth,ite_eq_right hc]
    rw [Nat.log2_def (n-1),ite_eq_left htwo]

def parityHeadFlip (n : Nat) : Assignment n := fun i => decide (i.val = 0)

theorem parity_head_flip (n : Nat) (x : Assignment n) (hn : 0 < n) :
    parity n (clauseLiteralAssignment (parityHeadFlip n) x) = !(parity n x) := by
  cases n with
  | zero => omega
  | succ n =>
    simp only [parity,clauseLiteralAssignment,parityHeadFlip,
      Fin.val_zero,Fin.val_succ,Nat.add_eq_zero_iff,Nat.one_ne_zero,
      and_false,decide_true,decide_false,Bool.xor_true,Bool.xor_false]
    cases x 0 <;> cases parity n (fun i => x i.succ) <;> decide

theorem odd_bits_realizes_unit_cost (n : Nat) :
    RealizesCost (oddBitsEnergy n)
      (fun x => if parity n x then 0 else 1) := by
  have he := oddBitsEnergy_correct n
  refine ⟨?_,?_⟩
  · intro x s
    have hn := he.nonnegative x s
    cases hp : parity n x
    · have hne : oddBitsEnergy n x s ≠ 0 := by
        intro hz
        have hh := (he.zero_iff x).mp ⟨s,hz⟩
        simp [hp] at hh
      omega
    · exact hn
  · intro x
    cases hp : parity n x
    · let cap := (n-1)/2
      let k := min (population n x / 2) cap
      have hk : k ≤ cap := Nat.min_le_right _ _
      obtain ⟨s,hs⟩ := boundedValue_covers cap k hk
      refine ⟨s,?_⟩
      have hb := population_bound n x
      have hr : population n x % 2 = 0 := by
        rw [population_mod_two,hp]
        rfl
      have hd : (population n x : Int)-(1+2*(k : Int)) = 1 ∨
          (population n x : Int)-(1+2*(k : Int)) = -1 := by
        by_cases hcap : population n x / 2 ≤ cap
        · simp only [k,Nat.min_eq_left hcap]
          omega
        · have hrev : cap ≤ population n x / 2 := by omega
          simp only [k,Nat.min_eq_right hrev]
          unfold cap at *
          omega
      change squarePenalty (population n x : Int)
        (1+2*(boundedValue cap s : Int)) = 1
      rw [hs]
      unfold squarePenalty
      rcases hd with hd | hd <;> rw [hd] <;> decide
    · obtain ⟨s,hs⟩ := (he.zero_iff x).mpr hp
      exact ⟨s,hs⟩

theorem odd_bits_qubo_realizes_unit_cost (n : Nat) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (registerWidth ((n-1)/2))) =>
        (parityBitsQubo n ((n-1)/2) 1).eval (joinAssignment x s))
      (fun x => if parity n x then 0 else 1) := by
  have he := odd_bits_realizes_unit_cost n
  refine ⟨?_,?_⟩
  · intro x s
    rw [oddBitsQubo_join]
    exact he.lower_bound x s
  · intro x
    obtain ⟨s,hs⟩ := he.attained x
    exact ⟨s,by rw [oddBitsQubo_join]; exact hs⟩

theorem odd_parity_minimum_unit_cost (n : Nat) (hn : 2 ≤ n) :
    ∃ q : Quadratic (n+(n-1).log2),
      RealizesCost
        (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
          q.eval (joinAssignment x s))
        (fun x => if parity n x then 0 else 1) := by
  rw [← odd_register_minimum_width n hn]
  exact ⟨parityBitsQubo n ((n-1)/2) 1,odd_bits_qubo_realizes_unit_cost n⟩

theorem parity_minimum_unit_cost (n : Nat) (target : Bool) (hn : 2 ≤ n) :
    ∃ q : Quadratic (n+(n-1).log2),
      RealizesCost
        (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
          q.eval (joinAssignment x s))
        (fun x => if parity n x = target then 0 else 1) := by
  obtain ⟨q,hq⟩ := odd_parity_minimum_unit_cost n hn
  cases target
  · refine ⟨flipInputQubo n (n-1).log2 (parityHeadFlip n) q,?_⟩
    have he := flip_input_realizes_cost n (n-1).log2 (parityHeadFlip n) q _ hq
    have hc : (fun x : Assignment n =>
          if parity n (clauseLiteralAssignment (parityHeadFlip n) x) then (0 : Int) else 1) =
        (fun x => if parity n x = false then 0 else 1) := by
      funext x
      rw [parity_head_flip n x (by omega)]
      cases parity n x <;> rfl
    rw [hc] at he
    exact he
  · exact ⟨q,hq⟩

theorem parity_minimum_encodes (n : Nat) (target : Bool) (hn : 2 ≤ n) :
    ∃ q : Quadratic (n+(n-1).log2),
      Encodes
        (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
          q.eval (joinAssignment x s))
        (fun x => parity n x = target) := by
  obtain ⟨q,hq⟩ := parity_minimum_unit_cost n target hn
  refine ⟨q,?_⟩
  have he := unit_cost_encodes
    (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
      q.eval (joinAssignment x s)) (fun x => decide (parity n x = target)) (by simpa using hq)
  simpa using he

theorem parity_auxiliary_optimal (n : Nat) (target : Bool) (hn : 2 ≤ n) :
    (∃ q : Quadratic (n+(n-1).log2),
      RealizesCost
        (fun (x : Assignment n) (s : Assignment (n-1).log2) =>
          q.eval (joinAssignment x s))
        (fun x => if parity n x = target then 0 else 1)) ∧
    (∀ (m : Nat) (q : Quadratic (n+m)),
      Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
        (fun x => parity n x = target) → (n-1).log2 ≤ m) := by
  refine ⟨parity_minimum_unit_cost n target hn,?_⟩
  intro m q he
  exact parity_auxiliary_log_lower_bound n m target hn q he

end CryptoQUBO
