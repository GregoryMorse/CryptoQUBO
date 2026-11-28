module
public import CryptoQUBO.OlderCovering
@[expose] public section
namespace CryptoQUBO

def coveringNextCounts : Nat → Int → List Nat → List Int
  | _,_,[] => []
  | previous,p,next::rest =>
    let q := p - (max 1 (next-previous) : Nat)
    q :: coveringNextCounts next q rest

def coveringUpperCounts (n : Int) : List Nat → List Int
  | [] => []
  | w::ws => (n-(w : Int)) :: coveringNextCounts w (n-(w : Int)) ws

def coveringPrintedCounts (n : Int) : List Nat → List Int
  | [] => []
  | w::ws => (n-2) :: coveringNextCounts w (n-2) ws

def CoveringCountRoots (n : Int) : List Nat → List Int → Prop
  | [],[] => True
  | w::ws,p::ps => (p = n-(w : Int) ∨ p = n-(w : Int)-1) ∧ CoveringCountRoots n ws ps
  | _,_ => False

theorem covering_next_counts_length (previous : Nat) (p : Int) (ws : List Nat) :
    (coveringNextCounts previous p ws).length = ws.length := by
  induction ws generalizing previous p with
  | nil => rfl
  | cons w ws ih => simp [coveringNextCounts,ih]

theorem covering_printed_counts_length (n : Int) (ws : List Nat) :
    (coveringPrintedCounts n ws).length = ws.length := by
  cases ws <;> simp [coveringPrintedCounts,covering_next_counts_length]

theorem covering_strict_step (n p : Int) (previous next : Nat)
    (hw : previous < next)
    (hp : p = n-(previous : Int) ∨ p = n-(previous : Int)-1) :
    p-(max 1 (next-previous) : Nat) = n-(next : Int) ∨
      p-(max 1 (next-previous) : Nat) = n-(next : Int)-1 := by
  have hg : 1 ≤ next-previous := by omega
  rw [Nat.max_eq_right hg]
  rcases hp with hp | hp <;> omega

theorem covering_next_upper_step (n : Int) (previous next : Nat)
    (ws : List Nat) (hw : previous < next) :
    coveringNextCounts previous (n-(previous : Int)) (next::ws) =
      coveringUpperCounts n (next::ws) := by
  have hg : 1 ≤ next-previous := by omega
  have he : n-(previous : Int)-(max 1 (next-previous) : Nat) = n-(next : Int) := by
    rw [Nat.max_eq_right hg]
    omega
  simp only [coveringNextCounts,coveringUpperCounts,he]

theorem doubling_covering_count_roots (n p : Int) (m previous w : Nat)
    (hw : 0 < w) (hprev : previous < w)
    (hp : p = n-(previous : Int) ∨ p = n-(previous : Int)-1) :
    CoveringCountRoots n (doublingWeights m w) (coveringNextCounts previous p (doublingWeights m w)) := by
  induction m generalizing previous w p with
  | zero => trivial
  | succ m ih =>
    have hstep := covering_strict_step n p previous w hprev hp
    simp only [doublingWeights,coveringNextCounts,CoveringCountRoots]
    refine ⟨hstep,?_⟩
    exact ih _ _ _ (by omega) (by omega) hstep

theorem corrected_covering_first_positive (m w c : Nat) (hw : 0 < w) (hc : 0 < c)
    (v : Nat) (ws : List Nat) (he : correctedCoveringWeights m w c = v::ws) :
    w < v := by
  cases m with
  | zero => simp [correctedCoveringWeights] at he
  | succ m =>
    by_cases hcw : c ≤ w <;> simp [correctedCoveringWeights,hcw] at he <;> omega

theorem corrected_covering_capacity_after_carry (m w c : Nat)
    (hc : c ≤ w*(2^(m+1)-1)) :
    c-w ≤ (2*w)*(2^m-1) := by
  have hpos := power_two_positive m
  simp only [Nat.pow_succ] at hc
  rw [Nat.mul_sub] at hc ⊢
  simp only [Nat.mul_one,Nat.mul_assoc,Nat.mul_left_comm,Nat.mul_comm] at hc ⊢
  omega

theorem covering_isolated_coefficient_at_roots (n : Nat) (w p : Int)
    (hp : p = (n : Int)-w ∨ p = (n : Int)-w-1) :
    -((1-(n : Int))*p + p*(p-1)/2 + (n : Int)*((n : Int)-1)/2 + p*w) =
      w*(w-(2*(n : Int)-1))/2 := by
  have hn := integer_choose_two_twice (n : Int)
  have hpop := integer_choose_two_twice p
  have hw := integer_adjacent_coefficient_even w (n : Int)
  rcases hp with hp | hp <;> subst p <;>
    simp only [Int.two_mul,Int.mul_add,Int.sub_mul,Int.mul_sub,
      Int.one_mul,Int.mul_one] at hn hpop hw ⊢ <;>
    simp only [Int.mul_comm] at hn hpop hw ⊢ <;> omega


theorem corrected_covering_upper_count_roots (n : Int) (m w c : Nat)
    (hw : 0 < w) (hc : c ≤ w*(2^m-1)) :
    CoveringCountRoots n (correctedCoveringWeights m w c)
      (coveringUpperCounts n (correctedCoveringWeights m w c)) := by
  induction m generalizing w c with
  | zero => trivial
  | succ m ih =>
    by_cases hcw : c ≤ w
    · simp only [correctedCoveringWeights,hcw,ite_true,coveringUpperCounts,
        CoveringCountRoots]
      refine ⟨by simp,?_⟩
      by_cases heq : c = w
      · subst c
        cases m with
        | zero => trivial
        | succ m =>
          simp only [doublingWeights,coveringNextCounts,CoveringCountRoots]
          have hdelta : 2*w-(w+w) = 0 := by omega
          rw [hdelta]
          refine ⟨Or.inr (by simp only [Int.natCast_add,Int.natCast_mul]; omega),?_⟩
          apply doubling_covering_count_roots
          · omega
          · omega
          · apply Or.inr
            simp only [Int.natCast_add,Int.natCast_mul]
            omega
      · apply doubling_covering_count_roots
        · omega
        · omega
        · exact Or.inl rfl
    · have hc' := corrected_covering_capacity_after_carry m w c hc
      have ht := ih (2*w) (c-w) (by omega) hc'
      simp only [correctedCoveringWeights,hcw,ite_false,coveringUpperCounts,
        CoveringCountRoots]
      refine ⟨by simp,?_⟩
      cases hws : correctedCoveringWeights m (2*w) (c-w) with
      | nil => trivial
      | cons v vs =>
        have hv := corrected_covering_first_positive m (2*w) (c-w)
          (by omega) (by omega) v vs hws
        rw [covering_next_upper_step n (2*w) v vs hv]
        simpa only [hws] using ht

theorem corrected_covering_zero_surplus_roots (n : Int) (m : Nat) :
    CoveringCountRoots n (correctedCoveringWeights m 1 0)
      (coveringPrintedCounts n (correctedCoveringWeights m 1 0)) := by
  cases m with
  | zero => trivial
  | succ m =>
    simp only [correctedCoveringWeights,Nat.zero_le,ite_true,Nat.add_zero,
      coveringPrintedCounts,CoveringCountRoots]
    refine ⟨Or.inr (by omega),?_⟩
    exact doubling_covering_count_roots n (n-2) m 1 2 (by decide) (by decide)
      (Or.inr (by omega))

theorem corrected_covering_positive_first_two (m c : Nat) (hc : 0 < c)
    (v : Nat) (ws : List Nat) (he : correctedCoveringWeights m 1 c = v::ws) :
    v = 2 := by
  cases m with
  | zero => simp [correctedCoveringWeights] at he
  | succ m =>
    by_cases hcw : c ≤ 1
    · have hce : c = 1 := by omega
      subst c
      simp [correctedCoveringWeights] at he
      omega
    · simp [correctedCoveringWeights,hcw] at he
      omega

theorem corrected_covering_printed_count_roots (n m c : Nat)
    (hc : c ≤ 2^m-1) :
    CoveringCountRoots (n : Int) (correctedCoveringWeights m 1 c)
      (coveringPrintedCounts (n : Int) (correctedCoveringWeights m 1 c)) := by
  by_cases hz : c = 0
  · subst c
    exact corrected_covering_zero_surplus_roots (n : Int) m
  · have ht := corrected_covering_upper_count_roots (n : Int) m 1 c (by decide) (by simpa using hc)
    cases hws : correctedCoveringWeights m 1 c with
    | nil => trivial
    | cons v vs =>
      have hv := corrected_covering_positive_first_two m c (by omega) v vs hws
      subst v
      simpa [hws, coveringUpperCounts, coveringPrintedCounts] using ht

theorem older_corrected_covering_count_roots (n : Nat) (hn : 3 ≤ n) :
    CoveringCountRoots (n : Int)
      (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2))
      (coveringPrintedCounts (n : Int)
        (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2))) := by
  obtain ⟨hl,hu⟩ := log2_power_bracket (n-1) (by omega)
  apply corrected_covering_printed_count_roots
  simp only [Nat.pow_succ] at hu
  omega


def coveringComputedLinears (n : Nat) (weights : List Nat) (counts : List Int) :
    List Int :=
  List.zipWith (fun (w : Nat) (p : Int) =>
    -((1-(n : Int))*p + p*(p-1)/2 + (n : Int)*((n : Int)-1)/2 + p*(w : Int)))
    weights counts

def coveringIdealLinears (n : Nat) (weights : List Nat) : List Int :=
  weights.map (fun (w : Nat) => (w : Int)*((w : Int)-(2*(n : Int)-1))/2)

theorem covering_count_roots_length (n : Int) (ws : List Nat) (ps : List Int)
    (h : CoveringCountRoots n ws ps) : ps.length = ws.length := by
  induction ws generalizing ps with
  | nil => cases ps <;> simp_all [CoveringCountRoots]
  | cons w ws ih =>
    cases ps with
    | nil => simp [CoveringCountRoots] at h
    | cons p ps => simp only [List.length_cons]; exact congrArg Nat.succ (ih ps h.2)

theorem covering_computed_linears_eq_ideal (n : Nat) (ws : List Nat) (ps : List Int)
    (h : CoveringCountRoots (n : Int) ws ps) :
    coveringComputedLinears n ws ps = coveringIdealLinears n ws := by
  induction ws generalizing ps with
  | nil => cases ps <;> simp_all [CoveringCountRoots,coveringComputedLinears,coveringIdealLinears]
  | cons w ws ih =>
    cases ps with
    | nil => simp [CoveringCountRoots] at h
    | cons p ps =>
      change _ :: coveringComputedLinears n ws ps = _ :: coveringIdealLinears n ws
      exact congr (congrArg List.cons
        (covering_isolated_coefficient_at_roots n (w : Int) p h.1)) (ih ps h.2)

theorem older_corrected_covering_auxiliary_linears (n : Nat) (hn : 3 ≤ n) :
    coveringComputedLinears n
      (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2))
      (coveringPrintedCounts (n : Int)
        (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2))) =
    coveringIdealLinears n
      (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2)) :=
  covering_computed_linears_eq_ideal _ _ _ (older_corrected_covering_count_roots n hn)

end CryptoQUBO
