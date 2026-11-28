module
public import CryptoQUBO.Basic
@[expose] public section
namespace CryptoQUBO

/-- Input order agrees with the manuscript's truth-table index 4*a+2*b+c. -/
def ternaryAssignment (a b c : Bool) : Assignment 3 :=
  fun i => if i.val = 0 then a else if i.val = 1 then b else c

def ternaryParity (a b c : Bool) : Bool := Bool.xor a (Bool.xor b c)

theorem quadratic3_parity_identity (q : Quadratic 3) :
    q.eval (ternaryAssignment false false false) +
      q.eval (ternaryAssignment false true true) +
      q.eval (ternaryAssignment true false true) +
      q.eval (ternaryAssignment true true false) =
    q.eval (ternaryAssignment false false true) +
      q.eval (ternaryAssignment false true false) +
      q.eval (ternaryAssignment true false false) +
      q.eval (ternaryAssignment true true true) := by
  simp only [Quadratic.eval,List.ofFn_succ,List.ofFn_zero,List.sum_cons,List.sum_nil]
  simp [ternaryAssignment,bit]
  omega

/-- A nonnegative quadratic vanishing on an entire cube parity class vanishes everywhere. -/
theorem quadratic3_zero_parity (q : Quadratic 3)
    (hn : ∀ a b c, 0 ≤ q.eval (ternaryAssignment a b c))
    (parity : Bool)
    (hz : ∀ a b c, ternaryParity a b c = parity → q.eval (ternaryAssignment a b c) = 0) :
    ∀ a b c, q.eval (ternaryAssignment a b c) = 0 := by
  have hid := quadratic3_parity_identity q
  have hn0 := hn false false false
  have hn1 := hn false false true
  have hn2 := hn false true false
  have hn3 := hn false true true
  have hn4 := hn true false false
  have hn5 := hn true false true
  have hn6 := hn true true false
  have hn7 := hn true true true
  cases parity with
  | false =>
    have h0 := hz false false false (by decide)
    have h3 := hz false true true (by decide)
    have h5 := hz true false true (by decide)
    have h6 := hz true true false (by decide)
    have h1 : q.eval (ternaryAssignment false false true) = 0 := by omega
    have h2 : q.eval (ternaryAssignment false true false) = 0 := by omega
    have h4 : q.eval (ternaryAssignment true false false) = 0 := by omega
    have h7 : q.eval (ternaryAssignment true true true) = 0 := by omega
    intro a b c
    cases a <;> cases b <;> cases c <;> assumption
  | true =>
    have h1 := hz false false true (by decide)
    have h2 := hz false true false (by decide)
    have h4 := hz true false false (by decide)
    have h7 := hz true true true (by decide)
    have h0 : q.eval (ternaryAssignment false false false) = 0 := by omega
    have h3 : q.eval (ternaryAssignment false true true) = 0 := by omega
    have h5 : q.eval (ternaryAssignment true false true) = 0 := by omega
    have h6 : q.eval (ternaryAssignment true true false) = 0 := by omega
    intro a b c
    cases a <;> cases b <;> cases c <;> assumption

/-- Lower bound over arbitrary integer coefficients, with no synthesis search bound. -/
theorem ternary_parity_cover_no_auxiliary (P : Bool → Bool → Bool → Prop)
    (hcover : ∃ parity : Bool, ∀ a b c, ternaryParity a b c = parity → P a b c)
    (hfalse : ∃ a b c, ¬ P a b c) :
    ¬ ∃ q : Quadratic 3,
      (∀ a b c, 0 ≤ q.eval (ternaryAssignment a b c)) ∧
      (∀ a b c, q.eval (ternaryAssignment a b c) = 0 ↔ P a b c) := by
  rintro ⟨q,hn,hq⟩
  rcases hcover with ⟨parity,hcover⟩
  have hz := quadratic3_zero_parity q hn parity
    (fun a b c h => (hq a b c).mpr (hcover a b c h))
  rcases hfalse with ⟨a,b,c,hfalse⟩
  exact hfalse ((hq a b c).mp (hz a b c))

theorem ternary_parity_no_auxiliary (parity : Bool) :
    ¬ ∃ q : Quadratic 3,
      (∀ a b c, 0 ≤ q.eval (ternaryAssignment a b c)) ∧
      (∀ a b c, q.eval (ternaryAssignment a b c) = 0 ↔ ternaryParity a b c = parity) := by
  apply ternary_parity_cover_no_auxiliary
  · exact ⟨parity,fun _ _ _ h => h⟩
  · refine ⟨!parity,false,false,?_⟩
    cases parity <;> decide

end CryptoQUBO
