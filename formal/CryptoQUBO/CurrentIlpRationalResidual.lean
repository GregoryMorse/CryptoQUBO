module
public import CryptoQUBO.CurrentIlpPostprocessProvider
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def ilpPackedRatDot (xs : List Rat) (ys : List Int) : Rat :=
  (List.zipWith (fun x y => x*(y:Rat)) xs ys).sum

def ilpPackedRoundL1 (rounded : List Int) (raw : List Rat) : Rat :=
  (List.zipWith (fun c r => |(c:Rat)-r|) rounded raw).sum

theorem current_ilp_rat_dot_cast (xs ys : List Int) :
    ilpPackedRatDot (xs.map (fun c => (c:Rat))) ys=(ilpPackedDot xs ys:Rat) := by
  induction xs generalizing ys with
  | nil => simp [ilpPackedRatDot,ilpPackedDot]
  | cons c xs ih =>
    cases ys with
    | nil => simp [ilpPackedRatDot,ilpPackedDot]
    | cons y ys => simpa [ilpPackedRatDot,ilpPackedDot] using ih ys

theorem current_ilp_integer_eq_of_residual (v b : Int) (raw tol err : Rat)
    (hs : |raw-(b:Rat)|≤tol) (hr : |(v:Rat)-raw|≤err) (hb : tol+err<1) : v=b := by
  have h : |(v:Rat)-(b:Rat)|<1 := lt_of_le_of_lt
    (le_trans (abs_sub_le (v:Rat) raw (b:Rat)) (add_le_add hr hs)) (by linarith)
  have hl : (b:Rat)-1<(v:Rat) := by have hh := (abs_lt.mp h).1; linarith
  have hu : (v:Rat)<(b:Rat)+1 := by have hh := (abs_lt.mp h).2; linarith
  have hil : b-1<v := by exact_mod_cast hl
  have hiu : v<b+1 := by exact_mod_cast hu
  omega

theorem current_ilp_integer_le_of_residual (v b : Int) (raw tol err : Rat)
    (hs : raw≤(b:Rat)+tol) (hr : |(v:Rat)-raw|≤err) (hb : tol+err<1) : v≤b := by
  have hu : (v:Rat)<(b:Rat)+1 := by have hh := (abs_le.mp hr).2; linarith
  have hiu : v<b+1 := by exact_mod_cast hu
  omega

theorem current_ilp_round_l1_nonneg (rounded : List Int) (raw : List Rat) :
    0≤ilpPackedRoundL1 rounded raw := by
  induction rounded generalizing raw with
  | nil => simp [ilpPackedRoundL1]
  | cons c rounded ih =>
    cases raw with
    | nil => simp [ilpPackedRoundL1]
    | cons r raw =>
      change 0≤|(c:Rat)-r|+ilpPackedRoundL1 rounded raw
      exact add_nonneg (abs_nonneg _) (ih raw)

theorem current_ilp_round_dot_error (rounded : List Int) (raw : List Rat)
    (row : List Int) (hlen : raw.length=rounded.length)
    (hrow : ∀ a∈row,|(a:Rat)|≤1) :
    |(ilpPackedDot rounded row:Rat)-ilpPackedRatDot raw row|≤ilpPackedRoundL1 rounded raw := by
  rw [←current_ilp_rat_dot_cast]
  induction rounded generalizing raw row with
  | nil => cases raw <;> simp_all [ilpPackedRatDot,ilpPackedRoundL1]
  | cons c rounded ih =>
    cases raw with
    | nil => simp at hlen
    | cons r raw =>
      cases row with
      | nil => simpa [ilpPackedRatDot] using current_ilp_round_l1_nonneg (c::rounded) (r::raw)
      | cons a row =>
        have ht := ih raw row (by simpa using hlen) (fun v hv => hrow v (List.mem_cons_of_mem _ hv))
        have ha := hrow a (List.mem_cons_self ..)
        have hm : |((c:Rat)-r)*(a:Rat)|≤|(c:Rat)-r| := by
          rw [abs_mul]
          simpa using mul_le_mul_of_nonneg_left ha (abs_nonneg ((c:Rat)-r))
        change |(c:Rat)*(a:Rat)+ilpPackedRatDot (rounded.map (fun c => (c:Rat))) row-
          (r*(a:Rat)+ilpPackedRatDot raw row)|≤|(c:Rat)-r|+ilpPackedRoundL1 rounded raw
        calc
          _=|((c:Rat)-r)*(a:Rat)+(ilpPackedRatDot (rounded.map (fun c => (c:Rat))) row-
            ilpPackedRatDot raw row)| := by congr 1; ring
          _≤|((c:Rat)-r)*(a:Rat)|+|ilpPackedRatDot (rounded.map (fun c => (c:Rat))) row-
            ilpPackedRatDot raw row| := abs_add_le _ _
          _≤_ := add_le_add hm ht

theorem current_ilp_rat_dot_zero_padding (xs : List Rat) (k : Nat) :
    ilpPackedRatDot xs (List.replicate k 0)=0 := by
  induction xs generalizing k with
  | nil => simp [ilpPackedRatDot]
  | cons x xs ih =>
    cases k with
    | zero => simp [ilpPackedRatDot]
    | succ k => simpa [ilpPackedRatDot,List.replicate_succ] using ih k

theorem current_ilp_rat_dot_source_prefix (xs : List Rat) (row : List Int) (k : Nat) :
    ilpPackedRatDot xs (row++List.replicate k 0)=ilpPackedRatDot (xs.take row.length) row := by
  induction row generalizing xs with
  | nil =>
    change ilpPackedRatDot xs (List.replicate k 0)=0
    exact current_ilp_rat_dot_zero_padding xs k
  | cons a row ih =>
    cases xs with
    | nil => simp [ilpPackedRatDot]
    | cons x xs => simpa [ilpPackedRatDot] using ih xs

end CryptoQUBO
