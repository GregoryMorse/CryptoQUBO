module
public import CryptoQUBO.HashCarryCoefficientLayout
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO

/-- Both signed Gram inequalities follow from the two genuine squares. -/
theorem int_gram_pair_sandwich (x y : Int) :
    -(x*x+y*y)≤2*(x*y) ∧ 2*(x*y)≤x*x+y*y := by
  have hp := Int.sq_nonneg (x+y)
  have hm := Int.sq_nonneg (x-y)
  simp only [Int.pow_succ,Int.pow_zero,Int.one_mul,Int.add_mul,Int.mul_add,
    Int.sub_mul,Int.mul_sub,Int.mul_comm y x] at hp hm
  omega

/-- Zero-offset affine squares have nonnegative diagonal coefficients. -/
theorem compiled_squares_linear_nonnegative {N : Nat} (rows : List (Affine N))
    (hz : ∀ r∈rows, affineScalarConstant r=0) (i : Fin N) :
    0≤(compiledAffineSquares rows).linear i := by
  induction rows with
  | nil => exact Int.le_refl _
  | cons r rows ih =>
    have hr := hz r (by simp)
    have ht := ih (fun r h => hz r (by simp [h]))
    change 0≤(affineProductQubo r r).linear i+(compiledAffineSquares rows).linear i
    rw [affine_square_linear_coefficient _ hr]
    have hs := Int.sq_nonneg (affineWireCoefficient r i)
    simp only [Int.pow_succ,Int.pow_zero,Int.one_mul] at hs
    omega

/-- Shared rows add their actual signed products; arbitrary wire aliases
are already included in each affine coefficient. -/
theorem compiled_squares_pair_sandwich {N : Nat} (rows : List (Affine N))
    (hz : ∀ r∈rows, affineScalarConstant r=0) (i j : Fin N) (hij : i.val<j.val) :
    -((compiledAffineSquares rows).linear i+(compiledAffineSquares rows).linear j)≤
      (compiledAffineSquares rows).pair i j ∧
    (compiledAffineSquares rows).pair i j≤
      (compiledAffineSquares rows).linear i+(compiledAffineSquares rows).linear j := by
  induction rows with
  | nil => exact ⟨Int.le_refl _,Int.le_refl _⟩
  | cons r rows ih =>
    have hr := hz r (by simp)
    have ht := ih (fun r h => hz r (by simp [h]))
    have hs := int_gram_pair_sandwich (affineWireCoefficient r i) (affineWireCoefficient r j)
    change -((affineProductQubo r r).linear i+(compiledAffineSquares rows).linear i+
      ((affineProductQubo r r).linear j+(compiledAffineSquares rows).linear j))≤
      (affineProductQubo r r).pair i j+(compiledAffineSquares rows).pair i j ∧
      (affineProductQubo r r).pair i j+(compiledAffineSquares rows).pair i j≤
      (affineProductQubo r r).linear i+(compiledAffineSquares rows).linear i+
      ((affineProductQubo r r).linear j+(compiledAffineSquares rows).linear j)
    rw [affine_square_linear_coefficient _ hr,affine_square_linear_coefficient _ hr,
      affine_square_pair_coefficient _ hr _ _ hij]
    omega

/-- The symmetric matrix maximum of a zero-offset sum of squares is governed
by its diagonal maximum; sorted polynomial pairs count twice. -/
theorem compiled_squares_coefficient_bound_from_diagonal {N : Nat}
    (rows : List (Affine N)) (hz : ∀ r∈rows, affineScalarConstant r=0) (D : Nat)
    (hd : ∀ i, (compiledAffineSquares rows).linear i≤(D : Int)) :
    (∀ i, ((compiledAffineSquares rows).linear i).natAbs≤D) ∧
    (∀ i j, i.val<j.val → ((compiledAffineSquares rows).pair i j).natAbs≤2*D) := by
  constructor
  · intro i
    apply Int.ofNat_le.mp
    rw [Int.ofNat_natAbs_of_nonneg (compiled_squares_linear_nonnegative rows hz i)]
    exact hd i
  · intro i j hij
    have hs := compiled_squares_pair_sandwich rows hz i j hij
    have hi := hd i
    have hj := hd j
    apply Int.ofNat_le.mp
    by_cases hp : 0≤(compiledAffineSquares rows).pair i j
    · rw [Int.ofNat_natAbs_of_nonneg hp]
      omega
    · rw [Int.ofNat_natAbs_of_nonpos (by omega)]
      omega

/-- Every actual binary residual has zero scalar offset, including carries
and a possibly short final block. -/
theorem hash_mixed_rows_zero_scalar {N : Nat} (m k n : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin N)
    (out : (i : Fin n) → Fin (w i) → Fin N) (carry : Fin n → Fin k → Fin N)
    (cin : Affine N) (hc : affineScalarConstant cin=0) :
    ∀ r∈hashMixedBinaryRows m k n w a out carry cin, affineScalarConstant r=0 := by
  have ho : ∀ (r b : Nat) (aa : Fin r → Fin b → Fin N), affineScalarConstant (hashOperandAffines r aa)=0 := by
    intro r
    induction r with
    | zero => intro b aa; rfl
    | succ r ih =>
      intro b aa
      simp only [hashOperandAffines,affine_scalar_constant_append,binary_affine_scalar_constant,
        ih,Int.zero_add]
  induction n generalizing cin with
  | zero => intro r h; exact False.elim (List.not_mem_nil h)
  | succ n ih =>
    intro r h
    change r∈_::_ at h
    rcases List.mem_cons.mp h with h | h
    · subst r
      simp only [affine_scalar_constant_append,affine_scalar_constant_scale,ho,
        binary_affine_scalar_constant,hc,Int.mul_zero,Int.add_zero]
    · exact ih (fun i => w i.succ) (fun j i => a j i.succ) (fun i => out i.succ)
        (fun i => carry i.succ) _ (binary_affine_scalar_constant _ _) r h

/-- The actual allocated generator satisfies the Gram bound; no restriction
on sharing among primary wire maps or on their signs is needed. -/
theorem hash_allocated_coefficient_bound_from_diagonal {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) (D : Nat)
    (hd : ∀ i, (hashMixedAllocatedQubo m n k w a out).linear i≤(D : Int)) :
    (∀ i, ((hashMixedAllocatedQubo m n k w a out).linear i).natAbs≤D) ∧
    (∀ i j, i.val<j.val → ((hashMixedAllocatedQubo m n k w a out).pair i j).natAbs≤2*D) := by
  apply compiled_squares_coefficient_bound_from_diagonal _ _ D hd
  exact hash_mixed_rows_zero_scalar _ _ _ _ _ _ _ [] rfl

/-- When auxiliary carries are zero, the actual sum retains the square of
each primary residual; shared primary wires can cancel or reinforce. -/
theorem hash_zero_carries_energy_sum (n : Nat) (q a out : Fin n → Nat) :
    hashMixedCarryEnergy n q a out 0 (fun _ => 0)=
      (List.ofFn (fun i => ((a i : Int)-(out i : Int))^2)).sum := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [hashMixedCarryEnergy,Nat.add_zero,Nat.mul_zero,ih,List.ofFn_succ,List.sum_cons]

/-- Exact primary-wire diagonal as the sum of squared weighted alias loads.
All occurrences of a physical wire are counted before squaring. -/
theorem hash_allocated_primary_diagonal {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P) (p : Fin P) :
    (hashMixedAllocatedQubo m n k w a out).linear (inputIndex P (n*k) p)=
      (List.ofFn (fun i =>
        ((hashAdditionColumnSum m (fun j => binaryValue (w i) (fun d => coefficientOneAssignment p (a j i d))) : Int)-
          (binaryValue (w i) (fun d => coefficientOneAssignment p (out i d)) : Int))^2)).sum := by
  have he : joinAssignment (coefficientOneAssignment p) (fun _ : Fin (n*k) => false)=
      coefficientOneAssignment (inputIndex P (n*k) p) := by
    funext i; refine Fin.addCases ?_ ?_ i
    · intro j
      change joinAssignment _ _ (inputIndex P (n*k) j)=_
      rw [joinAssignment_input]
      have hh : inputIndex P (n*k) j=inputIndex P (n*k) p ↔ j=p := by
        constructor
        · intro h; have hv:=congrArg Fin.val h; change j.val=p.val at hv; exact Fin.ext hv
        · intro h; subst j; rfl
      change decide (j=p)=decide (inputIndex P (n*k) j=inputIndex P (n*k) p)
      simp only [hh]
    · intro j
      change joinAssignment _ _ (auxIndex P (n*k) j)=_
      rw [joinAssignment_aux]
      have hn : auxIndex P (n*k) j≠inputIndex P (n*k) p := by
        intro h; have hv:=congrArg Fin.val h; change P+j.val=p.val at hv; have hp:=p.isLt; omega
      change false=decide (auxIndex P (n*k) j=inputIndex P (n*k) p)
      simp [hn]
  have h := hash_mixed_allocated_qubo_eval m n k w a out (coefficientOneAssignment p) (fun _ => false)
  rw [he,quadratic_coefficient_one_eval,hash_allocated_constant_zero,Int.zero_add] at h
  simp only [hash_binary_value_false] at h
  rw [hash_zero_carries_energy_sum] at h
  exact h

/-- An unconditional Gram sandwich for the actual allocated polynomial,
with every primary and carry overlap already merged. -/
theorem hash_allocated_pair_sandwich {P : Nat} (m n k : Nat) (w : Fin n → Nat)
    (a : Fin m → (i : Fin n) → Fin (w i) → Fin P)
    (out : (i : Fin n) → Fin (w i) → Fin P)
    (i j : Fin (P+n*k)) (hij : i.val<j.val) :
    -((hashMixedAllocatedQubo m n k w a out).linear i+
      (hashMixedAllocatedQubo m n k w a out).linear j)≤
      (hashMixedAllocatedQubo m n k w a out).pair i j ∧
    (hashMixedAllocatedQubo m n k w a out).pair i j≤
      (hashMixedAllocatedQubo m n k w a out).linear i+
      (hashMixedAllocatedQubo m n k w a out).linear j := by
  apply compiled_squares_pair_sandwich _ _ i j hij
  exact hash_mixed_rows_zero_scalar _ _ _ _ _ _ _ [] rfl

end CryptoQUBO
