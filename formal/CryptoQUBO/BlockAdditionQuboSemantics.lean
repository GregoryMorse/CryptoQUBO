module
public import CryptoQUBO.BlockAdditionQuboBounds
public import CryptoQUBO.ManuscriptModularAdditionComplete
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def additionWordValue (B blocks : Nat) (x : Assignment (3*blocks*B+blocks))
    (tag : Fin 3) (stage : Fin blocks) : Int :=
  (binaryValue B (fun digit => x (additionWireEncode (.primary tag stage digit))) : Int)

def additionCarryValue (B blocks : Nat) (x : Assignment (3*blocks*B+blocks))
    (stage : Fin blocks) : Int := bit (x (additionWireEncode (.carry stage)))

def additionIncomingValue (B blocks : Nat) (x : Assignment (3*blocks*B+blocks))
    (stage : Fin blocks) : Int :=
  if h : 0<stage.val then
    bit (x (additionWireEncode (.carry ⟨stage.val-1,by have hs:=stage.isLt;omega⟩)))
  else 0

def additionResidual (B blocks : Nat) (x : Assignment (3*blocks*B+blocks))
    (stage : Fin blocks) : Int :=
  additionWordValue B blocks x 0 stage+additionWordValue B blocks x 1 stage-
    additionWordValue B blocks x 2 stage+additionIncomingValue B blocks x stage-
    (2 : Int)^B*additionCarryValue B blocks x stage

theorem addition_primary_affine_eval (B blocks : Nat)
    (tag : Fin 3) (stage : Fin blocks) (x : Assignment (3*blocks*B+blocks)) :
    affineEval (additionPrimaryAffine B blocks tag stage) x=
      additionWordValue B blocks x tag stage := by
  exact binaryAffine_correct _ _ _

theorem addition_carry_out_affine_eval (B blocks : Nat) (stage : Fin blocks)
    (x : Assignment (3*blocks*B+blocks)) :
    affineEval (additionCarryOutAffine B blocks stage) x=
      -((2 : Int)^B)*additionCarryValue B blocks x stage := by
  simp [additionCarryOutAffine,additionCarryValue,affineEval,linearTermEval]

theorem addition_carry_in_affine_eval (B blocks : Nat) (stage : Fin blocks)
    (x : Assignment (3*blocks*B+blocks)) :
    affineEval (additionCarryInAffine B blocks stage) x=
      additionIncomingValue B blocks x stage := by
  unfold additionCarryInAffine additionIncomingValue
  split <;> simp [affineEval,linearTermEval]

theorem addition_block_affine_eval (B blocks : Nat) (stage : Fin blocks)
    (x : Assignment (3*blocks*B+blocks)) :
    affineEval (additionBlockAffine B blocks stage) x=additionResidual B blocks x stage := by
  simp only [additionBlockAffine,affineEval_append,affineScale_eval,
    addition_primary_affine_eval,addition_carry_in_affine_eval,
    addition_carry_out_affine_eval,additionResidual,Int.neg_mul,Int.one_mul,
    Int.sub_eq_add_neg,Int.add_assoc]

theorem compiled_affine_squares_nonnegative {n : Nat} (rows : List (Affine n))
    (x : Assignment n) : 0≤(compiledAffineSquares rows).eval x := by
  induction rows with
  | nil => simp [compiledAffineSquares,quadZero_eval]
  | cons a rows ih =>
    change 0≤(quadAdd (affineProductQubo a a) (compiledAffineSquares rows)).eval x
    rw [quadAdd_eval,affineProductQubo_correct]
    have hs : 0≤affineEval a x*affineEval a x := by
      simpa only [Int.pow_succ,Int.pow_zero,Int.one_mul] using Int.sq_nonneg (affineEval a x)
    omega

theorem compiled_affine_squares_zero_iff {n : Nat} (rows : List (Affine n))
    (x : Assignment n) :
    (compiledAffineSquares rows).eval x=0 ↔ ∀ a∈rows,affineEval a x=0 := by
  induction rows with
  | nil => simp [compiledAffineSquares,quadZero_eval]
  | cons a rows ih =>
    change (quadAdd (affineProductQubo a a) (compiledAffineSquares rows)).eval x=0 ↔
      ∀ b∈a::rows,affineEval b x=0
    rw [quadAdd_eval,affineProductQubo_correct]
    have ht := compiled_affine_squares_nonnegative rows x
    have hs : 0≤affineEval a x*affineEval a x := by
      simpa only [Int.pow_succ,Int.pow_zero,Int.one_mul] using Int.sq_nonneg (affineEval a x)
    have hz : affineEval a x*affineEval a x=0 ↔ affineEval a x=0 := by
      rw [Int.mul_eq_zero]
      omega
    constructor
    · intro h b hb
      have ha : affineEval a x=0 := hz.mp (by omega)
      have htail : (compiledAffineSquares rows).eval x=0 := by omega
      rcases List.mem_cons.mp hb with he|hm
      · subst b;exact ha
      · exact ih.mp htail b hm
    · intro h
      have ha:=h a (by simp)
      have htail:=(ih.mpr (fun b hb => h b (by simp [hb])))
      rw [ha,htail]
      rfl

theorem addition_full_qubo_eval (B blocks : Nat)
    (x : Assignment (3*blocks*B+blocks)) :
    (additionFullQubo B blocks).eval x=
      sumFn blocks (fun stage => additionResidual B blocks x stage*
        additionResidual B blocks x stage) := by
  rw [additionFullQubo,compiled_affine_squares_eval]
  simp only [List.map_ofFn]
  change sumFn blocks (fun stage => affineEval (additionBlockAffine B blocks stage) x*
    affineEval (additionBlockAffine B blocks stage) x)=_
  apply sumFn_congr
  intro stage
  rw [addition_block_affine_eval]

theorem addition_full_qubo_nonnegative (B blocks : Nat)
    (x : Assignment (3*blocks*B+blocks)) : 0≤(additionFullQubo B blocks).eval x :=
  compiled_affine_squares_nonnegative _ x

theorem addition_full_qubo_zero_iff_rows (B blocks : Nat)
    (x : Assignment (3*blocks*B+blocks)) :
    (additionFullQubo B blocks).eval x=0 ↔ ∀ stage,additionResidual B blocks x stage=0 := by
  rw [additionFullQubo,compiled_affine_squares_zero_iff]
  constructor
  · intro h stage
    have hs:=h (additionBlockAffine B blocks stage) (List.mem_ofFn.mpr ⟨stage,rfl⟩)
    rw [addition_block_affine_eval] at hs
    exact hs
  · intro h row hrow
    obtain ⟨stage,hstage⟩ := List.mem_ofFn.mp hrow
    subst row
    rw [addition_block_affine_eval]
    exact h stage

def additionCarryBefore {n : Nat} (cin : Int) (s : Fin n → Int) (stage : Fin n) : Int :=
  if h : 0<stage.val then s ⟨stage.val-1,by have hs:=stage.isLt;omega⟩ else cin

theorem addition_carry_before_zero {n : Nat} (cin : Int) (s : Fin (n+1) → Int) :
    additionCarryBefore cin s 0=cin := by simp [additionCarryBefore]

theorem addition_carry_before_succ {n : Nat} (cin : Int) (s : Fin (n+1) → Int)
    (stage : Fin n) :
    additionCarryBefore cin s stage.succ=s stage.castSucc := by
  unfold additionCarryBefore
  split
  · apply congrArg s
    apply Fin.ext
    change stage.val+1-1=stage.val
    omega
  · next h => have hs : stage.succ.val=stage.val+1 := rfl;omega

theorem addition_carry_before_tail {n : Nat} (s : Fin (n+1) → Int) (stage : Fin n) :
    additionCarryBefore (s 0) (fun i => s i.succ) stage=s stage.castSucc := by
  unfold additionCarryBefore
  split
  · next h =>
    apply congrArg s
    apply Fin.ext
    change (stage.val-1)+1=stage.val
    omega
  · next h =>
    have he : stage.castSucc=(0 : Fin (n+1)) := by
      apply Fin.ext
      change stage.val=0
      omega
    rw [he]

theorem manuscript_carry_rows_iff_all_indices (q : Int) (n : Nat)
    (a b c s : Fin n → Int) (cin : Int) :
    manuscriptCarryRows q n a b c cin s ↔
      ∀ stage,a stage+b stage-c stage+additionCarryBefore cin s stage-q*s stage=0 := by
  induction n generalizing cin with
  | zero => simp [manuscriptCarryRows]
  | succ n ih =>
    have ihTail := ih (fun i => a i.succ) (fun i => b i.succ)
      (fun i => c i.succ) (fun i => s i.succ) (s 0)
    constructor
    · rintro ⟨head,tail⟩ stage
      refine Fin.cases ?_ ?_ stage
      · simpa only [addition_carry_before_zero] using head
      · intro j
        have ht := ihTail.mp tail j
        rw [addition_carry_before_tail] at ht
        rw [addition_carry_before_succ]
        exact ht
    · intro h
      refine ⟨?_,ihTail.mpr ?_⟩
      · have hh:=h 0
        simpa only [addition_carry_before_zero] using hh
      · intro j
        have ht:=h j.succ
        rw [addition_carry_before_succ] at ht
        rw [addition_carry_before_tail]
        exact ht

theorem addition_incoming_value_before (B blocks : Nat)
    (x : Assignment (3*blocks*B+blocks)) (stage : Fin blocks) :
    additionIncomingValue B blocks x stage=
      additionCarryBefore 0 (additionCarryValue B blocks x) stage := by rfl

theorem addition_full_qubo_zero_iff_manuscript_rows (B blocks : Nat)
    (x : Assignment (3*blocks*B+blocks)) :
    (additionFullQubo B blocks).eval x=0 ↔
      manuscriptCarryRows ((2 : Int)^B) blocks
        (additionWordValue B blocks x 0) (additionWordValue B blocks x 1)
        (additionWordValue B blocks x 2) 0 (additionCarryValue B blocks x) := by
  rw [addition_full_qubo_zero_iff_rows,manuscript_carry_rows_iff_all_indices]
  simp only [additionResidual,addition_incoming_value_before]

end CryptoQUBO
