module
public import CryptoQUBO.BlockAdditionQuboSemantics
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def fourAdditionPrimaryIndex (B blocks : Nat) (tag : Fin 5)
    (stage : Fin blocks) (digit : Fin B) : Fin (5*blocks*B+2*blocks) :=
  inputIndex (5*blocks*B) (2*blocks)
    (additionPairIndex (additionPairIndex tag stage) digit)

def fourAdditionCarryIndex (B blocks : Nat) (stage : Fin blocks) (j : Fin 2) :
    Fin (5*blocks*B+2*blocks) :=
  auxIndex (5*blocks*B) (2*blocks)
    ⟨j.val+2*stage.val,by have hj:=j.isLt;have hs:=stage.isLt;omega⟩

theorem four_addition_primary_ne_carry (B blocks : Nat) (tag : Fin 5)
    (row stage : Fin blocks) (digit : Fin B) (j : Fin 2) :
    fourAdditionPrimaryIndex B blocks tag row digit≠fourAdditionCarryIndex B blocks stage j := by
  intro h
  have hv:=congrArg Fin.val h
  have hb:=(additionPairIndex (additionPairIndex tag row) digit).isLt
  change (additionPairIndex (additionPairIndex tag row) digit).val=
    5*blocks*B+(j.val+2*stage.val) at hv
  omega

theorem four_addition_carry_index_eq_iff (B blocks : Nat)
    (row stage : Fin blocks) (j k : Fin 2) :
    fourAdditionCarryIndex B blocks row j=fourAdditionCarryIndex B blocks stage k ↔
      row=stage ∧ j=k := by
  constructor
  · intro h
    have hv:=congrArg Fin.val h
    change 5*blocks*B+(j.val+2*row.val)=5*blocks*B+(k.val+2*stage.val) at hv
    have hj:=j.isLt;have hk:=k.isLt
    exact ⟨Fin.ext (by omega),Fin.ext (by omega)⟩
  · rintro ⟨rfl,rfl⟩;rfl

def fourAdditionPrimaryAffine (B blocks : Nat) (tag : Fin 5) (stage : Fin blocks) :
    Affine (5*blocks*B+2*blocks) :=
  binaryAffine B (fourAdditionPrimaryIndex B blocks tag stage)

def fourAdditionCarryOutAffine (B blocks : Nat) (stage : Fin blocks) :
    Affine (5*blocks*B+2*blocks) :=
  [.linear (-((2 : Int)^B)) (fourAdditionCarryIndex B blocks stage 0),
   .linear (-2*((2 : Int)^B)) (fourAdditionCarryIndex B blocks stage 1)]

def fourAdditionCarryInAffine (B blocks : Nat) (stage : Fin blocks) :
    Affine (5*blocks*B+2*blocks) :=
  if h : 0<stage.val then
    let prev : Fin blocks := ⟨stage.val-1,by have hs:=stage.isLt;omega⟩
    [.linear 1 (fourAdditionCarryIndex B blocks prev 0),
     .linear 2 (fourAdditionCarryIndex B blocks prev 1)]
  else []

def fourAdditionBlockAffine (B blocks : Nat) (stage : Fin blocks) :
    Affine (5*blocks*B+2*blocks) :=
  fourAdditionPrimaryAffine B blocks 0 stage ++
  fourAdditionPrimaryAffine B blocks 1 stage ++
  fourAdditionPrimaryAffine B blocks 2 stage ++
  fourAdditionPrimaryAffine B blocks 3 stage ++
  affineScale (-1) (fourAdditionPrimaryAffine B blocks 4 stage) ++
  fourAdditionCarryInAffine B blocks stage ++ fourAdditionCarryOutAffine B blocks stage

def fourAdditionFullQubo (B blocks : Nat) : Quadratic (5*blocks*B+2*blocks) :=
  compiledAffineSquares (List.ofFn (fourAdditionBlockAffine B blocks))

theorem four_addition_block_scalar_constant (B blocks : Nat) (stage : Fin blocks) :
    affineScalarConstant (fourAdditionBlockAffine B blocks stage)=0 := by
  simp only [fourAdditionBlockAffine,affine_scalar_constant_append,affine_scalar_constant_scale,
    fourAdditionPrimaryAffine,binary_affine_scalar_constant,Int.mul_zero,Int.add_zero]
  unfold fourAdditionCarryInAffine fourAdditionCarryOutAffine
  split <;> rfl

theorem four_addition_rows_zero_constant (B blocks : Nat) :
    ∀ row∈List.ofFn (fourAdditionBlockAffine B blocks),affineScalarConstant row=0 := by
  intro row hrow
  obtain ⟨stage,hstage⟩:=List.mem_ofFn.mp hrow
  subst row
  exact four_addition_block_scalar_constant B blocks stage

theorem four_addition_primary_carry_coefficient (B blocks : Nat)
    (tag : Fin 5) (row stage : Fin blocks) (j : Fin 2) :
    affineWireCoefficient (fourAdditionPrimaryAffine B blocks tag row)
      (fourAdditionCarryIndex B blocks stage j)=0 := by
  simp [fourAdditionPrimaryAffine,binary_affine_wire_coefficient,
    four_addition_primary_ne_carry,sumFn_zero]

theorem four_addition_out_high_coefficient (B blocks : Nat) (row stage : Fin blocks) :
    affineWireCoefficient (fourAdditionCarryOutAffine B blocks row)
      (fourAdditionCarryIndex B blocks stage 1)=
      if row=stage then -2*((2 : Int)^B) else 0 := by
  simp [fourAdditionCarryOutAffine,affineWireCoefficient,linearWireCoefficient,
    four_addition_carry_index_eq_iff]

theorem four_addition_in_high_coefficient (B blocks : Nat) (row stage : Fin blocks) :
    affineWireCoefficient (fourAdditionCarryInAffine B blocks row)
      (fourAdditionCarryIndex B blocks stage 1)=
      if stage.val+1=row.val then 2 else 0 := by
  unfold fourAdditionCarryInAffine
  split
  · next h =>
    simp only [affineWireCoefficient,List.map_cons,List.map_nil,List.sum_cons,
      List.sum_nil,Int.add_zero,linearWireCoefficient,four_addition_carry_index_eq_iff]
    have hc : (⟨row.val-1,by have hs:=row.isLt;omega⟩ : Fin blocks)=stage ↔
        stage.val+1=row.val := by
      constructor
      · intro he;have hv:=congrArg Fin.val he;change row.val-1=stage.val at hv;omega
      · intro he;apply Fin.ext;change row.val-1=stage.val;omega
    simp [hc]
  · next h =>
    have hn : stage.val+1≠row.val := by omega
    simp [affineWireCoefficient,hn]

theorem four_addition_block_high_coefficient (B blocks : Nat) (row stage : Fin blocks) :
    affineWireCoefficient (fourAdditionBlockAffine B blocks row)
      (fourAdditionCarryIndex B blocks stage 1)=
      (if row=stage then -2*((2 : Int)^B) else 0)+
      (if stage.val+1=row.val then 2 else 0) := by
  simp only [fourAdditionBlockAffine,affine_wire_coefficient_append,affine_wire_coefficient_scale,
    four_addition_primary_carry_coefficient,four_addition_in_high_coefficient,
    four_addition_out_high_coefficient,Int.mul_zero,Int.zero_add]
  rw [Int.add_comm]

theorem four_addition_high_column_square (B blocks : Nat) (row stage : Fin blocks) :
    affineWireCoefficient (fourAdditionBlockAffine B blocks row)
      (fourAdditionCarryIndex B blocks stage 1)*
    affineWireCoefficient (fourAdditionBlockAffine B blocks row)
      (fourAdditionCarryIndex B blocks stage 1)=
      (if row=stage then 4*(((2 : Int)^B)*((2 : Int)^B)) else 0)+
      (if row.val=stage.val+1 then 4 else 0) := by
  rw [four_addition_block_high_coefficient]
  by_cases he : row=stage
  · subst row
    have hn : stage.val+1≠stage.val := by omega
    have hn' : stage.val≠stage.val+1 := by omega
    simp only [hn,hn',↓reduceIte,Int.add_zero]
    rw [Int.mul_assoc,Int.mul_left_comm ((2 : Int)^B) (-2),←Int.mul_assoc]
    rfl
  · by_cases hn : stage.val+1=row.val
    · simp [he,hn]
    · have hn' : row.val≠stage.val+1 := fun h=>hn h.symm
      simp [he,hn,hn']

theorem four_addition_full_qubo_high_carry_linear (B blocks : Nat) (stage : Fin blocks) :
    (fourAdditionFullQubo B blocks).linear (fourAdditionCarryIndex B blocks stage 1)=
      4*(((2 : Int)^B)*((2 : Int)^B)+(if stage.val+1<blocks then 1 else 0)) := by
  rw [fourAdditionFullQubo,compiled_affine_squares_linear _ (four_addition_rows_zero_constant B blocks)]
  simp only [List.map_ofFn]
  change sumFn blocks (fun row=>
    affineWireCoefficient (fourAdditionBlockAffine B blocks row) (fourAdditionCarryIndex B blocks stage 1)*
    affineWireCoefficient (fourAdditionBlockAffine B blocks row) (fourAdditionCarryIndex B blocks stage 1))=_
  simp only [four_addition_high_column_square]
  rw [sumFn_add,sumFn_single]
  have he : (fun row : Fin blocks=>if row.val=stage.val+1 then (4 : Int) else 0)=
      (fun row=>4*(if row.val=stage.val+1 then 1 else 0)) := by
    funext row;split <;> rfl
  rw [he,manuscript_sumFn_scale,addition_sum_next_indicator]
  rw [Int.mul_add]

theorem four_addition_full_qubo_coefficient_lower_witness (B blocks : Nat) (hn : 0<blocks) :
    ∃ i : Fin (5*blocks*B+2*blocks),
      ((fourAdditionFullQubo B blocks).linear i).natAbs=2^(2*B+2) := by
  let stage : Fin blocks := ⟨blocks-1,by omega⟩
  refine ⟨fourAdditionCarryIndex B blocks stage 1,?_⟩
  rw [four_addition_full_qubo_high_carry_linear]
  have hf : ¬stage.val+1<blocks := by dsimp [stage];omega
  simp only [hf,↓reduceIte,Int.add_zero,Int.natAbs_mul,Int.natAbs_pow]
  rw [show 2*B+2=B+B+2 by omega,Nat.pow_add,Nat.pow_add]
  change 4*(2^B*2^B)=2^B*2^B*4
  exact Nat.mul_comm _ _

def fourAdditionWordValue (B blocks : Nat) (x : Assignment (5*blocks*B+2*blocks))
    (tag : Fin 5) (stage : Fin blocks) : Int :=
  (binaryValue B (fun digit=>x (fourAdditionPrimaryIndex B blocks tag stage digit)) : Int)

def fourAdditionCarryValue (B blocks : Nat) (x : Assignment (5*blocks*B+2*blocks))
    (stage : Fin blocks) : Int :=
  bit (x (fourAdditionCarryIndex B blocks stage 0))+2*bit (x (fourAdditionCarryIndex B blocks stage 1))

def fourAdditionResidual (B blocks : Nat) (x : Assignment (5*blocks*B+2*blocks))
    (stage : Fin blocks) : Int :=
  (fourAdditionWordValue B blocks x 0 stage+fourAdditionWordValue B blocks x 1 stage)+
  (fourAdditionWordValue B blocks x 2 stage+fourAdditionWordValue B blocks x 3 stage)-
  fourAdditionWordValue B blocks x 4 stage+
  additionCarryBefore 0 (fourAdditionCarryValue B blocks x) stage-
  (2 : Int)^B*fourAdditionCarryValue B blocks x stage

theorem four_addition_primary_affine_eval (B blocks : Nat) (tag : Fin 5) (stage : Fin blocks)
    (x : Assignment (5*blocks*B+2*blocks)) :
    affineEval (fourAdditionPrimaryAffine B blocks tag stage) x=fourAdditionWordValue B blocks x tag stage :=
  binaryAffine_correct _ _ _

theorem four_addition_out_affine_eval (B blocks : Nat) (stage : Fin blocks)
    (x : Assignment (5*blocks*B+2*blocks)) :
    affineEval (fourAdditionCarryOutAffine B blocks stage) x=
      -((2 : Int)^B)*fourAdditionCarryValue B blocks x stage := by
  simp only [fourAdditionCarryOutAffine,fourAdditionCarryValue,affineEval,
    List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,linearTermEval]
  simp only [Int.add_zero,Int.mul_add,Int.neg_mul,Int.mul_assoc,
    Int.mul_left_comm ((2 : Int)^B) 2]

theorem four_addition_in_affine_eval (B blocks : Nat) (stage : Fin blocks)
    (x : Assignment (5*blocks*B+2*blocks)) :
    affineEval (fourAdditionCarryInAffine B blocks stage) x=
      additionCarryBefore 0 (fourAdditionCarryValue B blocks x) stage := by
  unfold fourAdditionCarryInAffine additionCarryBefore
  split <;> simp [fourAdditionCarryValue,affineEval,linearTermEval]

theorem four_addition_block_affine_eval (B blocks : Nat) (stage : Fin blocks)
    (x : Assignment (5*blocks*B+2*blocks)) :
    affineEval (fourAdditionBlockAffine B blocks stage) x=fourAdditionResidual B blocks x stage := by
  simp only [fourAdditionBlockAffine,affineEval_append,affineScale_eval,
    four_addition_primary_affine_eval,four_addition_in_affine_eval,four_addition_out_affine_eval,
    fourAdditionResidual]
  simp only [Int.sub_eq_add_neg,Int.neg_mul,Int.one_mul,Int.add_assoc]

theorem four_addition_full_qubo_nonnegative (B blocks : Nat)
    (x : Assignment (5*blocks*B+2*blocks)) : 0≤(fourAdditionFullQubo B blocks).eval x :=
  compiled_affine_squares_nonnegative _ x

theorem four_addition_full_qubo_zero_iff_manuscript_rows (B blocks : Nat)
    (x : Assignment (5*blocks*B+2*blocks)) :
    (fourAdditionFullQubo B blocks).eval x=0 ↔
      manuscriptCarryRows ((2 : Int)^B) blocks
        (fun i=>fourAdditionWordValue B blocks x 0 i+fourAdditionWordValue B blocks x 1 i)
        (fun i=>fourAdditionWordValue B blocks x 2 i+fourAdditionWordValue B blocks x 3 i)
        (fourAdditionWordValue B blocks x 4) 0 (fourAdditionCarryValue B blocks x) := by
  rw [fourAdditionFullQubo,compiled_affine_squares_zero_iff,manuscript_carry_rows_iff_all_indices]
  constructor
  · intro h stage
    have hs:=h (fourAdditionBlockAffine B blocks stage) (List.mem_ofFn.mpr ⟨stage,rfl⟩)
    rw [four_addition_block_affine_eval] at hs
    exact hs
  · intro h row hrow
    obtain ⟨stage,hstage⟩:=List.mem_ofFn.mp hrow
    subst row
    rw [four_addition_block_affine_eval]
    exact h stage

end CryptoQUBO
