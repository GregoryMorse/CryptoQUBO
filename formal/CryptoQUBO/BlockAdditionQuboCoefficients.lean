module
public import CryptoQUBO.AffineSquareCoefficients
public import CryptoQUBO.QuboPopulation
public import CryptoQUBO.ManuscriptModularAddition
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem term_compiler_lower_pair {n : Nat} (t : QTerm n) (u v : Fin n)
    (huv : v.val≤u.val) : (termCompile t).pair u v=0 := by
  cases t with
  | constant a => rfl
  | linear a i => rfl
  | product a i j =>
    by_cases he : i=j
    · simp [termCompile,he,quadLinear]
    · by_cases hij : i.val<j.val
      · simp only [termCompile,he,hij,↓reduceIte,quadPair]
        split
        · next h =>
          obtain ⟨hu,hv⟩ := h
          subst u;subst v;omega
        · rfl
      · have hne : i.val≠j.val := fun h => he (Fin.ext h)
        have hji : j.val<i.val := by omega
        simp only [termCompile,he,hij,↓reduceIte,quadPair]
        split
        · next h =>
          obtain ⟨hu,hv⟩ := h
          subst u;subst v;omega
        · rfl

theorem terms_compiler_lower_pair {n : Nat} (ts : List (QTerm n)) (u v : Fin n)
    (huv : v.val≤u.val) : (termsCompile ts).pair u v=0 := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    change (termCompile t).pair u v+(termsCompile ts).pair u v=0
    rw [term_compiler_lower_pair _ _ _ huv,ih]
    rfl

theorem compiled_affine_squares_lower_pair {n : Nat} (rows : List (Affine n))
    (u v : Fin n) (huv : v.val≤u.val) :
    (compiledAffineSquares rows).pair u v=0 := by
  induction rows with
  | nil => rfl
  | cons a rows ih =>
    change (termsCompile (affineProduct a a)).pair u v+
      (compiledAffineSquares rows).pair u v=0
    rw [terms_compiler_lower_pair _ _ _ huv,ih]
    rfl

def additionPairIndex {m n : Nat} (i : Fin m) (j : Fin n) : Fin (m*n) :=
  ⟨j.val+n*i.val,by
    have hm := Nat.mul_le_mul_left n (Nat.succ_le_of_lt i.isLt)
    simp only [Nat.mul_succ] at hm
    have hj := j.isLt
    have hc : n*m=m*n := Nat.mul_comm _ _
    omega⟩

theorem addition_pair_index_injective {m n : Nat} (i i' : Fin m) (j j' : Fin n)
    (h : additionPairIndex i j=additionPairIndex i' j') : i=i' ∧ j=j' := by
  have hv := congrArg Fin.val h
  change j.val+n*i.val=j'.val+n*i'.val at hv
  have hr := congrArg (fun v : Nat => v%n) hv
  rw [Nat.add_mul_mod_self_left,Nat.add_mul_mod_self_left,
    Nat.mod_eq_of_lt j.isLt,Nat.mod_eq_of_lt j'.isLt] at hr
  have hm : n*i.val=n*i'.val := by omega
  have hn : 0<n := by have h := j.isLt;omega
  exact ⟨Fin.ext (Nat.mul_left_cancel hn hm),Fin.ext hr⟩

theorem addition_pair_index_surjective {m n : Nat} (p : Fin (m*n)) :
    ∃ i : Fin m, ∃ j : Fin n, additionPairIndex i j=p := by
  have hn : 0<n := by
    by_cases h : 0<n
    · exact h
    · have hz : n=0 := by omega
      have hp := p.isLt
      simp only [hz,Nat.mul_zero] at hp
      omega
  let i : Fin m := ⟨p.val/n,(Nat.div_lt_iff_lt_mul hn).mpr p.isLt⟩
  let j : Fin n := ⟨p.val%n,Nat.mod_lt _ hn⟩
  exact ⟨i,j,Fin.ext (Nat.mod_add_div p.val n)⟩

inductive AdditionWire (B blocks : Nat) where
  | primary (tag : Fin 3) (stage : Fin blocks) (digit : Fin B)
  | carry (stage : Fin blocks)
deriving DecidableEq, Repr

def additionWireEncode {B blocks : Nat} :
    AdditionWire B blocks → Fin (3*blocks*B+blocks)
  | .primary tag stage digit =>
    inputIndex (3*blocks*B) blocks (additionPairIndex (additionPairIndex tag stage) digit)
  | .carry stage => auxIndex (3*blocks*B) blocks stage

theorem addition_wire_encode_injective {B blocks : Nat}
    (x y : AdditionWire B blocks) (h : additionWireEncode x=additionWireEncode y) : x=y := by
  cases x with
  | primary tag stage digit =>
    cases y with
    | primary tag' stage' digit' =>
      have hv := congrArg Fin.val h
      change (additionPairIndex (additionPairIndex tag stage) digit).val=
        (additionPairIndex (additionPairIndex tag' stage') digit').val at hv
      have hp := addition_pair_index_injective
        (additionPairIndex tag stage) (additionPairIndex tag' stage') digit digit' (Fin.ext hv)
      obtain ⟨houter,hdigit⟩ := hp
      obtain ⟨htag,hstage⟩ := addition_pair_index_injective tag tag' stage stage' houter
      subst tag';subst stage';subst digit'
      rfl
    | carry stage' =>
      have hv := congrArg Fin.val h
      have hp := (additionPairIndex (additionPairIndex tag stage) digit).isLt
      change (additionPairIndex (additionPairIndex tag stage) digit).val=
        3*blocks*B+stage'.val at hv
      omega
  | carry stage =>
    cases y with
    | primary tag' stage' digit' =>
      have hv := congrArg Fin.val h
      have hp := (additionPairIndex (additionPairIndex tag' stage') digit').isLt
      change 3*blocks*B+stage.val=
        (additionPairIndex (additionPairIndex tag' stage') digit').val at hv
      omega
    | carry stage' =>
      have hv := congrArg Fin.val h
      change 3*blocks*B+stage.val=3*blocks*B+stage'.val at hv
      have hs : stage=stage' := Fin.ext (by omega)
      subst stage'
      rfl

theorem addition_wire_encode_eq_iff {B blocks : Nat} (x y : AdditionWire B blocks) :
    additionWireEncode x=additionWireEncode y ↔ x=y :=
  ⟨addition_wire_encode_injective x y,fun h => congrArg additionWireEncode h⟩

theorem addition_wire_encode_surjective (B blocks : Nat)
    (p : Fin (3*blocks*B+blocks)) :
    ∃ x : AdditionWire B blocks,additionWireEncode x=p := by
  refine Fin.addCases ?_ ?_ p
  · intro input
    obtain ⟨tagStage,digit,hdigit⟩ :=
      addition_pair_index_surjective (m:=3*blocks) (n:=B) input
    obtain ⟨tag,stage,hstage⟩ :=
      addition_pair_index_surjective (m:=3) (n:=blocks) tagStage
    refine ⟨.primary tag stage digit,?_⟩
    change inputIndex (3*blocks*B) blocks
      (additionPairIndex (additionPairIndex tag stage) digit)=Fin.castAdd blocks input
    rw [hstage,hdigit]
    rfl
  · intro stage
    exact ⟨.carry stage,rfl⟩

def additionPrimaryAffine (B blocks : Nat) (tag : Fin 3) (stage : Fin blocks) :
    Affine (3*blocks*B+blocks) :=
  binaryAffine B (fun digit => additionWireEncode (.primary tag stage digit))

def additionCarryOutAffine (B blocks : Nat) (stage : Fin blocks) :
    Affine (3*blocks*B+blocks) :=
  [.linear (-((2 : Int)^B)) (additionWireEncode (.carry stage))]

def additionCarryInAffine (B blocks : Nat) (stage : Fin blocks) :
    Affine (3*blocks*B+blocks) :=
  if h : 0<stage.val then
    [.linear 1 (additionWireEncode (.carry ⟨stage.val-1,by have hs:=stage.isLt;omega⟩))]
  else []

def additionBlockAffine (B blocks : Nat) (stage : Fin blocks) :
    Affine (3*blocks*B+blocks) :=
  additionPrimaryAffine B blocks 0 stage ++
  additionPrimaryAffine B blocks 1 stage ++
  affineScale (-1) (additionPrimaryAffine B blocks 2 stage) ++
  additionCarryInAffine B blocks stage ++ additionCarryOutAffine B blocks stage

def additionFullQubo (B blocks : Nat) : Quadratic (3*blocks*B+blocks) :=
  compiledAffineSquares (List.ofFn (additionBlockAffine B blocks))

theorem binary_affine_scalar_constant {total : Nat} (B : Nat)
    (embed : Fin B → Fin total) : affineScalarConstant (binaryAffine B embed)=0 := by
  induction B with
  | zero => rfl
  | succ B ih =>
    change 0+affineScalarConstant (affineScale 2 (binaryAffine B (fun i => embed i.succ)))=0
    rw [affine_scalar_constant_scale,ih]
    rfl

theorem binary_affine_wire_coefficient {total : Nat} (B : Nat)
    (embed : Fin B → Fin total) (query : Fin total) :
    affineWireCoefficient (binaryAffine B embed) query=
      sumFn B (fun digit => if embed digit=query then (2 : Int)^digit.val else 0) := by
  induction B with
  | zero => rfl
  | succ B ih =>
    change (if embed 0=query then 1 else 0)+
      affineWireCoefficient (affineScale 2 (binaryAffine B (fun i => embed i.succ))) query=_
    rw [affine_wire_coefficient_scale,ih]
    simp only [sumFn,List.ofFn_succ,List.sum_cons,Fin.val_zero,Int.pow_zero]
    change (if embed 0=query then 1 else 0)+
      2*sumFn B (fun digit => if embed digit.succ=query then (2 : Int)^digit.val else 0)=
      (if embed 0=query then 1 else 0)+
      sumFn B (fun digit => if embed digit.succ=query then (2 : Int)^(digit.val+1) else 0)
    rw [←manuscript_sumFn_scale]
    congr 1
    apply sumFn_congr
    intro digit
    by_cases h : embed digit.succ=query
    · simp only [h,↓reduceIte,Int.pow_succ]
      rw [Int.mul_comm]
    · simp [h]

theorem addition_block_affine_scalar_constant (B blocks : Nat) (stage : Fin blocks) :
    affineScalarConstant (additionBlockAffine B blocks stage)=0 := by
  simp only [additionBlockAffine,affine_scalar_constant_append,affine_scalar_constant_scale,
    additionPrimaryAffine,binary_affine_scalar_constant,Int.mul_zero,Int.add_zero]
  unfold additionCarryInAffine additionCarryOutAffine
  split <;> rfl

theorem addition_primary_affine_primary_coefficient (B blocks : Nat)
    (tag queryTag : Fin 3) (stage queryStage : Fin blocks) (digit : Fin B) :
    affineWireCoefficient (additionPrimaryAffine B blocks tag stage)
      (additionWireEncode (.primary queryTag queryStage digit))=
      if tag=queryTag ∧ stage=queryStage then (2 : Int)^digit.val else 0 := by
  simp only [additionPrimaryAffine,binary_affine_wire_coefficient,
    addition_wire_encode_eq_iff,AdditionWire.primary.injEq]
  by_cases ht : tag=queryTag <;> by_cases hs : stage=queryStage
  · simp only [ht,hs,true_and,↓reduceIte]
    have he : (fun j : Fin B => if j=digit then (2 : Int)^j.val else 0)=
        (fun j : Fin B => if j=digit then (2 : Int)^digit.val else 0) := by
      funext j
      by_cases hj : j=digit <;> simp [hj]
    rw [he]
    exact sumFn_single B digit _
  · simp [hs,sumFn_zero]
  · simp [ht,sumFn_zero]
  · simp [ht,sumFn_zero]

theorem addition_primary_affine_carry_coefficient (B blocks : Nat)
    (tag : Fin 3) (stage queryStage : Fin blocks) :
    affineWireCoefficient (additionPrimaryAffine B blocks tag stage)
      (additionWireEncode (.carry queryStage))=0 := by
  simp [additionPrimaryAffine,binary_affine_wire_coefficient,
    addition_wire_encode_eq_iff,sumFn_zero]

theorem addition_carry_out_primary_coefficient (B blocks : Nat)
    (stage queryStage : Fin blocks) (tag : Fin 3) (digit : Fin B) :
    affineWireCoefficient (additionCarryOutAffine B blocks stage)
      (additionWireEncode (.primary tag queryStage digit))=0 := by
  simp [additionCarryOutAffine,affineWireCoefficient,linearWireCoefficient,
    addition_wire_encode_eq_iff]

theorem addition_carry_out_carry_coefficient (B blocks : Nat)
    (stage queryStage : Fin blocks) :
    affineWireCoefficient (additionCarryOutAffine B blocks stage)
      (additionWireEncode (.carry queryStage))=
      if stage=queryStage then -((2 : Int)^B) else 0 := by
  simp [additionCarryOutAffine,affineWireCoefficient,linearWireCoefficient,
    addition_wire_encode_eq_iff]

theorem addition_carry_in_primary_coefficient (B blocks : Nat)
    (stage queryStage : Fin blocks) (tag : Fin 3) (digit : Fin B) :
    affineWireCoefficient (additionCarryInAffine B blocks stage)
      (additionWireEncode (.primary tag queryStage digit))=0 := by
  unfold additionCarryInAffine
  split <;> simp [affineWireCoefficient,linearWireCoefficient,
    addition_wire_encode_eq_iff]

theorem addition_carry_in_carry_coefficient (B blocks : Nat)
    (stage queryStage : Fin blocks) :
    affineWireCoefficient (additionCarryInAffine B blocks stage)
      (additionWireEncode (.carry queryStage))=
      if queryStage.val+1=stage.val then 1 else 0 := by
  unfold additionCarryInAffine
  split
  · next h =>
    simp only [affineWireCoefficient,List.map_cons,List.map_nil,List.sum_cons,
      List.sum_nil,Int.add_zero,linearWireCoefficient,addition_wire_encode_eq_iff,
      AdditionWire.carry.injEq]
    have hc : (⟨stage.val-1,by have hs:=stage.isLt;omega⟩ : Fin blocks)=queryStage ↔
        queryStage.val+1=stage.val := by
      constructor
      · intro he
        have hv:=congrArg Fin.val he
        change stage.val-1=queryStage.val at hv
        omega
      · intro he
        apply Fin.ext
        change stage.val-1=queryStage.val
        omega
    simp only [hc]
  · next h =>
    have hn : queryStage.val+1≠stage.val := by omega
    simp [affineWireCoefficient,hn]

def additionPrimarySign (tag : Fin 3) : Int := if tag=2 then -1 else 1

theorem addition_block_primary_coefficient (B blocks : Nat)
    (stage queryStage : Fin blocks) (tag : Fin 3) (digit : Fin B) :
    affineWireCoefficient (additionBlockAffine B blocks stage)
      (additionWireEncode (.primary tag queryStage digit))=
      if stage=queryStage then additionPrimarySign tag*(2 : Int)^digit.val else 0 := by
  simp only [additionBlockAffine,affine_wire_coefficient_append,
    affine_wire_coefficient_scale,addition_primary_affine_primary_coefficient,
    addition_carry_in_primary_coefficient,addition_carry_out_primary_coefficient,
    Int.add_zero]
  by_cases hs : stage=queryStage
  · simp only [hs,and_true,↓reduceIte]
    have ht : tag=0 ∨ tag=1 ∨ tag=2 := by
      have h:=tag.isLt
      have hv : tag.val=0 ∨ tag.val=1 ∨ tag.val=2 := by omega
      rcases hv with h|h|h <;>
        simp only [Fin.ext_iff,Fin.val_zero,Fin.val_one] <;> omega
    rcases ht with ht|ht|ht <;> subst tag <;> simp [additionPrimarySign]
  · simp [hs]

theorem addition_block_carry_coefficient (B blocks : Nat)
    (stage queryStage : Fin blocks) :
    affineWireCoefficient (additionBlockAffine B blocks stage)
      (additionWireEncode (.carry queryStage))=
      (if stage=queryStage then -((2 : Int)^B) else 0)+
      (if queryStage.val+1=stage.val then 1 else 0) := by
  simp only [additionBlockAffine,affine_wire_coefficient_append,
    affine_wire_coefficient_scale,addition_primary_affine_carry_coefficient,
    addition_carry_in_carry_coefficient,addition_carry_out_carry_coefficient,
    Int.mul_zero,Int.zero_add]
  rw [Int.add_comm]

theorem addition_full_qubo_constant (B blocks : Nat) :
    (additionFullQubo B blocks).constant=0 := by
  unfold additionFullQubo
  apply compiled_affine_squares_constant
  intro row hrow
  obtain ⟨stage,hstage⟩ := List.mem_ofFn.mp hrow
  subst row
  exact addition_block_affine_scalar_constant B blocks stage

end CryptoQUBO
