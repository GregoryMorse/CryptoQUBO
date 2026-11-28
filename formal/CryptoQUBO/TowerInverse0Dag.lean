module
public import CryptoQUBO.TowerInverse0Source
public import CryptoQUBO.BooleanDataflow
public import CryptoQUBO.TowerSourceDag
public import CryptoQUBO.AesPhysicalEncoding
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def towerInverse0XorObservations : Fin 26 → TowerSourceXorObservation 110 36 :=
  fun i => ([
  ⟨0, 108, [4, 7], false⟩,
  ⟨1, 82, [4, 6], true⟩,
  ⟨2, 74, [6, 108], true⟩,
  ⟨3, 72, [2, 5, 7], true⟩,
  ⟨4, 93, [0, 3, 4], true⟩,
  ⟨5, 106, [0, 1, 82], false⟩,
  ⟨6, 70, [3, 4, 106], false⟩,
  ⟨7, 71, [5, 106], true⟩,
  ⟨10, 75, [74, 93], false⟩,
  ⟨11, 73, [71, 72], false⟩,
  ⟨12, 109, [82, 108], false⟩,
  ⟨13, 107, [70, 106], false⟩,
  ⟨15, 78, [70, 71, 76, 77, 102], false⟩,
  ⟨16, 84, [5, 70, 72, 76, 81], true⟩,
  ⟨17, 83, [4, 76, 77, 80, 93], false⟩,
  ⟨18, 79, [70, 71, 76, 82, 93, 105], false⟩,
  ⟨24, 92, [86, 88], false⟩,
  ⟨25, 91, [85, 87], false⟩,
  ⟨28, 9, [94, 97, 99, 100], false⟩,
  ⟨29, 15, [98, 99, 101, 9], false⟩,
  ⟨30, 12, [98, 103, 15], false⟩,
  ⟨31, 10, [99, 104, 15], false⟩,
  ⟨32, 8, [89, 94, 95], false⟩,
  ⟨33, 13, [89, 90, 96, 97, 99, 104, 12], false⟩,
  ⟨34, 11, [89, 90, 95, 98, 9, 103], false⟩,
  ⟨35, 14, [89, 95, 97, 13], false⟩
  ] : List (TowerSourceXorObservation 110 36)).get ⟨i.val,i.isLt⟩

theorem tower_inverse0_source_xor_coefficients :
    ∀ i : Fin 26, TowerSourceXorCertificate towerInverse0Blocks (by rfl)
      (towerInverse0XorObservations i) := by
  decide +kernel

def towerInverse0LogicalWires : Fin 56 → Fin 110 :=
  fun i => ([0, 1, 2, 3, 4, 5, 6, 7, 108, 82, 72, 93, 74, 106, 109, 70, 71, 80, 81, 75, 102, 105, 73, 107, 76, 77, 78, 84, 83, 79, 85, 86, 87, 88, 89, 90, 96, 97, 98, 99, 103, 104, 92, 91, 94, 95, 100, 101, 9, 8, 15, 11, 12, 10, 13, 14] : List (Fin 110)).get ⟨i.val,i.isLt⟩

def towerInverse0LogicalAssignment (z : Assignment 110) : Assignment 56 :=
  fun i => z (towerInverse0LogicalWires i)

def towerInverse0DagOutputs (z : Assignment 56) : Assignment 8 :=
  fun i => z (([49, 48, 53, 51, 52, 54, 55, 50] : List (Fin 56)).get ⟨i.val,i.isLt⟩)

def towerInverse0DagStep0 : BooleanDataflow 8 0 := .empty

def towerInverse0DagStep1 : BooleanDataflow 8 1 :=
  .append towerInverse0DagStep0
    {arity:=2, inputWires:=fun i => ([4, 7] : List (Fin 8)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerInverse0DagStep2 : BooleanDataflow 8 2 :=
  .append towerInverse0DagStep1
    {arity:=2, inputWires:=fun i => ([4, 6] : List (Fin 9)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor true (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerInverse0DagStep3 : BooleanDataflow 8 3 :=
  .append towerInverse0DagStep2
    {arity:=3, inputWires:=fun i => ([2, 5, 7] : List (Fin 10)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor true (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) false))))}

def towerInverse0DagStep4 : BooleanDataflow 8 4 :=
  .append towerInverse0DagStep3
    {arity:=3, inputWires:=fun i => ([0, 3, 4] : List (Fin 11)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor true (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) false))))}

def towerInverse0DagStep5 : BooleanDataflow 8 5 :=
  .append towerInverse0DagStep4
    {arity:=2, inputWires:=fun i => ([6, 8] : List (Fin 12)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor true (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerInverse0DagStep6 : BooleanDataflow 8 6 :=
  .append towerInverse0DagStep5
    {arity:=3, inputWires:=fun i => ([0, 1, 9] : List (Fin 13)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) false))))}

def towerInverse0DagStep7 : BooleanDataflow 8 7 :=
  .append towerInverse0DagStep6
    {arity:=2, inputWires:=fun i => ([9, 8] : List (Fin 14)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerInverse0DagStep8 : BooleanDataflow 8 8 :=
  .append towerInverse0DagStep7
    {arity:=3, inputWires:=fun i => ([3, 4, 13] : List (Fin 15)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) false))))}

def towerInverse0DagStep9 : BooleanDataflow 8 9 :=
  .append towerInverse0DagStep8
    {arity:=2, inputWires:=fun i => ([5, 13] : List (Fin 16)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor true (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerInverse0DagStep10 : BooleanDataflow 8 10 :=
  .append towerInverse0DagStep9
    {arity:=4, inputWires:=fun i => ([13, 8, 10, 12] : List (Fin 17)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerInverse0DagStep11 : BooleanDataflow 8 11 :=
  .append towerInverse0DagStep10
    {arity:=4, inputWires:=fun i => ([13, 8, 10, 12] : List (Fin 18)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerInverse0DagStep12 : BooleanDataflow 8 12 :=
  .append towerInverse0DagStep11
    {arity:=2, inputWires:=fun i => ([12, 11] : List (Fin 19)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerInverse0DagStep13 : BooleanDataflow 8 13 :=
  .append towerInverse0DagStep12
    {arity:=4, inputWires:=fun i => ([15, 9, 16, 11] : List (Fin 20)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerInverse0DagStep14 : BooleanDataflow 8 14 :=
  .append towerInverse0DagStep13
    {arity:=4, inputWires:=fun i => ([15, 9, 16, 11] : List (Fin 21)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerInverse0DagStep15 : BooleanDataflow 8 15 :=
  .append towerInverse0DagStep14
    {arity:=2, inputWires:=fun i => ([16, 10] : List (Fin 22)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerInverse0DagStep16 : BooleanDataflow 8 16 :=
  .append towerInverse0DagStep15
    {arity:=2, inputWires:=fun i => ([15, 13] : List (Fin 23)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerInverse0DagStep17 : BooleanDataflow 8 17 :=
  .append towerInverse0DagStep16
    {arity:=4, inputWires:=fun i => ([23, 14, 22, 19] : List (Fin 24)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerInverse0DagStep18 : BooleanDataflow 8 18 :=
  .append towerInverse0DagStep17
    {arity:=4, inputWires:=fun i => ([23, 14, 22, 19] : List (Fin 25)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerInverse0DagStep19 : BooleanDataflow 8 19 :=
  .append towerInverse0DagStep18
    {arity:=5, inputWires:=fun i => ([15, 16, 24, 25, 20] : List (Fin 26)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) (Bool.xor (x 4) false))))))}

def towerInverse0DagStep20 : BooleanDataflow 8 20 :=
  .append towerInverse0DagStep19
    {arity:=5, inputWires:=fun i => ([5, 15, 10, 24, 18] : List (Fin 27)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor true (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) (Bool.xor (x 4) false))))))}

def towerInverse0DagStep21 : BooleanDataflow 8 21 :=
  .append towerInverse0DagStep20
    {arity:=5, inputWires:=fun i => ([4, 24, 25, 17, 11] : List (Fin 28)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) (Bool.xor (x 4) false))))))}

def towerInverse0DagStep22 : BooleanDataflow 8 22 :=
  .append towerInverse0DagStep21
    {arity:=6, inputWires:=fun i => ([15, 16, 24, 9, 11, 21] : List (Fin 29)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) (Bool.xor (x 4) (Bool.xor (x 5) false)))))))}

def towerInverse0DagStep23 : BooleanDataflow 8 23 :=
  .append towerInverse0DagStep22
    {arity:=4, inputWires:=fun i => ([26, 29, 28, 27] : List (Fin 30)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf16Inv ((x 0,x 1),(x 2,x 3))).1.1}

def towerInverse0DagStep24 : BooleanDataflow 8 24 :=
  .append towerInverse0DagStep23
    {arity:=4, inputWires:=fun i => ([26, 29, 28, 27] : List (Fin 31)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf16Inv ((x 0,x 1),(x 2,x 3))).1.2}

def towerInverse0DagStep25 : BooleanDataflow 8 25 :=
  .append towerInverse0DagStep24
    {arity:=4, inputWires:=fun i => ([26, 29, 28, 27] : List (Fin 32)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf16Inv ((x 0,x 1),(x 2,x 3))).2.1}

def towerInverse0DagStep26 : BooleanDataflow 8 26 :=
  .append towerInverse0DagStep25
    {arity:=4, inputWires:=fun i => ([26, 29, 28, 27] : List (Fin 33)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf16Inv ((x 0,x 1),(x 2,x 3))).2.2}

def towerInverse0DagStep27 : BooleanDataflow 8 27 :=
  .append towerInverse0DagStep26
    {arity:=4, inputWires:=fun i => ([32, 33, 13, 8] : List (Fin 34)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerInverse0DagStep28 : BooleanDataflow 8 28 :=
  .append towerInverse0DagStep27
    {arity:=4, inputWires:=fun i => ([32, 33, 13, 8] : List (Fin 35)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerInverse0DagStep29 : BooleanDataflow 8 29 :=
  .append towerInverse0DagStep28
    {arity:=4, inputWires:=fun i => ([30, 31, 15, 9] : List (Fin 36)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerInverse0DagStep30 : BooleanDataflow 8 30 :=
  .append towerInverse0DagStep29
    {arity:=4, inputWires:=fun i => ([30, 31, 15, 9] : List (Fin 37)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerInverse0DagStep31 : BooleanDataflow 8 31 :=
  .append towerInverse0DagStep30
    {arity:=4, inputWires:=fun i => ([30, 31, 16, 11] : List (Fin 38)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerInverse0DagStep32 : BooleanDataflow 8 32 :=
  .append towerInverse0DagStep31
    {arity:=4, inputWires:=fun i => ([30, 31, 16, 11] : List (Fin 39)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerInverse0DagStep33 : BooleanDataflow 8 33 :=
  .append towerInverse0DagStep32
    {arity:=4, inputWires:=fun i => ([32, 33, 10, 12] : List (Fin 40)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerInverse0DagStep34 : BooleanDataflow 8 34 :=
  .append towerInverse0DagStep33
    {arity:=4, inputWires:=fun i => ([32, 33, 10, 12] : List (Fin 41)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerInverse0DagStep35 : BooleanDataflow 8 35 :=
  .append towerInverse0DagStep34
    {arity:=2, inputWires:=fun i => ([31, 33] : List (Fin 42)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerInverse0DagStep36 : BooleanDataflow 8 36 :=
  .append towerInverse0DagStep35
    {arity:=2, inputWires:=fun i => ([30, 32] : List (Fin 43)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerInverse0DagStep37 : BooleanDataflow 8 37 :=
  .append towerInverse0DagStep36
    {arity:=4, inputWires:=fun i => ([43, 42, 23, 14] : List (Fin 44)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerInverse0DagStep38 : BooleanDataflow 8 38 :=
  .append towerInverse0DagStep37
    {arity:=4, inputWires:=fun i => ([43, 42, 23, 14] : List (Fin 45)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerInverse0DagStep39 : BooleanDataflow 8 39 :=
  .append towerInverse0DagStep38
    {arity:=4, inputWires:=fun i => ([43, 42, 22, 19] : List (Fin 46)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerInverse0DagStep40 : BooleanDataflow 8 40 :=
  .append towerInverse0DagStep39
    {arity:=4, inputWires:=fun i => ([43, 42, 22, 19] : List (Fin 47)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerInverse0DagStep41 : BooleanDataflow 8 41 :=
  .append towerInverse0DagStep40
    {arity:=4, inputWires:=fun i => ([44, 37, 39, 46] : List (Fin 48)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) false)))))}

def towerInverse0DagStep42 : BooleanDataflow 8 42 :=
  .append towerInverse0DagStep41
    {arity:=3, inputWires:=fun i => ([34, 44, 45] : List (Fin 49)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) false))))}

def towerInverse0DagStep43 : BooleanDataflow 8 43 :=
  .append towerInverse0DagStep42
    {arity:=4, inputWires:=fun i => ([38, 39, 47, 48] : List (Fin 50)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) false)))))}

def towerInverse0DagStep44 : BooleanDataflow 8 44 :=
  .append towerInverse0DagStep43
    {arity:=6, inputWires:=fun i => ([34, 35, 45, 38, 48, 40] : List (Fin 51)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) (Bool.xor (x 4) (Bool.xor (x 5) false)))))))}

def towerInverse0DagStep45 : BooleanDataflow 8 45 :=
  .append towerInverse0DagStep44
    {arity:=3, inputWires:=fun i => ([38, 40, 50] : List (Fin 52)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) false))))}

def towerInverse0DagStep46 : BooleanDataflow 8 46 :=
  .append towerInverse0DagStep45
    {arity:=3, inputWires:=fun i => ([39, 41, 50] : List (Fin 53)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) false))))}

def towerInverse0DagStep47 : BooleanDataflow 8 47 :=
  .append towerInverse0DagStep46
    {arity:=7, inputWires:=fun i => ([34, 35, 36, 37, 39, 41, 52] : List (Fin 54)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) (Bool.xor (x 4) (Bool.xor (x 5) (Bool.xor (x 6) false))))))))}

def towerInverse0DagStep48 : BooleanDataflow 8 48 :=
  .append towerInverse0DagStep47
    {arity:=4, inputWires:=fun i => ([34, 45, 37, 54] : List (Fin 55)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) false)))))}

abbrev towerInverse0Dag := towerInverse0DagStep48

theorem tower_inverse0_source_logical_initial (z : Assignment 110) :
    circuitInitialAssignment 8 48 (towerInverse0LogicalAssignment z)=
      aesPhysicalInput (aux:=94) z := by
  funext i
  rcases i with ⟨i,hi⟩
  match i with
  | 0 => rfl | 1 => rfl | 2 => rfl | 3 => rfl
  | 4 => rfl | 5 => rfl | 6 => rfl | 7 => rfl
  | k+8 => omega

theorem tower_inverse0_source_logical_outputs (z : Assignment 110) :
    towerInverse0DagOutputs (towerInverse0LogicalAssignment z)=
      aesPhysicalOutput (aux:=94) z := by
  funext i
  rcases i with ⟨i,hi⟩
  match i with
  | 0 => rfl | 1 => rfl | 2 => rfl | 3 => rfl
  | 4 => rfl | 5 => rfl | 6 => rfl | 7 => rfl
  | k+8 => omega

theorem tower_inverse0_source_zero_dataflow_graph (z : Assignment 110)
    (hz : towerInverse0Qubo.eval z=0) :
    DataflowRelation towerInverse0Dag (towerInverse0LogicalAssignment z) := by
  have hg := tower_inverse0_source_zero_primitive_graph z hz
  have hx (i : Fin 26) :
      z (towerInverse0XorObservations i).output=
        Bool.xor (towerInverse0XorObservations i).constant
          (xagSupportParity (towerInverse0XorObservations i).inputs z) :=
    tower_source_xor_equation towerInverse0Blocks (by rfl) (towerInverse0XorObservations i)
      (tower_inverse0_source_xor_coefficients i) z hg
  have hf9 : (z 80,z 81)=gf4Mul (z 106,z 108) (z 72,z 74) :=
    hg (towerInverse0Blocks.get ⟨9,by decide⟩) (List.get_mem _ _)
  have hf8 : (z 102,z 105)=gf4Mul (z 70,z 82) (z 71,z 93) :=
    hg (towerInverse0Blocks.get ⟨8,by decide⟩) (List.get_mem _ _)
  have hf14 : (z 76,z 77)=gf4Mul (z 107,z 109) (z 73,z 75) :=
    hg (towerInverse0Blocks.get ⟨14,by decide⟩) (List.get_mem _ _)
  have hf19 : ((z 85,z 86),(z 87,z 88))=gf16Inv ((z 78,z 79),(z 83,z 84)) :=
    hg (towerInverse0Blocks.get ⟨19,by decide⟩) (List.get_mem _ _)
  have hf20 : (z 89,z 90)=gf4Mul (z 87,z 88) (z 106,z 108) :=
    hg (towerInverse0Blocks.get ⟨20,by decide⟩) (List.get_mem _ _)
  have hf21 : (z 96,z 97)=gf4Mul (z 85,z 86) (z 70,z 82) :=
    hg (towerInverse0Blocks.get ⟨21,by decide⟩) (List.get_mem _ _)
  have hf22 : (z 98,z 99)=gf4Mul (z 85,z 86) (z 71,z 93) :=
    hg (towerInverse0Blocks.get ⟨22,by decide⟩) (List.get_mem _ _)
  have hf23 : (z 103,z 104)=gf4Mul (z 87,z 88) (z 72,z 74) :=
    hg (towerInverse0Blocks.get ⟨23,by decide⟩) (List.get_mem _ _)
  have hf26 : (z 94,z 95)=gf4Mul (z 91,z 92) (z 107,z 109) :=
    hg (towerInverse0Blocks.get ⟨26,by decide⟩) (List.get_mem _ _)
  have hf27 : (z 100,z 101)=gf4Mul (z 91,z 92) (z 73,z 75) :=
    hg (towerInverse0Blocks.get ⟨27,by decide⟩) (List.get_mem _ _)
  have he0 : z 108=(Bool.xor false (Bool.xor (z 4) (Bool.xor (z 7) false))) := hx 0
  have he1 : z 82=(Bool.xor true (Bool.xor (z 4) (Bool.xor (z 6) false))) := hx 1
  have he2 : z 72=(Bool.xor true (Bool.xor (z 2) (Bool.xor (z 5) (Bool.xor (z 7) false)))) := hx 3
  have he3 : z 93=(Bool.xor true (Bool.xor (z 0) (Bool.xor (z 3) (Bool.xor (z 4) false)))) := hx 4
  have he4 : z 74=(Bool.xor true (Bool.xor (z 6) (Bool.xor (z 108) false))) := hx 2
  have he5 : z 106=(Bool.xor false (Bool.xor (z 0) (Bool.xor (z 1) (Bool.xor (z 82) false)))) := hx 5
  have he6 : z 109=(Bool.xor false (Bool.xor (z 82) (Bool.xor (z 108) false))) := hx 10
  have he7 : z 70=(Bool.xor false (Bool.xor (z 3) (Bool.xor (z 4) (Bool.xor (z 106) false)))) := hx 6
  have he8 : z 71=(Bool.xor true (Bool.xor (z 5) (Bool.xor (z 106) false))) := hx 7
  have he9 : z 80=(gf4Mul (z 106,z 108) (z 72,z 74)).1 := congrArg Prod.fst hf9
  have he10 : z 81=(gf4Mul (z 106,z 108) (z 72,z 74)).2 := congrArg Prod.snd hf9
  have he11 : z 75=(Bool.xor false (Bool.xor (z 74) (Bool.xor (z 93) false))) := hx 8
  have he12 : z 102=(gf4Mul (z 70,z 82) (z 71,z 93)).1 := congrArg Prod.fst hf8
  have he13 : z 105=(gf4Mul (z 70,z 82) (z 71,z 93)).2 := congrArg Prod.snd hf8
  have he14 : z 73=(Bool.xor false (Bool.xor (z 71) (Bool.xor (z 72) false))) := hx 9
  have he15 : z 107=(Bool.xor false (Bool.xor (z 70) (Bool.xor (z 106) false))) := hx 11
  have he16 : z 76=(gf4Mul (z 107,z 109) (z 73,z 75)).1 := congrArg Prod.fst hf14
  have he17 : z 77=(gf4Mul (z 107,z 109) (z 73,z 75)).2 := congrArg Prod.snd hf14
  have he18 : z 78=(Bool.xor false (Bool.xor (z 70) (Bool.xor (z 71) (Bool.xor (z 76) (Bool.xor (z 77) (Bool.xor (z 102) false)))))) := hx 12
  have he19 : z 84=(Bool.xor true (Bool.xor (z 5) (Bool.xor (z 70) (Bool.xor (z 72) (Bool.xor (z 76) (Bool.xor (z 81) false)))))) := hx 13
  have he20 : z 83=(Bool.xor false (Bool.xor (z 4) (Bool.xor (z 76) (Bool.xor (z 77) (Bool.xor (z 80) (Bool.xor (z 93) false)))))) := hx 14
  have he21 : z 79=(Bool.xor false (Bool.xor (z 70) (Bool.xor (z 71) (Bool.xor (z 76) (Bool.xor (z 82) (Bool.xor (z 93) (Bool.xor (z 105) false))))))) := hx 15
  have he22 : z 85=(gf16Inv ((z 78,z 79),(z 83,z 84))).1.1 := congrArg (fun p : GF16 => p.1.1) hf19
  have he23 : z 86=(gf16Inv ((z 78,z 79),(z 83,z 84))).1.2 := congrArg (fun p : GF16 => p.1.2) hf19
  have he24 : z 87=(gf16Inv ((z 78,z 79),(z 83,z 84))).2.1 := congrArg (fun p : GF16 => p.2.1) hf19
  have he25 : z 88=(gf16Inv ((z 78,z 79),(z 83,z 84))).2.2 := congrArg (fun p : GF16 => p.2.2) hf19
  have he26 : z 89=(gf4Mul (z 87,z 88) (z 106,z 108)).1 := congrArg Prod.fst hf20
  have he27 : z 90=(gf4Mul (z 87,z 88) (z 106,z 108)).2 := congrArg Prod.snd hf20
  have he28 : z 96=(gf4Mul (z 85,z 86) (z 70,z 82)).1 := congrArg Prod.fst hf21
  have he29 : z 97=(gf4Mul (z 85,z 86) (z 70,z 82)).2 := congrArg Prod.snd hf21
  have he30 : z 98=(gf4Mul (z 85,z 86) (z 71,z 93)).1 := congrArg Prod.fst hf22
  have he31 : z 99=(gf4Mul (z 85,z 86) (z 71,z 93)).2 := congrArg Prod.snd hf22
  have he32 : z 103=(gf4Mul (z 87,z 88) (z 72,z 74)).1 := congrArg Prod.fst hf23
  have he33 : z 104=(gf4Mul (z 87,z 88) (z 72,z 74)).2 := congrArg Prod.snd hf23
  have he34 : z 92=(Bool.xor false (Bool.xor (z 86) (Bool.xor (z 88) false))) := hx 16
  have he35 : z 91=(Bool.xor false (Bool.xor (z 85) (Bool.xor (z 87) false))) := hx 17
  have he36 : z 94=(gf4Mul (z 91,z 92) (z 107,z 109)).1 := congrArg Prod.fst hf26
  have he37 : z 95=(gf4Mul (z 91,z 92) (z 107,z 109)).2 := congrArg Prod.snd hf26
  have he38 : z 100=(gf4Mul (z 91,z 92) (z 73,z 75)).1 := congrArg Prod.fst hf27
  have he39 : z 101=(gf4Mul (z 91,z 92) (z 73,z 75)).2 := congrArg Prod.snd hf27
  have he40 : z 9=(Bool.xor false (Bool.xor (z 94) (Bool.xor (z 97) (Bool.xor (z 99) (Bool.xor (z 100) false))))) := hx 18
  have he41 : z 8=(Bool.xor false (Bool.xor (z 89) (Bool.xor (z 94) (Bool.xor (z 95) false)))) := hx 22
  have he42 : z 15=(Bool.xor false (Bool.xor (z 98) (Bool.xor (z 99) (Bool.xor (z 101) (Bool.xor (z 9) false))))) := hx 19
  have he43 : z 11=(Bool.xor false (Bool.xor (z 89) (Bool.xor (z 90) (Bool.xor (z 95) (Bool.xor (z 98) (Bool.xor (z 9) (Bool.xor (z 103) false))))))) := hx 24
  have he44 : z 12=(Bool.xor false (Bool.xor (z 98) (Bool.xor (z 103) (Bool.xor (z 15) false)))) := hx 20
  have he45 : z 10=(Bool.xor false (Bool.xor (z 99) (Bool.xor (z 104) (Bool.xor (z 15) false)))) := hx 21
  have he46 : z 13=(Bool.xor false (Bool.xor (z 89) (Bool.xor (z 90) (Bool.xor (z 96) (Bool.xor (z 97) (Bool.xor (z 99) (Bool.xor (z 104) (Bool.xor (z 12) false)))))))) := hx 23
  have he47 : z 14=(Bool.xor false (Bool.xor (z 89) (Bool.xor (z 95) (Bool.xor (z 97) (Bool.xor (z 13) false))))) := hx 25
  change DataflowRelation towerInverse0DagStep48 _
  rw [towerInverse0DagStep48,DataflowRelation]
  refine ⟨?_,he47⟩
  change DataflowRelation towerInverse0DagStep47 _
  rw [towerInverse0DagStep47,DataflowRelation]
  refine ⟨?_,he46⟩
  change DataflowRelation towerInverse0DagStep46 _
  rw [towerInverse0DagStep46,DataflowRelation]
  refine ⟨?_,he45⟩
  change DataflowRelation towerInverse0DagStep45 _
  rw [towerInverse0DagStep45,DataflowRelation]
  refine ⟨?_,he44⟩
  change DataflowRelation towerInverse0DagStep44 _
  rw [towerInverse0DagStep44,DataflowRelation]
  refine ⟨?_,he43⟩
  change DataflowRelation towerInverse0DagStep43 _
  rw [towerInverse0DagStep43,DataflowRelation]
  refine ⟨?_,he42⟩
  change DataflowRelation towerInverse0DagStep42 _
  rw [towerInverse0DagStep42,DataflowRelation]
  refine ⟨?_,he41⟩
  change DataflowRelation towerInverse0DagStep41 _
  rw [towerInverse0DagStep41,DataflowRelation]
  refine ⟨?_,he40⟩
  change DataflowRelation towerInverse0DagStep40 _
  rw [towerInverse0DagStep40,DataflowRelation]
  refine ⟨?_,he39⟩
  change DataflowRelation towerInverse0DagStep39 _
  rw [towerInverse0DagStep39,DataflowRelation]
  refine ⟨?_,he38⟩
  change DataflowRelation towerInverse0DagStep38 _
  rw [towerInverse0DagStep38,DataflowRelation]
  refine ⟨?_,he37⟩
  change DataflowRelation towerInverse0DagStep37 _
  rw [towerInverse0DagStep37,DataflowRelation]
  refine ⟨?_,he36⟩
  change DataflowRelation towerInverse0DagStep36 _
  rw [towerInverse0DagStep36,DataflowRelation]
  refine ⟨?_,he35⟩
  change DataflowRelation towerInverse0DagStep35 _
  rw [towerInverse0DagStep35,DataflowRelation]
  refine ⟨?_,he34⟩
  change DataflowRelation towerInverse0DagStep34 _
  rw [towerInverse0DagStep34,DataflowRelation]
  refine ⟨?_,he33⟩
  change DataflowRelation towerInverse0DagStep33 _
  rw [towerInverse0DagStep33,DataflowRelation]
  refine ⟨?_,he32⟩
  change DataflowRelation towerInverse0DagStep32 _
  rw [towerInverse0DagStep32,DataflowRelation]
  refine ⟨?_,he31⟩
  change DataflowRelation towerInverse0DagStep31 _
  rw [towerInverse0DagStep31,DataflowRelation]
  refine ⟨?_,he30⟩
  change DataflowRelation towerInverse0DagStep30 _
  rw [towerInverse0DagStep30,DataflowRelation]
  refine ⟨?_,he29⟩
  change DataflowRelation towerInverse0DagStep29 _
  rw [towerInverse0DagStep29,DataflowRelation]
  refine ⟨?_,he28⟩
  change DataflowRelation towerInverse0DagStep28 _
  rw [towerInverse0DagStep28,DataflowRelation]
  refine ⟨?_,he27⟩
  change DataflowRelation towerInverse0DagStep27 _
  rw [towerInverse0DagStep27,DataflowRelation]
  refine ⟨?_,he26⟩
  change DataflowRelation towerInverse0DagStep26 _
  rw [towerInverse0DagStep26,DataflowRelation]
  refine ⟨?_,he25⟩
  change DataflowRelation towerInverse0DagStep25 _
  rw [towerInverse0DagStep25,DataflowRelation]
  refine ⟨?_,he24⟩
  change DataflowRelation towerInverse0DagStep24 _
  rw [towerInverse0DagStep24,DataflowRelation]
  refine ⟨?_,he23⟩
  change DataflowRelation towerInverse0DagStep23 _
  rw [towerInverse0DagStep23,DataflowRelation]
  refine ⟨?_,he22⟩
  change DataflowRelation towerInverse0DagStep22 _
  rw [towerInverse0DagStep22,DataflowRelation]
  refine ⟨?_,he21⟩
  change DataflowRelation towerInverse0DagStep21 _
  rw [towerInverse0DagStep21,DataflowRelation]
  refine ⟨?_,he20⟩
  change DataflowRelation towerInverse0DagStep20 _
  rw [towerInverse0DagStep20,DataflowRelation]
  refine ⟨?_,he19⟩
  change DataflowRelation towerInverse0DagStep19 _
  rw [towerInverse0DagStep19,DataflowRelation]
  refine ⟨?_,he18⟩
  change DataflowRelation towerInverse0DagStep18 _
  rw [towerInverse0DagStep18,DataflowRelation]
  refine ⟨?_,he17⟩
  change DataflowRelation towerInverse0DagStep17 _
  rw [towerInverse0DagStep17,DataflowRelation]
  refine ⟨?_,he16⟩
  change DataflowRelation towerInverse0DagStep16 _
  rw [towerInverse0DagStep16,DataflowRelation]
  refine ⟨?_,he15⟩
  change DataflowRelation towerInverse0DagStep15 _
  rw [towerInverse0DagStep15,DataflowRelation]
  refine ⟨?_,he14⟩
  change DataflowRelation towerInverse0DagStep14 _
  rw [towerInverse0DagStep14,DataflowRelation]
  refine ⟨?_,he13⟩
  change DataflowRelation towerInverse0DagStep13 _
  rw [towerInverse0DagStep13,DataflowRelation]
  refine ⟨?_,he12⟩
  change DataflowRelation towerInverse0DagStep12 _
  rw [towerInverse0DagStep12,DataflowRelation]
  refine ⟨?_,he11⟩
  change DataflowRelation towerInverse0DagStep11 _
  rw [towerInverse0DagStep11,DataflowRelation]
  refine ⟨?_,he10⟩
  change DataflowRelation towerInverse0DagStep10 _
  rw [towerInverse0DagStep10,DataflowRelation]
  refine ⟨?_,he9⟩
  change DataflowRelation towerInverse0DagStep9 _
  rw [towerInverse0DagStep9,DataflowRelation]
  refine ⟨?_,he8⟩
  change DataflowRelation towerInverse0DagStep8 _
  rw [towerInverse0DagStep8,DataflowRelation]
  refine ⟨?_,he7⟩
  change DataflowRelation towerInverse0DagStep7 _
  rw [towerInverse0DagStep7,DataflowRelation]
  refine ⟨?_,he6⟩
  change DataflowRelation towerInverse0DagStep6 _
  rw [towerInverse0DagStep6,DataflowRelation]
  refine ⟨?_,he5⟩
  change DataflowRelation towerInverse0DagStep5 _
  rw [towerInverse0DagStep5,DataflowRelation]
  refine ⟨?_,he4⟩
  change DataflowRelation towerInverse0DagStep4 _
  rw [towerInverse0DagStep4,DataflowRelation]
  refine ⟨?_,he3⟩
  change DataflowRelation towerInverse0DagStep3 _
  rw [towerInverse0DagStep3,DataflowRelation]
  refine ⟨?_,he2⟩
  change DataflowRelation towerInverse0DagStep2 _
  rw [towerInverse0DagStep2,DataflowRelation]
  refine ⟨?_,he1⟩
  change DataflowRelation towerInverse0DagStep1 _
  rw [towerInverse0DagStep1,DataflowRelation]
  refine ⟨?_,he0⟩
  trivial

theorem tower_inverse0_source_zero_output_unique (z w : Assignment 110)
    (hz : towerInverse0Qubo.eval z=0) (hw : towerInverse0Qubo.eval w=0)
    (hi : aesPhysicalInput (aux:=94) z=aesPhysicalInput (aux:=94) w) :
    aesPhysicalOutput (aux:=94) z=aesPhysicalOutput (aux:=94) w := by
  have he := dataflow_relation_unique towerInverse0Dag
    (towerInverse0LogicalAssignment z) (towerInverse0LogicalAssignment w)
    (tower_inverse0_source_zero_dataflow_graph z hz) (tower_inverse0_source_zero_dataflow_graph w hw)
    (by rw [tower_inverse0_source_logical_initial,tower_inverse0_source_logical_initial,hi])
  have ho := congrArg towerInverse0DagOutputs he
  simpa only [tower_inverse0_source_logical_outputs] using ho
end CryptoQUBO
