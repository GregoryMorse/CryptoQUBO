module
public import CryptoQUBO.TowerForward4Source
public import CryptoQUBO.BooleanDataflow
public import CryptoQUBO.TowerSourceDag
public import CryptoQUBO.AesPhysicalEncoding
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def towerForward4XorObservations : Fin 25 → TowerSourceXorObservation 110 35 :=
  fun i => ([
  ⟨0, 83, [0, 5, 6], false⟩,
  ⟨1, 109, [4, 83], false⟩,
  ⟨2, 107, [0, 1, 3, 4, 7], false⟩,
  ⟨3, 94, [1, 83], false⟩,
  ⟨4, 72, [7, 83], false⟩,
  ⟨5, 71, [2, 3, 5, 94], false⟩,
  ⟨6, 74, [2, 7, 94], false⟩,
  ⟨9, 75, [74, 94], false⟩,
  ⟨10, 73, [72, 109], false⟩,
  ⟨11, 108, [83, 107], false⟩,
  ⟨12, 106, [0, 71], false⟩,
  ⟨14, 78, [71, 72, 76, 77, 103], false⟩,
  ⟨15, 84, [73, 76, 81, 106], false⟩,
  ⟨16, 82, [1, 74, 76, 77, 80, 107], false⟩,
  ⟨17, 79, [1, 71, 72, 76, 105], false⟩,
  ⟨23, 97, [86, 88], false⟩,
  ⟨24, 96, [85, 87], false⟩,
  ⟨27, 15, [90, 98, 100, 104], false⟩,
  ⟨28, 14, [90, 92, 15], true⟩,
  ⟨29, 13, [91, 93, 98, 99, 100, 101], true⟩,
  ⟨30, 12, [92, 100, 15], false⟩,
  ⟨31, 8, [89, 91, 95, 98], true⟩,
  ⟨32, 9, [90, 91, 8, 101], false⟩,
  ⟨33, 11, [89, 91, 12], false⟩,
  ⟨34, 10, [98, 99, 102, 13, 15], true⟩
  ] : List (TowerSourceXorObservation 110 35)).get ⟨i.val,i.isLt⟩

theorem tower_forward4_source_xor_coefficients :
    ∀ i : Fin 25, TowerSourceXorCertificate towerForward4Blocks (by rfl)
      (towerForward4XorObservations i) := by
  decide +kernel

def towerForward4LogicalWires : Fin 55 → Fin 110 :=
  fun i => ([0, 1, 2, 3, 4, 5, 6, 7, 83, 107, 109, 94, 72, 108, 71, 74, 73, 103, 105, 80, 81, 75, 106, 76, 77, 78, 84, 82, 79, 85, 86, 87, 88, 89, 90, 91, 92, 93, 95, 102, 104, 97, 96, 98, 99, 100, 101, 15, 13, 8, 14, 12, 9, 10, 11] : List (Fin 110)).get ⟨i.val,i.isLt⟩

def towerForward4LogicalAssignment (z : Assignment 110) : Assignment 55 :=
  fun i => z (towerForward4LogicalWires i)

def towerForward4DagOutputs (z : Assignment 55) : Assignment 8 :=
  fun i => z (([49, 52, 53, 54, 51, 48, 50, 47] : List (Fin 55)).get ⟨i.val,i.isLt⟩)

def towerForward4DagStep0 : BooleanDataflow 8 0 := .empty

def towerForward4DagStep1 : BooleanDataflow 8 1 :=
  .append towerForward4DagStep0
    {arity:=3, inputWires:=fun i => ([0, 5, 6] : List (Fin 8)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) false))))}

def towerForward4DagStep2 : BooleanDataflow 8 2 :=
  .append towerForward4DagStep1
    {arity:=5, inputWires:=fun i => ([0, 1, 3, 4, 7] : List (Fin 9)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) (Bool.xor (x 4) false))))))}

def towerForward4DagStep3 : BooleanDataflow 8 3 :=
  .append towerForward4DagStep2
    {arity:=2, inputWires:=fun i => ([4, 8] : List (Fin 10)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerForward4DagStep4 : BooleanDataflow 8 4 :=
  .append towerForward4DagStep3
    {arity:=2, inputWires:=fun i => ([1, 8] : List (Fin 11)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerForward4DagStep5 : BooleanDataflow 8 5 :=
  .append towerForward4DagStep4
    {arity:=2, inputWires:=fun i => ([7, 8] : List (Fin 12)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerForward4DagStep6 : BooleanDataflow 8 6 :=
  .append towerForward4DagStep5
    {arity:=2, inputWires:=fun i => ([8, 9] : List (Fin 13)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerForward4DagStep7 : BooleanDataflow 8 7 :=
  .append towerForward4DagStep6
    {arity:=4, inputWires:=fun i => ([2, 3, 5, 11] : List (Fin 14)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) false)))))}

def towerForward4DagStep8 : BooleanDataflow 8 8 :=
  .append towerForward4DagStep7
    {arity:=3, inputWires:=fun i => ([2, 7, 11] : List (Fin 15)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) false))))}

def towerForward4DagStep9 : BooleanDataflow 8 9 :=
  .append towerForward4DagStep8
    {arity:=2, inputWires:=fun i => ([12, 10] : List (Fin 16)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerForward4DagStep10 : BooleanDataflow 8 10 :=
  .append towerForward4DagStep9
    {arity:=4, inputWires:=fun i => ([14, 8, 12, 11] : List (Fin 17)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerForward4DagStep11 : BooleanDataflow 8 11 :=
  .append towerForward4DagStep10
    {arity:=4, inputWires:=fun i => ([14, 8, 12, 11] : List (Fin 18)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerForward4DagStep12 : BooleanDataflow 8 12 :=
  .append towerForward4DagStep11
    {arity:=4, inputWires:=fun i => ([0, 9, 10, 15] : List (Fin 19)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerForward4DagStep13 : BooleanDataflow 8 13 :=
  .append towerForward4DagStep12
    {arity:=4, inputWires:=fun i => ([0, 9, 10, 15] : List (Fin 20)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerForward4DagStep14 : BooleanDataflow 8 14 :=
  .append towerForward4DagStep13
    {arity:=2, inputWires:=fun i => ([15, 11] : List (Fin 21)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerForward4DagStep15 : BooleanDataflow 8 15 :=
  .append towerForward4DagStep14
    {arity:=2, inputWires:=fun i => ([0, 14] : List (Fin 22)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerForward4DagStep16 : BooleanDataflow 8 16 :=
  .append towerForward4DagStep15
    {arity:=4, inputWires:=fun i => ([22, 13, 16, 21] : List (Fin 23)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerForward4DagStep17 : BooleanDataflow 8 17 :=
  .append towerForward4DagStep16
    {arity:=4, inputWires:=fun i => ([22, 13, 16, 21] : List (Fin 24)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerForward4DagStep18 : BooleanDataflow 8 18 :=
  .append towerForward4DagStep17
    {arity:=5, inputWires:=fun i => ([14, 12, 23, 24, 17] : List (Fin 25)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) (Bool.xor (x 4) false))))))}

def towerForward4DagStep19 : BooleanDataflow 8 19 :=
  .append towerForward4DagStep18
    {arity:=4, inputWires:=fun i => ([16, 23, 20, 22] : List (Fin 26)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) false)))))}

def towerForward4DagStep20 : BooleanDataflow 8 20 :=
  .append towerForward4DagStep19
    {arity:=6, inputWires:=fun i => ([1, 15, 23, 24, 19, 9] : List (Fin 27)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) (Bool.xor (x 4) (Bool.xor (x 5) false)))))))}

def towerForward4DagStep21 : BooleanDataflow 8 21 :=
  .append towerForward4DagStep20
    {arity:=5, inputWires:=fun i => ([1, 14, 12, 23, 18] : List (Fin 28)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) (Bool.xor (x 4) false))))))}

def towerForward4DagStep22 : BooleanDataflow 8 22 :=
  .append towerForward4DagStep21
    {arity:=4, inputWires:=fun i => ([25, 28, 27, 26] : List (Fin 29)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf16Inv ((x 0,x 1),(x 2,x 3))).1.1}

def towerForward4DagStep23 : BooleanDataflow 8 23 :=
  .append towerForward4DagStep22
    {arity:=4, inputWires:=fun i => ([25, 28, 27, 26] : List (Fin 30)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf16Inv ((x 0,x 1),(x 2,x 3))).1.2}

def towerForward4DagStep24 : BooleanDataflow 8 24 :=
  .append towerForward4DagStep23
    {arity:=4, inputWires:=fun i => ([25, 28, 27, 26] : List (Fin 31)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf16Inv ((x 0,x 1),(x 2,x 3))).2.1}

def towerForward4DagStep25 : BooleanDataflow 8 25 :=
  .append towerForward4DagStep24
    {arity:=4, inputWires:=fun i => ([25, 28, 27, 26] : List (Fin 32)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf16Inv ((x 0,x 1),(x 2,x 3))).2.2}

def towerForward4DagStep26 : BooleanDataflow 8 26 :=
  .append towerForward4DagStep25
    {arity:=4, inputWires:=fun i => ([29, 30, 14, 8] : List (Fin 33)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerForward4DagStep27 : BooleanDataflow 8 27 :=
  .append towerForward4DagStep26
    {arity:=4, inputWires:=fun i => ([29, 30, 14, 8] : List (Fin 34)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerForward4DagStep28 : BooleanDataflow 8 28 :=
  .append towerForward4DagStep27
    {arity:=4, inputWires:=fun i => ([31, 32, 0, 9] : List (Fin 35)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerForward4DagStep29 : BooleanDataflow 8 29 :=
  .append towerForward4DagStep28
    {arity:=4, inputWires:=fun i => ([31, 32, 0, 9] : List (Fin 36)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerForward4DagStep30 : BooleanDataflow 8 30 :=
  .append towerForward4DagStep29
    {arity:=4, inputWires:=fun i => ([29, 30, 12, 11] : List (Fin 37)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerForward4DagStep31 : BooleanDataflow 8 31 :=
  .append towerForward4DagStep30
    {arity:=4, inputWires:=fun i => ([29, 30, 12, 11] : List (Fin 38)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerForward4DagStep32 : BooleanDataflow 8 32 :=
  .append towerForward4DagStep31
    {arity:=4, inputWires:=fun i => ([31, 32, 10, 15] : List (Fin 39)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerForward4DagStep33 : BooleanDataflow 8 33 :=
  .append towerForward4DagStep32
    {arity:=4, inputWires:=fun i => ([31, 32, 10, 15] : List (Fin 40)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerForward4DagStep34 : BooleanDataflow 8 34 :=
  .append towerForward4DagStep33
    {arity:=2, inputWires:=fun i => ([30, 32] : List (Fin 41)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerForward4DagStep35 : BooleanDataflow 8 35 :=
  .append towerForward4DagStep34
    {arity:=2, inputWires:=fun i => ([29, 31] : List (Fin 42)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) false)))}

def towerForward4DagStep36 : BooleanDataflow 8 36 :=
  .append towerForward4DagStep35
    {arity:=4, inputWires:=fun i => ([42, 41, 16, 21] : List (Fin 43)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerForward4DagStep37 : BooleanDataflow 8 37 :=
  .append towerForward4DagStep36
    {arity:=4, inputWires:=fun i => ([42, 41, 16, 21] : List (Fin 44)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerForward4DagStep38 : BooleanDataflow 8 38 :=
  .append towerForward4DagStep37
    {arity:=4, inputWires:=fun i => ([42, 41, 22, 13] : List (Fin 45)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1}

def towerForward4DagStep39 : BooleanDataflow 8 39 :=
  .append towerForward4DagStep38
    {arity:=4, inputWires:=fun i => ([42, 41, 22, 13] : List (Fin 46)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2}

def towerForward4DagStep40 : BooleanDataflow 8 40 :=
  .append towerForward4DagStep39
    {arity:=4, inputWires:=fun i => ([34, 43, 45, 40] : List (Fin 47)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) false)))))}

def towerForward4DagStep41 : BooleanDataflow 8 41 :=
  .append towerForward4DagStep40
    {arity:=6, inputWires:=fun i => ([35, 37, 43, 44, 45, 46] : List (Fin 48)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor true (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) (Bool.xor (x 4) (Bool.xor (x 5) false)))))))}

def towerForward4DagStep42 : BooleanDataflow 8 42 :=
  .append towerForward4DagStep41
    {arity:=4, inputWires:=fun i => ([33, 35, 38, 43] : List (Fin 49)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor true (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) false)))))}

def towerForward4DagStep43 : BooleanDataflow 8 43 :=
  .append towerForward4DagStep42
    {arity:=3, inputWires:=fun i => ([34, 36, 47] : List (Fin 50)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor true (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) false))))}

def towerForward4DagStep44 : BooleanDataflow 8 44 :=
  .append towerForward4DagStep43
    {arity:=3, inputWires:=fun i => ([36, 45, 47] : List (Fin 51)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) false))))}

def towerForward4DagStep45 : BooleanDataflow 8 45 :=
  .append towerForward4DagStep44
    {arity:=4, inputWires:=fun i => ([34, 35, 49, 46] : List (Fin 52)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) false)))))}

def towerForward4DagStep46 : BooleanDataflow 8 46 :=
  .append towerForward4DagStep45
    {arity:=5, inputWires:=fun i => ([43, 44, 39, 48, 47] : List (Fin 53)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor true (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) (Bool.xor (x 3) (Bool.xor (x 4) false))))))}

def towerForward4DagStep47 : BooleanDataflow 8 47 :=
  .append towerForward4DagStep46
    {arity:=3, inputWires:=fun i => ([33, 35, 51] : List (Fin 54)).get ⟨i.val,i.isLt⟩,
      value:=fun x => (Bool.xor false (Bool.xor (x 0) (Bool.xor (x 1) (Bool.xor (x 2) false))))}

abbrev towerForward4Dag := towerForward4DagStep47

theorem tower_forward4_source_logical_initial (z : Assignment 110) :
    circuitInitialAssignment 8 47 (towerForward4LogicalAssignment z)=
      aesPhysicalInput (aux:=94) z := by
  funext i
  rcases i with ⟨i,hi⟩
  match i with
  | 0 => rfl | 1 => rfl | 2 => rfl | 3 => rfl
  | 4 => rfl | 5 => rfl | 6 => rfl | 7 => rfl
  | k+8 => omega

theorem tower_forward4_source_logical_outputs (z : Assignment 110) :
    towerForward4DagOutputs (towerForward4LogicalAssignment z)=
      aesPhysicalOutput (aux:=94) z := by
  funext i
  rcases i with ⟨i,hi⟩
  match i with
  | 0 => rfl | 1 => rfl | 2 => rfl | 3 => rfl
  | 4 => rfl | 5 => rfl | 6 => rfl | 7 => rfl
  | k+8 => omega

theorem tower_forward4_source_zero_dataflow_graph (z : Assignment 110)
    (hz : towerForward4Qubo.eval z=0) :
    DataflowRelation towerForward4Dag (towerForward4LogicalAssignment z) := by
  have hg := tower_forward4_source_zero_primitive_graph z hz
  have hx (i : Fin 25) :
      z (towerForward4XorObservations i).output=
        Bool.xor (towerForward4XorObservations i).constant
          (xagSupportParity (towerForward4XorObservations i).inputs z) :=
    tower_source_xor_equation towerForward4Blocks (by rfl) (towerForward4XorObservations i)
      (tower_forward4_source_xor_coefficients i) z hg
  have hf7 : (z 103,z 105)=gf4Mul (z 71,z 83) (z 72,z 94) :=
    hg (towerForward4Blocks.get ⟨7,by decide⟩) (List.get_mem _ _)
  have hf8 : (z 80,z 81)=gf4Mul (z 0,z 107) (z 109,z 74) :=
    hg (towerForward4Blocks.get ⟨8,by decide⟩) (List.get_mem _ _)
  have hf13 : (z 76,z 77)=gf4Mul (z 106,z 108) (z 73,z 75) :=
    hg (towerForward4Blocks.get ⟨13,by decide⟩) (List.get_mem _ _)
  have hf18 : ((z 85,z 86),(z 87,z 88))=gf16Inv ((z 78,z 79),(z 82,z 84)) :=
    hg (towerForward4Blocks.get ⟨18,by decide⟩) (List.get_mem _ _)
  have hf19 : (z 89,z 90)=gf4Mul (z 85,z 86) (z 71,z 83) :=
    hg (towerForward4Blocks.get ⟨19,by decide⟩) (List.get_mem _ _)
  have hf20 : (z 91,z 92)=gf4Mul (z 87,z 88) (z 0,z 107) :=
    hg (towerForward4Blocks.get ⟨20,by decide⟩) (List.get_mem _ _)
  have hf21 : (z 93,z 95)=gf4Mul (z 85,z 86) (z 72,z 94) :=
    hg (towerForward4Blocks.get ⟨21,by decide⟩) (List.get_mem _ _)
  have hf22 : (z 102,z 104)=gf4Mul (z 87,z 88) (z 109,z 74) :=
    hg (towerForward4Blocks.get ⟨22,by decide⟩) (List.get_mem _ _)
  have hf25 : (z 98,z 99)=gf4Mul (z 96,z 97) (z 73,z 75) :=
    hg (towerForward4Blocks.get ⟨25,by decide⟩) (List.get_mem _ _)
  have hf26 : (z 100,z 101)=gf4Mul (z 96,z 97) (z 106,z 108) :=
    hg (towerForward4Blocks.get ⟨26,by decide⟩) (List.get_mem _ _)
  have he0 : z 83=(Bool.xor false (Bool.xor (z 0) (Bool.xor (z 5) (Bool.xor (z 6) false)))) := hx 0
  have he1 : z 107=(Bool.xor false (Bool.xor (z 0) (Bool.xor (z 1) (Bool.xor (z 3) (Bool.xor (z 4) (Bool.xor (z 7) false)))))) := hx 2
  have he2 : z 109=(Bool.xor false (Bool.xor (z 4) (Bool.xor (z 83) false))) := hx 1
  have he3 : z 94=(Bool.xor false (Bool.xor (z 1) (Bool.xor (z 83) false))) := hx 3
  have he4 : z 72=(Bool.xor false (Bool.xor (z 7) (Bool.xor (z 83) false))) := hx 4
  have he5 : z 108=(Bool.xor false (Bool.xor (z 83) (Bool.xor (z 107) false))) := hx 9
  have he6 : z 71=(Bool.xor false (Bool.xor (z 2) (Bool.xor (z 3) (Bool.xor (z 5) (Bool.xor (z 94) false))))) := hx 5
  have he7 : z 74=(Bool.xor false (Bool.xor (z 2) (Bool.xor (z 7) (Bool.xor (z 94) false)))) := hx 6
  have he8 : z 73=(Bool.xor false (Bool.xor (z 72) (Bool.xor (z 109) false))) := hx 8
  have he9 : z 103=(gf4Mul (z 71,z 83) (z 72,z 94)).1 := congrArg Prod.fst hf7
  have he10 : z 105=(gf4Mul (z 71,z 83) (z 72,z 94)).2 := congrArg Prod.snd hf7
  have he11 : z 80=(gf4Mul (z 0,z 107) (z 109,z 74)).1 := congrArg Prod.fst hf8
  have he12 : z 81=(gf4Mul (z 0,z 107) (z 109,z 74)).2 := congrArg Prod.snd hf8
  have he13 : z 75=(Bool.xor false (Bool.xor (z 74) (Bool.xor (z 94) false))) := hx 7
  have he14 : z 106=(Bool.xor false (Bool.xor (z 0) (Bool.xor (z 71) false))) := hx 10
  have he15 : z 76=(gf4Mul (z 106,z 108) (z 73,z 75)).1 := congrArg Prod.fst hf13
  have he16 : z 77=(gf4Mul (z 106,z 108) (z 73,z 75)).2 := congrArg Prod.snd hf13
  have he17 : z 78=(Bool.xor false (Bool.xor (z 71) (Bool.xor (z 72) (Bool.xor (z 76) (Bool.xor (z 77) (Bool.xor (z 103) false)))))) := hx 11
  have he18 : z 84=(Bool.xor false (Bool.xor (z 73) (Bool.xor (z 76) (Bool.xor (z 81) (Bool.xor (z 106) false))))) := hx 12
  have he19 : z 82=(Bool.xor false (Bool.xor (z 1) (Bool.xor (z 74) (Bool.xor (z 76) (Bool.xor (z 77) (Bool.xor (z 80) (Bool.xor (z 107) false))))))) := hx 13
  have he20 : z 79=(Bool.xor false (Bool.xor (z 1) (Bool.xor (z 71) (Bool.xor (z 72) (Bool.xor (z 76) (Bool.xor (z 105) false)))))) := hx 14
  have he21 : z 85=(gf16Inv ((z 78,z 79),(z 82,z 84))).1.1 := congrArg (fun p : GF16 => p.1.1) hf18
  have he22 : z 86=(gf16Inv ((z 78,z 79),(z 82,z 84))).1.2 := congrArg (fun p : GF16 => p.1.2) hf18
  have he23 : z 87=(gf16Inv ((z 78,z 79),(z 82,z 84))).2.1 := congrArg (fun p : GF16 => p.2.1) hf18
  have he24 : z 88=(gf16Inv ((z 78,z 79),(z 82,z 84))).2.2 := congrArg (fun p : GF16 => p.2.2) hf18
  have he25 : z 89=(gf4Mul (z 85,z 86) (z 71,z 83)).1 := congrArg Prod.fst hf19
  have he26 : z 90=(gf4Mul (z 85,z 86) (z 71,z 83)).2 := congrArg Prod.snd hf19
  have he27 : z 91=(gf4Mul (z 87,z 88) (z 0,z 107)).1 := congrArg Prod.fst hf20
  have he28 : z 92=(gf4Mul (z 87,z 88) (z 0,z 107)).2 := congrArg Prod.snd hf20
  have he29 : z 93=(gf4Mul (z 85,z 86) (z 72,z 94)).1 := congrArg Prod.fst hf21
  have he30 : z 95=(gf4Mul (z 85,z 86) (z 72,z 94)).2 := congrArg Prod.snd hf21
  have he31 : z 102=(gf4Mul (z 87,z 88) (z 109,z 74)).1 := congrArg Prod.fst hf22
  have he32 : z 104=(gf4Mul (z 87,z 88) (z 109,z 74)).2 := congrArg Prod.snd hf22
  have he33 : z 97=(Bool.xor false (Bool.xor (z 86) (Bool.xor (z 88) false))) := hx 15
  have he34 : z 96=(Bool.xor false (Bool.xor (z 85) (Bool.xor (z 87) false))) := hx 16
  have he35 : z 98=(gf4Mul (z 96,z 97) (z 73,z 75)).1 := congrArg Prod.fst hf25
  have he36 : z 99=(gf4Mul (z 96,z 97) (z 73,z 75)).2 := congrArg Prod.snd hf25
  have he37 : z 100=(gf4Mul (z 96,z 97) (z 106,z 108)).1 := congrArg Prod.fst hf26
  have he38 : z 101=(gf4Mul (z 96,z 97) (z 106,z 108)).2 := congrArg Prod.snd hf26
  have he39 : z 15=(Bool.xor false (Bool.xor (z 90) (Bool.xor (z 98) (Bool.xor (z 100) (Bool.xor (z 104) false))))) := hx 17
  have he40 : z 13=(Bool.xor true (Bool.xor (z 91) (Bool.xor (z 93) (Bool.xor (z 98) (Bool.xor (z 99) (Bool.xor (z 100) (Bool.xor (z 101) false))))))) := hx 19
  have he41 : z 8=(Bool.xor true (Bool.xor (z 89) (Bool.xor (z 91) (Bool.xor (z 95) (Bool.xor (z 98) false))))) := hx 21
  have he42 : z 14=(Bool.xor true (Bool.xor (z 90) (Bool.xor (z 92) (Bool.xor (z 15) false)))) := hx 18
  have he43 : z 12=(Bool.xor false (Bool.xor (z 92) (Bool.xor (z 100) (Bool.xor (z 15) false)))) := hx 20
  have he44 : z 9=(Bool.xor false (Bool.xor (z 90) (Bool.xor (z 91) (Bool.xor (z 8) (Bool.xor (z 101) false))))) := hx 22
  have he45 : z 10=(Bool.xor true (Bool.xor (z 98) (Bool.xor (z 99) (Bool.xor (z 102) (Bool.xor (z 13) (Bool.xor (z 15) false)))))) := hx 24
  have he46 : z 11=(Bool.xor false (Bool.xor (z 89) (Bool.xor (z 91) (Bool.xor (z 12) false)))) := hx 23
  change DataflowRelation towerForward4DagStep47 _
  rw [towerForward4DagStep47,DataflowRelation]
  refine ⟨?_,he46⟩
  change DataflowRelation towerForward4DagStep46 _
  rw [towerForward4DagStep46,DataflowRelation]
  refine ⟨?_,he45⟩
  change DataflowRelation towerForward4DagStep45 _
  rw [towerForward4DagStep45,DataflowRelation]
  refine ⟨?_,he44⟩
  change DataflowRelation towerForward4DagStep44 _
  rw [towerForward4DagStep44,DataflowRelation]
  refine ⟨?_,he43⟩
  change DataflowRelation towerForward4DagStep43 _
  rw [towerForward4DagStep43,DataflowRelation]
  refine ⟨?_,he42⟩
  change DataflowRelation towerForward4DagStep42 _
  rw [towerForward4DagStep42,DataflowRelation]
  refine ⟨?_,he41⟩
  change DataflowRelation towerForward4DagStep41 _
  rw [towerForward4DagStep41,DataflowRelation]
  refine ⟨?_,he40⟩
  change DataflowRelation towerForward4DagStep40 _
  rw [towerForward4DagStep40,DataflowRelation]
  refine ⟨?_,he39⟩
  change DataflowRelation towerForward4DagStep39 _
  rw [towerForward4DagStep39,DataflowRelation]
  refine ⟨?_,he38⟩
  change DataflowRelation towerForward4DagStep38 _
  rw [towerForward4DagStep38,DataflowRelation]
  refine ⟨?_,he37⟩
  change DataflowRelation towerForward4DagStep37 _
  rw [towerForward4DagStep37,DataflowRelation]
  refine ⟨?_,he36⟩
  change DataflowRelation towerForward4DagStep36 _
  rw [towerForward4DagStep36,DataflowRelation]
  refine ⟨?_,he35⟩
  change DataflowRelation towerForward4DagStep35 _
  rw [towerForward4DagStep35,DataflowRelation]
  refine ⟨?_,he34⟩
  change DataflowRelation towerForward4DagStep34 _
  rw [towerForward4DagStep34,DataflowRelation]
  refine ⟨?_,he33⟩
  change DataflowRelation towerForward4DagStep33 _
  rw [towerForward4DagStep33,DataflowRelation]
  refine ⟨?_,he32⟩
  change DataflowRelation towerForward4DagStep32 _
  rw [towerForward4DagStep32,DataflowRelation]
  refine ⟨?_,he31⟩
  change DataflowRelation towerForward4DagStep31 _
  rw [towerForward4DagStep31,DataflowRelation]
  refine ⟨?_,he30⟩
  change DataflowRelation towerForward4DagStep30 _
  rw [towerForward4DagStep30,DataflowRelation]
  refine ⟨?_,he29⟩
  change DataflowRelation towerForward4DagStep29 _
  rw [towerForward4DagStep29,DataflowRelation]
  refine ⟨?_,he28⟩
  change DataflowRelation towerForward4DagStep28 _
  rw [towerForward4DagStep28,DataflowRelation]
  refine ⟨?_,he27⟩
  change DataflowRelation towerForward4DagStep27 _
  rw [towerForward4DagStep27,DataflowRelation]
  refine ⟨?_,he26⟩
  change DataflowRelation towerForward4DagStep26 _
  rw [towerForward4DagStep26,DataflowRelation]
  refine ⟨?_,he25⟩
  change DataflowRelation towerForward4DagStep25 _
  rw [towerForward4DagStep25,DataflowRelation]
  refine ⟨?_,he24⟩
  change DataflowRelation towerForward4DagStep24 _
  rw [towerForward4DagStep24,DataflowRelation]
  refine ⟨?_,he23⟩
  change DataflowRelation towerForward4DagStep23 _
  rw [towerForward4DagStep23,DataflowRelation]
  refine ⟨?_,he22⟩
  change DataflowRelation towerForward4DagStep22 _
  rw [towerForward4DagStep22,DataflowRelation]
  refine ⟨?_,he21⟩
  change DataflowRelation towerForward4DagStep21 _
  rw [towerForward4DagStep21,DataflowRelation]
  refine ⟨?_,he20⟩
  change DataflowRelation towerForward4DagStep20 _
  rw [towerForward4DagStep20,DataflowRelation]
  refine ⟨?_,he19⟩
  change DataflowRelation towerForward4DagStep19 _
  rw [towerForward4DagStep19,DataflowRelation]
  refine ⟨?_,he18⟩
  change DataflowRelation towerForward4DagStep18 _
  rw [towerForward4DagStep18,DataflowRelation]
  refine ⟨?_,he17⟩
  change DataflowRelation towerForward4DagStep17 _
  rw [towerForward4DagStep17,DataflowRelation]
  refine ⟨?_,he16⟩
  change DataflowRelation towerForward4DagStep16 _
  rw [towerForward4DagStep16,DataflowRelation]
  refine ⟨?_,he15⟩
  change DataflowRelation towerForward4DagStep15 _
  rw [towerForward4DagStep15,DataflowRelation]
  refine ⟨?_,he14⟩
  change DataflowRelation towerForward4DagStep14 _
  rw [towerForward4DagStep14,DataflowRelation]
  refine ⟨?_,he13⟩
  change DataflowRelation towerForward4DagStep13 _
  rw [towerForward4DagStep13,DataflowRelation]
  refine ⟨?_,he12⟩
  change DataflowRelation towerForward4DagStep12 _
  rw [towerForward4DagStep12,DataflowRelation]
  refine ⟨?_,he11⟩
  change DataflowRelation towerForward4DagStep11 _
  rw [towerForward4DagStep11,DataflowRelation]
  refine ⟨?_,he10⟩
  change DataflowRelation towerForward4DagStep10 _
  rw [towerForward4DagStep10,DataflowRelation]
  refine ⟨?_,he9⟩
  change DataflowRelation towerForward4DagStep9 _
  rw [towerForward4DagStep9,DataflowRelation]
  refine ⟨?_,he8⟩
  change DataflowRelation towerForward4DagStep8 _
  rw [towerForward4DagStep8,DataflowRelation]
  refine ⟨?_,he7⟩
  change DataflowRelation towerForward4DagStep7 _
  rw [towerForward4DagStep7,DataflowRelation]
  refine ⟨?_,he6⟩
  change DataflowRelation towerForward4DagStep6 _
  rw [towerForward4DagStep6,DataflowRelation]
  refine ⟨?_,he5⟩
  change DataflowRelation towerForward4DagStep5 _
  rw [towerForward4DagStep5,DataflowRelation]
  refine ⟨?_,he4⟩
  change DataflowRelation towerForward4DagStep4 _
  rw [towerForward4DagStep4,DataflowRelation]
  refine ⟨?_,he3⟩
  change DataflowRelation towerForward4DagStep3 _
  rw [towerForward4DagStep3,DataflowRelation]
  refine ⟨?_,he2⟩
  change DataflowRelation towerForward4DagStep2 _
  rw [towerForward4DagStep2,DataflowRelation]
  refine ⟨?_,he1⟩
  change DataflowRelation towerForward4DagStep1 _
  rw [towerForward4DagStep1,DataflowRelation]
  refine ⟨?_,he0⟩
  trivial

theorem tower_forward4_source_zero_output_unique (z w : Assignment 110)
    (hz : towerForward4Qubo.eval z=0) (hw : towerForward4Qubo.eval w=0)
    (hi : aesPhysicalInput (aux:=94) z=aesPhysicalInput (aux:=94) w) :
    aesPhysicalOutput (aux:=94) z=aesPhysicalOutput (aux:=94) w := by
  have he := dataflow_relation_unique towerForward4Dag
    (towerForward4LogicalAssignment z) (towerForward4LogicalAssignment w)
    (tower_forward4_source_zero_dataflow_graph z hz) (tower_forward4_source_zero_dataflow_graph w hw)
    (by rw [tower_forward4_source_logical_initial,tower_forward4_source_logical_initial,hi])
  have ho := congrArg towerForward4DagOutputs he
  simpa only [tower_forward4_source_logical_outputs] using ho
end CryptoQUBO
