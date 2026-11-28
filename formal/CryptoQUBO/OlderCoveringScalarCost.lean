module
public import CryptoQUBO.OlderCoveringCachedScan
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- A scalar instruction tree. Literal constants cost zero. Each input load,
-- negation, addition, subtraction, multiplication and integer division costs
-- one operation. This explicitly specified model is not bit complexity.
inductive CoveringScalarExpr where
  | literal : Int → CoveringScalarExpr
  | input : Nat → CoveringScalarExpr
  | neg : CoveringScalarExpr → CoveringScalarExpr
  | add : CoveringScalarExpr → CoveringScalarExpr → CoveringScalarExpr
  | sub : CoveringScalarExpr → CoveringScalarExpr → CoveringScalarExpr
  | mul : CoveringScalarExpr → CoveringScalarExpr → CoveringScalarExpr
  | div : CoveringScalarExpr → CoveringScalarExpr → CoveringScalarExpr

def coveringScalarEval : CoveringScalarExpr → (Nat → Int) → Int
  | .literal z, _ => z
  | .input i, env => env i
  | .neg x, env => -coveringScalarEval x env
  | .add x y, env => coveringScalarEval x env + coveringScalarEval y env
  | .sub x y, env => coveringScalarEval x env - coveringScalarEval y env
  | .mul x y, env => coveringScalarEval x env * coveringScalarEval y env
  | .div x y, env => coveringScalarEval x env / coveringScalarEval y env

def coveringScalarOps : CoveringScalarExpr → Nat
  | .literal _ => 0
  | .input _ => 1
  | .neg x => coveringScalarOps x + 1
  | .add x y => coveringScalarOps x + coveringScalarOps y + 1
  | .sub x y => coveringScalarOps x + coveringScalarOps y + 1
  | .mul x y => coveringScalarOps x + coveringScalarOps y + 1
  | .div x y => coveringScalarOps x + coveringScalarOps y + 1

-- Evaluate and count the same instruction tree, preserving evaluation order.
def coveringScalarRun : CoveringScalarExpr → (Nat → Int) → Int × Nat
  | .literal z, _ => (z,0)
  | .input i, env => (env i,1)
  | .neg x, env =>
      let a := coveringScalarRun x env
      (-a.1,a.2+1)
  | .add x y, env =>
      let a := coveringScalarRun x env
      let b := coveringScalarRun y env
      (a.1+b.1,a.2+b.2+1)
  | .sub x y, env =>
      let a := coveringScalarRun x env
      let b := coveringScalarRun y env
      (a.1-b.1,a.2+b.2+1)
  | .mul x y, env =>
      let a := coveringScalarRun x env
      let b := coveringScalarRun y env
      (a.1*b.1,a.2+b.2+1)
  | .div x y, env =>
      let a := coveringScalarRun x env
      let b := coveringScalarRun y env
      (a.1/b.1,a.2+b.2+1)

def coveringScalarBProgram : List CoveringScalarExpr :=
  [.sub (.literal 1) (.input 0), .literal 1,
    .div (.mul (.input 0) (.sub (.input 0) (.literal 1))) (.literal 2)]

def coveringScalarCellProgram : CoveringScalarExpr :=
  .neg (.add (.add (.add (.add
    (.mul (.input 0) (.input 3))
    (.div (.mul (.mul (.input 1) (.input 3))
      (.sub (.input 3) (.literal 1))) (.literal 2)))
    (.input 2)) (.mul (.input 3) (.input 4))) (.input 5))

def coveringScalarCellEnv (b : List Int) (p : Nat) (stats : Int × Int) : Nat → Int
  | 0 => b.getD 0 0
  | 1 => b.getD 1 0
  | 2 => b.getD 2 0
  | 3 => (p : Int)
  | 4 => stats.1
  | _ => stats.2

def coveringScalarLinearProgram : CoveringScalarExpr :=
  .neg (.add (.add (.add
    (.mul (.input 0) (.input 3))
    (.div (.mul (.mul (.input 1) (.input 3))
      (.sub (.input 3) (.literal 1))) (.literal 2)))
    (.input 2)) (.mul (.input 3) (.input 4)))

def coveringScalarLinearEnv (b : List Int) (p w : Int) : Nat → Int
  | 0 => b.getD 0 0
  | 1 => b.getD 1 0
  | 2 => b.getD 2 0
  | 3 => p
  | _ => w

def coveringScalarPairProgram : CoveringScalarExpr := .mul (.input 0) (.input 1)

theorem covering_scalar_run_exact (expr : CoveringScalarExpr) (env : Nat → Int) :
    coveringScalarRun expr env =
      (coveringScalarEval expr env,coveringScalarOps expr) := by
  induction expr <;> simp_all [coveringScalarRun, coveringScalarEval,
    coveringScalarOps]

theorem covering_scalar_b_source_and_ops (n : Nat) :
    coveringScalarBProgram.map (fun e => coveringScalarEval e (fun _ => (n : Int))) =
      olderCoveringSourceB n ∧
    (coveringScalarBProgram.map coveringScalarOps).sum = 7 := by
  constructor <;> rfl

theorem covering_scalar_cell_source_and_ops (b : List Int) (p : Nat)
    (stats : Int × Int) :
    coveringScalarRun coveringScalarCellProgram (coveringScalarCellEnv b p stats) =
      (olderCoveringCachedCell b p stats,20) := by
  rfl

theorem covering_scalar_linear_source_and_ops (n : Nat) (ws : List Nat) :
    List.zipWith (fun (w : Nat) (p : Int) =>
      (coveringScalarRun coveringScalarLinearProgram
        (coveringScalarLinearEnv (olderCoveringSourceB n) p (w : Int))).1)
      ws (olderCoveringSourceCounts n ws) = olderCoveringSourceSs n ws ∧
    coveringScalarOps coveringScalarLinearProgram = 18 := by
  constructor <;> rfl

theorem covering_scalar_pair_source_and_ops (ws : List Nat) :
    (olderCoveringSourcePairs ws.length).map (fun ij =>
      (coveringScalarRun coveringScalarPairProgram
        (fun k => if k = 0 then (ws.get ij.1 : Int) else (ws.get ij.2 : Int))).1) =
      olderCoveringSourceSm ws ∧
    coveringScalarOps coveringScalarPairProgram = 3 := by
  constructor <;> rfl

theorem covering_scalar_entire_cached_table (n : Nat) :
    (List.range n).map (fun i => (olderCoveringSourceMaskCache n).map (fun stats =>
      (coveringScalarRun coveringScalarCellProgram
        (coveringScalarCellEnv (olderCoveringSourceB n) (i+1) stats)).1)) =
      olderCoveringSourceSc n := by
  change olderCoveringSourceCachedSc n = olderCoveringSourceSc n
  exact older_covering_cached_entire_table_eq n

theorem covering_scalar_table_exact_ops (n : Nat) :
    ((List.range n).map (fun _ => ((olderCoveringSourceMaskCache n).map
      (fun _ => coveringScalarOps coveringScalarCellProgram)).sum)).sum =
      20*n*2^(olderCoveringSourceWeights n).length := by
  simp [coveringScalarCellProgram, coveringScalarOps, olderCoveringSourceMaskCache,
    List.map_map, Function.comp_def, Nat.mul_comm, Nat.mul_left_comm]

end CryptoQUBO
