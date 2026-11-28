module
public import CryptoQUBO.XagMaterialization
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 1000000
namespace CryptoQUBO

/-- Fresh cursor, cached (support,quotient) blocks, atom records, output blocks.
    Each atom records its inv4 flag, input supports, outputs and witnesses.
    Semantic inputs occupy0..7 and outputs8..15; fresh names start at16. -/
def AesCorePlan : Type :=
  Nat × List (List Nat × List Nat) ×
    List (Bool × List (List Nat) × List Nat × List Nat) ×
    List (List Nat × List Nat)

/-- Transparent structural sorting for the finite mathematical support sets.
    The pinned standard-library mergeSort has no exposed body in this environment. -/
def aesCorePlanInsert (i : Nat) : List Nat → List Nat
  | [] => [i]
  | j :: rest => if i ≤ j then i :: j :: rest else j :: aesCorePlanInsert i rest

def aesCorePlanSort : List Nat → List Nat
  | [] => []
  | i :: rest => aesCorePlanInsert i (aesCorePlanSort rest)

/-- Canonical finite symmetric difference; supports are mathematical sets. -/
def aesCorePlanXor (a b : List Nat) : List Nat :=
  aesCorePlanSort ((a.filter (fun i => !b.contains i)) ++ (b.filter (fun i => !a.contains i)))

def aesCorePlanMaterialize (s : List Nat) (p : AesCorePlan) : AesCorePlan :=
  if s.length ≤ 1 ∨ (p.2.1.any (fun e => e.1 == s)) then p else
  let width := registerWidth (s.length / 2)
  (p.1 + width, p.2.1 ++ [(s, List.range' p.1 width)], p.2.2.1, p.2.2.2)

def aesCorePlanMul2 (a b : List (List Nat)) (p : AesCorePlan) :
    List (List Nat) × AesCorePlan :=
  let inputs := a ++ b
  let p := inputs.foldl (fun p s => aesCorePlanMaterialize s p) p
  let outputs := List.range' p.1 2
  let witnesses := List.range' (p.1 + 2) 2
  (outputs.map (fun i => [i]), (p.1 + 4, p.2.1,
    p.2.2.1 ++ [(false, inputs, outputs, witnesses)], p.2.2.2))

def aesCorePlanMul4 (a b : List (List Nat)) (p : AesCorePlan) :
    List (List Nat) × AesCorePlan :=
  let mixedA := [aesCorePlanXor (a[2]?.getD []) (a[0]?.getD []),
    aesCorePlanXor (a[3]?.getD []) (a[1]?.getD [])]
  let mixedB := [aesCorePlanXor (b[2]?.getD []) (b[0]?.getD []),
    aesCorePlanXor (b[3]?.getD []) (b[1]?.getD [])]
  let (m,p) := aesCorePlanMul2 mixedA mixedB p
  let (l,p) := aesCorePlanMul2 (a.take 2) (b.take 2) p
  let (h,p) := aesCorePlanMul2 (a.drop 2) (b.drop 2) p
  ([aesCorePlanXor (l[0]?.getD []) (aesCorePlanXor (m[1]?.getD []) (m[0]?.getD [])),
    aesCorePlanXor (l[1]?.getD []) (m[0]?.getD []),
    aesCorePlanXor (h[0]?.getD []) (aesCorePlanXor (m[1]?.getD []) (m[0]?.getD [])),
    aesCorePlanXor (h[1]?.getD []) (m[0]?.getD [])], p)

def aesCorePlanInv4 (inputs : List (List Nat)) (p : AesCorePlan) :
    List (List Nat) × AesCorePlan :=
  let p := inputs.foldl (fun p s => aesCorePlanMaterialize s p) p
  let outputs := List.range' p.1 4
  (outputs.map (fun i => [i]), (p.1 + 5, p.2.1,
    p.2.2.1 ++ [(true, inputs, outputs, [p.1 + 4])], p.2.2.2))

def aesCorePlanOutput (s : List Nat) (p : AesCorePlan) : AesCorePlan :=
  let width := registerWidth (s.length / 2)
  (p.1 + width, p.2.1, p.2.2.1, p.2.2.2 ++ [(s, List.range' p.1 width)])

/-- The actual untwisted modinv_gf2_8_eliminated_xor algorithm, not AES85,
    tower94, a source interpreter, or a premise about an arbitrary compiler. -/
def aesCorePlanBuild : AesCorePlan :=
  let inputs := (List.range 8).map (fun i => [i])
  let (product,p) := aesCorePlanMul4 (inputs.drop 4) (inputs.take 4) (16,[],[],[])
  let d := (List.range 4).map (fun i =>
    aesCorePlanXor (inputs[i+4]?.getD []) (inputs[i]?.getD []))
  let squareScaled := [d[0]?.getD [],
    aesCorePlanXor (d[0]?.getD []) (d[1]?.getD []),
    aesCorePlanXor (d[3]?.getD []) (d[1]?.getD []),
    aesCorePlanXor (d[2]?.getD []) (d[0]?.getD [])]
  let inverseInput := (List.range 4).map (fun i =>
    aesCorePlanXor (squareScaled[i]?.getD []) (product[i]?.getD []))
  let (inverse,p) := aesCorePlanInv4 inverseInput p
  let (first,p) := aesCorePlanMul4 inverse (inputs.drop 4) p
  let (second,p) := aesCorePlanMul4 inverse (inputs.take 4) p
  (first ++ second).foldl (fun p s => aesCorePlanOutput s p) p

/-- Complete literal trace, including shared cache hits and every port. -/
def aesCorePlanExpected : AesCorePlan :=
  (79,
   [([4,6],[16]),([5,7],[17]),([0,2],[18]),([1,3],[19]),
    ([0,4,20,21,24],[32,33]),([0,1,4,5,20,25],[34,35]),
    ([1,3,5,7,20,21,28],[36,37]),([0,2,4,6,20,29],[38,39]),
    ([40,42],[45]),([41,43],[46])],
   [(false,[[4,6],[5,7],[0,2],[1,3]],[20,21],[22,23]),
    (false,[[4],[5],[0],[1]],[24,25],[26,27]),
    (false,[[6],[7],[2],[3]],[28,29],[30,31]),
    (true,[[0,4,20,21,24],[0,1,4,5,20,25],[1,3,5,7,20,21,28],
      [0,2,4,6,20,29]],[40,41,42,43],[44]),
    (false,[[40,42],[41,43],[4,6],[5,7]],[47,48],[49,50]),
    (false,[[40],[41],[4],[5]],[51,52],[53,54]),
    (false,[[42],[43],[6],[7]],[55,56],[57,58]),
    (false,[[40,42],[41,43],[0,2],[1,3]],[59,60],[61,62]),
    (false,[[40],[41],[0],[1]],[63,64],[65,66]),
    (false,[[42],[43],[2],[3]],[67,68],[69,70])],
   [([47,48,51],[71]),([47,52],[72]),([47,48,55],[73]),([47,56],[74]),
    ([59,60,63],[75]),([59,64],[76]),([59,60,67],[77]),([59,68],[78])])

theorem aes_core_plan_exact_trace : aesCorePlanBuild = aesCorePlanExpected := by
  rfl

def aesCorePlanWirePorts : List Nat := aesCorePlanExpected.2.2.1.flatMap (fun a => a.2.2.1)
def aesCorePlanGadgetPorts : List Nat := aesCorePlanExpected.2.2.1.flatMap (fun a => a.2.2.2)
def aesCorePlanQuotientPorts : List Nat :=
  (aesCorePlanExpected.2.1 ++ aesCorePlanExpected.2.2.2).flatMap Prod.snd

theorem aes_core_plan_counts :
    aesCorePlanBuild.1 = 79 ∧ aesCorePlanWirePorts.length = 22 ∧
    aesCorePlanGadgetPorts.length = 19 ∧ aesCorePlanQuotientPorts.length = 22 ∧
    aesCorePlanBuild.2.1.length = 10 ∧ aesCorePlanBuild.2.2.1.length = 10 ∧
    (aesCorePlanBuild.2.2.1.filter (fun a => !a.1)).length = 9 ∧
    aesCorePlanBuild.2.2.2.length = 8 ∧ aesCorePlanBuild.1 - 16 = 63 := by
  rw [aes_core_plan_exact_trace]
  unfold aesCorePlanWirePorts aesCorePlanGadgetPorts aesCorePlanQuotientPorts aesCorePlanExpected
  decide +kernel

theorem aes_core_plan_port_partition :
    aesCorePlanSort ((List.range 16) ++ aesCorePlanWirePorts ++ aesCorePlanGadgetPorts ++
      aesCorePlanQuotientPorts) = List.range 79 := by
  unfold aesCorePlanWirePorts aesCorePlanGadgetPorts aesCorePlanQuotientPorts aesCorePlanExpected
  decide +kernel

theorem aes_core_plan_blocks :
    ∀ e ∈ aesCorePlanBuild.2.1 ++ aesCorePlanBuild.2.2.2,
      e.1.Nodup ∧ e.2.length = registerWidth (e.1.length / 2) ∧
      (∀ i ∈ e.1, i < 79 ∧ i ∉ aesCorePlanQuotientPorts) ∧
      (∀ i ∈ e.2, i < 79) := by
  rw [aes_core_plan_exact_trace]
  unfold aesCorePlanQuotientPorts aesCorePlanExpected
  decide +kernel

theorem aes_core_plan_input_coverage :
    ∀ a ∈ aesCorePlanBuild.2.2.1,
      a.2.1.length = 4 ∧
      (∀ s ∈ a.2.1, s.length ≤ 1 ∨ ∃ e ∈ aesCorePlanBuild.2.1, e.1 = s) ∧
      a.2.2.1.length = (if a.1 then 4 else 2) ∧
      a.2.2.2.length = (if a.1 then 1 else 2) := by
  rw [aes_core_plan_exact_trace]
  unfold aesCorePlanExpected
  decide +kernel

/-- Typed reuse of the already-validated materialized-factor arithmetic. -/
def aesCorePlanCache : List (XagMaterializedFactor 79) :=
  [{support := [4,6], constant := false, quotient := fun _ => 16},
   {support := [5,7], constant := false, quotient := fun _ => 17},
   {support := [0,2], constant := false, quotient := fun _ => 18},
   {support := [1,3], constant := false, quotient := fun _ => 19},
   {support := [0,4,20,21,24], constant := false, quotient := fun i => if i.val = 0 then 32 else 33},
   {support := [0,1,4,5,20,25], constant := false, quotient := fun i => if i.val = 0 then 34 else 35},
   {support := [1,3,5,7,20,21,28], constant := false, quotient := fun i => if i.val = 0 then 36 else 37},
   {support := [0,2,4,6,20,29], constant := false, quotient := fun i => if i.val = 0 then 38 else 39},
   {support := [40,42], constant := false, quotient := fun _ => 45},
   {support := [41,43], constant := false, quotient := fun _ => 46}]

def aesCorePlanOutputFactors : List (XagMaterializedFactor 79) :=
  [{support := [47,48,51], constant := false, quotient := fun _ => 71},
   {support := [47,52], constant := false, quotient := fun _ => 72},
   {support := [47,48,55], constant := false, quotient := fun _ => 73},
   {support := [47,56], constant := false, quotient := fun _ => 74},
   {support := [59,60,63], constant := false, quotient := fun _ => 75},
   {support := [59,64], constant := false, quotient := fun _ => 76},
   {support := [59,60,67], constant := false, quotient := fun _ => 77},
   {support := [59,68], constant := false, quotient := fun _ => 78}]

theorem aes_core_plan_typed_cache :
    aesCorePlanCache.map (fun f =>
      (f.support.map Fin.val, (List.ofFn f.quotient).map Fin.val)) = aesCorePlanBuild.2.1 ∧
    aesCorePlanOutputFactors.map (fun f =>
      (f.support.map Fin.val, (List.ofFn f.quotient).map Fin.val)) = aesCorePlanBuild.2.2.2 := by
  rw [aes_core_plan_exact_trace]
  unfold aesCorePlanExpected aesCorePlanCache aesCorePlanOutputFactors
  decide +kernel

end CryptoQUBO
