module
public import CryptoQUBO.TowerFields
public import CryptoQUBO.QuadraticCompiler
@[expose] public section
namespace CryptoQUBO

structure GF4MulInput where
  x : GF4
  y : GF4
  z : GF4

structure GF16InvInput where
  x : GF16
  z : GF16

def gf4GadgetAssignment (v : GF4MulInput) (s : GF4) : Assignment 8 := fun i =>
  match i.val with
  | 0 => v.x.1 | 1 => v.x.2 | 2 => v.y.1 | 3 => v.y.2
  | 4 => v.z.1 | 5 => v.z.2 | 6 => s.1 | 7 => s.2 | _ => false

def gf16GadgetAssignment (v : GF16InvInput) (s : Bool) : Assignment 9 := fun i =>
  match i.val with
  | 0 => v.x.1.1 | 1 => v.x.1.2 | 2 => v.x.2.1 | 3 => v.x.2.2
  | 4 => v.z.1.1 | 5 => v.z.1.2 | 6 => v.z.2.1 | 7 => v.z.2.2 | 8 => s | _ => false

def publishedGF4Terms : List (QTerm 8) := [
  .linear 4 0,
  .product (-4) 0 1,
  .product (-3) 0 3,
  .product (-4) 0 4,
  .product 6 0 5,
  .product 8 0 6,
  .product (-15) 0 7,
  .product 1 1 2,
  .product 4 1 3,
  .product 2 1 4,
  .product (-7) 1 5,
  .product (-7) 1 6,
  .product 13 1 7,
  .product (-2) 2 4,
  .product (-10) 2 5,
  .product 11 2 6,
  .product 5 2 7,
  .product 2 3 4,
  .product (-5) 3 5,
  .product (-7) 3 6,
  .product 9 3 7,
  .linear 3 4,
  .product (-4) 4 5,
  .product (-8) 4 6,
  .product 10 4 7,
  .linear 17 5,
  .product (-18) 5 7,
  .linear 11 6,
  .product (-17) 6 7,
  .linear 11 7
]

def currentGF4Terms : List (QTerm 8) := [
  .linear 4 0,
  .product (-4) 0 1,
  .product (-3) 0 3,
  .product (-4) 0 4,
  .product 6 0 5,
  .product 8 0 6,
  .product (-15) 0 7,
  .product 1 1 2,
  .product 4 1 3,
  .product 2 1 4,
  .product (-7) 1 5,
  .product (-7) 1 6,
  .product 13 1 7,
  .product (-2) 2 4,
  .product (-10) 2 5,
  .product 11 2 6,
  .product 5 2 7,
  .product 2 3 4,
  .product (-5) 3 5,
  .product (-7) 3 6,
  .product 9 3 7,
  .linear 3 4,
  .product (-4) 4 5,
  .product (-8) 4 6,
  .product 10 4 7,
  .linear 17 5,
  .product (-18) 5 7,
  .linear 11 6,
  .product (-17) 6 7,
  .linear 11 7
]

def publishedGF16Terms : List (QTerm 9) := [
  .constant 28,
  .linear 32 0,
  .product 21 0 1,
  .product (-49) 0 2,
  .product (-32) 0 3,
  .product 65 0 4,
  .product 10 0 5,
  .product (-59) 0 6,
  .product (-38) 0 7,
  .linear (-13) 1,
  .product (-13) 1 2,
  .product (-19) 1 3,
  .product 26 1 4,
  .product 4 1 5,
  .product (-9) 1 6,
  .product 2 1 7,
  .product 32 1 8,
  .linear 31 2,
  .product 26 2 3,
  .product (-58) 2 4,
  .product (-12) 2 5,
  .product 38 2 6,
  .product 18 2 7,
  .linear 73 3,
  .product (-59) 3 4,
  .product (-8) 3 5,
  .product (-20) 3 7,
  .product (-72) 3 8,
  .product 14 4 5,
  .product (-27) 4 6,
  .product 59 4 8,
  .linear (-3) 5,
  .product (-6) 5 6,
  .product 10 5 8,
  .product 54 6 7,
  .product 59 6 8,
  .linear (-17) 7,
  .product 75 7 8,
  .linear (-28) 8
]

def currentGF16Terms : List (QTerm 9) := [
  .constant 10,
  .linear (-3) 0,
  .product 35 0 1,
  .product (-26) 0 2,
  .product (-22) 0 3,
  .product 38 0 4,
  .product 8 0 5,
  .product (-38) 0 6,
  .product (-3) 0 7,
  .product 38 0 8,
  .linear (-9) 1,
  .product (-12) 1 2,
  .product (-14) 1 3,
  .product 21 1 4,
  .product 3 1 5,
  .product (-27) 1 6,
  .product 2 1 7,
  .product 38 1 8,
  .linear 36 2,
  .product 17 2 3,
  .product (-38) 2 4,
  .product (-17) 2 5,
  .product 16 2 6,
  .product (-16) 2 8,
  .linear 35 3,
  .product (-31) 3 4,
  .product (-7) 3 5,
  .product 9 3 6,
  .product (-6) 3 7,
  .product (-34) 3 8,
  .linear (-7) 4,
  .product 19 4 5,
  .product (-19) 4 6,
  .product 3 4 7,
  .product 38 4 8,
  .linear (-3) 5,
  .product (-5) 5 6,
  .product 1 5 7,
  .product 9 5 8,
  .linear 32 6,
  .product 5 6 7,
  .product 38 6 8,
  .linear (-3) 7,
  .product 38 7 8,
  .linear (-10) 8
]

def publishedGF4Energy (v : GF4MulInput) (s : GF4) : Int :=
  termsEval publishedGF4Terms (gf4GadgetAssignment v s)

def publishedGF4Qubo := termsCompile publishedGF4Terms

theorem publishedGF4Qubo_correct (v : GF4MulInput) (s : GF4) :
    publishedGF4Qubo.eval (gf4GadgetAssignment v s) = publishedGF4Energy v s :=
  termsCompile_correct _ _

def currentGF4Energy (v : GF4MulInput) (s : GF4) : Int :=
  termsEval currentGF4Terms (gf4GadgetAssignment v s)

def currentGF4Qubo := termsCompile currentGF4Terms

theorem currentGF4Qubo_correct (v : GF4MulInput) (s : GF4) :
    currentGF4Qubo.eval (gf4GadgetAssignment v s) = currentGF4Energy v s :=
  termsCompile_correct _ _

def publishedGF16Energy (v : GF16InvInput) (s : Bool) : Int :=
  termsEval publishedGF16Terms (gf16GadgetAssignment v s)

def publishedGF16Qubo := termsCompile publishedGF16Terms

theorem publishedGF16Qubo_correct (v : GF16InvInput) (s : Bool) :
    publishedGF16Qubo.eval (gf16GadgetAssignment v s) = publishedGF16Energy v s :=
  termsCompile_correct _ _

def currentGF16Energy (v : GF16InvInput) (s : Bool) : Int :=
  termsEval currentGF16Terms (gf16GadgetAssignment v s)

def currentGF16Qubo := termsCompile currentGF16Terms

theorem currentGF16Qubo_correct (v : GF16InvInput) (s : Bool) :
    currentGF16Qubo.eval (gf16GadgetAssignment v s) = currentGF16Energy v s :=
  termsCompile_correct _ _

def currentGF4Witness (v : GF4MulInput) : GF4 :=
  (((((((((!v.x.1) && v.x.2) && (!v.y.1)) && v.y.2) && v.z.1) && (!v.z.2)) || (((((v.x.1 && (!v.x.2)) && (!v.y.1)) && v.y.2) && v.z.1) && v.z.2)) || (((((v.x.1 && v.x.2) && (!v.y.1)) && v.y.2) && (!v.z.1)) && v.z.2)),
   ((((((((v.x.1 && (!v.x.2)) && v.y.1) && (!v.y.2)) && (!v.z.1)) && v.z.2) || (((((v.x.1 && (!v.x.2)) && (!v.y.1)) && v.y.2) && v.z.1) && v.z.2)) || (((((v.x.1 && (!v.x.2)) && (!v.y.1)) && (!v.y.2)) && (!v.z.1)) && (!v.z.2))) || (((((v.x.1 && v.x.2) && (!v.y.1)) && v.y.2) && (!v.z.1)) && v.z.2)))

def currentGF16Witness (v : GF16InvInput) : Bool :=
  (((((!v.x.1.1) && (!v.x.1.2)) && (!v.z.2.1)) && (!v.z.2.2)) && ((((((!v.x.2.1) && (!v.x.2.2)) && (!v.z.1.1)) && (!v.z.1.2)) || (((v.x.2.1 && v.x.2.2) && v.z.1.1) && (!v.z.1.2))) || ((((!v.x.2.1) && v.x.2.2) && (!v.z.1.1)) && v.z.1.2)))

def publishedGF4Witness (v : GF4MulInput) : GF4 :=
  (((((((v.y.1 && (!v.y.2)) && (v.x.1 || v.x.2)) && (((!v.x.2) || (!v.z.1)) || (!v.z.2))) && (v.x.1 || v.z.1)) && ((!v.x.1) || v.z.2)) && (v.x.2 || v.z.1)),
   ((((((((v.z.2 && ((!v.x.2) || (!v.z.1))) && ((!v.y.2) || (!v.z.1))) && (((!v.x.1) || v.y.1) || v.y.2)) && ((v.x.2 || (!v.y.1)) || v.z.1)) && (v.x.1 || (!v.z.1))) && (v.x.1 || (!v.x.2))) && ((!v.x.2) || (!v.y.2))) && (v.x.1 || (!v.y.2))))

def publishedGF16Witness (v : GF16InvInput) : Bool :=
  (((((((((!v.x.1.1) && (!v.x.1.2)) && (!v.z.2.1)) && (!v.z.2.2)) && ((!v.x.2.1) || (!v.z.1.2))) && ((!v.x.2.1) || v.z.1.1)) && (v.z.1.1 || (!v.z.1.2))) && ((v.x.2.1 || v.x.2.2) || (!v.z.1.1))) && ((!v.x.2.2) || v.z.1.2))

theorem gf4_coefficients_identical : publishedGF4Terms = currentGF4Terms := by rfl

set_option maxHeartbeats 10000000 in
theorem publishedGF4_nonnegative (v : GF4MulInput) (s : GF4) :
    0 ≤ publishedGF4Energy v s := by
  have h : ∀ x0 x1 y0 y1 z0 z1 s0 s1 : Bool,
    0 ≤ publishedGF4Energy (⟨(x0,x1),(y0,y1),(z0,z1)⟩) (s0,s1) := by decide
  rcases v with ⟨⟨x0,x1⟩,⟨y0,y1⟩,⟨z0,z1⟩⟩
  rcases s with ⟨s0,s1⟩
  exact h x0 x1 y0 y1 z0 z1 s0 s1

set_option maxHeartbeats 10000000 in
theorem publishedGF4_zero_sound (v : GF4MulInput) (s : GF4) :
    publishedGF4Energy v s = 0 → v.z = gf4Mul v.x v.y := by
  have h : ∀ x0 x1 y0 y1 z0 z1 s0 s1 : Bool,
    publishedGF4Energy (⟨(x0,x1),(y0,y1),(z0,z1)⟩) (s0,s1) = 0 → (z0,z1) = gf4Mul (x0,x1) (y0,y1) := by decide
  rcases v with ⟨⟨x0,x1⟩,⟨y0,y1⟩,⟨z0,z1⟩⟩
  rcases s with ⟨s0,s1⟩
  exact h x0 x1 y0 y1 z0 z1 s0 s1

set_option maxHeartbeats 10000000 in
theorem publishedGF4_witness_complete (v : GF4MulInput) (hv : v.z = gf4Mul v.x v.y) :
    publishedGF4Energy v (currentGF4Witness v) = 0 := by
  have h : ∀ x0 x1 y0 y1 z0 z1 : Bool,
    (z0,z1) = gf4Mul (x0,x1) (y0,y1) → publishedGF4Energy (⟨(x0,x1),(y0,y1),(z0,z1)⟩) (currentGF4Witness (⟨(x0,x1),(y0,y1),(z0,z1)⟩)) = 0 := by decide
  rcases v with ⟨⟨x0,x1⟩,⟨y0,y1⟩,⟨z0,z1⟩⟩
  exact h x0 x1 y0 y1 z0 z1 hv

theorem publishedGF4_encodes :
    Encodes publishedGF4Energy (fun v => v.z = gf4Mul v.x v.y) := by
  refine ⟨publishedGF4_nonnegative, ?_⟩
  intro v
  constructor
  · rintro ⟨s, hs⟩
    exact publishedGF4_zero_sound v s hs
  · intro hv
    exact ⟨currentGF4Witness v, publishedGF4_witness_complete v hv⟩

set_option maxHeartbeats 10000000 in
theorem currentGF4_nonnegative (v : GF4MulInput) (s : GF4) :
    0 ≤ currentGF4Energy v s := by
  have h : ∀ x0 x1 y0 y1 z0 z1 s0 s1 : Bool,
    0 ≤ currentGF4Energy (⟨(x0,x1),(y0,y1),(z0,z1)⟩) (s0,s1) := by decide
  rcases v with ⟨⟨x0,x1⟩,⟨y0,y1⟩,⟨z0,z1⟩⟩
  rcases s with ⟨s0,s1⟩
  exact h x0 x1 y0 y1 z0 z1 s0 s1

set_option maxHeartbeats 10000000 in
theorem currentGF4_zero_sound (v : GF4MulInput) (s : GF4) :
    currentGF4Energy v s = 0 → v.z = gf4Mul v.x v.y := by
  have h : ∀ x0 x1 y0 y1 z0 z1 s0 s1 : Bool,
    currentGF4Energy (⟨(x0,x1),(y0,y1),(z0,z1)⟩) (s0,s1) = 0 → (z0,z1) = gf4Mul (x0,x1) (y0,y1) := by decide
  rcases v with ⟨⟨x0,x1⟩,⟨y0,y1⟩,⟨z0,z1⟩⟩
  rcases s with ⟨s0,s1⟩
  exact h x0 x1 y0 y1 z0 z1 s0 s1

set_option maxHeartbeats 10000000 in
theorem currentGF4_witness_complete (v : GF4MulInput) (hv : v.z = gf4Mul v.x v.y) :
    currentGF4Energy v (currentGF4Witness v) = 0 := by
  have h : ∀ x0 x1 y0 y1 z0 z1 : Bool,
    (z0,z1) = gf4Mul (x0,x1) (y0,y1) → currentGF4Energy (⟨(x0,x1),(y0,y1),(z0,z1)⟩) (currentGF4Witness (⟨(x0,x1),(y0,y1),(z0,z1)⟩)) = 0 := by decide
  rcases v with ⟨⟨x0,x1⟩,⟨y0,y1⟩,⟨z0,z1⟩⟩
  exact h x0 x1 y0 y1 z0 z1 hv

theorem currentGF4_encodes :
    Encodes currentGF4Energy (fun v => v.z = gf4Mul v.x v.y) := by
  refine ⟨currentGF4_nonnegative, ?_⟩
  intro v
  constructor
  · rintro ⟨s, hs⟩
    exact currentGF4_zero_sound v s hs
  · intro hv
    exact ⟨currentGF4Witness v, currentGF4_witness_complete v hv⟩

set_option maxHeartbeats 10000000 in
theorem publishedGF16_nonnegative (v : GF16InvInput) (s : Bool) :
    0 ≤ publishedGF16Energy v s := by
  have h : ∀ x0 x1 x2 x3 z0 z1 z2 z3 s : Bool,
    0 ≤ publishedGF16Energy (⟨((x0,x1),(x2,x3)),((z0,z1),(z2,z3))⟩) s := by decide
  rcases v with ⟨⟨⟨x0,x1⟩,⟨x2,x3⟩⟩,⟨⟨z0,z1⟩,⟨z2,z3⟩⟩⟩
  exact h x0 x1 x2 x3 z0 z1 z2 z3 s

set_option maxHeartbeats 10000000 in
theorem publishedGF16_zero_sound (v : GF16InvInput) (s : Bool) :
    publishedGF16Energy v s = 0 → v.z = gf16Inv v.x := by
  have h : ∀ x0 x1 x2 x3 z0 z1 z2 z3 s : Bool,
    publishedGF16Energy (⟨((x0,x1),(x2,x3)),((z0,z1),(z2,z3))⟩) s = 0 → ((z0,z1),(z2,z3)) = gf16Inv ((x0,x1),(x2,x3)) := by decide
  rcases v with ⟨⟨⟨x0,x1⟩,⟨x2,x3⟩⟩,⟨⟨z0,z1⟩,⟨z2,z3⟩⟩⟩
  exact h x0 x1 x2 x3 z0 z1 z2 z3 s

set_option maxHeartbeats 10000000 in
theorem publishedGF16_witness_complete (v : GF16InvInput) (hv : v.z = gf16Inv v.x) :
    publishedGF16Energy v (currentGF16Witness v) = 0 := by
  have h : ∀ x0 x1 x2 x3 z0 z1 z2 z3 : Bool,
    ((z0,z1),(z2,z3)) = gf16Inv ((x0,x1),(x2,x3)) → publishedGF16Energy (⟨((x0,x1),(x2,x3)),((z0,z1),(z2,z3))⟩) (currentGF16Witness (⟨((x0,x1),(x2,x3)),((z0,z1),(z2,z3))⟩)) = 0 := by decide
  rcases v with ⟨⟨⟨x0,x1⟩,⟨x2,x3⟩⟩,⟨⟨z0,z1⟩,⟨z2,z3⟩⟩⟩
  exact h x0 x1 x2 x3 z0 z1 z2 z3 hv

theorem publishedGF16_encodes :
    Encodes publishedGF16Energy (fun v => v.z = gf16Inv v.x) := by
  refine ⟨publishedGF16_nonnegative, ?_⟩
  intro v
  constructor
  · rintro ⟨s, hs⟩
    exact publishedGF16_zero_sound v s hs
  · intro hv
    exact ⟨currentGF16Witness v, publishedGF16_witness_complete v hv⟩

set_option maxHeartbeats 10000000 in
theorem currentGF16_nonnegative (v : GF16InvInput) (s : Bool) :
    0 ≤ currentGF16Energy v s := by
  have h : ∀ x0 x1 x2 x3 z0 z1 z2 z3 s : Bool,
    0 ≤ currentGF16Energy (⟨((x0,x1),(x2,x3)),((z0,z1),(z2,z3))⟩) s := by decide
  rcases v with ⟨⟨⟨x0,x1⟩,⟨x2,x3⟩⟩,⟨⟨z0,z1⟩,⟨z2,z3⟩⟩⟩
  exact h x0 x1 x2 x3 z0 z1 z2 z3 s

set_option maxHeartbeats 10000000 in
theorem currentGF16_zero_sound (v : GF16InvInput) (s : Bool) :
    currentGF16Energy v s = 0 → v.z = gf16Inv v.x := by
  have h : ∀ x0 x1 x2 x3 z0 z1 z2 z3 s : Bool,
    currentGF16Energy (⟨((x0,x1),(x2,x3)),((z0,z1),(z2,z3))⟩) s = 0 → ((z0,z1),(z2,z3)) = gf16Inv ((x0,x1),(x2,x3)) := by decide
  rcases v with ⟨⟨⟨x0,x1⟩,⟨x2,x3⟩⟩,⟨⟨z0,z1⟩,⟨z2,z3⟩⟩⟩
  exact h x0 x1 x2 x3 z0 z1 z2 z3 s

set_option maxHeartbeats 10000000 in
theorem currentGF16_witness_complete (v : GF16InvInput) (hv : v.z = gf16Inv v.x) :
    currentGF16Energy v (currentGF16Witness v) = 0 := by
  have h : ∀ x0 x1 x2 x3 z0 z1 z2 z3 : Bool,
    ((z0,z1),(z2,z3)) = gf16Inv ((x0,x1),(x2,x3)) → currentGF16Energy (⟨((x0,x1),(x2,x3)),((z0,z1),(z2,z3))⟩) (currentGF16Witness (⟨((x0,x1),(x2,x3)),((z0,z1),(z2,z3))⟩)) = 0 := by decide
  rcases v with ⟨⟨⟨x0,x1⟩,⟨x2,x3⟩⟩,⟨⟨z0,z1⟩,⟨z2,z3⟩⟩⟩
  exact h x0 x1 x2 x3 z0 z1 z2 z3 hv

theorem currentGF16_encodes :
    Encodes currentGF16Energy (fun v => v.z = gf16Inv v.x) := by
  refine ⟨currentGF16_nonnegative, ?_⟩
  intro v
  constructor
  · rintro ⟨s, hs⟩
    exact currentGF16_zero_sound v s hs
  · intro hv
    exact ⟨currentGF16Witness v, currentGF16_witness_complete v hv⟩

theorem published_gf4_witness0_counterexample :
    let v : GF4MulInput := ⟨(false,true),(false,true),(true,false)⟩
    v.z = gf4Mul v.x v.y ∧ publishedGF4Energy v (publishedGF4Witness v) = 11 := by decide

theorem published_gf4_witness1_counterexample :
    let v : GF4MulInput := ⟨(true,false),(true,false),(false,true)⟩
    v.z = gf4Mul v.x v.y ∧ publishedGF4Energy v (publishedGF4Witness v) = 17 := by decide

def gf4SourceMul (x y : GF4) : GF4 :=
  ((Bool.xor (Bool.xor (x.2 && y.2) (x.2 && y.1)) (x.1 && y.2)),(Bool.xor (Bool.xor (x.2 && y.1) (x.1 && y.2)) (x.1 && y.1)))

def gf16SourceInv (x : GF16) : GF16 :=
  (((Bool.xor (Bool.xor (Bool.xor (Bool.xor x.2.1 (x.1.1 && x.2.1)) (x.1.1 && x.2.2)) (x.1.2 && x.2.2)) ((x.1.2 && x.2.1) && x.2.2)),(Bool.xor (Bool.xor (Bool.xor (Bool.xor x.2.1 x.2.2) (x.1.1 && x.2.2)) (x.1.2 && x.2.2)) ((x.1.1 && x.2.1) && x.2.2))),((Bool.xor (Bool.xor (Bool.xor (Bool.xor x.1.1 (x.1.1 && x.2.1)) (x.1.2 && x.2.1)) (x.1.2 && x.2.2)) ((x.1.1 && x.1.2) && x.2.2)),(Bool.xor (Bool.xor (Bool.xor (Bool.xor x.1.1 x.1.2) (x.1.2 && x.2.1)) ((x.1.1 && x.1.2) && x.2.1)) (x.1.2 && x.2.2))))

set_option maxHeartbeats 10000000 in
theorem gf4_source_mul_correct (x y : GF4) :
    gf4SourceMul x y = gf4Mul x y := by
  have h : ∀ x0 x1 y0 y1 : Bool,
    gf4SourceMul (x0,x1) (y0,y1) = gf4Mul (x0,x1) (y0,y1) := by decide
  rcases x with ⟨x0,x1⟩
  rcases y with ⟨y0,y1⟩
  exact h x0 x1 y0 y1

set_option maxHeartbeats 10000000 in
theorem gf16_source_inv_correct (x : GF16) :
    gf16SourceInv x = gf16Inv x := by
  have h : ∀ x0 x1 x2 x3 : Bool,
    gf16SourceInv ((x0,x1),(x2,x3)) = gf16Inv ((x0,x1),(x2,x3)) := by decide
  rcases x with ⟨⟨x0,x1⟩,⟨x2,x3⟩⟩
  exact h x0 x1 x2 x3

theorem publishedGF4_qubo_encodes :
    Encodes (fun (v : GF4MulInput) (s : GF4) => publishedGF4Qubo.eval (gf4GadgetAssignment v s))
      (fun v => v.z = gf4Mul v.x v.y) := by
  rcases publishedGF4_encodes with ⟨hn,hz⟩
  refine ⟨?_, ?_⟩
  · intro v s
    change 0 ≤ publishedGF4Qubo.eval (gf4GadgetAssignment v s)
    rw [publishedGF4Qubo_correct]
    exact hn v s
  · intro v
    simpa only [publishedGF4Qubo_correct] using hz v

theorem currentGF4_qubo_encodes :
    Encodes (fun (v : GF4MulInput) (s : GF4) => currentGF4Qubo.eval (gf4GadgetAssignment v s))
      (fun v => v.z = gf4Mul v.x v.y) := by
  rcases currentGF4_encodes with ⟨hn,hz⟩
  refine ⟨?_, ?_⟩
  · intro v s
    change 0 ≤ currentGF4Qubo.eval (gf4GadgetAssignment v s)
    rw [currentGF4Qubo_correct]
    exact hn v s
  · intro v
    simpa only [currentGF4Qubo_correct] using hz v

theorem gf4_variants_equivalent (v : GF4MulInput) :
    (∃ s, publishedGF4Energy v s = 0) ↔ (∃ s, currentGF4Energy v s = 0) :=
  (publishedGF4_encodes.zero_iff v).trans (currentGF4_encodes.zero_iff v).symm

theorem publishedGF16_qubo_encodes :
    Encodes (fun (v : GF16InvInput) (s : Bool) => publishedGF16Qubo.eval (gf16GadgetAssignment v s))
      (fun v => v.z = gf16Inv v.x) := by
  rcases publishedGF16_encodes with ⟨hn,hz⟩
  refine ⟨?_, ?_⟩
  · intro v s
    change 0 ≤ publishedGF16Qubo.eval (gf16GadgetAssignment v s)
    rw [publishedGF16Qubo_correct]
    exact hn v s
  · intro v
    simpa only [publishedGF16Qubo_correct] using hz v

theorem currentGF16_qubo_encodes :
    Encodes (fun (v : GF16InvInput) (s : Bool) => currentGF16Qubo.eval (gf16GadgetAssignment v s))
      (fun v => v.z = gf16Inv v.x) := by
  rcases currentGF16_encodes with ⟨hn,hz⟩
  refine ⟨?_, ?_⟩
  · intro v s
    change 0 ≤ currentGF16Qubo.eval (gf16GadgetAssignment v s)
    rw [currentGF16Qubo_correct]
    exact hn v s
  · intro v
    simpa only [currentGF16Qubo_correct] using hz v

theorem gf16_variants_equivalent (v : GF16InvInput) :
    (∃ s, publishedGF16Energy v s = 0) ↔ (∃ s, currentGF16Energy v s = 0) :=
  (publishedGF16_encodes.zero_iff v).trans (currentGF16_encodes.zero_iff v).symm

theorem published_gf16_witness_counterexample :
    let v : GF16InvInput := ⟨((false,false),(false,true)),((false,true),(false,false))⟩
    v.z = gf16Inv v.x ∧
      publishedGF16Energy v (publishedGF16Witness v) = 90 ∧
      currentGF16Energy v (publishedGF16Witness v) = 35 := by decide

theorem published_gf4_witness0_unrepairable :
    let v : GF4MulInput := ⟨(false,true),(false,true),(true,false)⟩
    v.z = gf4Mul v.x v.y ∧ ∀ s1 : Bool,
      publishedGF4Energy v ((publishedGF4Witness v).1,s1) ≠ 0 := by decide

theorem published_gf4_witness1_unrepairable :
    let v : GF4MulInput := ⟨(true,false),(true,false),(false,true)⟩
    v.z = gf4Mul v.x v.y ∧ ∀ s0 : Bool,
      publishedGF4Energy v (s0,(publishedGF4Witness v).2) ≠ 0 := by decide

end CryptoQUBO
