module
public import CryptoQUBO.AesCompilerCoreQuotientExtension
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Pack all semantic,wire and witness bits at their actual physical ports. -/
def aesCorePhysicalPack (a y : GF256) (w : AesCoreAtomicWires)
    (s : AesCoreAtomicWitness) : Assignment 79 := fun i =>
  match i.val with
  | 0 => a.1.1.1
  | 1 => a.1.1.2
  | 2 => a.1.2.1
  | 3 => a.1.2.2
  | 4 => a.2.1.1
  | 5 => a.2.1.2
  | 6 => a.2.2.1
  | 7 => a.2.2.2
  | 8 => y.1.1.1
  | 9 => y.1.1.2
  | 10 => y.1.2.1
  | 11 => y.1.2.2
  | 12 => y.2.1.1
  | 13 => y.2.1.2
  | 14 => y.2.2.1
  | 15 => y.2.2.2
  | 20 => w.1.1.1
  | 21 => w.1.1.2
  | 22 => s.1.1.1
  | 23 => s.1.1.2
  | 24 => w.1.2.1.1
  | 25 => w.1.2.1.2
  | 26 => s.1.2.1.1
  | 27 => s.1.2.1.2
  | 28 => w.1.2.2.1
  | 29 => w.1.2.2.2
  | 30 => s.1.2.2.1
  | 31 => s.1.2.2.2
  | 40 => w.2.1.1.1
  | 41 => w.2.1.1.2
  | 42 => w.2.1.2.1
  | 43 => w.2.1.2.2
  | 44 => s.2.1
  | 47 => w.2.2.1.1.1
  | 48 => w.2.2.1.1.2
  | 49 => s.2.2.1.1.1
  | 50 => s.2.2.1.1.2
  | 51 => w.2.2.1.2.1.1
  | 52 => w.2.2.1.2.1.2
  | 53 => s.2.2.1.2.1.1
  | 54 => s.2.2.1.2.1.2
  | 55 => w.2.2.1.2.2.1
  | 56 => w.2.2.1.2.2.2
  | 57 => s.2.2.1.2.2.1
  | 58 => s.2.2.1.2.2.2
  | 59 => w.2.2.2.1.1
  | 60 => w.2.2.2.1.2
  | 61 => s.2.2.2.1.1
  | 62 => s.2.2.2.1.2
  | 63 => w.2.2.2.2.1.1
  | 64 => w.2.2.2.2.1.2
  | 65 => s.2.2.2.2.1.1
  | 66 => s.2.2.2.2.1.2
  | 67 => w.2.2.2.2.2.1
  | 68 => w.2.2.2.2.2.2
  | 69 => s.2.2.2.2.2.1
  | 70 => s.2.2.2.2.2.2
  | _ => false

theorem aes_core_physical_pack (a y : GF256) (w : AesCoreAtomicWires)
    (s : AesCoreAtomicWitness) :
    aesCorePhysicalInput (aesCorePhysicalPack a y w s) = a ∧
    aesCorePhysicalOutput (aesCorePhysicalPack a y w s) = y ∧
    aesCorePhysicalWires (aesCorePhysicalPack a y w s) = w ∧
    aesCorePhysicalWitness (aesCorePhysicalPack a y w s) = s := by
  exact ⟨rfl,rfl,rfl,rfl⟩

theorem aes_core_nonquotient_unpack (z t : Assignment 79)
    (h : ∀ i, i.val ∉ aesCorePlanQuotientPorts → t i = z i) :
    aesCorePhysicalInput t = aesCorePhysicalInput z ∧
    aesCorePhysicalOutput t = aesCorePhysicalOutput z ∧
    aesCorePhysicalWires t = aesCorePhysicalWires z ∧
    aesCorePhysicalWitness t = aesCorePhysicalWitness z := by
  refine ⟨?_,?_,?_,?_⟩
  all_goals dsimp [aesCorePhysicalInput,aesCorePhysicalOutput,aesCorePhysicalWires,aesCorePhysicalWitness]
  all_goals repeat (first | apply Prod.ext | exact h _ (by decide +kernel))

/-- Converse coordinate bridge for the eight actual output supports. -/
theorem aes_core_output_support (z : Assignment 79)
    (h : aesCorePhysicalOutput z = aesCoreAtomicOutput (aesCorePhysicalWires z))
    (i : Fin 8) : xagSupportParity
      (aesCorePlanOutputFactors.get ⟨i.val,by change i.val < 8;exact i.isLt⟩).support z =
      z ⟨i.val+8,by omega⟩ := by
  have swap (a b c : Bool) : Bool.xor a (Bool.xor b c) = Bool.xor c (Bool.xor b a) := by
    cases a <;> cases b <;> cases c <;> rfl
  rcases i with ⟨i,hi⟩
  match i with
  | 0 =>
    have hh := congrArg (fun v : GF256 => v.1.1.1) h
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,gf4Add,gf4Scale] at hh
    change (Bool.xor (z 47) (Bool.xor (z 48) (Bool.xor (z 51) false))) = z 8
    simp only [Bool.xor_false]
    exact (swap _ _ _).trans hh.symm
  | 1 =>
    have hh := congrArg (fun v : GF256 => v.1.1.2) h
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,gf4Add,gf4Scale] at hh
    change (Bool.xor (z 47) (Bool.xor (z 52) false)) = z 9
    simp only [Bool.xor_false]
    exact (Bool.xor_comm _ _).trans hh.symm
  | 2 =>
    have hh := congrArg (fun v : GF256 => v.1.2.1) h
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,gf4Add,gf4Scale] at hh
    change (Bool.xor (z 47) (Bool.xor (z 48) (Bool.xor (z 55) false))) = z 10
    simp only [Bool.xor_false]
    exact (swap _ _ _).trans hh.symm
  | 3 =>
    have hh := congrArg (fun v : GF256 => v.1.2.2) h
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,gf4Add,gf4Scale] at hh
    change (Bool.xor (z 47) (Bool.xor (z 56) false)) = z 11
    simp only [Bool.xor_false]
    exact (Bool.xor_comm _ _).trans hh.symm
  | 4 =>
    have hh := congrArg (fun v : GF256 => v.2.1.1) h
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,gf4Add,gf4Scale] at hh
    change (Bool.xor (z 59) (Bool.xor (z 60) (Bool.xor (z 63) false))) = z 12
    simp only [Bool.xor_false]
    exact (swap _ _ _).trans hh.symm
  | 5 =>
    have hh := congrArg (fun v : GF256 => v.2.1.2) h
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,gf4Add,gf4Scale] at hh
    change (Bool.xor (z 59) (Bool.xor (z 64) false)) = z 13
    simp only [Bool.xor_false]
    exact (Bool.xor_comm _ _).trans hh.symm
  | 6 =>
    have hh := congrArg (fun v : GF256 => v.2.2.1) h
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,gf4Add,gf4Scale] at hh
    change (Bool.xor (z 59) (Bool.xor (z 60) (Bool.xor (z 67) false))) = z 14
    simp only [Bool.xor_false]
    exact (swap _ _ _).trans hh.symm
  | 7 =>
    have hh := congrArg (fun v : GF256 => v.2.2.2) h
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,gf4Add,gf4Scale] at hh
    change (Bool.xor (z 59) (Bool.xor (z 68) false)) = z 15
    simp only [Bool.xor_false]
    exact (Bool.xor_comm _ _).trans hh.symm
  | k+8 => omega

/-- Realize the actual polynomial from a zero joint atom trace,with one common extension. -/
theorem aes_core_polynomial_trace_complete (z : Assignment 79)
    (ha : aesCoreAtomicEnergy (aesCorePhysicalInput z) (aesCorePhysicalWires z)
      (aesCorePhysicalWitness z) = 0)
    (ho : aesCorePhysicalOutput z = aesCoreAtomicOutput (aesCorePhysicalWires z)) :
    ∃ t : Assignment 79,
      (∀ i, i.val ∉ aesCorePlanQuotientPorts → t i = z i) ∧
      aesCorePolynomial.eval t = 0 := by
  obtain ⟨t,hkeep,hf⟩ := aes_core_simultaneous_quotient_extension z
  have hall (f : XagMaterializedFactor 79)
      (hm : f ∈ aesCorePlanCache ++ aesCorePlanOutputFactors) :
      affineEval (xagFactorAffine f) t = bit (xagFactorParity f z) := by
    obtain ⟨r,rfl⟩ := List.mem_iff_get.mp hm
    exact hf ⟨r.val,r.isLt⟩
  have hc : ∀ row ∈ aesCoreRanges, affineEval row t = 0 ∨ affineEval row t = 1 := by
    intro row hr
    obtain ⟨f,hm,rfl⟩ := List.mem_map.mp hr
    rw [hall f (List.mem_append_left _ hm)]
    cases xagFactorParity f z <;> simp [bit]
  have hu := aes_core_nonquotient_unpack z t hkeep
  refine ⟨t,hkeep,(aes_core_polynomial_zero_iff t).mpr ⟨hc,?_,?_⟩⟩
  · rw [aes_core_polynomial_atom_trace t hc,hu.1,hu.2.2.1,hu.2.2.2]
    exact ha
  · intro row hr
    obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hr
    rw [affineDifference_eval]
    rw [hall _ (List.mem_append_right _ (List.get_mem _ _))]
    have hconst : ∀ i : Fin 8, (aesCorePlanOutputFactors.get
        ⟨i.val,by change i.val < 8;exact i.isLt⟩).constant = false := by decide +kernel
    simp only [xagFactorParity,hconst,Bool.xor_false,aes_core_output_support z ho]
    have hk := hkeep ⟨i.val+8,by omega⟩ (by
      have hp : ∀ i : Fin 8, i.val+8 ∉ aesCorePlanQuotientPorts := by decide +kernel
      exact hp i)
    simp only [affineEval,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,
      linearTermEval,Int.one_mul,Int.add_zero,hk,Int.sub_self]

/-- All63 auxiliary bits are existential;the actual8+8 semantic ports encode the independent inverse. -/
theorem aes_core_polynomial_encodes (a y : GF256) :
    (∃ z : Assignment 79, aesCorePhysicalInput z = a ∧ aesCorePhysicalOutput z = y ∧
      aesCorePolynomial.eval z = 0) ↔ y = gf256Inv a := by
  constructor
  · rintro ⟨z,hin,hout,hzero⟩
    have h := (aes_core_polynomial_inverse_sound z hzero).2
    simpa only [hin,hout] using h
  · intro hy
    let w := aesCoreAtomicCanonical a
    let s := aesCoreAtomicWitness a w
    let z := aesCorePhysicalPack a y w s
    have hp := aes_core_physical_pack a y w s
    have ha : aesCoreAtomicEnergy (aesCorePhysicalInput z) (aesCorePhysicalWires z)
        (aesCorePhysicalWitness z) = 0 := by
      rw [hp.1,hp.2.2.1,hp.2.2.2]
      exact aes_core_atomic_witness_complete a
    have ho : aesCorePhysicalOutput z = aesCoreAtomicOutput (aesCorePhysicalWires z) := by
      rw [hp.2.1,hp.2.2.1,aes_core_atomic_canonical_output,hy]
    obtain ⟨t,hkeep,hzero⟩ := aes_core_polynomial_trace_complete z ha ho
    have hu := aes_core_nonquotient_unpack z t hkeep
    exact ⟨t,hu.1.trans hp.1,hu.2.1.trans hp.2.1,hzero⟩

end CryptoQUBO
