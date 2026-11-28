module
public import CryptoQUBO.CurrentCnfPacketGuard
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Actual immutable-source SciPy fallback packets. None results are retained.
def cnfSevenSourcePacket (mask : TernaryMask) : Option (Fin 7 → Int) :=
  match mask.val with
  | 0 => some ![0,0,0,0,0,0,1]
  | 1 => some ![1,1,1,0,0,0,0]
  | 2 => some ![1,0,-1,0,0,1,1]
  | 3 => some ![1,1,0,0,0,0,0]
  | 4 => some ![1,-1,0,0,0,1,1]
  | 5 => some ![1,0,1,0,0,0,0]
  | 6 => some ![1,-1,-1,0,0,2,1]
  | 7 => some ![1,0,0,0,0,1,0]
  | 8 => some ![1,0,0,0,0,-1,1]
  | 9 => some ![1,1,1,0,0,-2,0]
  | 10 => some ![1,0,-1,0,0,0,1]
  | 11 => some ![1,1,0,0,0,-1,0]
  | 12 => some ![1,-1,0,0,0,0,1]
  | 13 => some ![1,0,1,0,0,-1,0]
  | 14 => some ![1,-1,-1,0,0,1,1]
  | 15 => some ![1,0,0,0,0,0,0]
  | 16 => some ![-1,1,1,0,0,0,1]
  | 17 => some ![0,1,1,0,0,0,0]
  | 18 => some ![-1,1,-1,0,2,0,1]
  | 19 => some ![0,1,0,0,1,0,0]
  | 20 => some ![-1,-1,1,2,0,0,1]
  | 21 => some ![0,0,1,1,0,0,0]
  | 22 => some ![-1,-1,-1,2,2,2,1]
  | 23 => some ![0,0,0,1,1,1,0]
  | 24 => some ![-1,0,0,1,1,-1,1]
  | 25 => some ![0,1,1,1,0,-2,0]
  | 26 => some ![-1,0,-1,1,2,0,1]
  | 27 => some ![0,1,0,0,1,-1,0]
  | 28 => some ![-1,-1,0,2,1,0,1]
  | 29 => some ![0,0,1,1,0,-1,0]
  | 30 => some ![-1,-1,-1,2,2,1,1]
  | 31 => some ![0,0,0,1,1,0,0]
  | 32 => some ![0,1,0,0,-1,0,1]
  | 33 => some ![1,1,1,0,-2,0,0]
  | 34 => some ![0,1,-1,0,0,0,1]
  | 35 => some ![1,1,0,0,-1,0,0]
  | 36 => some ![0,-1,0,1,-1,1,1]
  | 37 => some ![1,0,1,1,-2,0,0]
  | 38 => some ![0,-1,-1,1,0,2,1]
  | 39 => some ![1,0,0,0,-1,1,0]
  | 40 => some ![0,0,0,2,-1,-1,1]
  | 41 => some ![1,1,1,2,-2,-2,0]
  | 42 => some ![0,0,-1,1,0,0,1]
  | 43 => some ![1,1,0,1,-1,-1,0]
  | 44 => some ![0,-1,0,2,-1,0,1]
  | 45 => some ![1,0,1,2,-2,-1,0]
  | 46 => some ![0,-1,-1,1,0,1,1]
  | 47 => some ![1,0,0,1,-1,0,0]
  | 48 => some ![-1,1,0,0,0,0,1]
  | 49 => some ![0,1,1,0,-1,0,0]
  | 50 => some ![-1,1,-1,0,1,0,1]
  | 51 => some ![0,1,0,0,0,0,0]
  | 52 => some ![-1,-1,0,2,0,1,1]
  | 53 => some ![0,0,1,1,-1,0,0]
  | 54 => some ![-1,-1,-1,2,1,2,1]
  | 55 => some ![0,0,0,1,0,1,0]
  | 56 => some ![-1,0,0,2,0,-1,1]
  | 57 => some ![0,1,1,2,-1,-2,0]
  | 58 => some ![-1,0,-1,1,1,0,1]
  | 59 => some ![0,1,0,1,0,-1,0]
  | 60 => some ![-1,-1,0,2,0,0,1]
  | 61 => some ![0,0,1,2,-1,-1,0]
  | 62 => some ![-1,-1,-1,2,1,1,1]
  | 63 => some ![0,0,0,1,0,0,0]
  | 64 => some ![0,0,0,-1,1,0,1]
  | 65 => some ![1,1,1,-2,0,0,0]
  | 66 => some ![0,0,-1,-1,1,1,1]
  | 67 => some ![1,1,0,-2,1,0,0]
  | 68 => some ![0,-1,1,0,0,0,1]
  | 69 => some ![1,0,1,-1,0,0,0]
  | 70 => some ![0,-1,-1,0,1,2,1]
  | 71 => some ![1,0,0,-1,0,1,0]
  | 72 => some ![0,0,0,-1,2,-1,1]
  | 73 => some ![1,1,1,-2,2,-2,0]
  | 74 => some ![0,0,-1,-1,2,0,1]
  | 75 => some ![1,1,0,-2,2,-1,0]
  | 76 => some ![0,-1,0,0,1,0,1]
  | 77 => some ![1,0,1,-1,1,-1,0]
  | 78 => some ![0,-1,-1,0,1,1,1]
  | 79 => some ![1,0,0,-1,1,0,0]
  | 80 => some ![-1,0,1,0,0,0,1]
  | 81 => some ![0,1,1,-1,0,0,0]
  | 82 => some ![-1,0,-1,0,2,1,1]
  | 83 => some ![0,1,0,-1,1,0,0]
  | 84 => some ![-1,-1,1,1,0,0,1]
  | 85 => some ![0,0,1,0,0,0,0]
  | 86 => some ![-1,-1,-1,1,2,2,1]
  | 87 => some ![0,0,0,0,1,1,0]
  | 88 => some ![-1,0,0,0,2,-1,1]
  | 89 => some ![0,1,1,-1,2,-2,0]
  | 90 => some ![-1,0,-1,0,2,0,1]
  | 91 => some ![0,1,0,-1,2,-1,0]
  | 92 => some ![-1,-1,0,1,1,0,1]
  | 93 => some ![0,0,1,0,1,-1,0]
  | 94 => some ![-1,-1,-1,1,2,1,1]
  | 95 => some ![0,0,0,0,1,0,0]
  | 96 => some ![0,0,0,-1,-1,2,1]
  | 97 => some ![1,1,1,-2,-2,2,0]
  | 98 => some ![0,0,-1,-1,0,2,1]
  | 99 => some ![1,1,0,-2,-1,2,0]
  | 100 => some ![0,-1,0,0,-1,2,1]
  | 101 => some ![1,0,1,-1,-2,2,0]
  | 102 => some ![0,-1,-1,0,0,2,1]
  | 103 => some ![1,0,0,-1,-1,2,0]
  | 104 => some ![-3,-3,-3,2,2,2,4]
  | 106 => some ![-2,-2,-3,1,2,2,3]
  | 108 => some ![-2,-3,-2,2,1,2,3]
  | 110 => some ![-1,-2,-2,1,1,2,2]
  | 112 => some ![-1,0,0,0,0,1,1]
  | 113 => some ![0,1,1,-1,-1,1,0]
  | 114 => some ![-1,0,-1,0,1,1,1]
  | 115 => some ![0,1,0,-1,0,1,0]
  | 116 => some ![-1,-1,0,1,0,1,1]
  | 117 => some ![0,0,1,0,-1,1,0]
  | 118 => some ![-1,-1,-1,1,1,2,1]
  | 119 => some ![0,0,0,0,0,1,0]
  | 120 => some ![-3,-2,-2,2,2,1,3]
  | 122 => some ![-2,-1,-2,1,2,1,2]
  | 124 => some ![-2,-2,-1,2,1,1,2]
  | 126 => some ![-1,-1,-1,1,1,1,1]
  | 128 => some ![0,0,0,-1,0,-1,2]
  | 129 => some ![1,1,1,-1,-1,-1,0]
  | 130 => some ![1,1,-1,-2,0,0,1]
  | 131 => some ![1,2,0,-2,0,-1,0]
  | 132 => some ![1,-1,1,0,-2,0,1]
  | 133 => some ![2,0,1,-1,-2,0,0]
  | 134 => some ![3,-2,-2,-2,-2,3,2]
  | 135 => some ![3,0,0,-2,-2,1,0]
  | 136 => some ![0,0,0,0,0,-1,1]
  | 137 => some ![1,1,1,-1,0,-2,0]
  | 138 => some ![1,0,-1,-1,0,0,1]
  | 139 => some ![1,1,0,-1,0,-1,0]
  | 140 => some ![1,-1,0,0,-1,0,1]
  | 141 => some ![1,0,1,0,-1,-1,0]
  | 142 => some ![2,-1,-1,-1,-1,1,1]
  | 143 => some ![2,0,0,-1,-1,0,0]
  | 144 => some ![-1,1,1,0,0,-2,1]
  | 145 => some ![0,2,1,-1,0,-2,0]
  | 146 => some ![-2,3,-2,-2,3,-2,2]
  | 147 => some ![0,3,0,-2,1,-2,0]
  | 148 => some ![-1,-1,3,2,-2,-2,1]
  | 149 => some ![0,0,3,1,-2,-2,0]
  | 152 => some ![-1,1,0,0,1,-2,1]
  | 153 => some ![0,1,1,0,0,-2,0]
  | 154 => some ![-1,2,-1,-1,2,-2,1]
  | 155 => some ![0,2,0,-1,1,-2,0]
  | 156 => some ![-1,-1,2,2,-1,-2,1]
  | 157 => some ![0,0,2,1,-1,-2,0]
  | 160 => some ![0,0,0,0,-1,0,1]
  | 161 => some ![1,1,1,-1,-2,0,0]
  | 162 => some ![0,1,-1,-1,0,0,1]
  | 163 => some ![1,1,0,-1,-1,0,0]
  | 164 => some ![1,-1,0,0,-2,1,1]
  | 165 => some ![1,0,1,0,-2,0,0]
  | 166 => some ![2,-1,-1,-1,-2,2,1]
  | 167 => some ![2,0,0,-1,-2,1,0]
  | 168 => some ![0,0,0,1,-1,-1,1]
  | 169 => some ![1,1,1,1,-2,-2,0]
  | 170 => some ![0,0,-1,0,0,0,1]
  | 171 => some ![1,1,0,0,-1,-1,0]
  | 172 => some ![0,-1,0,1,-1,0,1]
  | 173 => some ![1,0,1,1,-2,-1,0]
  | 174 => some ![1,-1,-1,0,-1,1,1]
  | 175 => some ![1,0,0,0,-1,0,0]
  | 176 => some ![-1,1,0,0,0,-1,1]
  | 177 => some ![0,1,1,0,-1,-1,0]
  | 178 => some ![-1,2,-1,-1,1,-1,1]
  | 179 => some ![0,2,0,-1,0,-1,0]
  | 180 => some ![-1,-1,2,2,-2,-1,1]
  | 181 => some ![0,0,2,1,-2,-1,0]
  | 184 => some ![-1,0,0,1,0,-1,1]
  | 185 => some ![0,1,1,1,-1,-2,0]
  | 186 => some ![-1,1,-1,0,1,-1,1]
  | 187 => some ![0,1,0,0,0,-1,0]
  | 188 => some ![-1,-1,1,2,-1,-1,1]
  | 189 => some ![0,0,1,1,-1,-1,0]
  | 192 => some ![0,0,0,-1,0,0,1]
  | 193 => some ![1,1,1,-2,-1,0,0]
  | 194 => some ![1,0,-1,-2,0,1,1]
  | 195 => some ![1,1,0,-2,0,0,0]
  | 196 => some ![0,-1,1,0,-1,0,1]
  | 197 => some ![1,0,1,-1,-1,0,0]
  | 198 => some ![2,-1,-1,-2,-1,2,1]
  | 199 => some ![2,0,0,-2,-1,1,0]
  | 200 => some ![0,0,0,-1,1,-1,1]
  | 201 => some ![1,1,1,-2,1,-2,0]
  | 202 => some ![0,0,-1,-1,1,0,1]
  | 203 => some ![1,1,0,-2,1,-1,0]
  | 204 => some ![0,-1,0,0,0,0,1]
  | 205 => some ![1,0,1,-1,0,-1,0]
  | 206 => some ![1,-1,-1,-1,0,1,1]
  | 207 => some ![1,0,0,-1,0,0,0]
  | 208 => some ![-1,0,1,0,0,-1,1]
  | 209 => some ![0,1,1,-1,0,-1,0]
  | 210 => some ![-1,2,-1,-2,2,-1,1]
  | 211 => some ![0,2,0,-2,1,-1,0]
  | 212 => some ![-1,-1,2,1,-1,-1,1]
  | 213 => some ![0,0,2,0,-1,-1,0]
  | 216 => some ![-1,0,0,0,1,-1,1]
  | 217 => some ![0,1,1,-1,1,-2,0]
  | 218 => some ![-1,1,-1,-1,2,-1,1]
  | 219 => some ![0,1,0,-1,1,-1,0]
  | 220 => some ![-1,-1,1,1,0,-1,1]
  | 221 => some ![0,0,1,0,0,-1,0]
  | 224 => some ![0,0,0,-1,-1,1,1]
  | 225 => some ![1,1,1,-2,-2,1,0]
  | 226 => some ![0,0,-1,-1,0,1,1]
  | 227 => some ![1,1,0,-2,-1,1,0]
  | 228 => some ![0,-1,0,0,-1,1,1]
  | 229 => some ![1,0,1,-1,-2,1,0]
  | 230 => some ![1,-1,-1,-1,-1,2,1]
  | 231 => some ![1,0,0,-1,-1,1,0]
  | 232 => some ![-2,-2,-2,1,1,1,3]
  | 234 => some ![-1,-1,-2,0,1,1,2]
  | 236 => some ![-1,-2,-1,1,0,1,2]
  | 238 => some ![0,-1,-1,0,0,1,1]
  | 240 => some ![-1,0,0,0,0,0,1]
  | 241 => some ![0,1,1,-1,-1,0,0]
  | 242 => some ![-1,1,-1,-1,1,0,1]
  | 243 => some ![0,1,0,-1,0,0,0]
  | 244 => some ![-1,-1,1,1,-1,0,1]
  | 245 => some ![0,0,1,0,-1,0,0]
  | 248 => some ![-2,-1,-1,1,1,0,2]
  | 250 => some ![-1,0,-1,0,1,0,1]
  | 252 => some ![-1,-1,0,1,0,0,1]
  | 255 => some ![0,0,0,0,0,0,0]
  | _ => none

def cnfSevenSourceValid (mask : TernaryMask) : Bool :=
  match cnfSevenSourcePacket mask with
  | none => true
  | some coeff => cnfPacketGuard mask coeff

set_option maxRecDepth 10000 in
set_option maxHeartbeats 4000000 in
theorem current_cnf_seven_source_all_checked (mask : TernaryMask) :
    cnfSevenSourceValid mask=true := by
  have h : ∀ mask : TernaryMask,cnfSevenSourceValid mask=true := by decide
  exact h mask

theorem current_cnf_seven_source_packet_feasible (mask : TernaryMask) (coeff : Fin 7 → Int)
    (h : cnfSevenSourcePacket mask=some coeff) : cnfGroupPacketFeasible coeff mask := by
  have hg := current_cnf_seven_source_all_checked mask
  simp only [cnfSevenSourceValid,h] at hg
  exact (current_cnf_packet_guard_exact mask coeff).mp hg

set_option maxRecDepth 10000 in
set_option maxHeartbeats 4000000 in
theorem current_cnf_seven_source_classification (mask : TernaryMask) :
    (cnfSevenSourcePacket mask).isSome=decide (¬ternaryNeedsAuxiliary mask) := by
  have h : ∀ mask : TernaryMask,
      (cnfSevenSourcePacket mask).isSome=decide (¬ternaryNeedsAuxiliary mask) := by decide
  exact h mask

theorem current_cnf_seven_source_none_impossible (mask : TernaryMask)
    (h : cnfSevenSourcePacket mask=none) : ¬ternaryNoAuxiliary mask := by
  have hb := current_cnf_seven_source_classification mask
  rw [h] at hb
  have hn : ternaryNeedsAuxiliary mask := by
    by_contra hn
    simp [hn] at hb
  exact ternary_required_no_auxiliary mask hn

theorem current_cnf_seven_source_sparse {N : Nat} (names : Fin N ↪o String)
    (wires : Fin 3 → Fin N) (coeff : Fin 7 → Int) (rows : List (List (Bool × Fin 3)))
    (h : cnfSevenSourcePacket (cnfGroupMask rows)=some coeff)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    let final := pesNamedEmissionEventRun initial
      (cnfGroupPacketEvents coeff (names (wires 0)) (names (wires 1)) (names (wires 2)))
    0≤pesNamedFiniteEnergy names final x-pesNamedFiniteEnergy names initial x ∧
      (pesNamedFiniteEnergy names final x=pesNamedFiniteEnergy names initial x ↔
        ∀ C∈rows,CnfSourceClause (C.map (fun p => (p.1,names (wires p.2)))) x) := by
  exact current_cnf_group_sparse_clauses names wires coeff rows
    (current_cnf_seven_source_packet_feasible _ _ h) initial x

end CryptoQUBO
