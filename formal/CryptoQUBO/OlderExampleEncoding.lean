module
public import CryptoQUBO.OlderExampleOptimum
@[expose] public section
namespace CryptoQUBO

def olderExampleVariableEnergy (x : Fin 32 → Int) (a b c s : Bool) : Int :=
  olderIntegerDot (fun i : Fin 11 => x ⟨i.val,by have h:=i.isLt;omega⟩)
    (olderExampleFeature a b c s)

set_option maxRecDepth 10000 in
set_option maxHeartbeats 3000000 in
theorem older_example_feasible_cube_contract
    (x : Fin 32 → Int) (hf : olderIntegerProgramFeasible olderExampleProgram x)
    (a b c s : Bool) :
    if Bool.xor (Bool.xor a b) c=true ∧ s=(a||b) then
      olderExampleVariableEnergy x a b c s=0
    else
      (if Bool.xor (Bool.xor a b) c=true then 4 else 1)≤
        olderExampleVariableEnergy x a b c s := by
  obtain ⟨hub,heq,_,_⟩:=(older_integer_program_feasible_components _ _).mp hf
  obtain ⟨ha,hb,hc,hab,hac,hbc,has,hbs,hcs⟩:=
    older_example_primary_coefficient_lower_bounds x hf
  have e0:=heq ⟨0,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((1 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))=0 at e0
  have e1:=heq ⟨1,by decide⟩
  change ((0 : Int)*x 0+((1 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((1 : Int)*x 7+((0 : Int)*x 8+((1 : Int)*x 9+((1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))=0 at e1
  have e2:=heq ⟨2,by decide⟩
  change ((1 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((1 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((1 : Int)*x 9+((1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))=0 at e2
  have e3:=heq ⟨3,by decide⟩
  change ((1 : Int)*x 0+((1 : Int)*x 1+((1 : Int)*x 2+((1 : Int)*x 3+((1 : Int)*x 4+((1 : Int)*x 5+((1 : Int)*x 6+((1 : Int)*x 7+((1 : Int)*x 8+((1 : Int)*x 9+((1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))=0 at e3
  have u0:=hub ⟨0,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u0
  have u1:=hub ⟨1,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((-1 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u1
  have u2:=hub ⟨2,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((-1 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((-1 : Int)*x 8+((-1 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(0 : Int) at u2
  have u3:=hub ⟨3,by decide⟩
  change ((0 : Int)*x 0+((-1 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(0 : Int) at u3
  have u4:=hub ⟨4,by decide⟩
  change ((0 : Int)*x 0+((-1 : Int)*x 1+((-1 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((-1 : Int)*x 5+((0 : Int)*x 6+((-1 : Int)*x 7+((-1 : Int)*x 8+((-1 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u4
  have u5:=hub ⟨5,by decide⟩
  change ((0 : Int)*x 0+((-1 : Int)*x 1+((-1 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((-1 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u5
  have u6:=hub ⟨6,by decide⟩
  change ((-1 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(0 : Int) at u6
  have u7:=hub ⟨7,by decide⟩
  change ((-1 : Int)*x 0+((0 : Int)*x 1+((-1 : Int)*x 2+((0 : Int)*x 3+((-1 : Int)*x 4+((0 : Int)*x 5+((-1 : Int)*x 6+((0 : Int)*x 7+((-1 : Int)*x 8+((-1 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u7
  have u8:=hub ⟨8,by decide⟩
  change ((-1 : Int)*x 0+((0 : Int)*x 1+((-1 : Int)*x 2+((0 : Int)*x 3+((-1 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u8
  have u9:=hub ⟨9,by decide⟩
  change ((-1 : Int)*x 0+((-1 : Int)*x 1+((0 : Int)*x 2+((-1 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((-1 : Int)*x 6+((-1 : Int)*x 7+((0 : Int)*x 8+((-1 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u9
  have u10:=hub ⟨10,by decide⟩
  change ((-1 : Int)*x 0+((-1 : Int)*x 1+((0 : Int)*x 2+((-1 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u10
  have u11:=hub ⟨11,by decide⟩
  change ((-1 : Int)*x 0+((-1 : Int)*x 1+((-1 : Int)*x 2+((-1 : Int)*x 3+((-1 : Int)*x 4+((-1 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(0 : Int) at u11
  cases a <;> cases b <;> cases c <;> cases s
  · change (1 : Int)≤(x 0*(0 : Int)+(x 1*(0 : Int)+(x 2*(0 : Int)+(x 3*(0 : Int)+(x 4*(0 : Int)+(x 5*(0 : Int)+(x 6*(0 : Int)+(x 7*(0 : Int)+(x 8*(0 : Int)+(x 9*(0 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))
    omega
  · change (1 : Int)≤(x 0*(0 : Int)+(x 1*(0 : Int)+(x 2*(0 : Int)+(x 3*(0 : Int)+(x 4*(0 : Int)+(x 5*(0 : Int)+(x 6*(0 : Int)+(x 7*(0 : Int)+(x 8*(0 : Int)+(x 9*(1 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))
    omega
  · change (x 0*(0 : Int)+(x 1*(0 : Int)+(x 2*(1 : Int)+(x 3*(0 : Int)+(x 4*(0 : Int)+(x 5*(0 : Int)+(x 6*(0 : Int)+(x 7*(0 : Int)+(x 8*(0 : Int)+(x 9*(0 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))=0
    omega
  · change (4 : Int)≤(x 0*(0 : Int)+(x 1*(0 : Int)+(x 2*(1 : Int)+(x 3*(0 : Int)+(x 4*(0 : Int)+(x 5*(0 : Int)+(x 6*(0 : Int)+(x 7*(0 : Int)+(x 8*(1 : Int)+(x 9*(1 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))
    omega
  · change (4 : Int)≤(x 0*(0 : Int)+(x 1*(1 : Int)+(x 2*(0 : Int)+(x 3*(0 : Int)+(x 4*(0 : Int)+(x 5*(0 : Int)+(x 6*(0 : Int)+(x 7*(0 : Int)+(x 8*(0 : Int)+(x 9*(0 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))
    omega
  · change (x 0*(0 : Int)+(x 1*(1 : Int)+(x 2*(0 : Int)+(x 3*(0 : Int)+(x 4*(0 : Int)+(x 5*(0 : Int)+(x 6*(0 : Int)+(x 7*(1 : Int)+(x 8*(0 : Int)+(x 9*(1 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))=0
    omega
  · change (1 : Int)≤(x 0*(0 : Int)+(x 1*(1 : Int)+(x 2*(1 : Int)+(x 3*(0 : Int)+(x 4*(0 : Int)+(x 5*(1 : Int)+(x 6*(0 : Int)+(x 7*(0 : Int)+(x 8*(0 : Int)+(x 9*(0 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))
    omega
  · change (1 : Int)≤(x 0*(0 : Int)+(x 1*(1 : Int)+(x 2*(1 : Int)+(x 3*(0 : Int)+(x 4*(0 : Int)+(x 5*(1 : Int)+(x 6*(0 : Int)+(x 7*(1 : Int)+(x 8*(1 : Int)+(x 9*(1 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))
    omega
  · change (4 : Int)≤(x 0*(1 : Int)+(x 1*(0 : Int)+(x 2*(0 : Int)+(x 3*(0 : Int)+(x 4*(0 : Int)+(x 5*(0 : Int)+(x 6*(0 : Int)+(x 7*(0 : Int)+(x 8*(0 : Int)+(x 9*(0 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))
    omega
  · change (x 0*(1 : Int)+(x 1*(0 : Int)+(x 2*(0 : Int)+(x 3*(0 : Int)+(x 4*(0 : Int)+(x 5*(0 : Int)+(x 6*(1 : Int)+(x 7*(0 : Int)+(x 8*(0 : Int)+(x 9*(1 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))=0
    omega
  · change (1 : Int)≤(x 0*(1 : Int)+(x 1*(0 : Int)+(x 2*(1 : Int)+(x 3*(0 : Int)+(x 4*(1 : Int)+(x 5*(0 : Int)+(x 6*(0 : Int)+(x 7*(0 : Int)+(x 8*(0 : Int)+(x 9*(0 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))
    omega
  · change (1 : Int)≤(x 0*(1 : Int)+(x 1*(0 : Int)+(x 2*(1 : Int)+(x 3*(0 : Int)+(x 4*(1 : Int)+(x 5*(0 : Int)+(x 6*(1 : Int)+(x 7*(0 : Int)+(x 8*(1 : Int)+(x 9*(1 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))
    omega
  · change (1 : Int)≤(x 0*(1 : Int)+(x 1*(1 : Int)+(x 2*(0 : Int)+(x 3*(1 : Int)+(x 4*(0 : Int)+(x 5*(0 : Int)+(x 6*(0 : Int)+(x 7*(0 : Int)+(x 8*(0 : Int)+(x 9*(0 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))
    omega
  · change (1 : Int)≤(x 0*(1 : Int)+(x 1*(1 : Int)+(x 2*(0 : Int)+(x 3*(1 : Int)+(x 4*(0 : Int)+(x 5*(0 : Int)+(x 6*(1 : Int)+(x 7*(1 : Int)+(x 8*(0 : Int)+(x 9*(1 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))
    omega
  · change (4 : Int)≤(x 0*(1 : Int)+(x 1*(1 : Int)+(x 2*(1 : Int)+(x 3*(1 : Int)+(x 4*(1 : Int)+(x 5*(1 : Int)+(x 6*(0 : Int)+(x 7*(0 : Int)+(x 8*(0 : Int)+(x 9*(0 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))
    omega
  · change (x 0*(1 : Int)+(x 1*(1 : Int)+(x 2*(1 : Int)+(x 3*(1 : Int)+(x 4*(1 : Int)+(x 5*(1 : Int)+(x 6*(1 : Int)+(x 7*(1 : Int)+(x 8*(1 : Int)+(x 9*(1 : Int)+(x 10*(1 : Int)+(0 : Int))))))))))))=0
    omega


theorem older_example_feasible_energy_nonnegative
    (x : Fin 32 → Int) (hf : olderIntegerProgramFeasible olderExampleProgram x)
    (a b c s : Bool) : 0≤olderExampleVariableEnergy x a b c s := by
  have h:=older_example_feasible_cube_contract x hf a b c s
  by_cases hg : Bool.xor (Bool.xor a b) c=true ∧ s=(a||b)
  · simp only [ite_eq_left hg] at h
    rw [h]
    exact Int.le_refl 0
  · simp only [ite_eq_right hg] at h
    by_cases hp : Bool.xor (Bool.xor a b) c=true
    · simp only [ite_eq_left hp] at h
      omega
    · simp only [ite_eq_right hp] at h
      omega

theorem older_example_feasible_energy_zero_iff
    (x : Fin 32 → Int) (hf : olderIntegerProgramFeasible olderExampleProgram x)
    (a b c s : Bool) :
    olderExampleVariableEnergy x a b c s=0 ↔
      Bool.xor (Bool.xor a b) c=true ∧ s=(a||b) := by
  have h:=older_example_feasible_cube_contract x hf a b c s
  constructor
  · intro hz
    by_cases hg : Bool.xor (Bool.xor a b) c=true ∧ s=(a||b)
    · exact hg
    · simp only [ite_eq_right hg] at h
      by_cases hp : Bool.xor (Bool.xor a b) c=true <;> simp [hp] at h <;> omega
  · intro hg
    simpa only [ite_eq_left hg] using h

theorem older_example_feasible_parity_zero_witness
    (x : Fin 32 → Int) (hf : olderIntegerProgramFeasible olderExampleProgram x)
    (a b c : Bool) :
    (∃ s, olderExampleVariableEnergy x a b c s=0) ↔
      Bool.xor (Bool.xor a b) c=true := by
  simp only [older_example_feasible_energy_zero_iff x hf]
  constructor
  · rintro ⟨s,hp,_⟩
    exact hp
  · intro hp
    exact ⟨a||b,hp,rfl⟩

end CryptoQUBO
