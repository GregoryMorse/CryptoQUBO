module
public import CryptoQUBO.ConstantInputXag
public import CryptoQUBO.XagTrace
public import CryptoQUBO.AesMsb
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 20000
namespace CryptoQUBO
def aes29SupportCircuit : XagSupportCircuit 9 29 :=
  let c0 : XagSupportCircuit 9 0 := .empty
  let c1 : XagSupportCircuit 9 1 := c0.append {leftSupport:=[⟨1,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨7,by decide⟩]}
  let c2 : XagSupportCircuit 9 2 := c1.append {leftSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c3 : XagSupportCircuit 9 3 := c2.append {leftSupport:=[⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨6,by decide⟩]}
  let c4 : XagSupportCircuit 9 4 := c3.append {leftSupport:=[⟨0,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c5 : XagSupportCircuit 9 5 := c4.append {leftSupport:=[⟨0,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩]}
  let c6 : XagSupportCircuit 9 6 := c5.append {leftSupport:=[⟨7,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨7,by decide⟩]}
  let c7 : XagSupportCircuit 9 7 := c6.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩],rightSupport:=[⟨5,by decide⟩,⟨6,by decide⟩]}
  let c8 : XagSupportCircuit 9 8 := c7.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩,⟨7,by decide⟩]}
  let c9 : XagSupportCircuit 9 9 := c8.append {leftSupport:=[⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c10 : XagSupportCircuit 9 10 := c9.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩]}
  let c11 : XagSupportCircuit 9 11 := c10.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨18,by decide⟩]}
  let c12 : XagSupportCircuit 9 12 := c11.append {leftSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨18,by decide⟩],rightSupport:=[⟨6,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩]}
  let c13 : XagSupportCircuit 9 13 := c12.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩],rightSupport:=[⟨18,by decide⟩,⟨20,by decide⟩]}
  let c14 : XagSupportCircuit 9 14 := c13.append {leftSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨18,by decide⟩,⟨21,by decide⟩]}
  let c15 : XagSupportCircuit 9 15 := c14.append {leftSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨3,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩]}
  let c16 : XagSupportCircuit 9 16 := c15.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩]}
  let c17 : XagSupportCircuit 9 17 := c16.append {leftSupport:=[⟨0,by decide⟩,⟨3,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨19,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩]}
  let c18 : XagSupportCircuit 9 18 := c17.append {leftSupport:=[⟨0,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩]}
  let c19 : XagSupportCircuit 9 19 := c18.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨6,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨19,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩]}
  let c20 : XagSupportCircuit 9 20 := c19.append {leftSupport:=[⟨1,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨21,by decide⟩],rightSupport:=[⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩]}
  let c21 : XagSupportCircuit 9 21 := c20.append {leftSupport:=[⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨21,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩]}
  let c22 : XagSupportCircuit 9 22 := c21.append {leftSupport:=[⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨7,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨20,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩]}
  let c23 : XagSupportCircuit 9 23 := c22.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨7,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨21,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨7,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩]}
  let c24 : XagSupportCircuit 9 24 := c23.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨20,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨5,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩]}
  let c25 : XagSupportCircuit 9 25 := c24.append {leftSupport:=[⟨2,by decide⟩,⟨5,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨21,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩]}
  let c26 : XagSupportCircuit 9 26 := c25.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨21,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩]}
  let c27 : XagSupportCircuit 9 27 := c26.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩]}
  let c28 : XagSupportCircuit 9 28 := c27.append {leftSupport:=[⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨21,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩]}
  let c29 : XagSupportCircuit 9 29 := c28.append {leftSupport:=[⟨1,by decide⟩,⟨3,by decide⟩,⟨7,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩]}
  c29

def aes29OutputSupports : Fin 8 → List (Fin 38) :=
  Fin.cases [⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨10,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩,⟨23,by decide⟩,⟨24,by decide⟩,⟨28,by decide⟩,⟨31,by decide⟩,⟨34,by decide⟩,⟨37,by decide⟩] (Fin.cases [⟨8,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩,⟨23,by decide⟩,⟨24,by decide⟩,⟨25,by decide⟩,⟨27,by decide⟩,⟨28,by decide⟩,⟨29,by decide⟩,⟨30,by decide⟩,⟨32,by decide⟩,⟨34,by decide⟩,⟨37,by decide⟩] (Fin.cases [⟨8,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩,⟨24,by decide⟩,⟨26,by decide⟩,⟨29,by decide⟩,⟨30,by decide⟩,⟨33,by decide⟩,⟨34,by decide⟩,⟨35,by decide⟩,⟨37,by decide⟩] (Fin.cases [⟨2,by decide⟩,⟨3,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨14,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩,⟨23,by decide⟩,⟨24,by decide⟩,⟨25,by decide⟩,⟨27,by decide⟩,⟨28,by decide⟩,⟨30,by decide⟩,⟨31,by decide⟩,⟨32,by decide⟩,⟨35,by decide⟩,⟨36,by decide⟩] (Fin.cases [⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨7,by decide⟩,⟨10,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩,⟨23,by decide⟩,⟨25,by decide⟩,⟨26,by decide⟩,⟨27,by decide⟩,⟨28,by decide⟩,⟨31,by decide⟩,⟨35,by decide⟩,⟨36,by decide⟩] (Fin.cases [⟨0,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩,⟨7,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩,⟨24,by decide⟩,⟨25,by decide⟩,⟨34,by decide⟩,⟨35,by decide⟩] (Fin.cases [⟨8,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨13,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩,⟨28,by decide⟩,⟨29,by decide⟩,⟨31,by decide⟩,⟨32,by decide⟩,⟨34,by decide⟩,⟨35,by decide⟩] (Fin.cases [⟨8,by decide⟩,⟨0,by decide⟩,⟨2,by decide⟩,⟨5,by decide⟩,⟨10,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨19,by decide⟩,⟨24,by decide⟩,⟨26,by decide⟩,⟨28,by decide⟩,⟨29,by decide⟩,⟨31,by decide⟩,⟨32,by decide⟩,⟨35,by decide⟩,⟨36,by decide⟩] (fun i => Fin.elim0 i))))))))

def aes29TraceBlocks : List (List Nat) :=
  [[256,52116805504,118159718720,87620086208,137442656544,6509610400,4298178912,536888288,206198538512,90232604048,83886416,75162534864,34630644016,142036101040,17196779888,63350790640,77483286792,164295616392,8254949704,146029447624,140819697960,816055720,5540938088,147640226792,43252842776,33559960,13153440088,17183704024,8757707064,10777593784,1090529656,174055238136],
    [68731733252,524676,180389159748,137876349380,151435642660,139858579876,163859143012,161079167460,8606717716,207232172436,34738342228,2437159380,107949499700,35435946420,68740711284,208480371188,1110455564,1770086796,33612,141746033100,2348812076,4393943468,54339766636,96035162604,65968015132,207599583644,139458414940,20690880988,34393359676,4454371772,637547388,28001198588],
    [308610818,73987522946,2529470786,150882003394,22704162082,33558946,640684898,1241711074,3259634962,66731377042,206181860178,18959471058,4844955442,155061133746,206295796082,9708767730,95579813642,51710747018,111778335050,3422575050,55871309098,21477245354,37149541226,68719493610,34368652570,1501577626,10486809434,8673903066,22561785658,17541812666,23762712954,1628465658],
    [39730807046,158925936006,18337542470,53710480326,5729419558,6459377574,51563137382,98786626022,139678712086,206175356822,137487092054,17830365654,161134489910,4714423734,168821110,539251702,1107501326,172219180430,8059093326,113819124686,103619793198,38045614,163255421294,158930639342,11274289438,207785826206,37581035870,944245214,8590098750,34399421886,60213436798,22154454014],
    [83766358273,38998664577,51589972801,107579232705,17201498913,183882763681,2772959585,52079837665,2705984273,69260823953,10821402961,9185706449,5622726961,38658463153,26440905585,2181063153,8305246473,69797086601,114085208905,301998537,77600688937,107516829097,623972713,68781867497,34368658201,1140854169,13962314073,11009069529,39445700921,104308843961,17501127545,137470149113],
    [73693932805,82241989509,17509417285,79459287493,90613749029,143882584485,2684551525,2553287653,137441314069,47244775829,17181086037,207045886933,76823465269,5234494389,9722405237,208305922549,148986334477,172436249485,6509572429,2154193357,154174765,78905655725,38688260461,34410677229,87778919709,30064787869,8618312029,257748386781,18307792189,35993283517,63085478269,43662856701],
    [171875247363,2147688835,275120451,181542323139,140802825507,23645162403,77583941987,36951822819,28521270547,87518878611,603984211,161151254995,42569925939,13942030771,42950861171,69038777331,154769884427,38654726539,78416752971,2229593035,137493089579,637553579,4718955,55116513771,47298776347,141029297051,14227177819,8590115291,258925933883,10200637883,25770852731,172388275195],
    [69273336583,1753247111,3039822151,138043085255,107629543719,51573212583,68796023655,6476087783,11280843031,35857646999,68858479447,9151988183,103088294711,209430109623,66748166519,208446841335,34493958927,34410663311,19771990351,82208399823,268435759,21630686639,146079945583,4456943,142002360607,80086431,22602744671,8615203295,157135481663,9806294463,444596607,27984396799]]

def aes29Trace (a : AesByte) : Assignment 38 :=
  fun i => ((aes29TraceBlocks.getD (a.val/32) []).getD (a.val%32) 0).testBit i.val

def aes29TraceCertificate (a : AesByte) : Prop :=
  xagStateCheck aes29SupportCircuit (aes29Trace a) = true ∧
  (∀ i : Fin 9, aes29Trace a (inputIndex 9 29 i) =
    joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true) i) ∧
  (∀ i : Fin 8, xagSupportParity (aes29OutputSupports i) (aes29Trace a) =
    aesMsbAssignment (aesReferenceSbox a) i)

instance (a : AesByte) : Decidable (aes29TraceCertificate a) :=
  inferInstanceAs (Decidable (_ ∧ _ ∧ _))
set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes29_trace_certificate_block0 (i : Fin 32) :
    aes29TraceCertificate (aesBlockByte 0 i) := by
  have h : ∀ i : Fin 32, aes29TraceCertificate (aesBlockByte 0 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes29_trace_certificate_block1 (i : Fin 32) :
    aes29TraceCertificate (aesBlockByte 1 i) := by
  have h : ∀ i : Fin 32, aes29TraceCertificate (aesBlockByte 1 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes29_trace_certificate_block2 (i : Fin 32) :
    aes29TraceCertificate (aesBlockByte 2 i) := by
  have h : ∀ i : Fin 32, aes29TraceCertificate (aesBlockByte 2 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes29_trace_certificate_block3 (i : Fin 32) :
    aes29TraceCertificate (aesBlockByte 3 i) := by
  have h : ∀ i : Fin 32, aes29TraceCertificate (aesBlockByte 3 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes29_trace_certificate_block4 (i : Fin 32) :
    aes29TraceCertificate (aesBlockByte 4 i) := by
  have h : ∀ i : Fin 32, aes29TraceCertificate (aesBlockByte 4 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes29_trace_certificate_block5 (i : Fin 32) :
    aes29TraceCertificate (aesBlockByte 5 i) := by
  have h : ∀ i : Fin 32, aes29TraceCertificate (aesBlockByte 5 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes29_trace_certificate_block6 (i : Fin 32) :
    aes29TraceCertificate (aesBlockByte 6 i) := by
  have h : ∀ i : Fin 32, aes29TraceCertificate (aesBlockByte 6 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes29_trace_certificate_block7 (i : Fin 32) :
    aes29TraceCertificate (aesBlockByte 7 i) := by
  have h : ∀ i : Fin 32, aes29TraceCertificate (aesBlockByte 7 i) := by
    decide
  exact h i

theorem aes29_trace_certificate (a : AesByte) :
    aes29TraceCertificate a := by
  have h : ∀ block : Fin 8, ∀ i : Fin 32,
      aes29TraceCertificate (aesBlockByte block i) := by
    intro block
    exact Fin.cases aes29_trace_certificate_block0 (Fin.cases aes29_trace_certificate_block1 (Fin.cases aes29_trace_certificate_block2 (Fin.cases aes29_trace_certificate_block3 (Fin.cases aes29_trace_certificate_block4 (Fin.cases aes29_trace_certificate_block5 (Fin.cases aes29_trace_certificate_block6 (Fin.cases aes29_trace_certificate_block7 (fun i => Fin.elim0 i)))))))) block
  let b : Fin 8 := ⟨a.val/32,by have ha := a.isLt; omega⟩
  let i : Fin 32 := ⟨a.val%32,Nat.mod_lt _ (by decide)⟩
  have ha : aesBlockByte b i = a := by
    apply Fin.ext
    simp only [aesBlockByte,b,i,Fin.val_mk]
    omega
  rw [← ha]
  exact h b i

theorem aes29_support_graph_correct (a : AesByte) :
    ∀ i, xagSupportParity (aes29OutputSupports i)
      (xagEvaluation aes29SupportCircuit
        (joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true))) =
      aesMsbAssignment (aesReferenceSbox a) i := by
  obtain ⟨hc,hi,ho⟩ := aes29_trace_certificate a
  exact xag_checked_trace_output aes29SupportCircuit aes29OutputSupports
    (joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true))
    (aes29Trace a) (aesMsbAssignment (aesReferenceSbox a)) hi hc ho


def aes29SupportQubo :
    Quadratic (16+xagOutputAuxiliaryCount aes29SupportCircuit aes29OutputSupports) :=
  constantInputXagQubo aes29SupportCircuit aes29OutputSupports

theorem aes29_support_qubo_encodes_bytes :
    Encodes
      (fun (ab : AesByte × AesByte)
        (s : Assignment (xagOutputAuxiliaryCount aes29SupportCircuit aes29OutputSupports)) =>
        aes29SupportQubo.eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2 = aesReferenceSbox ab.1) := by
  have he := constant_input_xag_qubo_encodes aes29SupportCircuit aes29OutputSupports
  refine ⟨?_,?_⟩
  · intro ab s
    exact he.nonnegative (aesMsbAssignment ab.1,aesMsbAssignment ab.2) s
  · intro ab
    rw [aes29SupportQubo,he.zero_iff (aesMsbAssignment ab.1,aesMsbAssignment ab.2)]
    simp only [aes29_support_graph_correct]
    constructor
    · intro h
      exact aes_msb_assignment_injective (funext h)
    · intro h
      rw [h]
      intro i
      rfl

theorem aes29_support_qubo_encodes_bits :
    Encodes
      (fun (xy : Assignment 8 × Assignment 8)
        (s : Assignment (xagOutputAuxiliaryCount aes29SupportCircuit aes29OutputSupports)) =>
        aes29SupportQubo.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => aesMsbByte xy.2 = aesReferenceSbox (aesMsbByte xy.1)) := by
  have he := aes29_support_qubo_encodes_bytes
  refine ⟨?_,?_⟩
  · intro xy s
    have hn := he.nonnegative (aesMsbByte xy.1,aesMsbByte xy.2) s
    simpa only [aes_msb_assignment_byte] using hn
  · intro xy
    have hz := he.zero_iff (aesMsbByte xy.1,aesMsbByte xy.2)
    simpa only [aes_msb_assignment_byte] using hz

theorem aes29_support_auxiliary_count :
    xagOutputAuxiliaryCount aes29SupportCircuit aes29OutputSupports = 266 := by
  rw [xag_output_auxiliary_count]
  decide

end CryptoQUBO
