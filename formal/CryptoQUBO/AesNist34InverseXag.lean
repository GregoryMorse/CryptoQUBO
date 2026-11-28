module
public import CryptoQUBO.ConstantInputXag
public import CryptoQUBO.XagTrace
public import CryptoQUBO.AesMsb
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 20000
namespace CryptoQUBO
def aesNist34InverseSupportCircuit : XagSupportCircuit 9 34 :=
  let c0 : XagSupportCircuit 9 0 := .empty
  let c1 : XagSupportCircuit 9 1 := c0.append {leftSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨1,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩]}
  let c2 : XagSupportCircuit 9 2 := c1.append {leftSupport:=[⟨0,by decide⟩,⟨3,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩]}
  let c3 : XagSupportCircuit 9 3 := c2.append {leftSupport:=[⟨8,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨2,by decide⟩,⟨5,by decide⟩]}
  let c4 : XagSupportCircuit 9 4 := c3.append {leftSupport:=[⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩]}
  let c5 : XagSupportCircuit 9 5 := c4.append {leftSupport:=[⟨8,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨7,by decide⟩]}
  let c6 : XagSupportCircuit 9 6 := c5.append {leftSupport:=[⟨8,by decide⟩,⟨1,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c7 : XagSupportCircuit 9 7 := c6.append {leftSupport:=[⟨3,by decide⟩,⟨4,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c8 : XagSupportCircuit 9 8 := c7.append {leftSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩]}
  let c9 : XagSupportCircuit 9 9 := c8.append {leftSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨1,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨4,by decide⟩,⟨7,by decide⟩]}
  let c10 : XagSupportCircuit 9 10 := c9.append {leftSupport:=[⟨8,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨7,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨1,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩]}
  let c11 : XagSupportCircuit 9 11 := c10.append {leftSupport:=[⟨8,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨18,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩]}
  let c12 : XagSupportCircuit 9 12 := c11.append {leftSupport:=[⟨8,by decide⟩,⟨4,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨18,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨4,by decide⟩,⟨7,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩]}
  let c13 : XagSupportCircuit 9 13 := c12.append {leftSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨1,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩]}
  let c14 : XagSupportCircuit 9 14 := c13.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩],rightSupport:=[⟨21,by decide⟩]}
  let c15 : XagSupportCircuit 9 15 := c14.append {leftSupport:=[⟨8,by decide⟩,⟨4,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨7,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩]}
  let c16 : XagSupportCircuit 9 16 := c15.append {leftSupport:=[⟨1,by decide⟩,⟨4,by decide⟩,⟨7,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩],rightSupport:=[⟨23,by decide⟩]}
  let c17 : XagSupportCircuit 9 17 := c16.append {leftSupport:=[⟨8,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨7,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨18,by decide⟩,⟨20,by decide⟩,⟨24,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩]}
  let c18 : XagSupportCircuit 9 18 := c17.append {leftSupport:=[⟨1,by decide⟩,⟨4,by decide⟩,⟨7,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨18,by decide⟩,⟨24,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩]}
  let c19 : XagSupportCircuit 9 19 := c18.append {leftSupport:=[⟨8,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨20,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨2,by decide⟩,⟨5,by decide⟩]}
  let c20 : XagSupportCircuit 9 20 := c19.append {leftSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨1,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨18,by decide⟩,⟨19,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩]}
  let c21 : XagSupportCircuit 9 21 := c20.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨18,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨7,by decide⟩]}
  let c22 : XagSupportCircuit 9 22 := c21.append {leftSupport:=[⟨8,by decide⟩,⟨4,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c23 : XagSupportCircuit 9 23 := c22.append {leftSupport:=[⟨2,by decide⟩,⟨3,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c24 : XagSupportCircuit 9 24 := c23.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩,⟨22,by decide⟩,⟨24,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩]}
  let c25 : XagSupportCircuit 9 25 := c24.append {leftSupport:=[⟨0,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨22,by decide⟩,⟨24,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨4,by decide⟩,⟨7,by decide⟩]}
  let c26 : XagSupportCircuit 9 26 := c25.append {leftSupport:=[⟨8,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨7,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨18,by decide⟩,⟨20,by decide⟩,⟨24,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨1,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c27 : XagSupportCircuit 9 27 := c26.append {leftSupport:=[⟨1,by decide⟩,⟨4,by decide⟩,⟨7,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨18,by decide⟩,⟨24,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨3,by decide⟩]}
  let c28 : XagSupportCircuit 9 28 := c27.append {leftSupport:=[⟨8,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨20,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c29 : XagSupportCircuit 9 29 := c28.append {leftSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨1,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨18,by decide⟩,⟨19,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c30 : XagSupportCircuit 9 30 := c29.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨18,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩]}
  let c31 : XagSupportCircuit 9 31 := c30.append {leftSupport:=[⟨8,by decide⟩,⟨4,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨1,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c32 : XagSupportCircuit 9 32 := c31.append {leftSupport:=[⟨2,by decide⟩,⟨3,by decide⟩,⟨7,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩],rightSupport:=[⟨3,by decide⟩,⟨4,by decide⟩]}
  let c33 : XagSupportCircuit 9 33 := c32.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩,⟨22,by decide⟩,⟨24,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩]}
  let c34 : XagSupportCircuit 9 34 := c33.append {leftSupport:=[⟨0,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨22,by decide⟩,⟨24,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨1,by decide⟩]}
  c34

def aesNist34InverseOutputSupports : Fin 8 → List (Fin 43) :=
  Fin.cases [⟨28,by decide⟩,⟨30,by decide⟩,⟨31,by decide⟩,⟨33,by decide⟩,⟨37,by decide⟩,⟨38,by decide⟩,⟨40,by decide⟩,⟨41,by decide⟩] (Fin.cases [⟨26,by decide⟩,⟨27,by decide⟩,⟨28,by decide⟩,⟨29,by decide⟩,⟨31,by decide⟩,⟨33,by decide⟩,⟨34,by decide⟩,⟨35,by decide⟩,⟨38,by decide⟩,⟨39,by decide⟩,⟨40,by decide⟩,⟨42,by decide⟩] (Fin.cases [⟨26,by decide⟩,⟨27,by decide⟩,⟨28,by decide⟩,⟨29,by decide⟩,⟨31,by decide⟩,⟨33,by decide⟩,⟨35,by decide⟩,⟨36,by decide⟩,⟨37,by decide⟩,⟨39,by decide⟩,⟨40,by decide⟩,⟨41,by decide⟩] (Fin.cases [⟨25,by decide⟩,⟨27,by decide⟩,⟨31,by decide⟩,⟨33,by decide⟩,⟨37,by decide⟩,⟨38,by decide⟩,⟨40,by decide⟩,⟨41,by decide⟩] (Fin.cases [⟨25,by decide⟩,⟨27,by decide⟩,⟨29,by decide⟩,⟨30,by decide⟩,⟨31,by decide⟩,⟨32,by decide⟩,⟨35,by decide⟩,⟨36,by decide⟩,⟨37,by decide⟩,⟨38,by decide⟩,⟨40,by decide⟩,⟨42,by decide⟩] (Fin.cases [⟨25,by decide⟩,⟨26,by decide⟩,⟨29,by decide⟩,⟨30,by decide⟩,⟨31,by decide⟩,⟨33,by decide⟩,⟨37,by decide⟩,⟨38,by decide⟩,⟨40,by decide⟩,⟨41,by decide⟩] (Fin.cases [⟨28,by decide⟩,⟨29,by decide⟩,⟨31,by decide⟩,⟨32,by decide⟩,⟨37,by decide⟩,⟨38,by decide⟩,⟨40,by decide⟩,⟨41,by decide⟩] (Fin.cases [⟨34,by decide⟩,⟨36,by decide⟩,⟨40,by decide⟩,⟨42,by decide⟩] (fun i => Fin.elim0 i))))))))

def aesNist34InverseTraceBlocks : List (List Nat) :=
  [[2291499346176,4545488032128,412922421568,6880537741760,7215887426336,276029641120,4813090267488,6627235398624,1239098231056,826456433040,1929606742352,1398641310160,1189739627312,4677756314032,4957808542064,5566344737776,4449619694344,1101927713160,103224215880,4462504723400,5125245030696,103626965416,1099511628136,5129271689704,6661528027928,4503407495576,2442635123032,2233792201688,2202244612408,4604213854648,5128462733688,51809681912],
    [7220987781892,4544179405188,413224415556,6622940382148,2285056846116,275090112932,4813459370340,6885101226468,5784247374612,6047686205844,1653562540372,4764789154772,1585319385396,550160343476,1376745062772,4605486836212,584126300428,1205281915276,4402609946956,584663306700,6049461469996,4411468417452,1203000052076,6058588410860,4458447831324,4951023636892,2786922479964,4398046511580,2218518512444,6631463082428,6747930708348,17349542908],
    [571998466,92509571970,644975958850,167772610,11814306082,85899346338,649103151458,6717440482,688706572562,1179102776210,1118875781970,138011034066,1239375532338,1108638499250,2199023255922,2345589064178,446745316618,3315848996234,1710809498954,2616440503754,3440268870954,2254958618538,3851780409194,1202657965546,310111644954,331878765978,173080585562,114017963482,653177398586,155996395450,192303605626,592809297402],
    [13447987462,774438146438,620096667974,454,2743337254,774605921190,620230888294,4294967782,3435980390678,86974955926,2290317623638,1658394317270,2753268121910,70475123638,3384602004342,2895217463798,1213395408142,1701179303822,3320043341646,3443490137550,2624493526318,3855001691566,2259219940718,447282163182,75195507998,64525174686,464764024670,354645722590,929535651134,300808144318,36708562302,382728424958],
    [310044532993,155962839425,200792875329,103079215553,661834443041,327550243745,185898378081,586299738593,206160265489,2483028025745,3046231884113,1589952197073,3373864683825,2797238576049,1392014541681,3610515913201,2896224112905,2285519242121,85934801737,2754744533449,1658931204393,3391010998697,68931586409,3436718604777,5442634009,210527060889,567598650201,1151599065,201326905,208513796537,574007548281,9001501177],
    [73182243077,296546730885,45231387461,344042523077,929334321445,51539607973,464663359845,384674578917,3608905259285,3050157679509,2478196228949,3371717175765,1582972899637,1400973631925,2783145623925,207234048501,2345052176653,1117835495821,1177022433613,1240046604749,137541255469,2203855193005,1111322821485,687498596845,404488477,30131902877,224018319709,2147484125,100663613,25870488509,226065138557,8589935101],
    [2222679197443,4956392457603,2783801775427,18557568963,4450730116387,6640086683043,6739609066851,4407710385635,1790196242195,4467362629011,34462106963,1794222639059,5661178615091,35233762739,4475516521843,5652856980979,1391594832139,4957473005963,4677487870283,1241514127819,5568559352619,1930110067115,825852445035,1187726408683,3045694316827,4676145713563,2339683574107,292059349467,5233954663227,6873215406523,2479865930107,893498231803],
    [2205734208775,4509917207943,2440286195015,51608421831,6648710039335,4615253415335,5122926134631,2237751822311,5542856787223,5600838684055,4445358394711,5534266725847,704410158903,4436801914295,5611442046327,704678467575,4760091499279,1377483268495,549925454159,5782636735439,4609848938799,1653830984111,6047317098863,1583239045615,5232881003295,4675071967647,2338878271839,894571924447,3044620525887,6871973888447,2478758637951,292327866879]]

def aesNist34InverseTrace (a : AesByte) : Assignment 43 :=
  fun i => ((aesNist34InverseTraceBlocks.getD (a.val/32) []).getD (a.val%32) 0).testBit i.val

def aesNist34InverseTraceCertificate (a : AesByte) : Prop :=
  xagStateCheck aesNist34InverseSupportCircuit (aesNist34InverseTrace a) = true ∧
  (∀ i : Fin 9, aesNist34InverseTrace a (inputIndex 9 34 i) =
    joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true) i) ∧
  (∀ i : Fin 8, xagSupportParity (aesNist34InverseOutputSupports i) (aesNist34InverseTrace a) =
    aesMsbAssignment (aesReferenceInverseSbox a) i)

instance (a : AesByte) : Decidable (aesNist34InverseTraceCertificate a) :=
  inferInstanceAs (Decidable (_ ∧ _ ∧ _))
set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist34_inverse_trace_certificate_block0 (i : Fin 32) :
    aesNist34InverseTraceCertificate (aesBlockByte 0 i) := by
  have h : ∀ i : Fin 32, aesNist34InverseTraceCertificate (aesBlockByte 0 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist34_inverse_trace_certificate_block1 (i : Fin 32) :
    aesNist34InverseTraceCertificate (aesBlockByte 1 i) := by
  have h : ∀ i : Fin 32, aesNist34InverseTraceCertificate (aesBlockByte 1 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist34_inverse_trace_certificate_block2 (i : Fin 32) :
    aesNist34InverseTraceCertificate (aesBlockByte 2 i) := by
  have h : ∀ i : Fin 32, aesNist34InverseTraceCertificate (aesBlockByte 2 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist34_inverse_trace_certificate_block3 (i : Fin 32) :
    aesNist34InverseTraceCertificate (aesBlockByte 3 i) := by
  have h : ∀ i : Fin 32, aesNist34InverseTraceCertificate (aesBlockByte 3 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist34_inverse_trace_certificate_block4 (i : Fin 32) :
    aesNist34InverseTraceCertificate (aesBlockByte 4 i) := by
  have h : ∀ i : Fin 32, aesNist34InverseTraceCertificate (aesBlockByte 4 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist34_inverse_trace_certificate_block5 (i : Fin 32) :
    aesNist34InverseTraceCertificate (aesBlockByte 5 i) := by
  have h : ∀ i : Fin 32, aesNist34InverseTraceCertificate (aesBlockByte 5 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist34_inverse_trace_certificate_block6 (i : Fin 32) :
    aesNist34InverseTraceCertificate (aesBlockByte 6 i) := by
  have h : ∀ i : Fin 32, aesNist34InverseTraceCertificate (aesBlockByte 6 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist34_inverse_trace_certificate_block7 (i : Fin 32) :
    aesNist34InverseTraceCertificate (aesBlockByte 7 i) := by
  have h : ∀ i : Fin 32, aesNist34InverseTraceCertificate (aesBlockByte 7 i) := by
    decide
  exact h i

theorem aes_nist34_inverse_trace_certificate (a : AesByte) :
    aesNist34InverseTraceCertificate a := by
  have h : ∀ block : Fin 8, ∀ i : Fin 32,
      aesNist34InverseTraceCertificate (aesBlockByte block i) := by
    intro block
    exact Fin.cases aes_nist34_inverse_trace_certificate_block0 (Fin.cases aes_nist34_inverse_trace_certificate_block1 (Fin.cases aes_nist34_inverse_trace_certificate_block2 (Fin.cases aes_nist34_inverse_trace_certificate_block3 (Fin.cases aes_nist34_inverse_trace_certificate_block4 (Fin.cases aes_nist34_inverse_trace_certificate_block5 (Fin.cases aes_nist34_inverse_trace_certificate_block6 (Fin.cases aes_nist34_inverse_trace_certificate_block7 (fun i => Fin.elim0 i)))))))) block
  let b : Fin 8 := ⟨a.val/32,by have ha := a.isLt; omega⟩
  let i : Fin 32 := ⟨a.val%32,Nat.mod_lt _ (by decide)⟩
  have ha : aesBlockByte b i = a := by
    apply Fin.ext
    simp only [aesBlockByte,b,i,Fin.val_mk]
    omega
  rw [← ha]
  exact h b i

theorem aes_nist34_inverse_support_graph_correct (a : AesByte) :
    ∀ i, xagSupportParity (aesNist34InverseOutputSupports i)
      (xagEvaluation aesNist34InverseSupportCircuit
        (joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true))) =
      aesMsbAssignment (aesReferenceInverseSbox a) i := by
  obtain ⟨hc,hi,ho⟩ := aes_nist34_inverse_trace_certificate a
  exact xag_checked_trace_output aesNist34InverseSupportCircuit aesNist34InverseOutputSupports
    (joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true))
    (aesNist34InverseTrace a) (aesMsbAssignment (aesReferenceInverseSbox a)) hi hc ho


def aesNist34InverseSupportQubo :
    Quadratic (16+xagOutputAuxiliaryCount aesNist34InverseSupportCircuit aesNist34InverseOutputSupports) :=
  constantInputXagQubo aesNist34InverseSupportCircuit aesNist34InverseOutputSupports

theorem aes_nist34_inverse_support_qubo_encodes_bytes :
    Encodes
      (fun (ab : AesByte × AesByte)
        (s : Assignment (xagOutputAuxiliaryCount aesNist34InverseSupportCircuit aesNist34InverseOutputSupports)) =>
        aesNist34InverseSupportQubo.eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2 = aesReferenceInverseSbox ab.1) := by
  have he := constant_input_xag_qubo_encodes aesNist34InverseSupportCircuit aesNist34InverseOutputSupports
  refine ⟨?_,?_⟩
  · intro ab s
    exact he.nonnegative (aesMsbAssignment ab.1,aesMsbAssignment ab.2) s
  · intro ab
    rw [aesNist34InverseSupportQubo,he.zero_iff (aesMsbAssignment ab.1,aesMsbAssignment ab.2)]
    simp only [aes_nist34_inverse_support_graph_correct]
    constructor
    · intro h
      exact aes_msb_assignment_injective (funext h)
    · intro h
      rw [h]
      intro i
      rfl

theorem aes_nist34_inverse_support_qubo_encodes_bits :
    Encodes
      (fun (xy : Assignment 8 × Assignment 8)
        (s : Assignment (xagOutputAuxiliaryCount aesNist34InverseSupportCircuit aesNist34InverseOutputSupports)) =>
        aesNist34InverseSupportQubo.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => aesMsbByte xy.2 = aesReferenceInverseSbox (aesMsbByte xy.1)) := by
  have he := aes_nist34_inverse_support_qubo_encodes_bytes
  refine ⟨?_,?_⟩
  · intro xy s
    have hn := he.nonnegative (aesMsbByte xy.1,aesMsbByte xy.2) s
    simpa only [aes_msb_assignment_byte] using hn
  · intro xy
    have hz := he.zero_iff (aesMsbByte xy.1,aesMsbByte xy.2)
    simpa only [aes_msb_assignment_byte] using hz

theorem aes_nist34_inverse_support_auxiliary_count :
    xagOutputAuxiliaryCount aesNist34InverseSupportCircuit aesNist34InverseOutputSupports = 276 := by
  rw [xag_output_auxiliary_count]
  decide

end CryptoQUBO
