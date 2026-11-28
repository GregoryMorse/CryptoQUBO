module
public import CryptoQUBO.XagFactoredProgram
public import CryptoQUBO.XagAffineCoefficients
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 100000
set_option maxHeartbeats 80000000
namespace CryptoQUBO

-- Literal source cache factors; coefficient certificates cover every physical coordinate.
def optimizedForward29LayoutFactor0 : XagMaterializedFactor 217 :=
  ⟨[⟨1,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨69,by decide⟩
    | 1 => ⟨70,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine0 : Affine 217 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨69,by decide⟩, .linear (-4) ⟨70,by decide⟩]

def optimizedForward29LayoutFactor1 : XagMaterializedFactor 217 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨129,by decide⟩
    | 1 => ⟨140,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine1 : Affine 217 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨129,by decide⟩, .linear (-4) ⟨140,by decide⟩]

def optimizedForward29LayoutFactor2 : XagMaterializedFactor 217 :=
  ⟨[⟨1,by decide⟩, ⟨2,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨151,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine2 : Affine 217 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨151,by decide⟩]

def optimizedForward29LayoutFactor3 : XagMaterializedFactor 217 :=
  ⟨[⟨1,by decide⟩, ⟨2,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨162,by decide⟩
    | 1 => ⟨173,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine3 : Affine 217 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨162,by decide⟩, .linear (-4) ⟨173,by decide⟩]

def optimizedForward29LayoutFactor4 : XagMaterializedFactor 217 :=
  ⟨[⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨184,by decide⟩
    | 1 => ⟨195,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine4 : Affine 217 :=
  [.linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨184,by decide⟩, .linear (-4) ⟨195,by decide⟩]

def optimizedForward29LayoutFactor5 : XagMaterializedFactor 217 :=
  ⟨[⟨0,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨206,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine5 : Affine 217 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨206,by decide⟩]

def optimizedForward29LayoutFactor6 : XagMaterializedFactor 217 :=
  ⟨[⟨0,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨71,by decide⟩
    | 1 => ⟨82,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine6 : Affine 217 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨71,by decide⟩, .linear (-4) ⟨82,by decide⟩]

def optimizedForward29LayoutFactor7 : XagMaterializedFactor 217 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨93,by decide⟩
    | 1 => ⟨104,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine7 : Affine 217 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨93,by decide⟩, .linear (-4) ⟨104,by decide⟩]

def optimizedForward29LayoutFactor8 : XagMaterializedFactor 217 :=
  ⟨[⟨0,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨115,by decide⟩
    | 1 => ⟨124,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine8 : Affine 217 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨115,by decide⟩, .linear (-4) ⟨124,by decide⟩]

def optimizedForward29LayoutFactor9 : XagMaterializedFactor 217 :=
  ⟨[⟨0,by decide⟩, ⟨3,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨125,by decide⟩
    | 1 => ⟨126,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine9 : Affine 217 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨125,by decide⟩, .linear (-4) ⟨126,by decide⟩]

def optimizedForward29LayoutFactor10 : XagMaterializedFactor 217 :=
  ⟨[⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨127,by decide⟩
    | 1 => ⟨128,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine10 : Affine 217 :=
  [.linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨127,by decide⟩, .linear (-4) ⟨128,by decide⟩]

def optimizedForward29LayoutFactor11 : XagMaterializedFactor 217 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨3,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨130,by decide⟩
    | 1 => ⟨131,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine11 : Affine 217 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨130,by decide⟩, .linear (-4) ⟨131,by decide⟩]

def optimizedForward29LayoutFactor12 : XagMaterializedFactor 217 :=
  ⟨[⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨132,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine12 : Affine 217 :=
  [.linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨132,by decide⟩]

def optimizedForward29LayoutFactor13 : XagMaterializedFactor 217 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨133,by decide⟩
    | 1 => ⟨134,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine13 : Affine 217 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨133,by decide⟩, .linear (-4) ⟨134,by decide⟩]

def optimizedForward29LayoutFactor14 : XagMaterializedFactor 217 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨5,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨135,by decide⟩
    | 1 => ⟨136,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine14 : Affine 217 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨135,by decide⟩, .linear (-4) ⟨136,by decide⟩]

def optimizedForward29LayoutFactor15 : XagMaterializedFactor 217 :=
  ⟨[⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨137,by decide⟩
    | 1 => ⟨138,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine15 : Affine 217 :=
  [.linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨137,by decide⟩, .linear (-4) ⟨138,by decide⟩]

def optimizedForward29LayoutFactor16 : XagMaterializedFactor 217 :=
  ⟨[⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨139,by decide⟩
    | 1 => ⟨141,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine16 : Affine 217 :=
  [.linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨139,by decide⟩, .linear (-4) ⟨141,by decide⟩]

def optimizedForward29LayoutFactor17 : XagMaterializedFactor 217 :=
  ⟨[⟨17,by decide⟩, ⟨28,by decide⟩, ⟨39,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨42,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨142,by decide⟩
    | 1 => ⟨143,by decide⟩
    | 2 => ⟨144,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine17 : Affine 217 :=
  [.linear (1) ⟨17,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨142,by decide⟩, .linear (-4) ⟨143,by decide⟩, .linear (-8) ⟨144,by decide⟩]

def optimizedForward29LayoutFactor18 : XagMaterializedFactor 217 :=
  ⟨[⟨38,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨42,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨145,by decide⟩
    | 1 => ⟨146,by decide⟩
    | 2 => ⟨147,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine18 : Affine 217 :=
  [.linear (1) ⟨38,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨145,by decide⟩, .linear (-4) ⟨146,by decide⟩, .linear (-8) ⟨147,by decide⟩]

def optimizedForward29LayoutFactor19 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨38,by decide⟩, ⟨39,by decide⟩, ⟨41,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨148,by decide⟩
    | 1 => ⟨149,by decide⟩
    | 2 => ⟨150,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine19 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨17,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (-2) ⟨148,by decide⟩, .linear (-4) ⟨149,by decide⟩, .linear (-8) ⟨150,by decide⟩]

def optimizedForward29LayoutFactor20 : XagMaterializedFactor 217 :=
  ⟨[⟨38,by decide⟩, ⟨39,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨44,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨152,by decide⟩
    | 1 => ⟨153,by decide⟩
    | 2 => ⟨154,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine20 : Affine 217 :=
  [.linear (1) ⟨38,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨152,by decide⟩, .linear (-4) ⟨153,by decide⟩, .linear (-8) ⟨154,by decide⟩]

def optimizedForward29LayoutFactor21 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨28,by decide⟩, ⟨38,by decide⟩, ⟨40,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨44,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨155,by decide⟩
    | 1 => ⟨156,by decide⟩
    | 2 => ⟨157,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine21 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨155,by decide⟩, .linear (-4) ⟨156,by decide⟩, .linear (-8) ⟨157,by decide⟩]

def optimizedForward29LayoutFactor22 : XagMaterializedFactor 217 :=
  ⟨[⟨39,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨43,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨158,by decide⟩
    | 1 => ⟨159,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine22 : Affine 217 :=
  [.linear (1) ⟨39,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨158,by decide⟩, .linear (-4) ⟨159,by decide⟩]

def optimizedForward29LayoutFactor23 : XagMaterializedFactor 217 :=
  ⟨[⟨38,by decide⟩, ⟨39,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨160,by decide⟩
    | 1 => ⟨161,by decide⟩
    | 2 => ⟨163,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine23 : Affine 217 :=
  [.linear (1) ⟨38,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨160,by decide⟩, .linear (-4) ⟨161,by decide⟩, .linear (-8) ⟨163,by decide⟩]

def optimizedForward29LayoutFactor24 : XagMaterializedFactor 217 :=
  ⟨[⟨19,by decide⟩, ⟨44,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨164,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine24 : Affine 217 :=
  [.linear (1) ⟨19,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (-2) ⟨164,by decide⟩]

def optimizedForward29LayoutFactor25 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨28,by decide⟩, ⟨38,by decide⟩, ⟨40,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨165,by decide⟩
    | 1 => ⟨166,by decide⟩
    | 2 => ⟨167,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine25 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨165,by decide⟩, .linear (-4) ⟨166,by decide⟩, .linear (-8) ⟨167,by decide⟩]

def optimizedForward29LayoutFactor26 : XagMaterializedFactor 217 :=
  ⟨[⟨20,by decide⟩, ⟨38,by decide⟩, ⟨39,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨44,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨168,by decide⟩
    | 1 => ⟨169,by decide⟩
    | 2 => ⟨170,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine26 : Affine 217 :=
  [.linear (1) ⟨20,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨44,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨168,by decide⟩, .linear (-4) ⟨169,by decide⟩, .linear (-8) ⟨170,by decide⟩]

def optimizedForward29LayoutFactor27 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨21,by decide⟩, ⟨38,by decide⟩, ⟨39,by decide⟩, ⟨41,by decide⟩, ⟨43,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨171,by decide⟩
    | 1 => ⟨172,by decide⟩
    | 2 => ⟨174,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine27 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨17,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨171,by decide⟩, .linear (-4) ⟨172,by decide⟩, .linear (-8) ⟨174,by decide⟩]

def optimizedForward29LayoutFactor28 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨28,by decide⟩, ⟨38,by decide⟩, ⟨40,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨1,by decide⟩, ⟨3,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨175,by decide⟩
    | 1 => ⟨176,by decide⟩
    | 2 => ⟨177,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine28 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨175,by decide⟩, .linear (-4) ⟨176,by decide⟩, .linear (-8) ⟨177,by decide⟩]

def optimizedForward29LayoutFactor29 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨21,by decide⟩, ⟨38,by decide⟩, ⟨39,by decide⟩, ⟨41,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨178,by decide⟩
    | 1 => ⟨179,by decide⟩
    | 2 => ⟨180,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine29 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨17,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨178,by decide⟩, .linear (-4) ⟨179,by decide⟩, .linear (-8) ⟨180,by decide⟩]

def optimizedForward29LayoutFactor30 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨28,by decide⟩, ⟨38,by decide⟩, ⟨40,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨181,by decide⟩
    | 1 => ⟨182,by decide⟩
    | 2 => ⟨183,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine30 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨181,by decide⟩, .linear (-4) ⟨182,by decide⟩, .linear (-8) ⟨183,by decide⟩]

def optimizedForward29LayoutFactor31 : XagMaterializedFactor 217 :=
  ⟨[⟨17,by decide⟩, ⟨18,by decide⟩, ⟨21,by decide⟩, ⟨28,by decide⟩, ⟨39,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨42,by decide⟩, ⟨0,by decide⟩, ⟨3,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨185,by decide⟩
    | 1 => ⟨186,by decide⟩
    | 2 => ⟨187,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine31 : Affine 217 :=
  [.linear (1) ⟨17,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨185,by decide⟩, .linear (-4) ⟨186,by decide⟩, .linear (-8) ⟨187,by decide⟩]

def optimizedForward29LayoutFactor32 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨28,by decide⟩, ⟨38,by decide⟩, ⟨40,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨188,by decide⟩
    | 1 => ⟨189,by decide⟩
    | 2 => ⟨190,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine32 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨188,by decide⟩, .linear (-4) ⟨189,by decide⟩, .linear (-8) ⟨190,by decide⟩]

def optimizedForward29LayoutFactor33 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨21,by decide⟩, ⟨38,by decide⟩, ⟨39,by decide⟩, ⟨41,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨191,by decide⟩
    | 1 => ⟨192,by decide⟩
    | 2 => ⟨193,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine33 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨17,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨191,by decide⟩, .linear (-4) ⟨192,by decide⟩, .linear (-8) ⟨193,by decide⟩]

def optimizedForward29LayoutFactor34 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨28,by decide⟩, ⟨38,by decide⟩, ⟨40,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨194,by decide⟩
    | 1 => ⟨196,by decide⟩
    | 2 => ⟨197,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine34 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨194,by decide⟩, .linear (-4) ⟨196,by decide⟩, .linear (-8) ⟨197,by decide⟩]

def optimizedForward29LayoutFactor35 : XagMaterializedFactor 217 :=
  ⟨[⟨17,by decide⟩, ⟨18,by decide⟩, ⟨21,by decide⟩, ⟨28,by decide⟩, ⟨39,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨42,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨198,by decide⟩
    | 1 => ⟨199,by decide⟩
    | 2 => ⟨200,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine35 : Affine 217 :=
  [.linear (1) ⟨17,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨198,by decide⟩, .linear (-4) ⟨199,by decide⟩, .linear (-8) ⟨200,by decide⟩]

def optimizedForward29LayoutFactor36 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨28,by decide⟩, ⟨38,by decide⟩, ⟨40,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨201,by decide⟩
    | 1 => ⟨202,by decide⟩
    | 2 => ⟨203,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine36 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨201,by decide⟩, .linear (-4) ⟨202,by decide⟩, .linear (-8) ⟨203,by decide⟩]

def optimizedForward29LayoutFactor37 : XagMaterializedFactor 217 :=
  ⟨[⟨20,by decide⟩, ⟨38,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨42,by decide⟩, ⟨1,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨204,by decide⟩
    | 1 => ⟨205,by decide⟩
    | 2 => ⟨207,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine37 : Affine 217 :=
  [.linear (1) ⟨20,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨204,by decide⟩, .linear (-4) ⟨205,by decide⟩, .linear (-8) ⟨207,by decide⟩]

def optimizedForward29LayoutFactor38 : XagMaterializedFactor 217 :=
  ⟨[⟨19,by decide⟩, ⟨20,by decide⟩, ⟨39,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨43,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨208,by decide⟩
    | 1 => ⟨209,by decide⟩
    | 2 => ⟨210,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine38 : Affine 217 :=
  [.linear (1) ⟨19,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨208,by decide⟩, .linear (-4) ⟨209,by decide⟩, .linear (-8) ⟨210,by decide⟩]

def optimizedForward29LayoutFactor39 : XagMaterializedFactor 217 :=
  ⟨[⟨20,by decide⟩, ⟨38,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨42,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨211,by decide⟩
    | 1 => ⟨212,by decide⟩
    | 2 => ⟨213,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine39 : Affine 217 :=
  [.linear (1) ⟨20,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨211,by decide⟩, .linear (-4) ⟨212,by decide⟩, .linear (-8) ⟨213,by decide⟩]

def optimizedForward29LayoutFactor40 : XagMaterializedFactor 217 :=
  ⟨[⟨19,by decide⟩, ⟨20,by decide⟩, ⟨39,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨214,by decide⟩
    | 1 => ⟨215,by decide⟩
    | 2 => ⟨216,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine40 : Affine 217 :=
  [.linear (1) ⟨19,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (-2) ⟨214,by decide⟩, .linear (-4) ⟨215,by decide⟩, .linear (-8) ⟨216,by decide⟩]

def optimizedForward29LayoutFactor41 : XagMaterializedFactor 217 :=
  ⟨[⟨19,by decide⟩, ⟨38,by decide⟩, ⟨39,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨72,by decide⟩
    | 1 => ⟨73,by decide⟩
    | 2 => ⟨74,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine41 : Affine 217 :=
  [.linear (1) ⟨19,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨72,by decide⟩, .linear (-4) ⟨73,by decide⟩, .linear (-8) ⟨74,by decide⟩]

def optimizedForward29LayoutFactor42 : XagMaterializedFactor 217 :=
  ⟨[⟨19,by decide⟩, ⟨20,by decide⟩, ⟨39,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨43,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨75,by decide⟩
    | 1 => ⟨76,by decide⟩
    | 2 => ⟨77,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine42 : Affine 217 :=
  [.linear (1) ⟨19,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨75,by decide⟩, .linear (-4) ⟨76,by decide⟩, .linear (-8) ⟨77,by decide⟩]

def optimizedForward29LayoutFactor43 : XagMaterializedFactor 217 :=
  ⟨[⟨20,by decide⟩, ⟨38,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨42,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨78,by decide⟩
    | 1 => ⟨79,by decide⟩
    | 2 => ⟨80,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine43 : Affine 217 :=
  [.linear (1) ⟨20,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨78,by decide⟩, .linear (-4) ⟨79,by decide⟩, .linear (-8) ⟨80,by decide⟩]

def optimizedForward29LayoutFactor44 : XagMaterializedFactor 217 :=
  ⟨[⟨19,by decide⟩, ⟨20,by decide⟩, ⟨39,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨81,by decide⟩
    | 1 => ⟨83,by decide⟩
    | 2 => ⟨84,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine44 : Affine 217 :=
  [.linear (1) ⟨19,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨81,by decide⟩, .linear (-4) ⟨83,by decide⟩, .linear (-8) ⟨84,by decide⟩]

def optimizedForward29LayoutFactor45 : XagMaterializedFactor 217 :=
  ⟨[⟨19,by decide⟩, ⟨38,by decide⟩, ⟨39,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨85,by decide⟩
    | 1 => ⟨86,by decide⟩
    | 2 => ⟨87,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine45 : Affine 217 :=
  [.linear (1) ⟨19,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨85,by decide⟩, .linear (-4) ⟨86,by decide⟩, .linear (-8) ⟨87,by decide⟩]

def optimizedForward29LayoutFactor46 : XagMaterializedFactor 217 :=
  ⟨[⟨19,by decide⟩, ⟨20,by decide⟩, ⟨39,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨88,by decide⟩
    | 1 => ⟨89,by decide⟩
    | 2 => ⟨90,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine46 : Affine 217 :=
  [.linear (1) ⟨19,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨88,by decide⟩, .linear (-4) ⟨89,by decide⟩, .linear (-8) ⟨90,by decide⟩]

def optimizedForward29LayoutFactor47 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨20,by decide⟩, ⟨21,by decide⟩, ⟨39,by decide⟩, ⟨40,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨2,by decide⟩, ⟨5,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨91,by decide⟩
    | 1 => ⟨92,by decide⟩
    | 2 => ⟨94,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine47 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨17,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨91,by decide⟩, .linear (-4) ⟨92,by decide⟩, .linear (-8) ⟨94,by decide⟩]

def optimizedForward29LayoutFactor48 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨19,by decide⟩, ⟨20,by decide⟩, ⟨28,by decide⟩, ⟨38,by decide⟩, ⟨39,by decide⟩, ⟨41,by decide⟩, ⟨42,by decide⟩, ⟨1,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨95,by decide⟩
    | 1 => ⟨96,by decide⟩
    | 2 => ⟨97,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine48 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨19,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨95,by decide⟩, .linear (-4) ⟨96,by decide⟩, .linear (-8) ⟨97,by decide⟩]

def optimizedForward29LayoutFactor49 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨20,by decide⟩, ⟨21,by decide⟩, ⟨39,by decide⟩, ⟨40,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨1,by decide⟩, ⟨3,by decide⟩, ⟨5,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨98,by decide⟩
    | 1 => ⟨99,by decide⟩
    | 2 => ⟨100,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine49 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨17,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨98,by decide⟩, .linear (-4) ⟨99,by decide⟩, .linear (-8) ⟨100,by decide⟩]

def optimizedForward29LayoutFactor50 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨19,by decide⟩, ⟨20,by decide⟩, ⟨28,by decide⟩, ⟨38,by decide⟩, ⟨39,by decide⟩, ⟨41,by decide⟩, ⟨42,by decide⟩, ⟨1,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨101,by decide⟩
    | 1 => ⟨102,by decide⟩
    | 2 => ⟨103,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine50 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨19,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨101,by decide⟩, .linear (-4) ⟨102,by decide⟩, .linear (-8) ⟨103,by decide⟩]

def optimizedForward29LayoutFactor51 : XagMaterializedFactor 217 :=
  ⟨[⟨17,by decide⟩, ⟨18,by decide⟩, ⟨19,by decide⟩, ⟨21,by decide⟩, ⟨28,by decide⟩, ⟨38,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨105,by decide⟩
    | 1 => ⟨106,by decide⟩
    | 2 => ⟨107,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine51 : Affine 217 :=
  [.linear (1) ⟨17,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨19,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (-2) ⟨105,by decide⟩, .linear (-4) ⟨106,by decide⟩, .linear (-8) ⟨107,by decide⟩]

def optimizedForward29LayoutFactor52 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨19,by decide⟩, ⟨20,by decide⟩, ⟨28,by decide⟩, ⟨38,by decide⟩, ⟨39,by decide⟩, ⟨41,by decide⟩, ⟨42,by decide⟩, ⟨0,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨108,by decide⟩
    | 1 => ⟨109,by decide⟩
    | 2 => ⟨110,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine52 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨19,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨108,by decide⟩, .linear (-4) ⟨109,by decide⟩, .linear (-8) ⟨110,by decide⟩]

def optimizedForward29LayoutFactor53 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨20,by decide⟩, ⟨21,by decide⟩, ⟨39,by decide⟩, ⟨40,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨2,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨111,by decide⟩
    | 1 => ⟨112,by decide⟩
    | 2 => ⟨113,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine53 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨17,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨111,by decide⟩, .linear (-4) ⟨112,by decide⟩, .linear (-8) ⟨113,by decide⟩]

def optimizedForward29LayoutFactor54 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨19,by decide⟩, ⟨20,by decide⟩, ⟨28,by decide⟩, ⟨38,by decide⟩, ⟨39,by decide⟩, ⟨41,by decide⟩, ⟨42,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨5,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨114,by decide⟩
    | 1 => ⟨116,by decide⟩
    | 2 => ⟨117,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine54 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨19,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (-2) ⟨114,by decide⟩, .linear (-4) ⟨116,by decide⟩, .linear (-8) ⟨117,by decide⟩]

def optimizedForward29LayoutFactor55 : XagMaterializedFactor 217 :=
  ⟨[⟨17,by decide⟩, ⟨18,by decide⟩, ⟨19,by decide⟩, ⟨21,by decide⟩, ⟨28,by decide⟩, ⟨38,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨43,by decide⟩, ⟨1,by decide⟩, ⟨3,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨118,by decide⟩
    | 1 => ⟨119,by decide⟩
    | 2 => ⟨120,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine55 : Affine 217 :=
  [.linear (1) ⟨17,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨19,by decide⟩, .linear (1) ⟨21,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨118,by decide⟩, .linear (-4) ⟨119,by decide⟩, .linear (-8) ⟨120,by decide⟩]

def optimizedForward29LayoutFactor56 : XagMaterializedFactor 217 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨19,by decide⟩, ⟨20,by decide⟩, ⟨28,by decide⟩, ⟨38,by decide⟩, ⟨39,by decide⟩, ⟨41,by decide⟩, ⟨42,by decide⟩, ⟨1,by decide⟩, ⟨3,by decide⟩, ⟨5,by decide⟩, ⟨7,by decide⟩], false, fun i => match i.val with
    | 0 => ⟨121,by decide⟩
    | 1 => ⟨122,by decide⟩
    | 2 => ⟨123,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine56 : Affine 217 :=
  [.linear (1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨19,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨38,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨1,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (-2) ⟨121,by decide⟩, .linear (-4) ⟨122,by decide⟩, .linear (-8) ⟨123,by decide⟩]

def optimizedForward29LayoutFactor57 : XagMaterializedFactor 217 :=
  ⟨[⟨7,by decide⟩], false, fun i => match i.val with
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29LayoutSourceAffine57 : Affine 217 :=
  [.linear (1) ⟨7,by decide⟩]

def optimizedForward29LayoutFactorAt (i : Fin 58) : XagMaterializedFactor 217 :=
  match i.val with
  | 0 => optimizedForward29LayoutFactor0
  | 1 => optimizedForward29LayoutFactor1
  | 2 => optimizedForward29LayoutFactor2
  | 3 => optimizedForward29LayoutFactor3
  | 4 => optimizedForward29LayoutFactor4
  | 5 => optimizedForward29LayoutFactor5
  | 6 => optimizedForward29LayoutFactor6
  | 7 => optimizedForward29LayoutFactor7
  | 8 => optimizedForward29LayoutFactor8
  | 9 => optimizedForward29LayoutFactor9
  | 10 => optimizedForward29LayoutFactor10
  | 11 => optimizedForward29LayoutFactor11
  | 12 => optimizedForward29LayoutFactor12
  | 13 => optimizedForward29LayoutFactor13
  | 14 => optimizedForward29LayoutFactor14
  | 15 => optimizedForward29LayoutFactor15
  | 16 => optimizedForward29LayoutFactor16
  | 17 => optimizedForward29LayoutFactor17
  | 18 => optimizedForward29LayoutFactor18
  | 19 => optimizedForward29LayoutFactor19
  | 20 => optimizedForward29LayoutFactor20
  | 21 => optimizedForward29LayoutFactor21
  | 22 => optimizedForward29LayoutFactor22
  | 23 => optimizedForward29LayoutFactor23
  | 24 => optimizedForward29LayoutFactor24
  | 25 => optimizedForward29LayoutFactor25
  | 26 => optimizedForward29LayoutFactor26
  | 27 => optimizedForward29LayoutFactor27
  | 28 => optimizedForward29LayoutFactor28
  | 29 => optimizedForward29LayoutFactor29
  | 30 => optimizedForward29LayoutFactor30
  | 31 => optimizedForward29LayoutFactor31
  | 32 => optimizedForward29LayoutFactor32
  | 33 => optimizedForward29LayoutFactor33
  | 34 => optimizedForward29LayoutFactor34
  | 35 => optimizedForward29LayoutFactor35
  | 36 => optimizedForward29LayoutFactor36
  | 37 => optimizedForward29LayoutFactor37
  | 38 => optimizedForward29LayoutFactor38
  | 39 => optimizedForward29LayoutFactor39
  | 40 => optimizedForward29LayoutFactor40
  | 41 => optimizedForward29LayoutFactor41
  | 42 => optimizedForward29LayoutFactor42
  | 43 => optimizedForward29LayoutFactor43
  | 44 => optimizedForward29LayoutFactor44
  | 45 => optimizedForward29LayoutFactor45
  | 46 => optimizedForward29LayoutFactor46
  | 47 => optimizedForward29LayoutFactor47
  | 48 => optimizedForward29LayoutFactor48
  | 49 => optimizedForward29LayoutFactor49
  | 50 => optimizedForward29LayoutFactor50
  | 51 => optimizedForward29LayoutFactor51
  | 52 => optimizedForward29LayoutFactor52
  | 53 => optimizedForward29LayoutFactor53
  | 54 => optimizedForward29LayoutFactor54
  | 55 => optimizedForward29LayoutFactor55
  | 56 => optimizedForward29LayoutFactor56
  | 57 => optimizedForward29LayoutFactor57
  | _ => optimizedForward29LayoutFactor0

def optimizedForward29LayoutSourceAffineAt (i : Fin 58) : Affine 217 :=
  match i.val with
  | 0 => optimizedForward29LayoutSourceAffine0
  | 1 => optimizedForward29LayoutSourceAffine1
  | 2 => optimizedForward29LayoutSourceAffine2
  | 3 => optimizedForward29LayoutSourceAffine3
  | 4 => optimizedForward29LayoutSourceAffine4
  | 5 => optimizedForward29LayoutSourceAffine5
  | 6 => optimizedForward29LayoutSourceAffine6
  | 7 => optimizedForward29LayoutSourceAffine7
  | 8 => optimizedForward29LayoutSourceAffine8
  | 9 => optimizedForward29LayoutSourceAffine9
  | 10 => optimizedForward29LayoutSourceAffine10
  | 11 => optimizedForward29LayoutSourceAffine11
  | 12 => optimizedForward29LayoutSourceAffine12
  | 13 => optimizedForward29LayoutSourceAffine13
  | 14 => optimizedForward29LayoutSourceAffine14
  | 15 => optimizedForward29LayoutSourceAffine15
  | 16 => optimizedForward29LayoutSourceAffine16
  | 17 => optimizedForward29LayoutSourceAffine17
  | 18 => optimizedForward29LayoutSourceAffine18
  | 19 => optimizedForward29LayoutSourceAffine19
  | 20 => optimizedForward29LayoutSourceAffine20
  | 21 => optimizedForward29LayoutSourceAffine21
  | 22 => optimizedForward29LayoutSourceAffine22
  | 23 => optimizedForward29LayoutSourceAffine23
  | 24 => optimizedForward29LayoutSourceAffine24
  | 25 => optimizedForward29LayoutSourceAffine25
  | 26 => optimizedForward29LayoutSourceAffine26
  | 27 => optimizedForward29LayoutSourceAffine27
  | 28 => optimizedForward29LayoutSourceAffine28
  | 29 => optimizedForward29LayoutSourceAffine29
  | 30 => optimizedForward29LayoutSourceAffine30
  | 31 => optimizedForward29LayoutSourceAffine31
  | 32 => optimizedForward29LayoutSourceAffine32
  | 33 => optimizedForward29LayoutSourceAffine33
  | 34 => optimizedForward29LayoutSourceAffine34
  | 35 => optimizedForward29LayoutSourceAffine35
  | 36 => optimizedForward29LayoutSourceAffine36
  | 37 => optimizedForward29LayoutSourceAffine37
  | 38 => optimizedForward29LayoutSourceAffine38
  | 39 => optimizedForward29LayoutSourceAffine39
  | 40 => optimizedForward29LayoutSourceAffine40
  | 41 => optimizedForward29LayoutSourceAffine41
  | 42 => optimizedForward29LayoutSourceAffine42
  | 43 => optimizedForward29LayoutSourceAffine43
  | 44 => optimizedForward29LayoutSourceAffine44
  | 45 => optimizedForward29LayoutSourceAffine45
  | 46 => optimizedForward29LayoutSourceAffine46
  | 47 => optimizedForward29LayoutSourceAffine47
  | 48 => optimizedForward29LayoutSourceAffine48
  | 49 => optimizedForward29LayoutSourceAffine49
  | 50 => optimizedForward29LayoutSourceAffine50
  | 51 => optimizedForward29LayoutSourceAffine51
  | 52 => optimizedForward29LayoutSourceAffine52
  | 53 => optimizedForward29LayoutSourceAffine53
  | 54 => optimizedForward29LayoutSourceAffine54
  | 55 => optimizedForward29LayoutSourceAffine55
  | 56 => optimizedForward29LayoutSourceAffine56
  | 57 => optimizedForward29LayoutSourceAffine57
  | _ => optimizedForward29LayoutSourceAffine0

def optimizedForward29LayoutFactorCoefficientCertificate (i : Fin 58) : Prop :=
  xagAffineConstant (optimizedForward29LayoutSourceAffineAt i)=xagAffineConstant (xagFactorAffine (optimizedForward29LayoutFactorAt i)) ∧
  (∀ j : Fin 217, xagAffineLinear (optimizedForward29LayoutSourceAffineAt i) j=xagAffineLinear (xagFactorAffine (optimizedForward29LayoutFactorAt i)) j)
instance (i : Fin 58) : Decidable (optimizedForward29LayoutFactorCoefficientCertificate i) :=
  inferInstanceAs (Decidable (_ ∧ _))

private theorem optimizedForward29LayoutCoefficientRow0 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨0, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow1 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨1, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow2 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨2, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow3 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨3, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow4 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨4, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow5 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨5, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow6 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨6, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow7 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨7, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow8 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨8, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow9 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨9, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow10 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨10, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow11 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨11, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow12 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨12, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow13 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨13, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow14 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨14, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow15 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨15, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow16 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨16, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow17 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨17, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow18 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨18, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow19 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨19, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow20 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨20, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow21 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨21, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow22 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨22, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow23 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨23, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow24 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨24, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow25 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨25, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow26 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨26, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow27 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨27, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow28 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨28, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow29 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨29, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow30 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨30, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow31 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨31, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow32 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨32, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow33 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨33, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow34 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨34, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow35 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨35, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow36 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨36, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow37 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨37, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow38 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨38, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow39 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨39, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow40 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨40, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow41 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨41, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow42 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨42, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow43 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨43, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow44 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨44, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow45 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨45, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow46 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨46, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow47 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨47, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow48 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨48, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow49 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨49, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow50 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨50, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow51 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨51, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow52 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨52, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow53 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨53, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow54 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨54, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow55 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨55, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow56 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨56, by decide⟩ := by
  decide +kernel

private theorem optimizedForward29LayoutCoefficientRow57 :
    optimizedForward29LayoutFactorCoefficientCertificate ⟨57, by decide⟩ := by
  decide +kernel

theorem optimized_forward29_layout_factor_coefficients : ∀ i : Fin 58, optimizedForward29LayoutFactorCoefficientCertificate i := by
  refine Fin.cases optimizedForward29LayoutCoefficientRow0 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow1 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow2 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow3 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow4 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow5 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow6 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow7 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow8 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow9 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow10 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow11 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow12 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow13 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow14 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow15 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow16 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow17 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow18 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow19 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow20 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow21 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow22 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow23 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow24 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow25 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow26 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow27 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow28 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow29 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow30 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow31 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow32 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow33 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow34 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow35 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow36 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow37 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow38 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow39 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow40 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow41 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow42 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow43 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow44 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow45 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow46 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow47 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow48 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow49 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow50 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow51 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow52 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow53 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow54 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow55 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow56 ?_
  refine Fin.cases optimizedForward29LayoutCoefficientRow57 ?_
  exact fun i => Fin.elim0 i

theorem optimized_forward29_layout_factor_source_affine_eval (i : Fin 58) (z : Assignment 217) :
    affineEval (optimizedForward29LayoutSourceAffineAt i) z=affineEval (xagFactorAffine (optimizedForward29LayoutFactorAt i)) z := by
  have h := optimized_forward29_layout_factor_coefficients i
  exact xag_affine_coefficient_extensional _ _ h.1 h.2 z

def optimizedForward29LayoutCache : List (XagMaterializedFactor 217) :=
  [optimizedForward29LayoutFactor0, optimizedForward29LayoutFactor1, optimizedForward29LayoutFactor2, optimizedForward29LayoutFactor3, optimizedForward29LayoutFactor4, optimizedForward29LayoutFactor5, optimizedForward29LayoutFactor6, optimizedForward29LayoutFactor7, optimizedForward29LayoutFactor8, optimizedForward29LayoutFactor9, optimizedForward29LayoutFactor10, optimizedForward29LayoutFactor11, optimizedForward29LayoutFactor12, optimizedForward29LayoutFactor13, optimizedForward29LayoutFactor14, optimizedForward29LayoutFactor15, optimizedForward29LayoutFactor16, optimizedForward29LayoutFactor17, optimizedForward29LayoutFactor18, optimizedForward29LayoutFactor19, optimizedForward29LayoutFactor20, optimizedForward29LayoutFactor21, optimizedForward29LayoutFactor22, optimizedForward29LayoutFactor23, optimizedForward29LayoutFactor24, optimizedForward29LayoutFactor25, optimizedForward29LayoutFactor26, optimizedForward29LayoutFactor27, optimizedForward29LayoutFactor28, optimizedForward29LayoutFactor29, optimizedForward29LayoutFactor30, optimizedForward29LayoutFactor31, optimizedForward29LayoutFactor32, optimizedForward29LayoutFactor33, optimizedForward29LayoutFactor34, optimizedForward29LayoutFactor35, optimizedForward29LayoutFactor36, optimizedForward29LayoutFactor37, optimizedForward29LayoutFactor38, optimizedForward29LayoutFactor39, optimizedForward29LayoutFactor40, optimizedForward29LayoutFactor41, optimizedForward29LayoutFactor42, optimizedForward29LayoutFactor43, optimizedForward29LayoutFactor44, optimizedForward29LayoutFactor45, optimizedForward29LayoutFactor46, optimizedForward29LayoutFactor47, optimizedForward29LayoutFactor48, optimizedForward29LayoutFactor49, optimizedForward29LayoutFactor50, optimizedForward29LayoutFactor51, optimizedForward29LayoutFactor52, optimizedForward29LayoutFactor53, optimizedForward29LayoutFactor54, optimizedForward29LayoutFactor55, optimizedForward29LayoutFactor56]

def optimizedForward29LayoutGates : List (XagFactoredGate 217) :=
  [
    ⟨optimizedForward29LayoutFactor0, optimizedForward29LayoutFactor1, ⟨16,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor2, optimizedForward29LayoutFactor3, ⟨17,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor4, optimizedForward29LayoutFactor5, ⟨28,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor6, optimizedForward29LayoutFactor7, ⟨38,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor8, optimizedForward29LayoutFactor9, ⟨39,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor57, optimizedForward29LayoutFactor10, ⟨40,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor11, optimizedForward29LayoutFactor12, ⟨41,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor13, optimizedForward29LayoutFactor14, ⟨42,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor15, optimizedForward29LayoutFactor16, ⟨43,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor17, optimizedForward29LayoutFactor18, ⟨44,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor19, optimizedForward29LayoutFactor20, ⟨18,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor21, optimizedForward29LayoutFactor22, ⟨19,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor23, optimizedForward29LayoutFactor24, ⟨20,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor25, optimizedForward29LayoutFactor26, ⟨21,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor27, optimizedForward29LayoutFactor28, ⟨22,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor29, optimizedForward29LayoutFactor30, ⟨23,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor31, optimizedForward29LayoutFactor32, ⟨24,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor33, optimizedForward29LayoutFactor34, ⟨25,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor35, optimizedForward29LayoutFactor36, ⟨26,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor37, optimizedForward29LayoutFactor38, ⟨27,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor39, optimizedForward29LayoutFactor40, ⟨29,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor41, optimizedForward29LayoutFactor42, ⟨30,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor43, optimizedForward29LayoutFactor44, ⟨31,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor45, optimizedForward29LayoutFactor46, ⟨32,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor47, optimizedForward29LayoutFactor48, ⟨33,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor49, optimizedForward29LayoutFactor50, ⟨34,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor51, optimizedForward29LayoutFactor52, ⟨35,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor53, optimizedForward29LayoutFactor54, ⟨36,by decide⟩⟩,
    ⟨optimizedForward29LayoutFactor55, optimizedForward29LayoutFactor56, ⟨37,by decide⟩⟩
  ]

theorem optimized_forward29_layout_source_cache_coverage : XagFactoredGatesCovered optimizedForward29LayoutCache optimizedForward29LayoutGates := by
  simp [XagFactoredGatesCovered,optimizedForward29LayoutCache,optimizedForward29LayoutGates,optimizedForward29LayoutFactor57]

theorem optimized_forward29_layout_source_atom_nonnegative (z : Assignment 217) (hc : XagFactorCacheValid optimizedForward29LayoutCache z) :
    0 ≤ termsEval (xagFactoredAtomTerms optimizedForward29LayoutGates) z := by
  exact xag_factored_atom_nonnegative optimizedForward29LayoutCache optimizedForward29LayoutGates z optimized_forward29_layout_source_cache_coverage hc

theorem optimized_forward29_layout_source_atom_zero_iff (z : Assignment 217) (hc : XagFactorCacheValid optimizedForward29LayoutCache z) :
    termsEval (xagFactoredAtomTerms optimizedForward29LayoutGates) z=0 ↔
      ∀ g ∈ optimizedForward29LayoutGates, z g.output=(xagFactorParity g.left z && xagFactorParity g.right z) := by
  exact xag_factored_atom_zero_iff optimizedForward29LayoutCache optimizedForward29LayoutGates z optimized_forward29_layout_source_cache_coverage hc

end CryptoQUBO
