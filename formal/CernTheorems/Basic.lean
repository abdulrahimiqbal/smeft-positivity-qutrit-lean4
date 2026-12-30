/-
  CernTheorems.Basic
  Exact integer-scaled 4-momentum kinematics (e.g., MeV/keV integer representation)
  for zero-dependency, kernel-checked Lean 4 proofs of physical inequalities and
  invariants extracted from CERN ATLAS and CMS data.
-/

namespace CernTheorems

/-- A relativistic 4-momentum vector (E, px, py, pz) over exact integers (e.g., MeV). -/
structure FourVec where
  E  : Int
  px : Int
  py : Int
  pz : Int
  deriving Repr, DecidableEq

/-- Minkowski inner product p · q = E1*E2 - px1*px2 - py1*py2 - pz1*pz2. -/
def minkowskiDot (p q : FourVec) : Int :=
  p.E * q.E - p.px * q.px - p.py * q.py - p.pz * q.pz

/-- Squared invariant mass m^2 = p · p = E^2 - px^2 - py^2 - pz^2. -/
def invMassSq (p : FourVec) : Int :=
  minkowskiDot p p

/-- Squared transverse energy m_T^2 = E^2 - pz^2. -/
def mTSq (p : FourVec) : Int :=
  p.E * p.E - p.pz * p.pz

/-- Squared transverse momentum p_T^2 = px^2 + py^2. -/
def pTSq (p : FourVec) : Int :=
  p.px * p.px + p.py * p.py

/-- 4-vector addition. -/
def addVec (p q : FourVec) : FourVec :=
  { E := p.E + q.E, px := p.px + q.px, py := p.py + q.py, pz := p.pz + q.pz }

/-- Physical on-shell/timelike-or-null future-directed condition. -/
def IsPhysical (p : FourVec) : Prop :=
  0 ≤ p.E ∧ 0 ≤ invMassSq p

/-- Longitudinal factor appearing in M_12^2 - M_T,12^2: L(p, q) = E1*E2 - pz1*pz2. -/
def longDot (p q : FourVec) : Int :=
  p.E * q.E - p.pz * q.pz

end CernTheorems
