/-
  HierBoolean/Prune.lean
  The pruning arithmetic of the hierarchical engine (src/db/hier_topo.cpp), proven.
  PolyEngine.lean assumes two things about the C++ code: gather() finds every foreign box that
  meets a footprint, and the bbox() hulls contain each cell's geometry.  Both rest on the integer
  arithmetic proven here, transcribed from the C++ (no `sorry`):
    * `fdiv` / `cdiv` (floor / ceil division, C++ `/` applied only to nonnegative operands,
      where it equals `Int.ediv`): `fdiv_spec`, `cdiv_spec`.
    * `range1`, the lattice index range of `HT::elems`.  `range1_correct`: index k of an array
      of n is returned iff k*step lies in [lo, hi].  So no array element whose bbox meets the
      window is skipped (`elems_complete`).
    * bbox() hulls only the 4 corner elements of an array.  `array_corners`: every element's
      translate lies between the corner translates, so the hull of the corners contains the
      whole array.
    * inv_window: closed-box contact is invariant under every D4 x Z^2 box map (`covl_iso`), so
      testing child bboxes against T^-1(window) in child coordinates is exact.
-/
import HierBoolean.PolyEngine

namespace HierBoolean.PolyTopo

/-- C++ `fdiv` (d > 0). -/
def fdiv (a d : Int) : Int := if 0 ≤ a then a / d else -((-a + d - 1) / d)
/-- C++ `cdiv` (d > 0). -/
def cdiv (a d : Int) : Int := if 0 ≤ a then (a + d - 1) / d else -((-a) / d)

theorem fdiv_spec {a d : Int} (hd : 0 < d) (k : Int) : k ≤ fdiv a d ↔ k * d ≤ a := by
  unfold fdiv
  split
  · exact Int.le_ediv_iff_mul_le hd
  · have e : (-k + 1) * d = -(k * d) + d := by rw [Int.add_mul, Int.neg_mul, Int.one_mul]
    constructor
    · intro h
      have h1 : (-a + d - 1) / d < -k + 1 := by omega
      have := (Int.ediv_lt_iff_lt_mul hd).1 h1
      rw [e] at this; omega
    · intro h
      have h1 : -a + d - 1 < (-k + 1) * d := by rw [e]; omega
      have := (Int.ediv_lt_iff_lt_mul hd).2 h1
      omega

theorem cdiv_spec {a d : Int} (hd : 0 < d) (k : Int) : cdiv a d ≤ k ↔ a ≤ k * d := by
  unfold cdiv
  split
  · have e : (k + 1) * d = k * d + d := by rw [Int.add_mul, Int.one_mul]
    constructor
    · intro h
      have h1 : (a + d - 1) / d < k + 1 := by omega
      have := (Int.ediv_lt_iff_lt_mul hd).1 h1
      rw [e] at this; omega
    · intro h
      have h1 : a + d - 1 < (k + 1) * d := by rw [e]; omega
      have := (Int.ediv_lt_iff_lt_mul hd).2 h1
      omega
  · have e : (-k) * d = -(k * d) := Int.neg_mul k d
    constructor
    · intro h
      have h1 : -k ≤ (-a) / d := by omega
      have := (Int.le_ediv_iff_mul_le hd).1 h1
      rw [e] at this; omega
    · intro h
      have h1 : (-k) * d ≤ -a := by rw [e]; omega
      have := (Int.le_ediv_iff_mul_le hd).2 h1
      omega

def r1lo (lo hi s : Int) : Int := if 0 < s then cdiv lo s else cdiv (-hi) (-s)
def r1hi (lo hi s : Int) : Int := if 0 < s then fdiv hi s else fdiv (-lo) (-s)

/-- C++ `range1(lo, hi, step, n, k0, k1)`; `none` = returns false. -/
def range1 (lo hi s n : Int) : Option (Int × Int) :=
  if s = 0 then (if lo ≤ 0 ∧ 0 ≤ hi ∧ 0 < n then some (0, n - 1) else none)
  else if max (r1lo lo hi s) 0 ≤ min (r1hi lo hi s) (n - 1)
       then some (max (r1lo lo hi s) 0, min (r1hi lo hi s) (n - 1)) else none

theorem r1_key {lo hi s : Int} (hs : s ≠ 0) (k : Int) :
    (lo ≤ k * s ∧ k * s ≤ hi) ↔ (r1lo lo hi s ≤ k ∧ k ≤ r1hi lo hi s) := by
  unfold r1lo r1hi
  split
  · rename_i hp
    rw [cdiv_spec hp, fdiv_spec hp]
  · rename_i hp
    have hn : 0 < -s := by omega
    rw [cdiv_spec hn, fdiv_spec hn]
    have e : k * (-s) = -(k * s) := Int.mul_neg k s
    rw [e]; omega

/-- `range1_correct`: for every index k of an array of n elements, k is in the returned range
    iff lo ≤ k*step ≤ hi. -/
theorem range1_correct (lo hi s n k : Int) (hk0 : 0 ≤ k) (hkn : k < n) :
    (lo ≤ k * s ∧ k * s ≤ hi) ↔ ∃ k0 k1, range1 lo hi s n = some (k0, k1) ∧ k0 ≤ k ∧ k ≤ k1 := by
  by_cases hs : s = 0
  · subst hs
    have e : range1 lo hi 0 n = if lo ≤ 0 ∧ 0 ≤ hi ∧ 0 < n then some (0, n - 1) else none := by
      unfold range1; exact if_pos rfl
    rw [Int.mul_zero, e]
    constructor
    · intro h; refine ⟨0, n - 1, ?_, hk0, by omega⟩; rw [if_pos ⟨h.1, h.2, by omega⟩]
    · rintro ⟨k0, k1, he, _, _⟩
      by_cases hc : lo ≤ 0 ∧ 0 ≤ hi ∧ 0 < n
      · exact ⟨hc.1, hc.2.1⟩
      · rw [if_neg hc] at he; cases he
  · rw [r1_key hs]
    unfold range1
    rw [if_neg hs]
    constructor
    · intro h
      exact ⟨_, _, by rw [if_pos (by omega)], by omega, by omega⟩
    · rintro ⟨k0, k1, he, h0, h1⟩
      split at he
      · simp only [Option.some.injEq, Prod.mk.injEq] at he
        obtain ⟨rfl, rfl⟩ := he; omega
      · exact absurd he (by simp)

/-- `elems_complete` (orthogonal lattice, k moves x): if the element's translated bbox meets the
    closed window, its index passes the x-range test of `HT::elems`. -/
theorem elems_complete (b0x1 b0x2 wx1 wx2 ux n k : Int) (hk0 : 0 ≤ k) (hkn : k < n)
    (hmeet : wx1 ≤ b0x2 + k * ux ∧ b0x1 + k * ux ≤ wx2) :
    ∃ k0 k1, range1 (wx1 - b0x2) (wx2 - b0x1) ux n = some (k0, k1) ∧ k0 ≤ k ∧ k ≤ k1 :=
  (range1_correct _ _ ux n k hk0 hkn).1 ⟨by omega, by omega⟩

theorem mul_between (k n u : Int) (hk0 : 0 ≤ k) (hkn : k ≤ n) (hn : 0 ≤ n) :
    min 0 (n * u) ≤ k * u ∧ k * u ≤ max 0 (n * u) := by
  by_cases hu : 0 ≤ u
  · have h1 : 0 * u ≤ k * u := Int.mul_le_mul_of_nonneg_right hk0 hu
    have h2 : k * u ≤ n * u := Int.mul_le_mul_of_nonneg_right hkn hu
    rw [Int.zero_mul] at h1; omega
  · have hu' : 0 ≤ -u := by omega
    have h1 : 0 * (-u) ≤ k * (-u) := Int.mul_le_mul_of_nonneg_right hk0 hu'
    have h2 : k * (-u) ≤ n * (-u) := Int.mul_le_mul_of_nonneg_right hkn hu'
    rw [Int.zero_mul, Int.mul_neg, Int.mul_neg] at *; omega

/-- `array_corners`: the shift k*u + r*v of element (k, r) of a cols x rows array lies between the
    min and max over the 4 corner elements, so bbox() (which hulls the corner elements only)
    contains every element. -/
theorem array_corners (k r c R u v : Int) (hk : 0 ≤ k ∧ k ≤ c - 1) (hr : 0 ≤ r ∧ r ≤ R - 1)
    (hc : 1 ≤ c) (hR : 1 ≤ R) :
    let s00 := (0 : Int); let s10 := (c - 1) * u; let s01 := (R - 1) * v; let s11 := (c - 1) * u + (R - 1) * v
    min (min s00 s10) (min s01 s11) ≤ k * u + r * v ∧ k * u + r * v ≤ max (max s00 s10) (max s01 s11) := by
  have a := mul_between k (c - 1) u hk.1 hk.2 (by omega)
  have b := mul_between r (R - 1) v hr.1 hr.2 (by omega)
  simp only
  omega

/-- Closed-box contact is invariant under the box maps of every D4 x Z^2 placement, so the
    inv_window test in child coordinates equals the test in root coordinates. -/
def BoxIso.covlInv (T : BoxIso) : Prop := ∀ a b, covl (T.bx a) (T.bx b) ↔ covl a b

theorem covl_rot : rotB.covlInv := fun a b => by simp only [covl, rotB]; omega
theorem covl_mir : mirB.covlInv := fun a b => by simp only [covl, mirB]; omega
theorem covl_tr (x y : Int) : (trB x y).covlInv := fun a b => by simp only [covl, trB]; omega
theorem covl_comp {S T : BoxIso} (hS : S.covlInv) (hT : T.covlInv) : (S.comp T).covlInv :=
  fun a b => (hS _ _).trans (hT a b)

end HierBoolean.PolyTopo
