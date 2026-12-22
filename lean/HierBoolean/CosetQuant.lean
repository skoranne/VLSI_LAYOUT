/-
  HierBoolean/CosetQuant.lean
  Pattern grouping of top-level shapes, cosets and quantization (HPLAN H11).

  Question: top-level shapes (power rails, straps) are re-cut into new cells ("ideal" hierarchy),
  and so are repeated groups of placed cells.  When do two such cells meet in the same relative
  position often enough for a hierarchical operation to share its work, and what does
  quantizing the placement buy?

  Model: the placement group is Z^2 (translations in database units).  A region is a predicate
  on Z^2.  `Stab T` is the set of translations that leave T unchanged.

  Results (plain Lean 4 core, no Mathlib, no `sorry`):
    1. `stab_zero`, `stab_add`, `stab_neg`, `stab_zsmul`, `stab_lat`: Stab T is a subgroup; two
       axis periods generate a lattice inside it.
    2. `ctx_coset_iff`: a cell placed at g and at g' sees the same T  iff  g' - g is in Stab T.
       Variants of a cell against T are exactly the cosets of Stab T that its placements meet
       (`variant_shared`, `variant_split`); with a bounded window the classes can only merge
       (`ctxW_coset`, `ctxW_free`).
    3. `site_classes`: placements on a site lattice s x r against a pattern of period
       (s*m) x (r*n) fall in at most m*n classes; `sky130hd_classes`: 59 * 10 for pdngen's grid.
       `phase_iff`: on a lattice that does not divide the period the count is period / gcd,
       exactly.
    4. `jitter_classes`, `jitter_split`: a placement error e moves a cell to another coset
       unless e is itself a period; each error value adds its own m*n classes.
    5. `recut`, `recut_unique`: a pattern with periods a, b is the a x b array of its unit cell,
       and the array elements do not overlap.  `bool_unit`: a Boolean of two patterns with a
       common lattice is the array of the Boolean of the two unit cells (one evaluation).
       `inter_lcm`: the common lattice of two pitches is their lcm.
    6. `pair_double_coset`: the result of two placed cells depends on their relative offset
       only up to Stab Q1 + Stab Q4.
    7. `quantized_one_variant`: placements on the stabiliser lattice share one variant;
       `pad_cost`: moving an origin up to the next lattice point costs less than one period.
       `snap_err`, `snap_jitter`: rounding to the lattice moves a placement by at most half a
       pitch and removes an error smaller than that.
    8. `colour_swap`: a translation that exchanges the two supply nets is a period of the
       geometry and its double is a period of each net (subgroup of index 2).
-/
namespace HierBoolean.Coset

abbrev V := Int × Int
abbrev Rgn := V → Prop

/-- T seen from a cell placed at g (pull-back into the cell's coordinates). -/
def ctx (T : Rgn) (g : V) : Rgn := fun q => T (q.1 + g.1, q.2 + g.2)
/-- T moved by g. -/
def tr (g : V) (T : Rgn) : Rgn := fun p => T (p.1 - g.1, p.2 - g.2)
/-- h is a period of T. -/
def Stab (T : Rgn) (h : V) : Prop := ∀ p : V, T (p.1 + h.1, p.2 + h.2) ↔ T p

theorem T_congr (T : Rgn) {a b c d : Int} (h1 : a = c) (h2 : b = d) : T (a, b) ↔ T (c, d) := by
  subst h1; subst h2; exact Iff.rfl

/-- Closes coordinate equalities. -/
macro "pt" : tactic =>
  `(tactic| first | omega | (dsimp only <;> omega) | (dsimp only <;> grind) | grind)

/-! ## 1. The stabiliser is a subgroup -/

theorem stab_zero (T : Rgn) : Stab T (0, 0) := fun p =>
  T_congr T (c := p.1) (d := p.2) (by pt) (by pt)

theorem stab_add {T : Rgn} {h k : V} (hh : Stab T h) (hk : Stab T k) :
    Stab T (h.1 + k.1, h.2 + k.2) := fun p =>
  (T_congr T (by pt) (by pt)).trans ((hh (p.1 + k.1, p.2 + k.2)).trans (hk p))

theorem stab_neg {T : Rgn} {h : V} (hh : Stab T h) : Stab T (-h.1, -h.2) := fun p =>
  (T_congr T (by pt) (by pt)).trans
    ((hh (p.1 - h.1, p.2 - h.2)).symm.trans (T_congr T (c := p.1) (d := p.2) (by pt) (by pt)))

theorem stab_nsmul {T : Rgn} {h : V} (hh : Stab T h) :
    ∀ n : Nat, Stab T ((n : Int) * h.1, (n : Int) * h.2)
  | 0 => fun p => T_congr T (c := p.1) (d := p.2) (by pt) (by pt)
  | n + 1 => fun p =>
      (T_congr T (by pt) (by pt)).trans (stab_add (stab_nsmul hh n) hh p)

theorem stab_zsmul {T : Rgn} {h : V} (hh : Stab T h) (k : Int) : Stab T (k * h.1, k * h.2) := by
  obtain ⟨n, rfl | rfl⟩ := Int.eq_nat_or_neg k
  · exact stab_nsmul hh n
  · intro p
    exact (T_congr T (by pt) (by pt)).trans (stab_neg (stab_nsmul hh n) p)

/-- Two axis periods a, b generate the lattice aZ x bZ of periods. -/
theorem stab_lat {T : Rgn} {a b : Int} (ha : Stab T (a, 0)) (hb : Stab T (0, b)) (i j : Int) :
    Stab T (a * i, b * j) := fun p =>
  (T_congr T (by pt) (by pt)).trans (stab_add (stab_zsmul ha i) (stab_zsmul hb j) p)

theorem stab_op (f : Prop → Prop → Prop) {T1 T2 : Rgn} {h : V} (h1 : Stab T1 h)
    (h2 : Stab T2 h) : Stab (fun p => f (T1 p) (T2 p)) h := by
  intro p
  show f (T1 _) (T2 _) ↔ f (T1 p) (T2 p)
  rw [propext (h1 p), propext (h2 p)]

/-! ## 2. Variants are cosets -/

/-- The context of a placement is a function of its coset, and of nothing less. -/
theorem ctx_coset_iff (T : Rgn) (g g' : V) :
    ctx T g = ctx T g' ↔ Stab T (g'.1 - g.1, g'.2 - g.2) := by
  constructor
  · intro h p
    have e : T (p.1 - g.1 + g.1, p.2 - g.2 + g.2) = T (p.1 - g.1 + g'.1, p.2 - g.2 + g'.2) :=
      congrFun h (p.1 - g.1, p.2 - g.2)
    exact (T_congr T (by pt) (by pt)).trans
      ((iff_of_eq e).symm.trans (T_congr T (c := p.1) (d := p.2) (by pt) (by pt)))
  · intro h
    funext q
    exact propext ((T_congr T (by pt) (by pt)).trans (h (q.1 + g.1, q.2 + g.2))).symm

/-- Whatever the engine computes for a cell from its context is shared inside a coset. -/
theorem variant_shared {α : Type} (F : Rgn → α) (T : Rgn) {g g' : V}
    (h : Stab T (g'.1 - g.1, g'.2 - g.2)) : F (ctx T g) = F (ctx T g') := by
  rw [(ctx_coset_iff T g g').mpr h]

/-- Two placements in different cosets see different patterns. -/
theorem variant_split (T : Rgn) {g g' : V} (h : ¬ Stab T (g'.1 - g.1, g'.2 - g.2)) :
    ctx T g ≠ ctx T g' := fun e => h ((ctx_coset_iff T g g').mp e)

/-- Context clipped to the cell's window W (its footprint, or footprint plus halo). -/
def ctxW (T W : Rgn) (g : V) : Rgn := fun q => W q ∧ ctx T g q

theorem ctxW_coset (T W : Rgn) {g g' : V} (h : Stab T (g'.1 - g.1, g'.2 - g.2)) :
    ctxW T W g = ctxW T W g' := by
  unfold ctxW; rw [(ctx_coset_iff T g g').mpr h]

/-- All placements whose window misses the pattern form one class, whatever their cosets:
    the coset count is an upper bound on the variants, not their number. -/
theorem ctxW_free (T W : Rgn) {g g' : V} (h : ∀ q, W q → ¬ ctx T g q)
    (h' : ∀ q, W q → ¬ ctx T g' q) : ctxW T W g = ctxW T W g' := by
  funext q; apply propext; constructor
  · rintro ⟨hw, ht⟩; exact absurd ht (h q hw)
  · rintro ⟨hw, ht⟩; exact absurd ht (h' q hw)

/-! ## 3. Counting cosets on a placement lattice -/

theorem ctx_site {T : Rgn} {a b s r m n : Int} (ha : Stab T (a, 0)) (hb : Stab T (0, b))
    (hs : a = s * m) (hr : b = r * n) (i j : Int) :
    ctx T (s * i, r * j) = ctx T (s * (i % m), r * (j % n)) := by
  apply (ctx_coset_iff T _ _).mpr
  intro p
  have e1 := Int.emod_def i m
  have e2 := Int.emod_def j n
  subst hs; subst hr
  refine (T_congr T ?_ ?_).trans (stab_lat ha hb (-(i / m)) (-(j / n)) p)
  · dsimp only; rw [e1]; grind
  · dsimp only; rw [e2]; grind

/-- Cells on a site lattice s x r against a pattern of period (s*m) x (r*n): at most m*n
    contexts, whatever the number of placements. -/
theorem site_classes {T : Rgn} {a b s r m n : Int} (ha : Stab T (a, 0)) (hb : Stab T (0, b))
    (hs : a = s * m) (hr : b = r * n) (hm : 0 < m) (hn : 0 < n) (i j : Int) :
    ∃ i' j', 0 ≤ i' ∧ i' < m ∧ 0 ≤ j' ∧ j' < n ∧
      ctx T (s * i, r * j) = ctx T (s * i', r * j') :=
  ⟨i % m, j % n, Int.emod_nonneg _ (by omega), Int.emod_lt_of_pos _ hm,
    Int.emod_nonneg _ (by omega), Int.emod_lt_of_pos _ hn, ctx_site ha hb hs hr i j⟩

/-- pdngen's SKY130HD grid (met4 pitch 27.14 um = 59 sites, met5 pitch 27.2 um = 10 rows)
    against the unithd site lattice 0.46 x 2.72 um: 590 contexts per master at most. -/
theorem sky130hd_classes {T : Rgn} (ha : Stab T (27140, 0)) (hb : Stab T (0, 27200))
    (i j : Int) :
    ∃ i' j', 0 ≤ i' ∧ i' < 59 ∧ 0 ≤ j' ∧ j' < 10 ∧
      ctx T (460 * i, 2720 * j) = ctx T (460 * i', 2720 * j') :=
  site_classes ha hb (by decide) (by decide) (by decide) (by decide) i j

/-- The JuliaXLS mesh (one net every 27.6 / 27.2 um, so 55.2 / 54.4 um per net). -/
theorem juliaxls_classes {T : Rgn} (ha : Stab T (55200, 0)) (hb : Stab T (0, 54400))
    (i j : Int) :
    ∃ i' j', 0 ≤ i' ∧ i' < 120 ∧ 0 ≤ j' ∧ j' < 20 ∧
      ctx T (460 * i, 2720 * j) = ctx T (460 * i', 2720 * j') :=
  site_classes ha hb (by decide) (by decide) (by decide) (by decide) i j

/-- Exact count in one dimension.  Placement pitch g*t, pattern period g*m, t and m coprime
    (Bezout u, v): placements i and j are in the same coset iff i = j mod m.  So the m cosets
    are all met, and m = period / gcd(pitch, period). -/
theorem phase_iff {g t m u v : Int} (hg : 0 < g) (hbez : u * t + v * m = 1) (i j : Int) :
    (g * t * i) % (g * m) = (g * t * j) % (g * m) ↔ i % m = j % m := by
  rw [Int.emod_eq_emod_iff_emod_sub_eq_zero, Int.emod_eq_emod_iff_emod_sub_eq_zero,
    ← Int.dvd_iff_emod_eq_zero, ← Int.dvd_iff_emod_eq_zero]
  have e : g * t * i - g * t * j = g * (t * (i - j)) := by grind
  rw [e, Int.mul_dvd_mul_iff_left (by omega)]
  constructor
  · rintro ⟨c, hc⟩
    refine ⟨u * c + v * (i - j), ?_⟩
    have h1 : i - j = (u * t + v * m) * (i - j) := by rw [hbez, Int.one_mul]
    have h2 : (u * t + v * m) * (i - j) = u * (t * (i - j)) + v * m * (i - j) := by grind
    rw [h1, h2, hc]; grind
  · intro h; exact Int.dvd_trans h (Int.dvd_mul_left _ _)

/-- The strap geometry repeats every 13.57 um (both nets), which is 29.5 sites: cells on the
    site lattice still meet 59 phases, not 29.5.  Pitch 460 = 230*2, period 13570 = 230*59. -/
theorem strap_site_phases (i j : Int) :
    (460 * i) % 13570 = (460 * j) % 13570 ↔ i % 59 = j % 59 :=
  phase_iff (g := 230) (t := 2) (m := 59) (u := -29) (v := 1) (by decide) (by decide) i j

/-- Wires on the met1 track lattice (0.34 um) against the 13.57 um strap period: 1357 phases. -/
theorem strap_track_phases (i j : Int) :
    (340 * i) % 13570 = (340 * j) % 13570 ↔ i % 1357 = j % 1357 :=
  phase_iff (g := 10) (t := 34) (m := 1357) (u := -439) (v := 11) (by decide) (by decide) i j

/-! ## 4. Placement error (jitter) -/

theorem ctx_shift (T : Rgn) (g e : V) : ctx T (g.1 + e.1, g.2 + e.2) = ctx (ctx T e) g := by
  funext q
  exact propext (T_congr T (by pt) (by pt))

theorem stab_ctx {T : Rgn} {h : V} (hh : Stab T h) (e : V) : Stab (ctx T e) h := fun p =>
  (T_congr T (by pt) (by pt)).trans (hh (p.1 + e.1, p.2 + e.2))

/-- Every error value e brings its own m*n classes: with |J| error values the bound is
    |J| * m * n. -/
theorem jitter_classes {T : Rgn} {a b s r m n : Int} (ha : Stab T (a, 0)) (hb : Stab T (0, b))
    (hs : a = s * m) (hr : b = r * n) (hm : 0 < m) (hn : 0 < n) (e : V) (i j : Int) :
    ∃ i' j', 0 ≤ i' ∧ i' < m ∧ 0 ≤ j' ∧ j' < n ∧
      ctx T (s * i + e.1, r * j + e.2) = ctx T (s * i' + e.1, r * j' + e.2) := by
  obtain ⟨i', j', h1, h2, h3, h4, h5⟩ :=
    site_classes (stab_ctx ha e) (stab_ctx hb e) hs hr hm hn i j
  refine ⟨i', j', h1, h2, h3, h4, ?_⟩
  have := ctx_shift T (s * i, r * j) e
  have := ctx_shift T (s * i', r * j') e
  simp_all

/-- An error that is not a period makes a new variant: a 1 nm rounding error is enough. -/
theorem jitter_split (T : Rgn) (g e : V) (h : ¬ Stab T e) :
    ctx T g ≠ ctx T (g.1 + e.1, g.2 + e.2) := by
  apply variant_split
  intro hs
  exact h (fun p => (T_congr T (by pt) (by pt)).trans (hs p))

/-- Rounding to the nearest multiple of q. -/
def snap (q x : Int) : Int := q * ((x + q / 2) / q)

theorem snap_dvd (q x : Int) : q ∣ snap q x := ⟨_, rfl⟩

/-- Snapping moves a coordinate by at most half a pitch: it changes the layout. -/
theorem snap_err {q : Int} (hq : 0 < q) (x : Int) :
    snap q x - x ≤ q / 2 ∧ x - snap q x ≤ q - 1 - q / 2 := by
  unfold snap
  have h1 := Int.emod_def (x + q / 2) q
  have h2 := Int.emod_nonneg (x + q / 2) (by omega : q ≠ 0)
  have h3 := Int.emod_lt_of_pos (x + q / 2) hq
  omega

/-- Snapping removes an error smaller than half a pitch. -/
theorem snap_jitter {q : Int} (hq : 0 < q) (k e : Int) (h1 : -(q / 2) ≤ e)
    (h2 : e < q - q / 2) : snap q (q * k + e) = q * k := by
  unfold snap
  have h := (Int.ediv_emod_unique (a := q * k + e + q / 2) (r := e + q / 2) (q := k) hq).mpr
    ⟨by omega, by omega, by omega⟩
  rw [h.1]

/-! ## 5. Re-cutting a periodic pattern into a cell and an array -/

def Win (a b : Int) (q : V) : Prop := 0 ≤ q.1 ∧ q.1 < a ∧ 0 ≤ q.2 ∧ q.2 < b
/-- The new cell: the pattern inside one period. -/
def unitCell (a b : Int) (T : Rgn) : Rgn := fun q => Win a b q ∧ T q
/-- The a x b array of U. -/
def arr (a b : Int) (U : Rgn) : Rgn := fun p => ∃ i j : Int, U (p.1 - a * i, p.2 - b * j)

/-- "Top shapes == cell x layer x placement": the pattern is the array of its unit cell. -/
theorem recut {T : Rgn} {a b : Int} (ha : 0 < a) (hb : 0 < b) (h1 : Stab T (a, 0))
    (h2 : Stab T (0, b)) : arr a b (unitCell a b T) = T := by
  funext p; apply propext; constructor
  · rintro ⟨i, j, _, hT⟩
    exact (T_congr T (c := p.1) (d := p.2) (by pt) (by pt)).mp
      ((stab_lat h1 h2 i j (p.1 - a * i, p.2 - b * j)).mpr hT)
  · intro hT
    have e1 := Int.emod_def p.1 a
    have e2 := Int.emod_def p.2 b
    have n1 := Int.emod_nonneg p.1 (by omega : a ≠ 0)
    have n2 := Int.emod_nonneg p.2 (by omega : b ≠ 0)
    have l1 := Int.emod_lt_of_pos p.1 ha
    have l2 := Int.emod_lt_of_pos p.2 hb
    refine ⟨p.1 / a, p.2 / b, ⟨by pt, by pt, by pt, by pt⟩, ?_⟩
    exact (stab_lat h1 h2 (p.1 / a) (p.2 / b) (p.1 - a * (p.1 / a), p.2 - b * (p.2 / b))).mp
      ((T_congr T (a := p.1) (b := p.2) (by pt) (by pt)).mp hT)

/-- The array elements do not overlap: every point lies in exactly one element. -/
theorem recut_unique {a b : Int} (ha : 0 < a) (hb : 0 < b) {p : V} {i j i' j' : Int}
    (h : Win a b (p.1 - a * i, p.2 - b * j)) (h' : Win a b (p.1 - a * i', p.2 - b * j')) :
    i = i' ∧ j = j' := by
  obtain ⟨x0, x1, y0, y1⟩ := h
  obtain ⟨x0', x1', y0', y1'⟩ := h'
  have e1 := ((Int.ediv_emod_unique (a := p.1) (r := p.1 - a * i) (q := i) ha).mpr
    ⟨by omega, x0, x1⟩).1
  have e1' := ((Int.ediv_emod_unique (a := p.1) (r := p.1 - a * i') (q := i') ha).mpr
    ⟨by omega, x0', x1'⟩).1
  have e2 := ((Int.ediv_emod_unique (a := p.2) (r := p.2 - b * j) (q := j) hb).mpr
    ⟨by omega, y0, y1⟩).1
  have e2' := ((Int.ediv_emod_unique (a := p.2) (r := p.2 - b * j') (q := j') hb).mpr
    ⟨by omega, y0', y1'⟩).1
  exact ⟨e1.symm.trans e1', e2.symm.trans e2'⟩

/-- Two patterns on a common lattice ("placed exactly on top"): any pointwise operation of
    them is the array of the operation of the two unit cells.  One evaluation. -/
theorem bool_unit (f : Prop → Prop → Prop) {T1 T2 : Rgn} {a b : Int} (ha : 0 < a) (hb : 0 < b)
    (h1a : Stab T1 (a, 0)) (h1b : Stab T1 (0, b)) (h2a : Stab T2 (a, 0)) (h2b : Stab T2 (0, b)) :
    (fun p => f (T1 p) (T2 p)) =
      arr a b (fun q => Win a b q ∧ f (unitCell a b T1 q) (unitCell a b T2 q)) := by
  have e : (fun q => Win a b q ∧ f (unitCell a b T1 q) (unitCell a b T2 q)) =
      unitCell a b (fun p => f (T1 p) (T2 p)) := by
    funext q; apply propext
    have key : Win a b q → (f (unitCell a b T1 q) (unitCell a b T2 q) ↔ f (T1 q) (T2 q)) := by
      intro hw
      have e1 : unitCell a b T1 q = T1 q := propext ⟨fun h => h.2, fun h => ⟨hw, h⟩⟩
      have e2 : unitCell a b T2 q = T2 q := propext ⟨fun h => h.2, fun h => ⟨hw, h⟩⟩
      rw [e1, e2]
    exact ⟨fun ⟨hw, hf⟩ => ⟨hw, (key hw).mp hf⟩, fun ⟨hw, hf⟩ => ⟨hw, (key hw).mpr hf⟩⟩
  rw [e, recut ha hb (stab_op f h1a h2a) (stab_op f h1b h2b)]

/-- The common lattice of two pitches is their lcm: in integer coordinates two patterns are
    always commensurate, the question is only how large the common cell is. -/
theorem inter_lcm (a b x : Int) : (a ∣ x ∧ b ∣ x) ↔ ((Int.lcm a b : Nat) : Int) ∣ x := by
  constructor
  · rintro ⟨h1, h2⟩
    exact Int.ofNat_dvd_left.mpr (Int.lcm_dvd (Int.dvd_natAbs.mpr h1) (Int.dvd_natAbs.mpr h2))
  · intro h
    exact ⟨Int.dvd_trans (Int.dvd_lcm_left a b) h, Int.dvd_trans (Int.dvd_lcm_right a b) h⟩

/-- Site pitch and strap geometry period: common period 27.14 um (two straps, 59 sites). -/
theorem site_strap_lcm : Int.lcm 460 13570 = 27140 := by decide
/-- A strap pitch that is not a multiple of the site pitch, e.g. 27.2 um: the common period is
    625.6 um, 1360 site phases instead of 59. -/
theorem site_strap_lcm_bad : Int.lcm 460 27200 = 625600 ∧ 625600 = 460 * 1360 := by decide

/-! ## 6. Two placed cells: relative offsets up to both stabilisers -/

/-- Q1 at the origin, Q4 at offset d.  Changing d by a period of Q4 changes nothing; changing it
    by a period s1 of Q1 gives the same result cell moved by s1.  Distinct results up to
    placement correspond to cosets of Stab Q1 + Stab Q4 among the relative offsets. -/
theorem pair_double_coset (f : Prop → Prop → Prop) {Q1 Q4 : Rgn} {s1 s4 : V}
    (h1 : Stab Q1 s1) (h4 : Stab Q4 s4) (d : V) :
    (fun p => f (Q1 p) (tr (d.1 + s1.1 + s4.1, d.2 + s1.2 + s4.2) Q4 p)) =
      tr s1 (fun p => f (Q1 p) (tr d Q4 p)) := by
  funext p
  have e1 : Q1 p = Q1 (p.1 - s1.1, p.2 - s1.2) :=
    propext ((T_congr Q1 (a := p.1) (b := p.2) (by pt) (by pt)).trans
      (h1 (p.1 - s1.1, p.2 - s1.2)))
  have e4 : Q4 (p.1 - (d.1 + s1.1 + s4.1), p.2 - (d.2 + s1.2 + s4.2)) =
      Q4 (p.1 - s1.1 - d.1, p.2 - s1.2 - d.2) :=
    propext ((h4 (p.1 - (d.1 + s1.1 + s4.1), p.2 - (d.2 + s1.2 + s4.2))).symm.trans
      (T_congr Q4 (by pt) (by pt)))
  show f (Q1 p) (Q4 (p.1 - (d.1 + s1.1 + s4.1), p.2 - (d.2 + s1.2 + s4.2))) =
    f (Q1 (p.1 - s1.1, p.2 - s1.2)) (Q4 (p.1 - s1.1 - d.1, p.2 - s1.2 - d.2))
  rw [e4, ← e1]

/-! ## 7. Quantization -/

/-- Placements on the stabiliser lattice all share one variant. -/
theorem quantized_one_variant {α : Type} (F : Rgn → α) {T : Rgn} {a b : Int}
    (ha : Stab T (a, 0)) (hb : Stab T (0, b)) (i j i' j' : Int) :
    F (ctx T (a * i, b * j)) = F (ctx T (a * i', b * j')) := by
  apply variant_shared
  intro p
  exact (T_congr T (by pt) (by pt)).trans (stab_lat ha hb (i' - i) (j' - j) p)

/-- Next lattice point at or above x. -/
def pad (q x : Int) : Int := q * ((x + q - 1) / q)

/-- Moving an origin up to the lattice costs less than one period per axis. -/
theorem pad_cost {q : Int} (hq : 0 < q) (x : Int) : x ≤ pad q x ∧ pad q x < x + q := by
  unfold pad
  have h1 := Int.emod_def (x + q - 1) q
  have h2 := Int.emod_nonneg (x + q - 1) (by omega : q ≠ 0)
  have h3 := Int.emod_lt_of_pos (x + q - 1) hq
  omega

/-! ## 8. Two nets: the colour subgroup -/

/-- A translation that exchanges the two supply nets is a period of their union, and twice
    it is a period of each net: the net-preserving periods have index 2 in the geometric
    ones.  (pdngen: (13.57, 13.6) um exchanges VPWR and VGND.) -/
theorem colour_swap {P G : Rgn} {h : V} (hp : ∀ p, P (p.1 + h.1, p.2 + h.2) ↔ G p)
    (hg : ∀ p, G (p.1 + h.1, p.2 + h.2) ↔ P p) :
    Stab (fun p => P p ∨ G p) h ∧ Stab P (h.1 + h.1, h.2 + h.2) := by
  refine ⟨fun p => ?_, fun p => ?_⟩
  · show (P _ ∨ G _) ↔ (P p ∨ G p)
    rw [propext (hp p), propext (hg p)]; exact Or.comm
  · exact (T_congr P (by pt) (by pt)).trans ((hp (p.1 + h.1, p.2 + h.2)).trans (hg p))

end HierBoolean.Coset
