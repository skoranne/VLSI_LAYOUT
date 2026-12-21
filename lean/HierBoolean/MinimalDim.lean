/-
  HierBoolean/MinimalDim.lean
  Minimal promotion for the DIMENSIONAL checks (src/db/hier_min.cpp, hier_dim).  Plain Lean 4
  core, no Mathlib, no `sorry`.  Markers and the pixel model are those of DimCheck.lean.

  The earlier engine kept an occurrence only if no foreign geometry met its hull grown by the
  halo dmax, for all three checks.  The polygon is the right atom, and two of the three checks
  need no halo at all:

  1. WIDTH.  `width_part`, `width_cover`: a WIDTH marker lies inside ONE polygon of A, so the
     markers of a union of parts without edge contact are the union of the markers of the
     parts.  No distance enters.

  2. ENCLOSURE.  `encl_part`, `encl_cover`: an ENCLOSURE marker lies inside one polygon of the
     outer layer and reads the inner layer only on that polygon, so a part without edge contact
     keeps its markers against any view of the inner layer that agrees with it on the part.

  3. SPACE.  `V_view`: a marker anchored at x reads only pixels aligned with x within the
     distance d.  `space_owner`: every SPACE marker starts on a pixel of A, so if A is covered
     by held parts, each with a view of A that is exact within d along the rows and columns
     through its pixels, the markers of the root are those the holders report from their views.
     Only SPACE has a halo, and it is on the polygon, not on the hull of the occurrence.

  4. Plan.  `dim_min_correct` (WIDTH, ENCLOSURE): the induction over the DAG of variants, as
     `MinimalHier.min_correct`.

  5. The engine's box tests.  `gap_iff`: the straight gap test `dx > -halo` between two boxes is
     exactly "a run of fewer than halo free pixels fits between them".
-/
import HierBoolean.DimCheck
import HierBoolean.MinimalHier

namespace HierBoolean.MinimalDim
open HierBoolean.PolyTopo HierBoolean.DimCheck HierBoolean.MinimalHier

theorem aligned_refl (x : Px) : aligned x x := Or.inl rfl
theorem dist_self (x : Px) : dist x x = 0 := by unfold dist; omega

/-- A pixel strictly between the ends of an aligned marker is aligned with the anchor and
    closer to it than the other end. -/
theorem btw_aligned {x y z : Px} (al : aligned x y) (hz : btw x z y) :
    aligned x z ∧ dist x z ≤ dist x y := by
  unfold btw dist at hz; unfold aligned at *; unfold dist
  rcases al with h | h
  · exact ⟨Or.inl (by omega), by omega⟩
  · exact ⟨Or.inr (by omega), by omega⟩

/-! ## SPACE: views and ownership -/

theorem V_view_mp (op : Op) (d : Nat) {R R' : Rgn Px × Rgn Px} {x y : Px}
    (h : ∀ z, aligned x z → dist x z ≤ d → ((R.1 z ↔ R'.1 z) ∧ (R.2 z ↔ R'.2 z)))
    (v : V op d R x y) : V op d R' x y := by
  have hx := h x (aligned_refl x) (by rw [dist_self]; exact Nat.zero_le _)
  cases op with
  | width =>
    obtain ⟨al, h2, hd, nx, ny, hb⟩ := v
    have hy := h y al hd
    exact ⟨al, h2, hd, fun p => nx (hx.1.2 p), fun p => ny (hy.1.2 p),
      fun z hz => (h z (btw_aligned al hz).1 (Nat.le_trans (btw_aligned al hz).2 hd)).1.1 (hb z hz)⟩
  | space =>
    obtain ⟨al, h2, hd, ax, ay, hb⟩ := v
    have hy := h y al hd
    exact ⟨al, h2, hd, hx.1.1 ax, hy.1.1 ay,
      fun z hz p => hb z hz ((h z (btw_aligned al hz).1 (Nat.le_trans (btw_aligned al hz).2 hd)).1.2 p)⟩
  | encl =>
    obtain ⟨al, h1, hd, bx, ox, ny, hb⟩ := v
    have hy := h y al hd
    refine ⟨al, h1, hd, hx.2.1 bx, hx.1.1 ox, fun p => ny (hy.1.2 p), fun z hz => ?_⟩
    have hz' := h z (btw_aligned al hz).1 (Nat.le_trans (btw_aligned al hz).2 hd)
    exact ⟨hz'.1.1 (hb z hz).1, fun p => (hb z hz).2 (hz'.2.2 p)⟩

/-- `V_view`: a marker anchored at x is decided by the pixels aligned with x within distance d. -/
theorem V_view (op : Op) (d : Nat) {R R' : Rgn Px × Rgn Px} {x y : Px}
    (h : ∀ z, aligned x z → dist x z ≤ d → ((R.1 z ↔ R'.1 z) ∧ (R.2 z ↔ R'.2 z))) :
    V op d R x y ↔ V op d R' x y :=
  ⟨V_view_mp op d h, V_view_mp op d (fun z a b => ⟨(h z a b).1.symm, (h z a b).2.symm⟩)⟩

/-- `space_owner`: A is covered by held parts (own_i, view_i); each view is exact within d along
    the rows and columns through the part's pixels.  Then the SPACE markers of the root are the
    markers the holders report: those that start on an own pixel, evaluated in the view. -/
theorem space_owner (d : Nat) (A B : Rgn Px) (ps : List (Rgn Px × Rgn Px))
    (cover : ∀ x, A x ↔ ∃ p, p ∈ ps ∧ p.1 x)
    (view : ∀ p, p ∈ ps → ∀ x, p.1 x → ∀ z, aligned x z → dist x z ≤ d → (A z ↔ p.2 z)) (x y : Px) :
    V .space d (A, B) x y ↔ ∃ p, p ∈ ps ∧ p.1 x ∧ V .space d (p.2, B) x y := by
  constructor
  · intro v
    obtain ⟨p, hp, hx⟩ := (cover x).1 v.2.2.2.1
    exact ⟨p, hp, hx, V_view_mp .space d (R := (A, B)) (R' := (p.2, B)) (fun z a b => ⟨view p hp x hx z a b, Iff.rfl⟩) v⟩
  · rintro ⟨p, hp, hx, v⟩
    exact V_view_mp .space d (R := (p.2, B)) (R' := (A, B)) (fun z a b => ⟨(view p hp x hx z a b).symm, Iff.rfl⟩) v

/-! ## Runs stay inside one polygon -/

/-- The first pixel after x, and the last before y, on an aligned marker of length >= 2. -/
theorem step_first {x y : Px} (al : aligned x y) (h2 : 2 ≤ dist x y) : ∃ z, btw x z y ∧ dist x z = 1 := by
  unfold aligned at al
  rcases al with h | h
  · by_cases hl : x.2 < y.2
    · exact ⟨(x.1, x.2 + 1), by unfold btw dist at *; simp only; omega, by unfold dist at *; simp only; omega⟩
    · exact ⟨(x.1, x.2 - 1), by unfold btw dist at *; simp only; omega, by unfold dist at *; simp only; omega⟩
  · by_cases hl : x.1 < y.1
    · exact ⟨(x.1 + 1, x.2), by unfold btw dist at *; simp only; omega, by unfold dist at *; simp only; omega⟩
    · exact ⟨(x.1 - 1, x.2), by unfold btw dist at *; simp only; omega, by unfold dist at *; simp only; omega⟩

theorem step_last {x y : Px} (al : aligned x y) (h2 : 2 ≤ dist x y) : ∃ z, btw x z y ∧ dist z y = 1 := by
  unfold aligned at al
  rcases al with h | h
  · by_cases hl : x.2 < y.2
    · exact ⟨(y.1, y.2 - 1), by unfold btw dist at *; simp only; omega, by unfold dist at *; simp only; omega⟩
    · exact ⟨(y.1, y.2 + 1), by unfold btw dist at *; simp only; omega, by unfold dist at *; simp only; omega⟩
  · by_cases hl : x.1 < y.1
    · exact ⟨(y.1 - 1, y.2), by unfold btw dist at *; simp only; omega, by unfold dist at *; simp only; omega⟩
    · exact ⟨(y.1 + 1, y.2), by unfold btw dist at *; simp only; omega, by unfold dist at *; simp only; omega⟩

/-- From z (the anchor x, or a pixel of the run) one step towards another pixel z' of the run
    stays on the run. -/
theorem seg_next {x y z z' : Px} (al : aligned x y) (hz : z = x ∨ btw x z y) (hz' : btw x z' y)
    (ne : z ≠ z') : ∃ w, btw x w y ∧ dist z w = 1 ∧ dist w z' + 1 = dist z z' := by
  unfold aligned at al
  rcases al with h | h
  · have e1 : z.1 = z'.1 := by
      rcases hz with e | hb
      · subst e; unfold btw dist at hz'; omega
      · unfold btw dist at hz' hb; omega
    have n2 : z.2 ≠ z'.2 := fun e => ne (Prod.ext e1 e)
    by_cases hl : z.2 < z'.2
    · refine ⟨(z.1, z.2 + 1), ?_, ?_, ?_⟩
      · rcases hz with e | hb
        · subst e; unfold btw dist at *; simp only; omega
        · unfold btw dist at *; simp only; omega
      · unfold dist; simp only; omega
      · unfold dist; simp only; omega
    · refine ⟨(z.1, z.2 - 1), ?_, ?_, ?_⟩
      · rcases hz with e | hb
        · subst e; unfold btw dist at *; simp only; omega
        · unfold btw dist at *; simp only; omega
      · unfold dist; simp only; omega
      · unfold dist; simp only; omega
  · have e2 : z.2 = z'.2 := by
      rcases hz with e | hb
      · subst e; unfold btw dist at hz'; omega
      · unfold btw dist at hz' hb; omega
    have n1 : z.1 ≠ z'.1 := fun e => ne (Prod.ext e e2)
    by_cases hl : z.1 < z'.1
    · refine ⟨(z.1 + 1, z.2), ?_, ?_, ?_⟩
      · rcases hz with e | hb
        · subst e; unfold btw dist at *; simp only; omega
        · unfold btw dist at *; simp only; omega
      · unfold dist; simp only; omega
      · unfold dist; simp only; omega
    · refine ⟨(z.1 - 1, z.2), ?_, ?_, ?_⟩
      · rcases hz with e | hb
        · subst e; unfold btw dist at *; simp only; omega
        · unfold btw dist at *; simp only; omega
      · unfold dist; simp only; omega
      · unfold dist; simp only; omega

theorem eadj_of_dist1 {z w : Px} (h : dist z w = 1) : pixel.eadj z w := by
  show (z.1 - w.1).natAbs + (z.2 - w.2).natAbs ≤ 1
  unfold dist at h; omega

/-- `run_one_part`: a run of pixels of A1 ∪ A2 (no edge contact between A1 and A2) that has one
    pixel in A1, or starts next to an anchor in A1, lies in A1. -/
theorem run_one_part {A1 A2 : Rgn Px} (nc : ∀ a b, A1 a → A2 b → ¬ pixel.eadj a b) {x y : Px}
    (al : aligned x y) (hU : ∀ z, btw x z y → A1 z ∨ A2 z) :
    ∀ n z z', dist z z' = n → (z = x ∨ btw x z y) → btw x z' y → A1 z → A1 z' := by
  intro n
  induction n with
  | zero =>
    intro z z' h0 _ _ a1
    have e : z = z' := by unfold dist at h0; exact Prod.ext (by omega) (by omega)
    exact e ▸ a1
  | succ n ih =>
    intro z z' hn hz hz' a1
    have ne : z ≠ z' := by
      intro e; rw [e, dist_self] at hn; omega
    obtain ⟨w, hw, h1, hd⟩ := seg_next al hz hz' ne
    have aw : A1 w := by
      rcases hU w hw with p | q
      · exact p
      · exact absurd (eadj_of_dist1 h1) (nc z w a1 q)
    exact ih w z' (by omega) (Or.inr hw) hz' aw

theorem nc_flip {A1 A2 : Rgn Px} (nc : ∀ a b, A1 a → A2 b → ¬ pixel.eadj a b) :
    ∀ a b, A2 a → A1 b → ¬ pixel.eadj a b :=
  fun a b ha hb he => nc b a hb ha (pixel.eadj_symm _ _ he)

/-! ## WIDTH: per polygon, no halo -/

/-- A WIDTH marker of a part stays a marker when a part without edge contact is added. -/
theorem width_out {A1 A2 : Rgn Px} (nc : ∀ a b, A1 a → A2 b → ¬ pixel.eadj a b) (d : Nat) (B B' : Rgn Px)
    {x y : Px} (v : V .width d (A1, B) x y) : V .width d (U A1 A2, B') x y := by
  obtain ⟨al, h2, hd, nx, ny, hb⟩ := v
  obtain ⟨z1, hz1, d1⟩ := step_first al h2
  obtain ⟨z2, hz2, d2⟩ := step_last al h2
  refine ⟨al, h2, hd, fun p => p.elim nx (fun q => ?_), fun p => p.elim ny (fun q => ?_), fun z hz => Or.inl (hb z hz)⟩
  · exact nc z1 x (hb z1 hz1) q (pixel.eadj_symm _ _ (eadj_of_dist1 d1))
  · exact nc z2 y (hb z2 hz2) q (eadj_of_dist1 d2)

/-- `width_part`: the WIDTH markers of two parts without edge contact are the union of their
    markers.  No distance: a run of A pixels is 4-connected, so it lies in one polygon. -/
theorem width_part {A1 A2 : Rgn Px} (nc : ∀ a b, A1 a → A2 b → ¬ pixel.eadj a b) (d : Nat) (B : Rgn Px)
    (x y : Px) : V .width d (U A1 A2, B) x y ↔ V .width d (A1, B) x y ∨ V .width d (A2, B) x y := by
  constructor
  · intro v
    obtain ⟨al, h2, hd, nx, ny, hb⟩ := v
    obtain ⟨z0, hz0⟩ := step1 al h2
    rcases hb z0 hz0 with a | a
    · exact Or.inl ⟨al, h2, hd, fun p => nx (Or.inl p), fun p => ny (Or.inl p),
        fun z hz => run_one_part nc al hb _ z0 z rfl (Or.inr hz0) hz a⟩
    · exact Or.inr ⟨al, h2, hd, fun p => nx (Or.inr p), fun p => ny (Or.inr p),
        fun z hz => run_one_part (nc_flip nc) al (fun w hw => (hb w hw).symm) _ z0 z rfl (Or.inr hz0) hz a⟩
  · rintro (v | v)
    · exact width_out nc d B B v
    · have := width_out (nc_flip nc) d B B v
      exact (V_congr .width d (R := (U A2 A1, B)) (R' := (U A1 A2, B)) (fun _ => Or.comm) (fun _ => Iff.rfl) x y).1 this

/-- `width_cover`: WIDTH over a list of parts without edge contact. -/
theorem width_cover (d : Nat) (B : Rgn Px) : ∀ (ps : List (Rgn Px × Rgn Px)), ps.Pairwise (NoContact pixel) →
    ∀ x y, (V .width d ((UL ps).1, B) x y ↔ ∃ p, p ∈ ps ∧ V .width d (p.1, B) x y)
  | [], _, x, y => by
    constructor
    · intro v
      obtain ⟨al, h2, _, _, _, hb⟩ := v
      obtain ⟨z0, hz0⟩ := step1 al h2
      obtain ⟨_, hm, _⟩ := hb z0 hz0
      exact absurd hm (List.not_mem_nil)
    · rintro ⟨_, hm, _⟩; exact absurd hm (List.not_mem_nil)
  | a :: ps, hp, x, y => by
    rw [List.pairwise_cons] at hp
    have h12 : ∀ u v, a.1 u → (UL ps).1 v → ¬ pixel.eadj u v := fun u v hu ⟨b, hb, hv⟩ => hp.1 b hb u v hu hv
    have ih := width_cover d B ps hp.2 x y
    rw [(UL_cons a ps).1, width_part h12 d B x y, ih]
    constructor
    · rintro (v | ⟨p, hm, v⟩)
      · exact ⟨a, List.mem_cons.2 (Or.inl rfl), v⟩
      · exact ⟨p, List.mem_cons.2 (Or.inr hm), v⟩
    · rintro ⟨p, hm, v⟩
      rcases List.mem_cons.1 hm with e | hm'
      · subst e; exact Or.inl v
      · exact Or.inr ⟨p, hm', v⟩

/-! ## ENCLOSURE: per polygon of the outer layer, inner layer read on the polygon only -/

/-- `encl_part`: an ENCLOSURE marker anchored in part A1 (no edge contact with A2) is decided by
    A1 and by any view B1 of the inner layer that agrees with B on A1. -/
theorem encl_part {A1 A2 B B1 : Rgn Px} (nc : ∀ a b, A1 a → A2 b → ¬ pixel.eadj a b)
    (view : ∀ z, A1 z → (B z ↔ B1 z)) (d : Nat) {x y : Px} (hx : A1 x) :
    V .encl d (U A1 A2, B) x y ↔ V .encl d (A1, B1) x y := by
  constructor
  · intro v
    obtain ⟨al, h1, hd, bx, _, ny, hb⟩ := v
    have inA : ∀ z, btw x z y → A1 z := fun z hz =>
      run_one_part nc al (fun w hw => (hb w hw).1) _ x z rfl (Or.inl rfl) hz hx
    exact ⟨al, h1, hd, (view x hx).1 bx, hx, fun p => ny (Or.inl p),
           fun z hz => ⟨inA z hz, fun p => (hb z hz).2 ((view z (inA z hz)).2 p)⟩⟩
  · intro v
    obtain ⟨al, h1, hd, bx, _, ny, hb⟩ := v
    refine ⟨al, h1, hd, (view x hx).2 bx, Or.inl hx, fun p => p.elim ny (fun q => ?_),
            fun z hz => ⟨Or.inl (hb z hz).1, fun p => (hb z hz).2 ((view z (hb z hz).1).1 p)⟩⟩
    -- y is next to x or to the last pixel of the run, both in A1
    by_cases h2 : 2 ≤ dist x y
    · obtain ⟨z2, hz2, d2⟩ := step_last al h2
      exact nc z2 y (hb z2 hz2).1 q (eadj_of_dist1 d2)
    · exact nc x y hx q (eadj_of_dist1 (by omega))

/-- `encl_cover`: ENCLOSURE over a list of parts (outer_i, view_i) without edge contact, each
    view agreeing with the inner layer on its own outer polygons. -/
theorem encl_cover (d : Nat) (B : Rgn Px) : ∀ (ps : List (Rgn Px × Rgn Px)), ps.Pairwise (NoContact pixel) →
    (∀ p, p ∈ ps → ∀ z, p.1 z → (B z ↔ p.2 z)) →
    ∀ x y, (V .encl d ((UL ps).1, B) x y ↔ ∃ p, p ∈ ps ∧ V .encl d (p.1, p.2) x y)
  | [], _, _, x, y => by
    constructor
    · intro v
      obtain ⟨_, hm, _⟩ := v.2.2.2.2.1
      exact absurd hm (List.not_mem_nil)
    · rintro ⟨_, hm, _⟩; exact absurd hm (List.not_mem_nil)
  | a :: ps, hp, hv, x, y => by
    rw [List.pairwise_cons] at hp
    have h12 : ∀ u v, a.1 u → (UL ps).1 v → ¬ pixel.eadj u v := fun u v hu ⟨b, hb, hv⟩ => hp.1 b hb u v hu hv
    have ih := encl_cover d B ps hp.2 (fun p hm => hv p (List.mem_cons.2 (Or.inr hm))) x y
    rw [(UL_cons a ps).1]
    constructor
    · intro v
      rcases v.2.2.2.2.1 with hx | hx
      · exact ⟨a, List.mem_cons.2 (Or.inl rfl), (encl_part h12 (hv a (List.mem_cons.2 (Or.inl rfl))) d hx).1 v⟩
      · have v' : V .encl d (U (UL ps).1 a.1, B) x y :=
          (V_congr .encl d (R := (U a.1 (UL ps).1, B)) (R' := (U (UL ps).1 a.1, B)) (fun _ => Or.comm) (fun _ => Iff.rfl) x y).1 v
        obtain ⟨p, hm, hs⟩ := ih.1 ((encl_part (nc_flip h12) (fun _ _ => Iff.rfl) d hx).1 v')
        exact ⟨p, List.mem_cons.2 (Or.inr hm), hs⟩
    · rintro ⟨p, hm, v⟩
      rcases List.mem_cons.1 hm with e | hm'
      · subst e
        exact (encl_part h12 (hv p (List.mem_cons.2 (Or.inl rfl))) d v.2.2.2.2.1).2 v
      · have v' := ih.2 ⟨p, hm', v⟩
        have := (encl_part (nc_flip h12) (fun _ _ => Iff.rfl) d v'.2.2.2.2.1).2 v'
        exact (V_congr .encl d (R := (U (UL ps).1 a.1, B)) (R' := (U a.1 (UL ps).1, B)) (fun _ => Or.comm) (fun _ => Iff.rfl) x y).1 this

/-! ## The plan (WIDTH and ENCLOSURE): induction over the DAG of variants -/

/-- As `MinimalHier.MPlan`, with distance-preserving placements. -/
structure DMPlan (D : Type) where
  fa   : D → Rgn Px
  fb   : D → Rgn Px
  held : D → Rgn Px
  occ  : D → List (DIso × D)
  meas : D → Nat
  meas_lt : ∀ d o, o ∈ occ d → meas o.2 < meas d

def DMPlan.parts {D : Type} (M : DMPlan D) (d : D) : List (Rgn Px × Rgn Px) :=
  (M.held d, M.fb d) :: (M.occ d).map (fun o => dimg o.1 (M.fa o.2, M.fb o.2))

/-- `dim_min_correct` for ENCLOSURE: each variant's result (the markers of its held polygons
    against its cell's own inner layer, plus the placed results of its element variants) is the
    flat marker set of what the variant keeps.  No halo anywhere. -/
theorem dim_min_correct_encl {D : Type} (M : DMPlan D) (dm : Nat)
    (cover : ∀ d x, M.fa d x ↔ (UL (M.parts d)).1 x)
    (nocontact : ∀ d, (M.parts d).Pairwise (NoContact pixel))
    (view : ∀ d p, p ∈ M.parts d → ∀ z, p.1 z → (M.fb d z ↔ p.2 z))
    (H : D → Px → Px → Prop)
    (hrec : ∀ d x y, H d x y ↔ (V .encl dm (M.held d, M.fb d) x y ∨
                                 ∃ o, o ∈ M.occ d ∧ H o.2 (o.1.g x) (o.1.g y))) :
    ∀ d x y, H d x y ↔ V .encl dm (M.fa d, M.fb d) x y := by
  have main : ∀ n, ∀ d, M.meas d < n → ∀ x y, H d x y ↔ V .encl dm (M.fa d, M.fb d) x y := by
    intro n
    induction n with
    | zero => intro d h; exact absurd h (Nat.not_lt_zero _)
    | succ n ih =>
      intro d hd x y
      rw [hrec d x y, V_congr .encl dm (R := (M.fa d, M.fb d)) (R' := ((UL (M.parts d)).1, M.fb d)) (fun z => cover d z) (fun _ => Iff.rfl) x y,
          encl_cover dm (M.fb d) _ (nocontact d) (view d) x y]
      simp only [DMPlan.parts, List.mem_cons, List.mem_map]
      constructor
      · rintro (h | ⟨o, ho, hx⟩)
        · exact ⟨_, Or.inl rfl, h⟩
        · have ihx := (ih o.2 (Nat.lt_of_lt_of_le (M.meas_lt d o ho) (Nat.le_of_lt_succ hd)) _ _).1 hx
          exact ⟨_, Or.inr ⟨o, ho, rfl⟩, (V_image .encl dm o.1 _ x y).2 ihx⟩
      · rintro ⟨p, hp | ⟨o, ho, rfl⟩, h⟩
        · subst hp; exact Or.inl h
        · refine Or.inr ⟨o, ho, ?_⟩
          exact (ih o.2 (Nat.lt_of_lt_of_le (M.meas_lt d o ho) (Nat.le_of_lt_succ hd)) _ _).2
            ((V_image .encl dm o.1 _ x y).1 h)
  exact fun d x y => main (M.meas d + 1) d (Nat.lt_succ_self _) x y

/-- `dim_min_correct` for WIDTH (the inner layer is not read). -/
theorem dim_min_correct_width {D : Type} (M : DMPlan D) (dm : Nat)
    (cover : ∀ d x, M.fa d x ↔ (UL (M.parts d)).1 x)
    (nocontact : ∀ d, (M.parts d).Pairwise (NoContact pixel))
    (H : D → Px → Px → Prop)
    (hrec : ∀ d x y, H d x y ↔ (V .width dm (M.held d, M.fb d) x y ∨
                                 ∃ o, o ∈ M.occ d ∧ H o.2 (o.1.g x) (o.1.g y))) :
    ∀ d x y, H d x y ↔ V .width dm (M.fa d, M.fb d) x y := by
  have wB : ∀ (A B B' : Rgn Px) (x y : Px), V .width dm (A, B) x y ↔ V .width dm (A, B') x y :=
    fun _ _ _ _ _ => Iff.rfl
  have main : ∀ n, ∀ d, M.meas d < n → ∀ x y, H d x y ↔ V .width dm (M.fa d, M.fb d) x y := by
    intro n
    induction n with
    | zero => intro d h; exact absurd h (Nat.not_lt_zero _)
    | succ n ih =>
      intro d hd x y
      rw [hrec d x y, V_congr .width dm (R := (M.fa d, M.fb d)) (R' := ((UL (M.parts d)).1, M.fb d)) (fun z => cover d z) (fun _ => Iff.rfl) x y,
          width_cover dm (M.fb d) _ (nocontact d) x y]
      simp only [DMPlan.parts, List.mem_cons, List.mem_map]
      constructor
      · rintro (h | ⟨o, ho, hx⟩)
        · exact ⟨_, Or.inl rfl, h⟩
        · have ihx := (ih o.2 (Nat.lt_of_lt_of_le (M.meas_lt d o ho) (Nat.le_of_lt_succ hd)) _ _).1 hx
          refine ⟨_, Or.inr ⟨o, ho, rfl⟩, ?_⟩
          exact (wB _ _ _ x y).1 ((V_image .width dm o.1 _ x y).2 ihx)
      · rintro ⟨p, hp | ⟨o, ho, rfl⟩, h⟩
        · subst hp; exact Or.inl h
        · refine Or.inr ⟨o, ho, ?_⟩
          exact (ih o.2 (Nat.lt_of_lt_of_le (M.meas_lt d o ho) (Nat.le_of_lt_succ hd)) _ _).2
            ((V_image .width dm o.1 _ x y).1 ((wB _ _ _ x y).1 h))
  exact fun d x y => main (M.meas d + 1) d (Nat.lt_succ_self _) x y

/-! ## The engine's straight-gap test -/

/-- `gap_iff`: two pixels of one row, p in the box ending at bx2 and a in the box starting at
    ax1 >= bx2, bound a run of L = ax1 - bx2 free pixels at the closest; the C++ conflict test
    `dx > -halo` with dx = bx2 - ax1 is exactly L < halo, the SPACE violation range. -/
theorem gap_iff (bx2 ax1 halo : Int) : (bx2 - ax1 > -halo) ↔ (ax1 - bx2 < halo) := by omega

/-- The closest pixels of the two boxes are at distance L + 1, so a SPACE marker between them
    exists at threshold d iff L + 1 <= d, i.e. L < d + 1: the engine's halo is dmax with the
    C++ threshold convention "run length < d" (Lean threshold d = C++ d). -/
theorem gap_dist (y bx2 ax1 : Int) (h : bx2 ≤ ax1) :
    dist (bx2 - 1, y) (ax1, y) = (ax1 - bx2).toNat + 1 := by
  unfold dist; simp only; omega

end HierBoolean.MinimalDim
