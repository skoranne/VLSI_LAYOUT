/-
  HierBoolean/DimCheck.lean
  Machine-checked core of the hierarchical DIMENSIONAL checks INTERNAL WIDTH, EXTERNAL SPACE and
  ENCLOSURE (src/db/hier_topo.{hpp,cpp}: dim_flat, hier_dim).  Plain Lean 4 core, no `sorry`.

  Model.  Pixels of the integer grid (exact for integer boxes), projection metric.  A marker is a
  pair of aligned pixels (x, y) (same row or same column) at taxicab distance `dist x y`; the
  pixels strictly between them are `btw x z y`.  With R = (A, B):
    WIDTH  A < d   x, y not in A, every pixel between in A,            2 <= dist <= d
    SPACE  A < d   x, y in A, no pixel between in A (notches included), 2 <= dist <= d
    ENCL   O, I<d  x in I and O, y not in O, every pixel between in O minus I, 1 <= dist <= d
  (a run of L pixels between x and y is the C++ run of length L = dist - 1 < d; dist = 1 for
  ENCL is the zero-length marker: inner edge on the outer edge.)

  Results.
    1. Threshold: `V_threshold`.  V at d is V at dmax filtered by dist <= d, so all thresholds
       d <= dmax come from one evaluation at dmax (WIDTH < 0.5 and WIDTH < 0.6 are one pass).
    2. Locality: `V_decomp`, `V_list`.  If two parts are SEPARATED at dmax (every pixel the check
       reads in one part is at distance > dmax from every such pixel of the other), the markers of
       the union are the union of the markers of the parts.
    3. Equivariance: `V_image`.  Markers commute with every distance- and alignment-preserving
       bijection (`DIso`): the D4 x Z^2 generators `rotD`, `mirD`, `trD`, and `DIso.comp`.
    4. Induction on placement coordinate space over the cell DAG: `dim_hier_correct`.  If each
       cell's result is its residual's markers plus its clean occurrences' results, placed, and
       the parts are pairwise separated, the result equals the flat markers of the cell, for
       every cell.  `dim_hier_thresholds`: and so does every threshold d <= dmax, by filtering.
    5. The C++ clean test is sound: `halo_sep`.  A pixel inside the occurrence's hull and a
       foreign pixel whose box does not meet the hull expanded by halo h (closed) are at
       distance >= h + 2; with h = dmax that is the separation of 2.
-/
import HierBoolean.PolyTopo

namespace HierBoolean.DimCheck
open HierBoolean.PolyTopo

def dist (x y : Px) : Nat := (x.1 - y.1).natAbs + (x.2 - y.2).natAbs
def aligned (x y : Px) : Prop := x.1 = y.1 ∨ x.2 = y.2
def btw (x z y : Px) : Prop := dist x z + dist z y = dist x y ∧ 0 < dist x z ∧ 0 < dist z y

theorem dist_symm (x y : Px) : dist x y = dist y x := by unfold dist; omega
theorem dist_tri (x y z : Px) : dist x z ≤ dist x y + dist y z := by unfold dist; omega

/-- Two pixels strictly between the ends of an aligned marker are closer than its length - 1. -/
theorem btw_close {x y a b : Px} (al : aligned x y) (ha : btw x a y) (hb : btw x b y) :
    dist a b + 2 ≤ dist x y := by
  unfold btw dist at *; unfold aligned at al
  rcases al with h | h <;> omega

/-- The first pixel after x on an aligned marker of length >= 2. -/
theorem step1 {x y : Px} (al : aligned x y) (h2 : 2 ≤ dist x y) : ∃ z, btw x z y := by
  unfold aligned at al
  rcases al with h | h
  · by_cases hl : x.2 < y.2
    · exact ⟨(x.1, x.2 + 1), by unfold btw dist at *; simp only; omega⟩
    · exact ⟨(x.1, x.2 - 1), by unfold btw dist at *; simp only; omega⟩
  · by_cases hl : x.1 < y.1
    · exact ⟨(x.1 + 1, x.2), by unfold btw dist at *; simp only; omega⟩
    · exact ⟨(x.1 - 1, x.2), by unfold btw dist at *; simp only; omega⟩

inductive Op | width | space | encl

/-- The marker relation of a check at threshold d on R = (A, B) (B: inner, ENCL only). -/
def V : Op → Nat → Rgn Px × Rgn Px → Px → Px → Prop
  | .width, d, R, x, y => aligned x y ∧ 2 ≤ dist x y ∧ dist x y ≤ d ∧ ¬ R.1 x ∧ ¬ R.1 y ∧
      ∀ z, btw x z y → R.1 z
  | .space, d, R, x, y => aligned x y ∧ 2 ≤ dist x y ∧ dist x y ≤ d ∧ R.1 x ∧ R.1 y ∧
      ∀ z, btw x z y → ¬ R.1 z
  | .encl, d, R, x, y => aligned x y ∧ 1 ≤ dist x y ∧ dist x y ≤ d ∧ R.2 x ∧ R.1 x ∧ ¬ R.1 y ∧
      ∀ z, btw x z y → R.1 z ∧ ¬ R.2 z

/-- The layers a check reads (C++ D_needs_b: B only for ENCLOSURE). -/
def supp : Op → Rgn Px × Rgn Px → Rgn Px
  | .encl, R => fun x => R.1 x ∨ R.2 x
  | _, R => R.1

/-! ## 1. Thresholds -/

theorem V_threshold (op : Op) {k dm : Nat} (hk : k ≤ dm) (R : Rgn Px × Rgn Px) (x y : Px) :
    V op k R x y ↔ V op dm R x y ∧ dist x y ≤ k := by
  cases op <;> simp only [V] <;>
  exact ⟨fun ⟨a, b, c, e⟩ => ⟨⟨a, b, by omega, e⟩, c⟩, fun ⟨⟨a, b, _, e⟩, c⟩ => ⟨a, b, c, e⟩⟩

/-! ## 2. Locality -/

def Ucup (P Q : Rgn Px × Rgn Px) : Rgn Px × Rgn Px := (U P.1 Q.1, U P.2 Q.2)

/-- Part P is separated from part Q at distance d. -/
def SepD (op : Op) (d : Nat) (P Q : Rgn Px × Rgn Px) : Prop :=
  ∀ a b, supp op P a → supp op Q b → d < dist a b

def SepB (op : Op) (d : Nat) (P Q : Rgn Px × Rgn Px) : Prop := SepD op d P Q ∧ SepD op d Q P

theorem V_congr (op : Op) (d : Nat) {R R' : Rgn Px × Rgn Px} (h1 : ∀ z, R.1 z ↔ R'.1 z)
    (h2 : ∀ z, R.2 z ↔ R'.2 z) (x y : Px) : V op d R x y ↔ V op d R' x y := by
  have e1 : R.1 = R'.1 := funext fun z => propext (h1 z)
  have e2 : R.2 = R'.2 := funext fun z => propext (h2 z)
  have : R = R' := Prod.ext e1 e2
  subst this; exact Iff.rfl

/-- One direction of the decomposition: a marker of the union whose anchor lies in P is a
    marker of P. -/
theorem V_into (op : Op) {d : Nat} {P Q : Rgn Px × Rgn Px} (s : SepD op d P Q) {x y : Px}
    (h : V op d (Ucup P Q) x y)
    (anchor : match op with
      | .width => ∃ z, btw x z y ∧ P.1 z
      | .space => P.1 x
      | .encl => P.1 x ∨ P.2 x) : V op d P x y := by
  cases op with
  | width =>
    obtain ⟨al, h2, hd, hx, hy, hb⟩ := h
    obtain ⟨z0, hz0, pz0⟩ := anchor
    refine ⟨al, h2, hd, fun p => hx (Or.inl p), fun p => hy (Or.inl p), fun z hz => ?_⟩
    rcases hb z hz with p | q
    · exact p
    · have := s z0 z pz0 q; have := btw_close al hz0 hz; omega
  | space =>
    obtain ⟨al, h2, hd, _, hy, hb⟩ := h
    refine ⟨al, h2, hd, anchor, ?_, fun z hz p => hb z hz (Or.inl p)⟩
    rcases hy with p | q
    · exact p
    · have := s x y anchor q; omega
  | encl =>
    obtain ⟨al, h1, hd, hx2, hx1, hy, hb⟩ := h
    have sx : supp .encl P x := anchor
    have p1 : P.1 x := by
      rcases hx1 with p | q
      · exact p
      · have := s x x sx (Or.inl q); unfold dist at this; omega
    have p2 : P.2 x := by
      rcases hx2 with p | q
      · exact p
      · have := s x x sx (Or.inr q); unfold dist at this; omega
    refine ⟨al, h1, hd, p2, p1, fun p => hy (Or.inl p), fun z hz => ⟨?_, fun p => (hb z hz).2 (Or.inl p)⟩⟩
    rcases (hb z hz).1 with p | q
    · exact p
    · have := s x z sx (Or.inl q); unfold btw at hz; omega

/-- The other direction: a marker of P stays a marker of the union. -/
theorem V_out (op : Op) {d : Nat} {P Q : Rgn Px × Rgn Px} (s : SepD op d P Q) {x y : Px}
    (h : V op d P x y) : V op d (Ucup P Q) x y := by
  cases op with
  | width =>
    obtain ⟨al, h2, hd, hx, hy, hb⟩ := h
    obtain ⟨z0, hz0⟩ := step1 al h2
    refine ⟨al, h2, hd, fun p => p.elim hx (fun q => ?_), fun p => p.elim hy (fun q => ?_), fun z hz => Or.inl (hb z hz)⟩
    · have := s z0 x (hb z0 hz0) q; unfold btw at hz0; rw [dist_symm] at this; omega
    · have := s z0 y (hb z0 hz0) q; unfold btw at hz0; omega
  | space =>
    obtain ⟨al, h2, hd, hx, hy, hb⟩ := h
    refine ⟨al, h2, hd, Or.inl hx, Or.inl hy, fun z hz p => p.elim (hb z hz) (fun q => ?_)⟩
    have := s x z hx q; unfold btw at hz; omega
  | encl =>
    obtain ⟨al, h1, hd, hx2, hx1, hy, hb⟩ := h
    refine ⟨al, h1, hd, Or.inl hx2, Or.inl hx1, fun p => p.elim hy (fun q => ?_),
            fun z hz => ⟨Or.inl (hb z hz).1, fun p => p.elim (hb z hz).2 (fun q => ?_)⟩⟩
    · have := s x y (Or.inl hx1) (Or.inl q); omega
    · have := s x z (Or.inl hx1) (Or.inr q); unfold btw at hz; omega

theorem Ucup_comm (op : Op) (d : Nat) (P Q : Rgn Px × Rgn Px) (x y : Px) :
    V op d (Ucup P Q) x y ↔ V op d (Ucup Q P) x y :=
  V_congr op d (fun _ => Or.comm) (fun _ => Or.comm) x y

/-- `V_decomp`: the markers of two separated parts are the union of their markers. -/
theorem V_decomp (op : Op) {d : Nat} {P Q : Rgn Px × Rgn Px} (s : SepB op d P Q) (x y : Px) :
    V op d (Ucup P Q) x y ↔ V op d P x y ∨ V op d Q x y := by
  constructor
  · intro h
    have hQ : V op d (Ucup Q P) x y := (Ucup_comm op d P Q x y).1 h
    cases op with
    | width =>
      obtain ⟨z0, hz0⟩ := step1 h.1 h.2.1
      rcases h.2.2.2.2.2 z0 hz0 with p | q
      · exact Or.inl (V_into .width s.1 h ⟨z0, hz0, p⟩)
      · exact Or.inr (V_into .width s.2 hQ ⟨z0, hz0, q⟩)
    | space =>
      rcases h.2.2.2.1 with p | q
      · exact Or.inl (V_into .space s.1 h p)
      · exact Or.inr (V_into .space s.2 hQ q)
    | encl =>
      rcases h.2.2.2.2.1 with p | q
      · exact Or.inl (V_into .encl s.1 h (Or.inl p))
      · exact Or.inr (V_into .encl s.2 hQ (Or.inl q))
  · rintro (h | h)
    · exact V_out op s.1 h
    · exact (Ucup_comm op d P Q x y).2 (V_out op s.2 h)

theorem V_empty (op : Op) (d : Nat) (x y : Px) : ¬ V op d (UL ([] : List (Rgn Px × Rgn Px))) x y := by
  cases op with
  | width =>
    intro h; obtain ⟨z0, hz0⟩ := step1 h.1 h.2.1
    obtain ⟨_, hm, _⟩ := h.2.2.2.2.2 z0 hz0; exact absurd hm (List.not_mem_nil)
  | space => intro h; obtain ⟨_, hm, _⟩ := h.2.2.2.1; exact absurd hm (List.not_mem_nil)
  | encl => intro h; obtain ⟨_, hm, _⟩ := h.2.2.2.1; exact absurd hm (List.not_mem_nil)

/-- `V_list`: markers of pairwise-separated parts are the union of the parts' markers. -/
theorem V_list (op : Op) (d : Nat) : ∀ (ps : List (Rgn Px × Rgn Px)), ps.Pairwise (SepB op d) →
    ∀ x y, (V op d (UL ps) x y ↔ ∃ p, p ∈ ps ∧ V op d p x y)
  | [], _, x, y => ⟨fun h => absurd h (V_empty op d x y), fun ⟨_, h, _⟩ => absurd h (List.not_mem_nil)⟩
  | a :: ps, hp, x, y => by
    rw [List.pairwise_cons] at hp
    have e : UL (a :: ps) = Ucup a (UL ps) := Prod.ext (UL_cons a ps).1 (UL_cons a ps).2
    have s : SepB op d a (UL ps) := by
      constructor
      · intro u v hu hv
        cases op with
        | encl =>
          rcases hv with ⟨b, hb, hv⟩ | ⟨b, hb, hv⟩
          · exact (hp.1 b hb).1 u v hu (Or.inl hv)
          · exact (hp.1 b hb).1 u v hu (Or.inr hv)
        | width => obtain ⟨b, hb, hv⟩ := hv; exact (hp.1 b hb).1 u v hu hv
        | space => obtain ⟨b, hb, hv⟩ := hv; exact (hp.1 b hb).1 u v hu hv
      · intro u v hu hv
        cases op with
        | encl =>
          rcases hu with ⟨b, hb, hu⟩ | ⟨b, hb, hu⟩
          · exact (hp.1 b hb).2 u v (Or.inl hu) hv
          · exact (hp.1 b hb).2 u v (Or.inr hu) hv
        | width => obtain ⟨b, hb, hu⟩ := hu; exact (hp.1 b hb).2 u v hu hv
        | space => obtain ⟨b, hb, hu⟩ := hu; exact (hp.1 b hb).2 u v hu hv
    rw [e, V_decomp op s x y, V_list op d ps hp.2 x y]
    simp only [List.mem_cons]
    exact ⟨fun h => h.elim (fun h => ⟨a, Or.inl rfl, h⟩) (fun ⟨b, hb, h⟩ => ⟨b, Or.inr hb, h⟩),
           fun ⟨b, hb, h⟩ => hb.elim (fun e => Or.inl (e ▸ h)) (fun hm => Or.inr ⟨b, hm, h⟩)⟩

/-! ## 3. Equivariance -/

/-- A placement transform for dimensional checks: a bijection preserving distance and alignment. -/
structure DIso where
  f : Px → Px
  g : Px → Px
  fg : ∀ x, f (g x) = x
  gf : ∀ x, g (f x) = x
  dist_f : ∀ x y, dist (f x) (f y) = dist x y
  al_f : ∀ x y, aligned (f x) (f y) ↔ aligned x y

def dimg (t : DIso) (R : Rgn Px × Rgn Px) : Rgn Px × Rgn Px := (fun y => R.1 (t.g y), fun y => R.2 (t.g y))

theorem DIso.dist_g (t : DIso) (x y : Px) : dist (t.g x) (t.g y) = dist x y := by
  have := t.dist_f (t.g x) (t.g y); rw [t.fg, t.fg] at this; exact this.symm
theorem DIso.al_g (t : DIso) (x y : Px) : aligned (t.g x) (t.g y) ↔ aligned x y := by
  have := t.al_f (t.g x) (t.g y); rw [t.fg, t.fg] at this; exact this.symm
theorem DIso.btw_g (t : DIso) (x z y : Px) : btw (t.g x) (t.g z) (t.g y) ↔ btw x z y := by
  unfold btw; rw [t.dist_g, t.dist_g, t.dist_g]

/-- `V_image`: the markers of a placed part are the placed markers of the part. -/
theorem V_image (op : Op) (d : Nat) (t : DIso) (R : Rgn Px × Rgn Px) (x y : Px) :
    V op d (dimg t R) x y ↔ V op d R (t.g x) (t.g y) := by
  have fa : ∀ (Q : Px → Prop), (∀ z, btw x z y → Q (t.g z)) ↔ (∀ w, btw (t.g x) w (t.g y) → Q w) :=
    fun Q => ⟨fun h w hw => by
        have := h (t.f w) (by rw [← t.btw_g, t.gf]; exact hw); rw [t.gf] at this; exact this,
      fun h z hz => h (t.g z) ((t.btw_g x z y).2 hz)⟩
  cases op <;> simp only [V, dimg] <;> rw [t.al_g, t.dist_g] <;>
    first
    | rw [fa (fun w => R.1 w)]
    | rw [fa (fun w => ¬ R.1 w)]
    | rw [fa (fun w => R.1 w ∧ ¬ R.2 w)]

def DIso.comp (s t : DIso) : DIso where
  f := fun x => s.f (t.f x)
  g := fun x => t.g (s.g x)
  fg := fun x => by simp only [t.fg, s.fg]
  gf := fun x => by simp only [s.gf, t.gf]
  dist_f := fun x y => by rw [s.dist_f, t.dist_f]
  al_f := fun x y => (s.al_f _ _).trans (t.al_f _ _)

/-- The pixel maps of `PolyTopo.rotI`, `mirI`, `trI` preserve distance and alignment. -/
def rotD : DIso where
  f := fun p => (-p.2 - 1, p.1)
  g := fun p => (p.2, -p.1 - 1)
  fg := fun p => by ext <;> simp <;> omega
  gf := fun p => by ext <;> simp <;> omega
  dist_f := fun p q => by simp only [dist]; omega
  al_f := fun p q => by simp only [aligned]; omega
def mirD : DIso where
  f := fun p => (p.1, -p.2 - 1)
  g := fun p => (p.1, -p.2 - 1)
  fg := fun p => by ext <;> simp <;> omega
  gf := fun p => by ext <;> simp <;> omega
  dist_f := fun p q => by simp only [dist]; omega
  al_f := fun p q => by simp only [aligned]; omega
def trD (a b : Int) : DIso where
  f := fun p => (p.1 + a, p.2 + b)
  g := fun p => (p.1 - a, p.2 - b)
  fg := fun p => by ext <;> simp
  gf := fun p => by ext <;> simp
  dist_f := fun p q => by simp only [dist]; omega
  al_f := fun p q => by simp only [aligned]; omega

/-- Every D4 x Z^2 placement is a `DIso`. -/
def d4z2D (r : Nat) (m : Bool) (a b : Int) : DIso :=
  let rr : DIso := match r % 4 with
    | 0 => trD 0 0 | 1 => rotD | 2 => rotD.comp rotD | _ => rotD.comp (rotD.comp rotD)
  (trD a b).comp (if m then rr.comp mirD else rr)

/-! ## 4. Induction over the cell DAG (placement coordinate space) -/

/-- A hierarchical design with its dimensional evaluation plan (cf. `PolyTopo.Plan`). -/
structure DPlan (D : Type) where
  flat : D → Rgn Px × Rgn Px
  res  : D → Rgn Px × Rgn Px
  occ  : D → List (DIso × D)
  meas : D → Nat
  meas_lt : ∀ d o, o ∈ occ d → meas o.2 < meas d

def DPlan.parts {D : Type} (M : DPlan D) (d : D) : List (Rgn Px × Rgn Px) :=
  M.res d :: (M.occ d).map (fun o => dimg o.1 (M.flat o.2))

/-- `dim_hier_correct`: the hierarchical markers (computed once, at dmax) equal the flat markers of
    every cell. -/
theorem dim_hier_correct {D : Type} (M : DPlan D) (op : Op) (dm : Nat)
    (cover : ∀ d x, ((M.flat d).1 x ↔ (UL (M.parts d)).1 x) ∧ ((M.flat d).2 x ↔ (UL (M.parts d)).2 x))
    (sep : ∀ d, (M.parts d).Pairwise (SepB op dm))
    (HS : D → Px → Px → Prop)
    (hrec : ∀ d x y, HS d x y ↔ (V op dm (M.res d) x y ∨ ∃ o, o ∈ M.occ d ∧ HS o.2 (o.1.g x) (o.1.g y))) :
    ∀ d x y, HS d x y ↔ V op dm (M.flat d) x y := by
  have main : ∀ n, ∀ d, M.meas d < n → ∀ x y, HS d x y ↔ V op dm (M.flat d) x y := by
    intro n
    induction n with
    | zero => intro d h; exact absurd h (Nat.not_lt_zero _)
    | succ n ih =>
      intro d hd x y
      rw [hrec d x y, V_congr op dm (fun z => (cover d z).1) (fun z => (cover d z).2) x y,
          V_list op dm _ (sep d) x y]
      simp only [DPlan.parts, List.mem_cons, List.mem_map]
      constructor
      · rintro (h | ⟨o, ho, hx⟩)
        · exact ⟨_, Or.inl rfl, h⟩
        · have ihx := (ih o.2 (Nat.lt_of_lt_of_le (M.meas_lt d o ho) (Nat.le_of_lt_succ hd)) _ _).1 hx
          exact ⟨_, Or.inr ⟨o, ho, rfl⟩, (V_image op dm o.1 _ x y).2 ihx⟩
      · rintro ⟨p, hp | ⟨o, ho, rfl⟩, h⟩
        · subst hp; exact Or.inl h
        · refine Or.inr ⟨o, ho, ?_⟩
          exact (ih o.2 (Nat.lt_of_lt_of_le (M.meas_lt d o ho) (Nat.le_of_lt_succ hd)) _ _).2
            ((V_image op dm o.1 _ x y).1 h)
  exact fun d x y => main (M.meas d + 1) d (Nat.lt_succ_self _) x y

/-- `dim_hier_thresholds`: one plan at dmax answers every threshold k <= dmax by filtering the
    hierarchical markers on their length. -/
theorem dim_hier_thresholds {D : Type} (M : DPlan D) (op : Op) (dm : Nat)
    (cover : ∀ d x, ((M.flat d).1 x ↔ (UL (M.parts d)).1 x) ∧ ((M.flat d).2 x ↔ (UL (M.parts d)).2 x))
    (sep : ∀ d, (M.parts d).Pairwise (SepB op dm))
    (HS : D → Px → Px → Prop)
    (hrec : ∀ d x y, HS d x y ↔ (V op dm (M.res d) x y ∨ ∃ o, o ∈ M.occ d ∧ HS o.2 (o.1.g x) (o.1.g y)))
    (k : Nat) (hk : k ≤ dm) :
    ∀ d x y, (HS d x y ∧ dist x y ≤ k) ↔ V op k (M.flat d) x y := by
  intro d x y
  rw [V_threshold op hk, dim_hier_correct M op dm cover sep HS hrec d x y]

/-- The output pixels of the C++ code: the pixels strictly inside some marker (the runs); and the
    ENCL zero-length markers.  Equal markers give equal outputs. -/
def runPix (op : Op) (d : Nat) (R : Rgn Px × Rgn Px) (z : Px) : Prop := ∃ x y, V op d R x y ∧ btw x z y

/-! ## 5. The C++ clean test (halo) -/

/-- Pixel p lies in the occurrence's hull [X1,X2) x [Y1,Y2); the foreign pixel q's closed box
    does not meet the closed hull expanded by h.  Then dist p q >= h + 2. -/
theorem halo_sep (X1 Y1 X2 Y2 h : Int) (p q : Px) (hh : 0 ≤ h)
    (hp : X1 ≤ p.1 ∧ p.1 < X2 ∧ Y1 ≤ p.2 ∧ p.2 < Y2)
    (hq : ¬ (X1 - h ≤ q.1 + 1 ∧ q.1 ≤ X2 + h ∧ Y1 - h ≤ q.2 + 1 ∧ q.2 ≤ Y2 + h)) :
    h + 2 ≤ (dist p q : Int) := by
  unfold dist; omega

/-- So the C++ halo dmax establishes separation at dmax (`SepD`), the hypothesis of
    `dim_hier_correct`; any halo h >= dmax - 1 suffices. -/
theorem halo_sepD (op : Op) (dm : Nat) (X1 Y1 X2 Y2 h : Int) (hh : (dm : Int) ≤ h + 1) (h0 : 0 ≤ h)
    (P Q : Rgn Px × Rgn Px)
    (hP : ∀ p, supp op P p → X1 ≤ p.1 ∧ p.1 < X2 ∧ Y1 ≤ p.2 ∧ p.2 < Y2)
    (hQ : ∀ q, supp op Q q → ¬ (X1 - h ≤ q.1 + 1 ∧ q.1 ≤ X2 + h ∧ Y1 - h ≤ q.2 + 1 ∧ q.2 ≤ Y2 + h)) :
    SepD op dm P Q := by
  intro a b ha hb
  have := halo_sep X1 Y1 X2 Y2 h a b h0 (hP a ha) (hQ b hb)
  omega

end HierBoolean.DimCheck
