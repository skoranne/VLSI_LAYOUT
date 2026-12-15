/-
  HierBoolean/PolyPred.lean
  Hierarchical POLYGON PREDICATES (AREA, PERIMETER, BBOX_MIN/MAX, RECT, ...) and the EDGE
  predicate on maximal boundary edges (EDGE_LENGTH), src/db/hier_topo.cpp ops 80-91.
  Plain Lean 4 core, no `sorry`.

  A polygon predicate is any property `π` of a polygon's point set (its PNUM class) that is
  invariant under the placement transforms in use.  `PSel π A` keeps the points of the polygons
  that satisfy π.  An edge predicate is a property `ρ` of a MAXIMAL boundary edge: the class of
  a unit boundary edge (p in A, q not in A, 4-adjacent) under parallel unit shifts along A's
  boundary (`ERun`).  `ESelP ρ A p q` keeps the unit edges whose maximal edge satisfies ρ.

  Only condition c1 is needed (no edge contact between an occurrence's A and foreign A):
    `psel_decomp` / `esel_run_decomp`  separated parts: selection of the union = union of the parts'
    `psel_image`  / `erun_image`       equivariance (D4 x Z^2: rotI, mirI, trI and compositions)
    `pred_hier_correct`, `epred_hier_correct`  induction over the cell DAG (placement coordinate space)
    `rect_rotI`, `rect_mirI`, `rect_trI` RECT is a concrete D4 x Z^2-invariant predicate
-/
import HierBoolean.PolyTopo

namespace HierBoolean.PolyTopo

variable {α : Type} {G : Grid α}

/-! ## Polygon predicates -/

def PSel (G : Grid α) (π : Rgn α → Prop) (A : Rgn α) : Rgn α := fun x => A x ∧ π (Conn G A x)

/-- c1 in one direction. -/
def Sep1 (G : Grid α) (A1 A2 : Rgn α) : Prop := ∀ x y, A1 x → A2 y → ¬ G.eadj x y

theorem psel_part {π : Rgn α → Prop} {A1 A2 : Rgn α} (h : Sep1 G A1 A2) {x} (hx : A1 x) :
    PSel G π (U A1 A2) x ↔ PSel G π A1 x := by
  have e : Conn G (U A1 A2) x = Conn G A1 x := funext fun y => propext (comp_part h hx y)
  unfold PSel; rw [e]; exact ⟨fun h => ⟨hx, h.2⟩, fun h => ⟨Or.inl hx, h.2⟩⟩


theorem psel_decomp (π : Rgn α → Prop) {A1 A2 : Rgn α} (h12 : Sep1 G A1 A2) (h21 : Sep1 G A2 A1) (x : α) :
    PSel G π (U A1 A2) x ↔ PSel G π A1 x ∨ PSel G π A2 x := by
  constructor
  · intro h
    rcases h.1 with h1 | h2
    · exact Or.inl ((psel_part h12 h1).1 h)
    · rw [U_comm] at h; exact Or.inr ((psel_part h21 h2).1 h)
  · rintro (h | h)
    · exact (psel_part h12 h.1).2 h
    · rw [U_comm]; exact (psel_part h21 h.1).2 h

theorem psel_image (π : Rgn α → Prop) (t : GIso G) (hπ : ∀ P, π (img t P) ↔ π P) (A : Rgn α) (y : α) :
    PSel G π (img t A) y ↔ PSel G π A (t.g y) := by
  unfold PSel; rw [img_comp, hπ]; exact Iff.rfl

def Sep1B (G : Grid α) (a b : Rgn α) : Prop := Sep1 G a b ∧ Sep1 G b a

def ULa (ps : List (Rgn α)) : Rgn α := fun x => ∃ p, p ∈ ps ∧ p x

theorem psel_list (π : Rgn α → Prop) : ∀ (ps : List (Rgn α)), ps.Pairwise (Sep1B G) → ∀ x,
    (PSel G π (ULa ps) x ↔ ∃ p, p ∈ ps ∧ PSel G π p x)
  | [], _, x => ⟨fun ⟨⟨_, h, _⟩, _⟩ => absurd h (List.not_mem_nil), fun ⟨_, h, _⟩ => absurd h (List.not_mem_nil)⟩
  | a :: ps, hp, x => by
    rw [List.pairwise_cons] at hp
    have e : ULa (a :: ps) = U a (ULa ps) := by
      apply funext; intro z; apply propext; simp only [ULa, U, List.mem_cons]
      exact ⟨fun ⟨b, hb, hz⟩ => hb.elim (fun e => Or.inl (e ▸ hz)) (fun hm => Or.inr ⟨b, hm, hz⟩),
             fun h => h.elim (fun hz => ⟨a, Or.inl rfl, hz⟩) (fun ⟨b, hm, hz⟩ => ⟨b, Or.inr hm, hz⟩)⟩
    have s1 : Sep1 G a (ULa ps) := fun u v hu ⟨b, hb, hv⟩ => (hp.1 b hb).1 u v hu hv
    have s2 : Sep1 G (ULa ps) a := fun u v ⟨b, hb, hu⟩ hv => (hp.1 b hb).2 u v hu hv
    rw [e, psel_decomp π s1 s2 x, psel_list π ps hp.2 x]
    simp only [List.mem_cons]
    exact ⟨fun h => h.elim (fun h => ⟨a, Or.inl rfl, h⟩) (fun ⟨b, hb, h⟩ => ⟨b, Or.inr hb, h⟩),
           fun ⟨b, hb, h⟩ => hb.elim (fun e => Or.inl (e ▸ h)) (fun hm => Or.inr ⟨b, hm, h⟩)⟩

/-- A hierarchical design for one layer: flat region, residual, clean occurrences. -/
structure Plan1 (G : Grid α) (D : Type) where
  flat : D → Rgn α
  res  : D → Rgn α
  occ  : D → List (GIso G × D)
  meas : D → Nat
  meas_lt : ∀ d o, o ∈ occ d → meas o.2 < meas d

def Plan1.parts {D : Type} (M : Plan1 G D) (d : D) : List (Rgn α) :=
  M.res d :: (M.occ d).map (fun o => img o.1 (M.flat o.2))

/-- `pred_hier_correct`: polygon predicates, hierarchical = flat, for every cell, provided π is
    invariant under every placement transform of a clean occurrence. -/
theorem pred_hier_correct {D : Type} (M : Plan1 G D) (π : Rgn α → Prop)
    (inv : ∀ d o, o ∈ M.occ d → ∀ P, π (img o.1 P) ↔ π P)
    (cover : ∀ d x, M.flat d x ↔ ULa (M.parts d) x)
    (sep : ∀ d, (M.parts d).Pairwise (Sep1B G))
    (HS : D → Rgn α)
    (hrec : ∀ d x, HS d x ↔ (PSel G π (M.res d) x ∨ ∃ o, o ∈ M.occ d ∧ img o.1 (HS o.2) x)) :
    ∀ d x, HS d x ↔ PSel G π (M.flat d) x := by
  have main : ∀ n, ∀ d, M.meas d < n → ∀ x, HS d x ↔ PSel G π (M.flat d) x := by
    intro n
    induction n with
    | zero => intro d h; exact absurd h (Nat.not_lt_zero _)
    | succ n ih =>
      intro d hd x
      have ef : M.flat d = ULa (M.parts d) := funext fun z => propext (cover d z)
      rw [hrec d x, ef, psel_list π _ (sep d) x]
      simp only [Plan1.parts, List.mem_cons, List.mem_map]
      constructor
      · rintro (h | ⟨o, ho, hx⟩)
        · exact ⟨_, Or.inl rfl, h⟩
        · have ihx := (ih o.2 (Nat.lt_of_lt_of_le (M.meas_lt d o ho) (Nat.le_of_lt_succ hd)) (o.1.g x)).1 hx
          exact ⟨_, Or.inr ⟨o, ho, rfl⟩, (psel_image π o.1 (inv d o ho) _ x).2 ihx⟩
      · rintro ⟨p, hp | ⟨o, ho, rfl⟩, h⟩
        · subst hp; exact Or.inl h
        · refine Or.inr ⟨o, ho, ?_⟩
          have := (psel_image π o.1 (inv d o ho) _ x).1 h
          exact (ih o.2 (Nat.lt_of_lt_of_le (M.meas_lt d o ho) (Nat.le_of_lt_succ hd)) (o.1.g x)).2 this
  exact fun d x => main (M.meas d + 1) d (Nat.lt_succ_self _) x

/-! ## RECT, a concrete invariant predicate on the pixel grid -/

def IsRect (P : Rgn Px) : Prop := ∃ b : IBox, b.x1 < b.x2 ∧ b.y1 < b.y2 ∧ ∀ z, P z ↔ b.mem z

theorem rect_trI (a c : Int) (P : Rgn Px) : IsRect (img (trI a c) P) ↔ IsRect P := by
  constructor
  · rintro ⟨b, h1, h2, hb⟩
    refine ⟨⟨b.x1 - a, b.y1 - c, b.x2 - a, b.y2 - c⟩, by simp only; omega, by simp only; omega, fun z => ?_⟩
    have := hb (z.1 + a, z.2 + c); simp only [img, trI, IBox.mem] at this ⊢
    rw [show (z.1 + a - a, z.2 + c - c) = z by ext <;> simp] at this; rw [this]; omega
  · rintro ⟨b, h1, h2, hb⟩
    refine ⟨⟨b.x1 + a, b.y1 + c, b.x2 + a, b.y2 + c⟩, by simp only; omega, by simp only; omega, fun z => ?_⟩
    have := hb (z.1 - a, z.2 - c); simp only [img, trI, IBox.mem] at this ⊢
    rw [this]; omega

theorem rect_mirI (P : Rgn Px) : IsRect (img mirI P) ↔ IsRect P := by
  constructor
  · rintro ⟨b, h1, h2, hb⟩
    refine ⟨⟨b.x1, -b.y2, b.x2, -b.y1⟩, by simp only; omega, by simp only; omega, fun z => ?_⟩
    have := hb (z.1, -z.2 - 1); simp only [img, mirI, IBox.mem] at this ⊢
    rw [show (z.1, -(-z.2 - 1) - 1) = z by ext <;> simp <;> omega] at this; rw [this]; omega
  · rintro ⟨b, h1, h2, hb⟩
    refine ⟨⟨b.x1, -b.y2, b.x2, -b.y1⟩, by simp only; omega, by simp only; omega, fun z => ?_⟩
    have := hb (z.1, -z.2 - 1); simp only [img, mirI, IBox.mem] at this ⊢
    rw [this]; omega

theorem rect_rotI (P : Rgn Px) : IsRect (img rotI P) ↔ IsRect P := by
  -- rotI.g p = (p.2, -p.1 - 1);  rotI.f p = (-p.2 - 1, p.1)
  constructor
  · rintro ⟨b, h1, h2, hb⟩
    -- img rotI P z ↔ P (rotI.g z); P w ↔ img (rotI.f w) ↔ b.mem (rotI.f w)
    refine ⟨⟨b.y1, -b.x2, b.y2, -b.x1⟩, by simp only; omega, by simp only; omega, fun w => ?_⟩
    have := hb (-w.2 - 1, w.1); simp only [img, rotI, IBox.mem] at this ⊢
    rw [show (w.1, -(-w.2 - 1) - 1) = w by ext <;> simp <;> omega] at this; rw [this]; omega
  · rintro ⟨b, h1, h2, hb⟩
    refine ⟨⟨-b.y2, b.x1, -b.y1, b.x2⟩, by simp only; omega, by simp only; omega, fun z => ?_⟩
    have := hb (z.2, -z.1 - 1); simp only [img, rotI, IBox.mem] at this ⊢
    rw [this]; omega

/-- Invariance is closed under composition, so RECT is invariant under every D4 x Z^2 placement
    built from the generators (`d4z2`). -/
theorem inv_comp (π : Rgn α → Prop) (s t : GIso G) (hs : ∀ P, π (img s P) ↔ π P)
    (ht : ∀ P, π (img t P) ↔ π P) (P : Rgn α) : π (img (s.comp t) P) ↔ π P := by
  have e : img (s.comp t) P = img s (img t P) := rfl
  rw [e, hs, ht]

/-! ## Edge predicates on maximal boundary edges (pixel grid) -/

/-- Unit boundary edge of A: p in A, q not in A, 4-adjacent. -/
def bnd (A : Rgn Px) (p q : Px) : Prop := A p ∧ ¬ A q ∧ pixel.adj p q

/-- Same outward direction. -/
def sdir (p q p' q' : Px) : Prop := q.1 - p.1 = q'.1 - p'.1 ∧ q.2 - p.2 = q'.2 - p'.2

/-- The maximal edge through the unit edge (p, q): unit boundary edges reached by parallel unit
    shifts (p' 4-adjacent to the previous p, same outward direction). -/
inductive ERun (A : Rgn Px) (p q : Px) : Px → Px → Prop
  | refl : bnd A p q → ERun A p q p q
  | step {p1 q1 p2 q2} : ERun A p q p1 q1 → bnd A p2 q2 → pixel.adj p1 p2 → sdir p1 q1 p2 q2 → ERun A p q p2 q2

def ESelP (ρ : (Px → Px → Prop) → Prop) (A : Rgn Px) (p q : Px) : Prop := bnd A p q ∧ ρ (ERun A p q)

theorem ERun.start {A : Rgn Px} {p q p' q'} (h : ERun A p q p' q') : bnd A p q := by
  induction h with
  | refl h => exact h
  | step _ _ _ _ ih => exact ih
theorem ERun.cur {A : Rgn Px} {p q p' q'} (h : ERun A p q p' q') : bnd A p' q' := by
  cases h with
  | refl h => exact h
  | step _ h _ _ => exact h

/-- Under c1 the maximal edge of the union started in A1 is the maximal edge of A1. -/
theorem erun_part {A1 A2 : Rgn Px} (h : Sep1 pixel A1 A2) {p q} (hp : A1 p) (p' q' : Px) :
    ERun (U A1 A2) p q p' q' ↔ ERun A1 p q p' q' := by
  -- a unit boundary edge of the union with p in A1 is one of A1, and conversely
  have bU : ∀ {u v}, A1 u → pixel.adj u v → (bnd (U A1 A2) u v ↔ bnd A1 u v) := by
    intro u v hu ha
    have nv : ¬ A2 v := fun h2 => h u v hu h2 (pixel.adj_eadj _ _ ha)
    exact ⟨fun ⟨_, hn, a⟩ => ⟨hu, fun h1 => hn (Or.inl h1), a⟩,
           fun ⟨_, hn, a⟩ => ⟨Or.inl hu, fun h' => h'.elim hn nv, a⟩⟩
  constructor
  · intro hr
    have key : ∀ {a b}, ERun (U A1 A2) p q a b → A1 a ∧ ERun A1 p q a b := by
      intro a b hr
      induction hr with
      | refl hb => exact ⟨hp, ERun.refl ((bU hp hb.2.2).1 hb)⟩
      | step _ hb ha hs ih =>
        have a2 : A1 _ := hb.1.elim id (fun h2 => absurd (pixel.adj_eadj _ _ ha) (h _ _ ih.1 h2))
        exact ⟨a2, ERun.step ih.2 ((bU a2 hb.2.2).1 hb) ha hs⟩
    exact (key hr).2
  · intro hr
    induction hr with
    | refl hb => exact ERun.refl ((bU hb.1 hb.2.2).2 hb)
    | step _ hb ha hs ih => exact ERun.step ih ((bU hb.1 hb.2.2).2 hb) ha hs

theorem esel_run_decomp (ρ : (Px → Px → Prop) → Prop) {A1 A2 : Rgn Px}
    (h12 : Sep1 pixel A1 A2) (h21 : Sep1 pixel A2 A1) (p q : Px) :
    ESelP ρ (U A1 A2) p q ↔ ESelP ρ A1 p q ∨ ESelP ρ A2 p q := by
  have side : ∀ {B1 B2 : Rgn Px}, Sep1 pixel B1 B2 → B1 p → (ESelP ρ (U B1 B2) p q ↔ ESelP ρ B1 p q) := by
    intro B1 B2 hs hb
    have e : ERun (U B1 B2) p q = ERun B1 p q := funext fun a => funext fun b => propext (erun_part hs hb a b)
    unfold ESelP; rw [e]
    have nq : ¬ B2 q → (bnd (U B1 B2) p q ↔ bnd B1 p q) := fun n2 =>
      ⟨fun ⟨_, hn, a⟩ => ⟨hb, fun h1 => hn (Or.inl h1), a⟩, fun ⟨_, hn, a⟩ => ⟨Or.inl hb, fun h' => h'.elim hn n2, a⟩⟩
    constructor
    · rintro ⟨hb', hr⟩
      exact ⟨⟨hb, fun h1 => hb'.2.1 (Or.inl h1), hb'.2.2⟩, hr⟩
    · rintro ⟨hb', hr⟩
      exact ⟨(nq (fun h2 => hs p q hb h2 (pixel.adj_eadj _ _ hb'.2.2))).2 hb', hr⟩
  constructor
  · intro h
    rcases h.1.1 with h1 | h2
    · exact Or.inl ((side h12 h1).1 h)
    · rw [U_comm] at h; exact Or.inr ((side h21 h2).1 h)
  · rintro (h | h)
    · exact (side h12 h.1.1).2 h
    · rw [U_comm]; exact (side h21 h.1.1).2 h

/-- Placement transforms whose linear part preserves outward directions (rotI, mirI, trI and
    compositions) carry maximal edges to maximal edges. -/
def DirIso (t : GIso pixel) : Prop := ∀ p q p' q', sdir (t.g p) (t.g q) (t.g p') (t.g q') ↔ sdir p q p' q'

theorem dir_trI (a c : Int) : DirIso (trI a c) := fun _ _ _ _ => by simp only [sdir, trI]; omega
theorem dir_mirI : DirIso mirI := fun _ _ _ _ => by simp only [sdir, mirI]; omega
theorem dir_rotI : DirIso rotI := fun _ _ _ _ => by simp only [sdir, rotI]; omega
theorem dir_comp {s t : GIso pixel} (hs : DirIso s) (ht : DirIso t) : DirIso (s.comp t) :=
  fun p q p' q' => (ht _ _ _ _).trans (hs p q p' q')

theorem erun_image (t : GIso pixel) (ht : DirIso t) (A : Rgn Px) (p q a b : Px) :
    ERun (img t A) p q a b ↔ ERun A (t.g p) (t.g q) (t.g a) (t.g b) := by
  have bI : ∀ u v, bnd (img t A) u v ↔ bnd A (t.g u) (t.g v) := fun u v =>
    and_congr Iff.rfl (and_congr Iff.rfl (t.adj_g u v).symm)
  constructor
  · intro h
    induction h with
    | refl hb => exact ERun.refl ((bI _ _).1 hb)
    | step _ hb ha hs ih => exact ERun.step ih ((bI _ _).1 hb) ((t.adj_g _ _).2 ha) ((ht _ _ _ _).2 hs)
  · intro h
    have key : ∀ a' b', ERun A (t.g p) (t.g q) a' b' → ERun (img t A) p q (t.f a') (t.f b') := by
      intro a' b' h
      induction h with
      | refl hb => rw [t.fg, t.fg]; exact ERun.refl ((bI _ _).2 hb)
      | step _ hb ha hs ih =>
        refine ERun.step ih ((bI _ _).2 (by rw [t.gf, t.gf]; exact hb)) ?_ ?_
        · exact (t.adj_iff _ _).2 ha
        · exact (ht _ _ _ _).1 (by rw [t.gf, t.gf, t.gf, t.gf]; exact hs)
    have := key _ _ h; rwa [t.fg, t.fg] at this

theorem esel_run_list (ρ : (Px → Px → Prop) → Prop) : ∀ (ps : List (Rgn Px)), ps.Pairwise (Sep1B pixel) → ∀ p q,
    (ESelP ρ (ULa ps) p q ↔ ∃ a, a ∈ ps ∧ ESelP ρ a p q)
  | [], _, _, _ => ⟨fun ⟨⟨⟨_, h, _⟩, _⟩, _⟩ => absurd h (List.not_mem_nil), fun ⟨_, h, _⟩ => absurd h (List.not_mem_nil)⟩
  | a :: ps, hp, p, q => by
    rw [List.pairwise_cons] at hp
    have e : ULa (a :: ps) = U a (ULa ps) := by
      apply funext; intro z; apply propext; simp only [ULa, U, List.mem_cons]
      exact ⟨fun ⟨b, hb, hz⟩ => hb.elim (fun e => Or.inl (e ▸ hz)) (fun hm => Or.inr ⟨b, hm, hz⟩),
             fun h => h.elim (fun hz => ⟨a, Or.inl rfl, hz⟩) (fun ⟨b, hm, hz⟩ => ⟨b, Or.inr hm, hz⟩)⟩
    have s1 : Sep1 pixel a (ULa ps) := fun u v hu ⟨b, hb, hv⟩ => (hp.1 b hb).1 u v hu hv
    have s2 : Sep1 pixel (ULa ps) a := fun u v ⟨b, hb, hu⟩ hv => (hp.1 b hb).2 u v hu hv
    rw [e, esel_run_decomp ρ s1 s2 p q, esel_run_list ρ ps hp.2 p q]
    simp only [List.mem_cons]
    exact ⟨fun h => h.elim (fun h => ⟨a, Or.inl rfl, h⟩) (fun ⟨b, hb, h⟩ => ⟨b, Or.inr hb, h⟩),
           fun ⟨b, hb, h⟩ => hb.elim (fun e => Or.inl (e ▸ h)) (fun hm => Or.inr ⟨b, hm, h⟩)⟩

theorem esel_run_image (ρ : (Px → Px → Prop) → Prop) (t : GIso pixel) (ht : DirIso t)
    (hρ : ∀ R : Px → Px → Prop, ρ (fun a b => R (t.g a) (t.g b)) ↔ ρ R) (A : Rgn Px) (p q : Px) :
    ESelP ρ (img t A) p q ↔ ESelP ρ A (t.g p) (t.g q) := by
  have e : ERun (img t A) p q = fun a b => ERun A (t.g p) (t.g q) (t.g a) (t.g b) :=
    funext fun a => funext fun b => propext (erun_image t ht A p q a b)
  unfold ESelP; rw [e, hρ]
  exact and_congr (and_congr Iff.rfl (and_congr Iff.rfl (t.adj_g p q).symm)) Iff.rfl

/-- `epred_hier_correct`: edge predicates on maximal edges (EDGE_LENGTH), hierarchical = flat. -/
theorem epred_hier_correct {D : Type} (M : Plan1 pixel D) (ρ : (Px → Px → Prop) → Prop)
    (dir : ∀ d o, o ∈ M.occ d → DirIso o.1)
    (inv : ∀ d o, o ∈ M.occ d → ∀ R : Px → Px → Prop, ρ (fun a b => R (o.1.g a) (o.1.g b)) ↔ ρ R)
    (cover : ∀ d x, M.flat d x ↔ ULa (M.parts d) x)
    (sep : ∀ d, (M.parts d).Pairwise (Sep1B pixel))
    (HS : D → Px → Px → Prop)
    (hrec : ∀ d p q, HS d p q ↔ (ESelP ρ (M.res d) p q ∨ ∃ o, o ∈ M.occ d ∧ HS o.2 (o.1.g p) (o.1.g q))) :
    ∀ d p q, HS d p q ↔ ESelP ρ (M.flat d) p q := by
  have main : ∀ n, ∀ d, M.meas d < n → ∀ p q, HS d p q ↔ ESelP ρ (M.flat d) p q := by
    intro n
    induction n with
    | zero => intro d h; exact absurd h (Nat.not_lt_zero _)
    | succ n ih =>
      intro d hd p q
      have ef : M.flat d = ULa (M.parts d) := funext fun z => propext (cover d z)
      rw [hrec d p q, ef, esel_run_list ρ _ (sep d) p q]
      simp only [Plan1.parts, List.mem_cons, List.mem_map]
      constructor
      · rintro (h | ⟨o, ho, hx⟩)
        · exact ⟨_, Or.inl rfl, h⟩
        · have ihx := (ih o.2 (Nat.lt_of_lt_of_le (M.meas_lt d o ho) (Nat.le_of_lt_succ hd)) _ _).1 hx
          exact ⟨_, Or.inr ⟨o, ho, rfl⟩, (esel_run_image ρ o.1 (dir d o ho) (inv d o ho) _ p q).2 ihx⟩
      · rintro ⟨a, ha | ⟨o, ho, rfl⟩, h⟩
        · subst ha; exact Or.inl h
        · refine Or.inr ⟨o, ho, ?_⟩
          exact (ih o.2 (Nat.lt_of_lt_of_le (M.meas_lt d o ho) (Nat.le_of_lt_succ hd)) _ _).2
            ((esel_run_image ρ o.1 (dir d o ho) (inv d o ho) _ p q).1 h)
  exact fun d p q => main (M.meas d + 1) d (Nat.lt_succ_self _) p q

end HierBoolean.PolyTopo
