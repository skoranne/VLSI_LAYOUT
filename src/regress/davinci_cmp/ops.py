"""The operations both tools run, in one list.

Each entry: (name, kind, A, B, value[, value2]).  Layers are SKY130 names; an operation is left
out when the design does not draw one of its layers.  The MAGPARSER spelling and the Davinci
spelling of each kind are in mp_line() and dv_run(); the equivalences are the ones
KLAYOUT_OPERATIONS.md states against KLayout, which Davinci follows.
"""

LAYERS = {
    "poly": (66, 20), "li1": (67, 20), "met1": (68, 20), "met2": (69, 20), "met3": (70, 20),
    "met4": (71, 20), "met5": (72, 20),
    "licon": (66, 44), "mcon": (67, 44), "via": (68, 44), "via2": (69, 44), "via3": (70, 44),
}

OPS = []
for a, b in (("li1", "met1"), ("met1", "met2"), ("met2", "met3")):
    for k in ("and", "or", "xor", "not"):
        OPS.append((f"{a}_{k}_{b}", k, a, b))
OPS += [
    ("via_not_met1", "not", "via", "met1"),
    ("mcon_not_li1", "not", "mcon", "li1"),
    ("via_and_met2", "and", "via", "met2"),
    # sizing (um)
    ("met1_grow_0p1", "size", "met1", None, 0.1),
    ("met1_shrink_0p05", "size", "met1", None, -0.05),
    ("met2_grow_0p1", "size", "met2", None, 0.1),
    ("li1_shrink_0p05", "size", "li1", None, -0.05),
    # polygon selectors
    ("via_overlapping_met1", "interact", "via", "met1"),
    ("via_inside_met1", "inside", "via", "met1"),
    ("via_notinteracting_met2", "outside", "via", "met2"),
    ("met1_overlapping_via", "interact", "met1", "via"),
    ("met2_overlapping_via", "interact", "met2", "via"),
    ("li1_notinteracting_met1", "outside", "li1", "met1"),
    # distance checks at the SKY130 rule values (projection metric)
    ("li1_width_0p17", "width", "li1", None, 0.17),
    ("li1_space_0p17", "space", "li1", None, 0.17),
    ("met1_width_0p14", "width", "met1", None, 0.14),
    ("met1_space_0p14", "space", "met1", None, 0.14),
    ("met2_width_0p14", "width", "met2", None, 0.14),
    ("met2_space_0p14", "space", "met2", None, 0.14),
    ("met3_width_0p30", "width", "met3", None, 0.30),
    ("met3_space_0p30", "space", "met3", None, 0.30),
    ("met1_encl_via_0p055", "encl", "met1", "via", 0.055),
    ("met2_encl_via_0p055", "encl", "met2", "via", 0.055),
    # the same checks past the rule value, so that the answer is not empty
    ("met1_width_0p20", "width", "met1", None, 0.20),
    ("met1_space_0p20", "space", "met1", None, 0.20),
    ("met2_space_0p20", "space", "met2", None, 0.20),
    # polygon predicates
    ("met1_area_lt_0p083", "area", "met1", None, 0.0, 0.083),
    ("met2_area_lt_0p0676", "area", "met2", None, 0.0, 0.0676),
    ("li1_rectangles", "rect", "li1", None),
]

REGION_KINDS = {"and", "or", "xor", "not", "size", "interact", "inside", "outside", "area", "rect"}
GROUP = {"and": "boolean", "or": "boolean", "xor": "boolean", "not": "boolean", "size": "sizing",
         "interact": "selector", "inside": "selector", "outside": "selector",
         "width": "distance", "space": "distance", "encl": "distance",
         "area": "predicate", "rect": "predicate"}


def ops_for(present):
    """The operations whose layers are all in `present` (a set of (layer, datatype)).

    DVCMP_OPS=name,name,... restricts the list (large designs).
    """
    import os
    only = [n for n in os.environ.get("DVCMP_OPS", "").split(",") if n]
    out = []
    for op in OPS:
        if only and op[0] not in only:
            continue
        need = [op[2]] + ([op[3]] if op[3] else [])
        if all(LAYERS[n] in present for n in need):
            out.append(op)
    return out


def mp_layer(n):
    l, d = LAYERS[n]
    return f"d:L{l}_D{d}"


def mp_line(op):
    name, kind, a, b = op[:4]
    A = mp_layer(a)
    B = mp_layer(b) if b else "nothing"
    if kind in ("and", "or", "xor", "not"):
        sym = {"and": "*", "or": "+", "xor": "^", "not": "@"}[kind]
        return f"exec run m:{name} = {A} {sym} {B}"
    if kind == "size":
        return f"exec run m:{name} = {A} SIZE nothing {op[4]}"
    if kind in ("interact", "inside", "outside"):
        kw = {"interact": "POLY_INTERACT", "inside": "POLY_INSIDE", "outside": "POLY_OUTSIDE"}[kind]
        return f"exec run m:{name} = {A} {kw} {B}"
    if kind == "width":
        return f"exec run m:{name} = {A} DIM_WIDTH nothing {op[4]}"
    if kind == "space":
        return f"exec run m:{name} = {A} DIM_SPACE nothing {op[4]}"
    if kind == "encl":
        return f"exec run m:{name} = {A} DIM_ENCLOSURE {B} {op[4]}"
    if kind == "area":
        return f"exec run m:{name} = {A} POLY_AREA nothing {op[4]} {op[5]}"
    if kind == "rect":
        return f"exec run m:{name} = {A} POLY_RECT nothing"
    raise ValueError(kind)


def dv_run(dv, op, L):
    """Run one operation on Davinci layers L[name]; returns the result layer."""
    name, kind, a, b = op[:4]
    A = L[a]
    B = L[b] if b else None
    if kind == "and":
        return A & B
    if kind == "or":
        return A | B
    if kind == "xor":
        return A.xor(B)
    if kind == "not":
        return A - B
    if kind == "size":
        return A.sized(op[4])
    if kind == "interact":
        return A.overlapping(B)
    if kind == "inside":
        return A.inside(B)
    if kind == "outside":
        return A.not_interacting(B)
    if kind == "width":
        return A.width(op[4], dv.projection)
    if kind == "space":
        return A.space(op[4], dv.projection)
    if kind == "encl":
        return A.enclosing(B, op[4], dv.projection)
    if kind == "area":
        return A.with_area(op[4], op[5])
    if kind == "rect":
        return A.rectangles()
    raise ValueError(kind)
