#!/usr/bin/env python3
import os
BASE = "${NV_NVDLA_BASE_OASIS:-/scratch1/skoranne/LARGE_DESIGNS/NV_NVDLA_top_out/NV_NVDLA_top.oas}"
OUTDIR = os.path.dirname(os.path.abspath(__file__))
# Chosen layers (manageable counts): role -> (layer,datatype,name)
# L72_D20 count=43294, L65_D20 316152, L71_D20 239276, L70_D20 366321, L69_D20 630737
ROLES = [
    ("diff", "L65_D20"),
    ("poly", "L66_D20"),  # 981448 - medium
    ("li1",  "L70_D20"),
    ("met1", "L71_D20"),
    ("met2", "L72_D20"),
]
# lighter set for large arrays
ROLES_LIGHT = [
    ("a", "L72_D20"),
    ("b", "L71_D20"),
    ("c", "L70_D20"),
]

CASES = [
    ("NV_NVDLA_BASE", "NV_NVDLA_BASE_SELFTEST.ctr", None, 1, "full"),
    ("NV_NVDLA_2x2",  "NV_NVDLA_2x2_SELFTEST.ctr",  "NV_NVDLA_2x2.oas", 4, "full"),
    ("NV_NVDLA_4x4",  "NV_NVDLA_4x4_SELFTEST.ctr",  "NV_NVDLA_4x4.oas", 16, "medium"),
    ("NV_NVDLA_8x8",  "NV_NVDLA_8x8_SELFTEST.ctr",  "NV_NVDLA_8x8.oas", 64, "medium"),
    ("NV_NVDLA_16x16","NV_NVDLA_16x16_SELFTEST.ctr","NV_NVDLA_16x16.oas", 256, "light"),
]

def L(tok): return f"d:{tok}"

def write_full(w, roles):
    diff,poly,li1,met1,met2 = [t for _,t in roles]
    w(f"# --- Boolean basics ---")
    w(f"exec run o:diff_or_poly = {L(diff)} + {L(poly)}")
    w(f"exec run o:diff_and_poly = {L(diff)} * {L(poly)}")
    w(f"exec run o:diff_not_poly = {L(diff)} @ {L(poly)}")
    w(f"exec run o:diff_xor_poly = {L(diff)} ^ {L(poly)}")
    w(f"exec run o:diff_or2_poly = {L(diff)} OR2 {L(poly)}")
    w(f"exec run o:diff_and2_poly = {L(diff)} AND2 {L(poly)}")
    w(f"exec run o:diff_fnot_poly = {L(diff)} ~ {L(poly)}")
    w(f"exec run o:diff_bnot_poly = {L(diff)} ! {L(poly)}")
    w("")
    w("# --- Self-test identity: A AND (B NOT A) == 0 ---")
    pairs = [(diff,poly,"dp"), (poly,li1,"pl"), (li1,met1,"lm1"), (met1,met2,"m12")]
    for a,b,suf in pairs:
        w(f"exec run m:bnot_a_{suf} = {L(b)} @ {L(a)}")
        w(f"exec run m:self_{suf} = {L(a)} * m:bnot_a_{suf}")
        w(f"exec run m:az_self_{suf} = m:self_{suf} ASSERT_ZERO nothing")
    w("")
    w("# --- Boolean identities ---")
    w(f"exec run m:xor_self = {L(diff)} ^ {L(diff)}")
    w(f"exec run m:az_xor_self = m:xor_self ASSERT_ZERO nothing")
    w(f"exec run m:not_self = {L(diff)} @ {L(diff)}")
    w(f"exec run m:az_not_self = m:not_self ASSERT_ZERO nothing")
    w(f"exec run m:and_self = {L(diff)} * {L(diff)}")
    w(f"exec run m:id_and = m:and_self ^ {L(diff)}")
    w(f"exec run m:az_id_and = m:id_and ASSERT_ZERO nothing")
    w(f"exec run m:or_self = {L(diff)} + {L(diff)}")
    w(f"exec run m:id_or = m:or_self ^ {L(diff)}")
    w(f"exec run m:az_id_or = m:id_or ASSERT_ZERO nothing")
    w(f"exec run m:not_sub = o:diff_not_poly @ {L(diff)}")
    w(f"exec run m:az_not_sub = m:not_sub ASSERT_ZERO nothing")
    w("")
    w("# --- Morphological / derivations ---")
    w(f"exec run m:g_poly = {L(poly)} GROW nothing 0.1 0.1 0.1 0.1")
    w(f"exec run m:s_poly = {L(poly)} SHRINK nothing 0.1 0.1 0.1 0.1")
    w(f"exec run o:poly_ring = m:g_poly ~ {L(poly)}")
    w(f"exec run o:poly_inner = {L(poly)} ~ m:s_poly")
    w("")
    w("# --- Topological/DE-9IM box ops (diff vs poly) ---")
    def bin_pair(op,a,b,base):
        nop="NOT_"+op
        w(f"exec run m:{base} = {L(a)} {op} {L(b)}")
        w(f"exec run m:n{base} = {L(a)} {nop} {L(b)}")
        w(f"exec run m:{base}_c = m:{base} * m:n{base}")
        w(f"exec run m:{base}_az = m:{base}_c ASSERT_ZERO nothing")
    bin_pair("INTERACT",diff,poly,"ti")
    w(f"exec run m:ti_u = m:ti + m:nti")
    w(f"exec run m:ti_eq = m:ti_u ^ {L(diff)}")
    w(f"exec run m:ti_eqaz = m:ti_eq ASSERT_ZERO nothing")
    bin_pair("CUT",diff,poly,"tc")
    bin_pair("TOUCH",diff,poly,"tt")
    bin_pair("INSIDE",diff,poly,"tin")
    bin_pair("OUTSIDE",diff,poly,"to")
    w(f"exec run m:to_u = m:to + m:nto")
    w(f"exec run m:to_eq = m:to_u ^ {L(diff)}")
    w(f"exec run m:to_eqaz = m:to_eq ASSERT_ZERO nothing")
    w("")
    w("# --- Egenhofer/DE-9IM relations ---")
    bin_pair("DISJOINT",diff,poly,"disj")
    bin_pair("MEET",diff,poly,"meet")
    bin_pair("OVERLAPS",diff,poly,"ov")
    w(f"exec run m:eqr = {L(diff)} EQUAL {L(diff)}")
    w(f"exec run m:neqr = {L(diff)} NOT_EQUAL {L(diff)}")
    w(f"exec run m:eqr_c = m:eqr * m:neqr")
    w(f"exec run m:eqr_az = m:eqr_c ASSERT_ZERO nothing")
    w(f"exec run m:cont = m:g_poly CONTAINS {L(poly)}")
    w(f"exec run m:ncont = m:g_poly NOT_CONTAINS {L(poly)}")
    w(f"exec run m:cont_c = m:cont * m:ncont")
    w(f"exec run m:cont_az = m:cont_c ASSERT_ZERO nothing")
    w(f"exec run m:covby = {L(poly)} COVEREDBY m:g_poly")
    w(f"exec run m:ncovby = {L(poly)} NOT_COVEREDBY m:g_poly")
    w(f"exec run m:covby_c = m:covby * m:ncovby")
    w(f"exec run m:covby_az = m:covby_c ASSERT_ZERO nothing")
    w("")
    w("# --- Edge topological / DE-9IM edge ops ---")
    for op,base in [("INSIDE_EDGE","ie"),("OUTSIDE_EDGE","oe"),("COINCIDENT_INSIDE_EDGE","cie"),("COINCIDENT_OUTSIDE_EDGE","coe")]:
        w(f"exec run m:{base} = {L(poly)} {op} m:g_poly")
        w(f"exec run m:n{base} = {L(poly)} NOT_{op} m:g_poly")
    for base in ["oe","cie","coe","nie"]:
        w(f"exec run m:{base}_az2 = m:{base} ASSERT_ZERO nothing")
    w("exec run m:ie_exc1 = m:ie * m:oe")
    w("exec run m:ie_exc1z = m:ie_exc1 ASSERT_ZERO nothing")
    w("exec run m:ie_exc2 = m:ie * m:cie")
    w("exec run m:ie_exc2z = m:ie_exc2 ASSERT_ZERO nothing")
    w("exec run m:ie_exc3 = m:ie * m:coe")
    w("exec run m:ie_exc3z = m:ie_exc3 ASSERT_ZERO nothing")
    w("")
    w("# --- More layer-pair coverage ---")
    w(f"exec run o:li1_not_met1 = {L(li1)} @ {L(met1)}")
    w(f"exec run m:self_lm = {L(met1)} * o:li1_not_met1")
    w(f"exec run m:az_self_lm = m:self_lm ASSERT_ZERO nothing")

def write_medium(w, roles):
    # fewer ops, still self-checking
    diff,poly,li1,met1,met2 = [t for _,t in roles]
    w("# --- Boolean basics ---")
    w(f"exec run o:dp_or = {L(diff)} + {L(poly)}")
    w(f"exec run o:dp_and = {L(diff)} * {L(poly)}")
    w(f"exec run o:dp_not = {L(diff)} @ {L(poly)}")
    w(f"exec run o:dp_xor = {L(diff)} ^ {L(poly)}")
    w("")
    w("# --- Identities ---")
    for a,b,suf in [(diff,poly,"dp"),(li1,met1,"lm"),(met1,met2,"m12")]:
        w(f"exec run m:bnot_{suf} = {L(b)} @ {L(a)}")
        w(f"exec run m:self_{suf} = {L(a)} * m:bnot_{suf}")
        w(f"exec run m:az_{suf} = m:self_{suf} ASSERT_ZERO nothing")
    w(f"exec run m:xor_self = {L(diff)} ^ {L(diff)}")
    w(f"exec run m:az_xs = m:xor_self ASSERT_ZERO nothing")
    w(f"exec run m:not_self = {L(diff)} @ {L(diff)}")
    w(f"exec run m:az_ns = m:not_self ASSERT_ZERO nothing")
    w(f"exec run m:and_self = {L(diff)} * {L(diff)}")
    w(f"exec run m:id_and = m:and_self ^ {L(diff)}")
    w(f"exec run m:az_ida = m:id_and ASSERT_ZERO nothing")
    w(f"exec run m:or_self = {L(diff)} + {L(diff)}")
    w(f"exec run m:id_or = m:or_self ^ {L(diff)}")
    w(f"exec run m:az_ido = m:id_or ASSERT_ZERO nothing")
    w("")
    w("# --- Topological complements ---")
    for op,base in [("INTERACT","ti"),("OUTSIDE","to"),("DISJOINT","dj")]:
        w(f"exec run m:{base} = {L(diff)} {op} {L(poly)}")
        w(f"exec run m:n{base} = {L(diff)} NOT_{op} {L(poly)}")
        w(f"exec run m:{base}c = m:{base} * m:n{base}")
        w(f"exec run m:{base}az = m:{base}c ASSERT_ZERO nothing")
    w(f"exec run m:tiu = m:ti + m:nti")
    w(f"exec run m:tieq = m:tiu ^ {L(diff)}")
    w(f"exec run m:tieqaz = m:tieq ASSERT_ZERO nothing")

def write_light(w, roles):
    a,b,c = [t for _,t in roles]
    w("# --- Light self-checking identities (large array) ---")
    for x,suf in [(a,"a"),(b,"b"),(c,"c")]:
        w(f"exec run m:xor_{suf} = {L(x)} ^ {L(x)}")
        w(f"exec run m:az_xor_{suf} = m:xor_{suf} ASSERT_ZERO nothing")
        w(f"exec run m:not_{suf} = {L(x)} @ {L(x)}")
        w(f"exec run m:az_not_{suf} = m:not_{suf} ASSERT_ZERO nothing")
    for x,y,suf in [(a,b,"ab"),(b,c,"bc")]:
        w(f"exec run m:bnot_{suf} = {L(y)} @ {L(x)}")
        w(f"exec run m:self_{suf} = {L(x)} * m:bnot_{suf}")
        w(f"exec run m:az_self_{suf} = m:self_{suf} ASSERT_ZERO nothing")
    w(f"exec run m:and_self = {L(a)} * {L(a)}")
    w(f"exec run m:id_and = m:and_self ^ {L(a)}")
    w(f"exec run m:az_ida = m:id_and ASSERT_ZERO nothing")

for name, ctr_name, wrapper, ninst, mode in CASES:
    lines=[]
    w=lines.append
    w(f"# NV_NVDLA_top self-checking regression: {name}")
    w(f"# Base: {BASE}")
    if wrapper:
        w(f"# Array wrapper: {wrapper} ({ninst} instances, random rotations, deterministic seed)")
        w(f"# Uses sequential multi-file load: base library + wrapper top")
    w(f"# Mode: {mode}")
    w(f"program {name.lower()}_selftest")
    w(f"var temp_folder /tmp/{name.lower()}_selftest/")
    w(f"var temporary_layers 2")
    w(f"var dag_gc 1")
    w(f"var abort_on_assert_zero 2")
    w(f"var debug_verbosity 1")
    w("systeminfo")
    if wrapper:
        w(f"decl hierdesign d = {BASE} db/regressions/nvdla_seq/{wrapper}")
    else:
        w(f"decl hierdesign d = {BASE}")
    w("decl memory m = nothing")
    w(f"decl output o = {name}_output.oas")
    w("info")
    w("")
    if mode == "full":
        write_full(w, ROLES)
    elif mode == "medium":
        write_medium(w, ROLES)
    else:
        write_light(w, ROLES_LIGHT)
    w("")
    w("flush")
    w("end")
    with open(os.path.join(OUTDIR, ctr_name), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("wrote", ctr_name)
