divert(-1)
# File   : ctr_macros.m4
# Purpose: Convenience macros for MAGPARSER control files: set-up, layer algebra, loops,
#          self-checks, design-rule checks, and annotation of the output (per-polygon
#          properties written by exec oasout).  Reference: docs/userguide/ug02_ctr.tex.
#
#   include(`ctr_macros.m4')dnl          with M4PATH=<repo>/src, or give the path
#
# Conventions
#   * A macro expands only when it is followed by "(": the bare word (UNION, OUT, ...) is left
#     alone, so it may appear in comments and names.
#   * No macro has the name of a CTR keyword, operator or FASCL function.
#   * Layers are written db:layer.  Macros that need intermediate layers, and the RULE_* macros,
#     use the work database named by WORK(db) (default t1).
#   * Distances are microns, as in the CTR.  CTR_DBU (default 1000) is the number of database
#     units per micron, used only to convert measured values in the *_UM properties:
#     define(`CTR_DBU', 2000) after the include when the design differs.
#   * Text arguments (descriptions, notes) are given without double quotes; quote them for m4
#     when they hold a comma: NOTE(t1:x, `gate, minimum length').

# ---------------------------------------------------------------- internals
# CTR_DEF(name, body): define name so that it expands only when called with parentheses
define(`_CTR_DEF2', `define(`$1', `ifelse(`$3', `0', ``$4'', `$2')')')
define(`CTR_DEF', `_CTR_DEF2(`$1', `$2', `$'`#', `$'`0')')
# apply $1 to each of the remaining arguments
define(`_CTR_EACH', `ifelse(`$2', `', `', `$1(`$2')`'_CTR_EACH(`$1', shift(shift($@)))')')
# apply $1 to consecutive pairs / triples
define(`_CTR_EACH2', `ifelse(`$2', `', `', `$1(`$2', `$3')`'_CTR_EACH2(`$1', shift(shift(shift($@))))')')
define(`_CTR_EACH3', `ifelse(`$2', `', `', `$1(`$2', `$3', `$4')`'_CTR_EACH3(`$1', shift(shift(shift(shift($@)))))')')
define(`_ctr_work', `t1')
define(`_ctr_n', 0)
define(`_ctr_rules', `')
define(`_ctr_nrules', 0)
define(`CTR_DBU', 1000)
# arithmetic on decimal numbers (m4 eval is integer only)
define(`_CTR_CALC', `esyscmd(`awk "BEGIN{printf \"%.9g\", $1}"')')
# a new intermediate layer of the work database
define(`_CTR_NEW', `define(`_ctr_n', incr(_ctr_n))define(`_ctr_last', _ctr_work`:ctr_tmp'_ctr_n)')
# $1 when it is not empty, else $2 (the result stays quoted)
define(`_CTR_OR', `ifelse(`$1', `', ``$2'', ``$1'')')
define(`_CTR_ENV', `esyscmd(`printf "%s" "$$1"')')

# ---------------------------------------------------------------- environment
CTR_DEF(`ENV', `ifelse(_CTR_ENV(`$1'), `', `$2', `_CTR_ENV(`$1')')')          # ENV(NAME, default)
CTR_DEF(`CTR_DATE', `esyscmd(`date +%Y-%m-%dT%H:%M:%S | tr -d "\n"')')
CTR_DEF(`CTR_HOST', `esyscmd(`hostname | tr -d "\n"')')
CTR_DEF(`CTR_GITREV', `esyscmd(`git rev-parse --short HEAD 2>/dev/null | tr -d "\n"')')

# ---------------------------------------------------------------- program set-up
# PROGRAM(name [, temp_folder]): program header; temp_folder is the directory (ending in /) of the
# backing files of new layers
CTR_DEF(`PROGRAM', `program $1`'ifelse(`$2', `', `', `
var temp_folder $2')')
# OPTIONS(name, value, name, value, ...)
define(`_CTR_VAR', `var $1 $2
')
CTR_DEF(`OPTIONS', `_CTR_EACH2(`_CTR_VAR', $@)dnl')
# INPUT(db, file [, tech]): a design; with tech (SKY130, ASAP7, GT2N) its layer names
CTR_DEF(`INPUT', `ifelse(`$3', `', `', `var tech $3
')decl design $1 = $2')
# WORK(db): a memory database with its empty layer; it becomes the work database
CTR_DEF(`WORK', `define(`_ctr_work', `$1')decl memory $1 = nothing
exec init $1:nothing')
# MEMORY(db): another memory database
CTR_DEF(`MEMORY', `decl memory $1 = nothing
exec init $1:nothing')
# FINISH(): flush and end
CTR_DEF(`FINISH', `flush
end')

# ---------------------------------------------------------------- loops
# FOREACH(`macro', a, b, c, ...): macro(a) macro(b) ...
CTR_DEF(`FOREACH', `_CTR_EACH($@)')
# FORPAIRS(`macro', a1, b1, a2, b2, ...);  FORTRIPLES likewise
CTR_DEF(`FORPAIRS', `_CTR_EACH2($@)')
CTR_DEF(`FORTRIPLES', `_CTR_EACH3($@)')
# LAYERS_INIT(db, l1, l2, ...): empty layers
define(`_CTR_INIT1', `exec init _ctr_db:$1
')
CTR_DEF(`LAYERS_INIT', `define(`_ctr_db', `$1')_CTR_EACH(`_CTR_INIT1', shift($@))dnl')
# LAYERS_COPY(dst_db, src_db, l1, l2, ...): dst_db:l = src_db:l
define(`_CTR_COPY1', `exec run _ctr_db:$1 = _ctr_src:$1 COPY _ctr_work:nothing
')
CTR_DEF(`LAYERS_COPY', `define(`_ctr_db', `$1')define(`_ctr_src', `$2')_CTR_EACH(`_CTR_COPY1', shift(shift($@)))dnl')

# ---------------------------------------------------------------- layer algebra (one statement each)
CTR_DEF(`UNION',     `exec run $1 = $2 + $3')
CTR_DEF(`INTERSECT', `exec run $1 = $2 * $3')
CTR_DEF(`SUBTRACT',  `exec run $1 = $2 @ $3')
CTR_DEF(`SYMDIFF',   `exec run $1 = $2 ^ $3')
CTR_DEF(`DUP',       `exec run $1 = $2 COPY _ctr_work:nothing')
CTR_DEF(`HEAL',      `exec run $1 = $2 MERGE _ctr_work:nothing')
CTR_DEF(`BOUNDS',    `exec run $1 = $2 EXTENT _ctr_work:nothing')
CTR_DEF(`BLOAT',     `exec run $1 = $2 GROW _ctr_work:nothing $3')          # BLOAT(dst, a, d)
CTR_DEF(`ERODE',     `exec run $1 = $2 SHRINK _ctr_work:nothing $3')
CTR_DEF(`RESIZE',    `exec run $1 = $2 SIZE _ctr_work:nothing $3')
CTR_DEF(`CLOSE_GAPS', `exec run $1 = $2 OVERUNDER _ctr_work:nothing $3')    # closing by d
CTR_DEF(`OPEN_NECKS', `exec run $1 = $2 UNDEROVER _ctr_work:nothing $3')    # opening by d
# SELECT(dst, a, SELECTOR, b): INTERACT, INSIDE, OUTSIDE, TOUCH, CUT, NOT_INTERACT, ...
CTR_DEF(`SELECT',    `exec run $1 = $2 $3 $4')
# FILTER(dst, a, PREDICATE, comparison...): FILTER(t1:big, d1:met1, AREA, > 0.5)
CTR_DEF(`FILTER',    `exec run $1 = $2 $3 _ctr_work:nothing $4`'ifelse(`$5', `', `', ` $5')')
# UNION_ALL(dst, a, b, c, ...) and INTERSECT_ALL: n-ary forms through intermediate layers
CTR_DEF(`UNION_ALL', `ifelse(`$3', `', `exec run $1 = $2 COPY _ctr_work:nothing', `_CTR_NARY(`+', $@)')')
CTR_DEF(`INTERSECT_ALL', `ifelse(`$3', `', `exec run $1 = $2 COPY _ctr_work:nothing', `_CTR_NARY(`*', $@)')')
# _CTR_NARY(op, dst, a, b, rest...)
define(`_CTR_NARY', `ifelse(`$5', `', `exec run $2 = $3 $1 $4',
`_CTR_NEW`'exec run _ctr_last = $3 $1 $4
_CTR_NARY(`$1', `$2', _ctr_last, shift(shift(shift(shift($@)))))')')
# RING_OUT(dst, a, d): the band of width d outside a;  RING_IN: inside
CTR_DEF(`RING_OUT', `_CTR_NEW`'exec run _ctr_last = $2 GROW _ctr_work:nothing $3
exec run $1 = _ctr_last @ $2')
CTR_DEF(`RING_IN', `_CTR_NEW`'exec run _ctr_last = $2 SHRINK _ctr_work:nothing $3
exec run $1 = $2 @ _ctr_last')
# DEVICE_LAYERS(prefix, poly, diff): prefix_gate, prefix_sd (diffusion outside the gate), prefix_field (poly outside)
CTR_DEF(`DEVICE_LAYERS', `exec run $1_gate = $2 * $3
exec run $1_sd = $3 @ $1_gate
exec run $1_field = $2 @ $1_gate')

# ---------------------------------------------------------------- self-checks
CTR_DEF(`CHECK_EMPTY', `exec run _ctr_work:nothing = $1 ASSERT_ZERO _ctr_work:nothing')
CTR_DEF(`CHECK_THIN', `exec run _ctr_work:nothing = $1 ASSERT_THIN _ctr_work:nothing $2')
# CHECK_SAME(a, b): a and b cover the same region
CTR_DEF(`CHECK_SAME', `_CTR_NEW`'exec run _ctr_last = $1 ^ $2
exec run _ctr_work:nothing = _ctr_last ASSERT_ZERO _ctr_work:nothing')
# CHECK_INSIDE(a, b): a lies inside b
CTR_DEF(`CHECK_INSIDE', `_CTR_NEW`'exec run _ctr_last = $1 @ $2
exec run _ctr_work:nothing = _ctr_last ASSERT_ZERO _ctr_work:nothing')
# CHECK_APART(a, b): a and b do not overlap
CTR_DEF(`CHECK_APART', `_CTR_NEW`'exec run _ctr_last = $1 * $2
exec run _ctr_work:nothing = _ctr_last ASSERT_ZERO _ctr_work:nothing')

# ---------------------------------------------------------------- reports
define(`_CTR_SP', ` $1')
CTR_DEF(`REPORT', `exec measure`'_CTR_EACH(`_CTR_SP', $@)')              # REPORT(db:a, db:b, ...)
CTR_DEF(`COUNTS', `exec count`'_CTR_EACH(`_CTR_SP', $@)')
CTR_DEF(`PROPS_CSV', `exec propdump $1 $2')                              # PROPS_CSV(layer, file.csv)

# ---------------------------------------------------------------- annotation: per-polygon properties
# PROPS(layer, NAME1, expr1, NAME2, expr2, ...): any FASCL expressions of the polygon id
define(`_CTR_PNAMES', `ifelse(`$1', `', `', `$1`'ifelse(`$3', `', `', `,')_CTR_PNAMES(shift(shift($@)))')')
define(`_CTR_PBODY', `ifelse(`$1', `', `', ` $1 = $2`'ifelse(`$3', `', `', `;')_CTR_PBODY(shift(shift($@)))')')
CTR_DEF(`PROPS', `PROPERTY:_CTR_PNAMES(shift($@)) = $1 FASCL [ (id)_CTR_PBODY(shift($@)) ] _ctr_work:nothing')
# NOTE(layer, text [, NAME]): the same text on every polygon (property NOTE)
CTR_DEF(`NOTE', `PROPERTY:_CTR_OR(`$3', `NOTE') = $1 FASCL [ (id) _CTR_OR(`$3', `NOTE') = "$2" ] _ctr_work:nothing')
# TAG(layer, NAME, number): the same number on every polygon
CTR_DEF(`TAG', `PROPERTY:$2 = $1 FASCL [ (id) $2 = $3 ] _ctr_work:nothing')
# PROP_GEOMETRY(layer): A_UM2, P_UM, W_UM, H_UM, NVERT of every polygon
CTR_DEF(`PROP_GEOMETRY', `PROPERTY:A_UM2,P_UM,W_UM,H_UM,NVERT = $1 FASCL [ (id) A_UM2 = AREA(id) / _CTR_CALC(CTR_DBU*CTR_DBU); P_UM = PERIMETER(id) / CTR_DBU.0; W_UM = BBOX_WIDTH(id) / CTR_DBU.0; H_UM = BBOX_HEIGHT(id) / CTR_DBU.0; NVERT = VERTICES(id) ] _ctr_work:nothing')
# PROP_BBOX(layer): X1, Y1, X2, Y2 in database units
CTR_DEF(`PROP_BBOX', `PROPERTY:X1,Y1,X2,Y2 = $1 FASCL [ (id) X1 = BBOX_X1(id); Y1 = BBOX_Y1(id); X2 = BBOX_X2(id); Y2 = BBOX_Y2(id) ] _ctr_work:nothing')
# PROP_ID(layer): PNUM, the canonical polygon number
CTR_DEF(`PROP_ID', `PROPERTY:PNUM = $1 FASCL [ (id) PNUM = POLYGON_NUMBER(id) ] _ctr_work:nothing')
# PROP_NET(layer): NET after a CONNECT;  PROP_NETNAME(layer): NET and NAME after exec defcheck
CTR_DEF(`PROP_NET', `PROPERTY:NET = $1 FASCL [ (id) NET = NET_ID(id) ] _ctr_work:nothing')
CTR_DEF(`PROP_NETNAME', `PROPERTY:NET,NAME = $1 FASCL [ (id) NET = NET_ID(id); NAME = NET_NAME(id) ] _ctr_work:nothing')
# PROP_LINE_END(layer): LE_DIR, LE_W_UM, LE_L_UM (Manhattan layers)
CTR_DEF(`PROP_LINE_END', `PROPERTY:LE_DIR,LE_W_UM,LE_L_UM = $1 FASCL [ (id) LE_DIR = LINE_END_DIR(id); LE_W_UM = LINE_END_WIDTH(id) / CTR_DBU.0; LE_L_UM = LINE_END_LENGTH(id) / CTR_DBU.0 ] _ctr_work:nothing')
# CLASSIFY(layer, NAME, expr, limit1, label1, limit2, label2, ..., label_else):
#   NAME = label1 when expr < limit1, else label2 when expr < limit2, ..., else label_else
define(`_CTR_CLASS', `ifelse(`$3', `', `"$2"', `IF(($1) < $2, "$3", _CTR_CLASS(`$1', shift(shift(shift($@)))))')')
CTR_DEF(`CLASSIFY', `PROPERTY:$2 = $1 FASCL [ (id) $2 = _CTR_CLASS(`$3', shift(shift(shift($@)))) ] _ctr_work:nothing')
# STAMP(layer [, text]): provenance on every polygon: CTR program text, user, host, date, git revision
CTR_DEF(`STAMP', `PROPERTY:STAMP = $1 FASCL [ (id) STAMP = STRUCT(by = "_CTR_ENV(`USER')", host = "CTR_HOST()", date = "CTR_DATE()", rev = "CTR_GITREV()"`'ifelse(`$2', `', `', `, what = "$2"')) ] _ctr_work:nothing')

# ---------------------------------------------------------------- output
# OUT(layer, file.oas, L, D): one layer with its properties
CTR_DEF(`OUT', `exec oasout $1 $2 $3 $4')
# OUT_DB(db, file.oas, name1, L1, D1, name2, L2, D2, ...): several layers of one database, one file
define(`_CTR_MAP1', `  $1=$2:$3
')
CTR_DEF(`OUT_DB', `exec oasout $1 $2 [
_CTR_EACH3(`_CTR_MAP1', shift(shift($@)))]')
# OUT_NOTED(layer, file.oas, L, D, text): NOTE, geometry properties and STAMP, then OUT
CTR_DEF(`OUT_NOTED', `NOTE(`$1', `$5')
PROP_GEOMETRY(`$1')
STAMP(`$1')
OUT(`$1', `$2', `$3', `$4')')

# ---------------------------------------------------------------- design-rule checks
# Every RULE_* macro computes the violations into <work>:<name>, counts them, and annotates each
# violation polygon with RULE (name), DESC (text), SRC (checked layers), LIMIT (the value),
# A_UM2 and its bounding box X1 Y1 X2 Y2.  The rules are remembered:
#   RULES_REPORT()            exec measure of every rule layer
#   RULES_OUT(prefix, L0)     prefix<name>.oas for every rule, layer numbers L0, L0+1, ... datatype 0
#   RULES_CSV(prefix)         prefix<name>.csv, the property table of every rule
#   RULES_CLEAN()             ASSERT_ZERO on every rule layer (level: var abort_on_assert_zero)
define(`_CTR_RULE_END', `define(`_ctr_rules', defn(`_ctr_rules')``$1',')define(`_ctr_nrules', incr(_ctr_nrules))dnl
exec count _ctr_work:$1
PROPERTY:RULE,DESC,SRC,LIMIT,A_UM2,X1,Y1,X2,Y2 = _ctr_work:$1 FASCL [ (id) RULE = "$1"; DESC = "$3"; SRC = "$2"; LIMIT = $4; A_UM2 = AREA(id) / _CTR_CALC(CTR_DBU*CTR_DBU); X1 = BBOX_X1(id); Y1 = BBOX_Y1(id); X2 = BBOX_X2(id); Y2 = BBOX_Y2(id) ] _ctr_work:nothing')
# RULE(name, src-text, description, limit, A op B ...): any one-statement check; the result is the violation
CTR_DEF(`RULE', ``#' RULE $1: $3
exec run _ctr_work:$1 = $5
_CTR_RULE_END(`$1', `$2', `$3', `$4')')
# RULE_WIDTH(name, layer, w [, description]): parts of layer narrower than w (removed by an opening by w/2)
CTR_DEF(`RULE_WIDTH', ``#' RULE $1: _CTR_OR(`$4', `width of $2 under $3')
_CTR_NEW`'exec run _ctr_last = $2 UNDEROVER _ctr_work:nothing _CTR_CALC(`$3/2')
exec run _ctr_work:$1 = $2 @ _ctr_last
_CTR_RULE_END(`$1', `$2', _CTR_OR(`$4', `width of $2 under $3'), `$3')')
# RULE_SPACE(name, layer, s [, description]): gaps and notches of layer narrower than s (filled by a closing by s/2)
CTR_DEF(`RULE_SPACE', ``#' RULE $1: _CTR_OR(`$4', `space of $2 under $3')
_CTR_NEW`'exec run _ctr_last = $2 OVERUNDER _ctr_work:nothing _CTR_CALC(`$3/2')
exec run _ctr_work:$1 = _ctr_last @ $2
_CTR_RULE_END(`$1', `$2', _CTR_OR(`$4', `space of $2 under $3'), `$3')')
# RULE_AREA(name, layer, a [, description]): polygons of layer with area under a (um^2)
CTR_DEF(`RULE_AREA', ``#' RULE $1: _CTR_OR(`$4', `area of $2 under $3')
exec run _ctr_work:$1 = $2 AREA _ctr_work:nothing < $3
_CTR_RULE_END(`$1', `$2', _CTR_OR(`$4', `area of $2 under $3'), `$3')')
# RULE_ENCLOSURE(name, inner, outer, e [, description]): where outer does not enclose inner by e
CTR_DEF(`RULE_ENCLOSURE', ``#' RULE $1: _CTR_OR(`$5', `$3 encloses $2 by less than $4')
_CTR_NEW`'exec run _ctr_last = $2 GROW _ctr_work:nothing $4
exec run _ctr_work:$1 = _ctr_last @ $3
_CTR_RULE_END(`$1', `$2 $3', _CTR_OR(`$5', `$3 encloses $2 by less than $4'), `$4')')
# RULE_SEPARATION(name, a, b, s [, description]): where a comes closer than s to b
CTR_DEF(`RULE_SEPARATION', ``#' RULE $1: _CTR_OR(`$5', `$2 closer than $4 to $3')
_CTR_NEW`'exec run _ctr_last = $2 GROW _ctr_work:nothing $4
exec run _ctr_work:$1 = _ctr_last * $3
_CTR_RULE_END(`$1', `$2 $3', _CTR_OR(`$5', `$2 closer than $4 to $3'), `$4')')
# RULE_NO_OVERLAP(name, a, b [, description]): where a overlaps b
CTR_DEF(`RULE_NO_OVERLAP', ``#' RULE $1: _CTR_OR(`$4', `$2 overlaps $3')
exec run _ctr_work:$1 = $2 * $3
_CTR_RULE_END(`$1', `$2 $3', _CTR_OR(`$4', `$2 overlaps $3'), `0')')
# RULE_COVERED(name, a, b [, description]): parts of a not covered by b
CTR_DEF(`RULE_COVERED', ``#' RULE $1: _CTR_OR(`$4', `$2 outside $3')
exec run _ctr_work:$1 = $2 @ $3
_CTR_RULE_END(`$1', `$2 $3', _CTR_OR(`$4', `$2 outside $3'), `0')')

define(`_CTR_R_MEAS', ` _ctr_work:$1')
CTR_DEF(`RULES_REPORT', `ifelse(_ctr_nrules, `0', ``#' no rules', `exec measure`'_CTR_EACH(`_CTR_R_MEAS', _ctr_rules)')')
define(`_CTR_R_OUT', `exec oasout _ctr_work:$1 _ctr_pfx`'$1.oas _ctr_lnum 0
define(`_ctr_lnum', incr(_ctr_lnum))')
CTR_DEF(`RULES_OUT', `define(`_ctr_pfx', `$1')define(`_ctr_lnum', _CTR_OR(`$2', `1000'))_CTR_EACH(`_CTR_R_OUT', _ctr_rules)dnl')
define(`_CTR_R_CSV', `exec propdump _ctr_work:$1 _ctr_pfx`'$1.csv
')
CTR_DEF(`RULES_CSV', `define(`_ctr_pfx', `$1')_CTR_EACH(`_CTR_R_CSV', _ctr_rules)dnl')
define(`_CTR_R_ZERO', `exec run _ctr_work:nothing = _ctr_work:$1 ASSERT_ZERO _ctr_work:nothing
')
CTR_DEF(`RULES_CLEAN', `_CTR_EACH(`_CTR_R_ZERO', _ctr_rules)dnl')
divert(0)dnl
