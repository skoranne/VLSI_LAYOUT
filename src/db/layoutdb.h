#ifndef LAYOUTDB_H
#define LAYOUTDB_H

#include <stdint.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct ldb_file ldb_file_t;

typedef struct {
    int64_t xmin, ymin, xmax, ymax;
    int valid;
} ldb_extent_t;

/* Open options: flags bitmask */
#define LDB_OPEN_DEFAULT      0u
#define LDB_OPEN_STRICT       1u  /* OASIS: enforce/expect STRICT mode semantics; strict validation */
#define LDB_OPEN_PROPERTY     2u  /* parse and retain properties (PROPERTY mode) */
#define LDB_OPEN_LOW_MEMORY   4u  /* keep large-cell geometry in disk-access/on-demand storage */
#define LDB_OPEN_SHAPES       8u  /* OASIS: also keep exact polygons, paths and texts next to the boxes
                                     (lossless model re-encoding, ldb_iterate_polygons); can take
                                     several times the box memory on flat polygon-heavy files.
                                     GDSII always keeps them (except with LOW_MEMORY). */
#define LDB_OPEN_GEOMETRY_ONLY 16u /* boxes and placements only: no properties (not even placement
                                     names), texts or exact polygons. For consumers that only
                                     flatten boxes (the MAGPARSER loader); overrides PROPERTY,
                                     SHAPES and the OASIS strict-mode property retention. */
#define LDB_OPEN_CURVES      32u  /* OASIS: MULTIGONs as curves only (LdbCell::curves), not in boxes and polygons */

typedef struct {
    uint32_t flags;
    uint64_t large_cell_box_threshold; /* if >0, cells with more boxes than this use disk/on-demand storage in LOW_MEMORY mode */
} ldb_open_opts_t;

/* Message of the last failed call on this thread (every entry point catches C++ exceptions and
   returns its error value instead; see ldb_guard.hpp). Limits (environment): LDB_MAX_DEPTH
   (hierarchy depth, default 1000), LDB_MAX_SHAPES (shapes per load, repetitions expanded),
   LDB_MAX_FLAT (placements + shapes of one flat walk, checked in O(cells) before it; 0 = no limit,
   the default). */
const char* ldb_last_error(void);

ldb_file_t* ldb_open(const char* path, char* errbuf, size_t errbuf_sz);
ldb_file_t* ldb_open_opts(const char* path, const ldb_open_opts_t* opts, char* errbuf, size_t errbuf_sz);
/* Attach a previously opened layout file as an external cell library for `f`.
   Missing or empty-stub cell references in `f` resolve from attached libraries
   (most recently attached first). Caller retains ownership of `lib`. */
int ldb_attach_library(ldb_file_t* f, ldb_file_t* lib);
void ldb_close(ldb_file_t* f);
int ldb_format(const ldb_file_t* f); /* 1=GDSII, 2=OASIS, 0=unknown */
int ldb_is_strict(const ldb_file_t* f); /* 1 if OASIS STRICT mode indicated/enforced */
size_t ldb_memory_bytes(const ldb_file_t* f);

/* 1) whole file extent */
int ldb_extent_whole(ldb_file_t* f, ldb_extent_t* out);
/* 2) extents per cell/layer: callback for each (cell,layer,datatype,extent) */
typedef void (*ldb_cell_layer_cb)(void* ud, const char* cell, int layer, int datatype, ldb_extent_t ext);
int ldb_extent_by_cell_layer(ldb_file_t* f, ldb_cell_layer_cb cb, void* ud);

/* Iterate geometry as boxes (bbox of each element). element_kind: 0=boundary/polygon,1=path,2=box/rect,3=sref,4=aref,5=other */
typedef void (*ldb_box_cb)(void* ud, const char* cell, int layer, int datatype, int element_kind,
                           int64_t x1, int64_t y1, int64_t x2, int64_t y2);
int ldb_iterate_boxes(ldb_file_t* f, ldb_box_cb cb, void* ud);
/* Iterate geometry as boxes with hierarchy flattened (SREF/AREF expanded). */
int ldb_iterate_boxes_flat(ldb_file_t* f, ldb_box_cb cb, void* ud);
/* Streaming flat load (OASIS): boxes are passed to cb while parsing, nothing is stored.
   Returns 0 ok, 2 hierarchical file (fall back to ldb_open), 3 not OASIS, -1 error. */
int ldb_stream_boxes(const char* path, ldb_box_cb cb, void* ud, char* errbuf, size_t errbuf_sz);
/* The same in batches of n boxes of one layer (x1,y1,x2,y2 each, lower corner first; boxes without
   area are left out).  The boxes of a layer come in file order.  cb is always called from the calling
   thread; the parser runs beside it in a thread of its own unless OMP_NUM_THREADS is 1 or
   LDB_STREAM_THREAD is 0.  cb returns 0, or 1 for "no more of this layer" (some may still come).
   Also returns 4: a coordinate does not fit 32 bits (errbuf). */
typedef int (*ldb_batch_cb)(void* ud, int layer, int datatype, const int32_t* xyxy, int64_t n);
int ldb_stream_batches(const char* path, ldb_batch_cb cb, void* ud, char* errbuf, size_t errbuf_sz);

void ldb_stream_exact(int on);                          /* slanted shapes as one batch of bounding boxes only */
int ldb_stream_slanted(int layer, int datatype);        /* 1: the last ldb_stream_batches met such a shape there, 0: no,
                                                           -1: it did not run this way, or not to its end */
/* The exact flattened shapes of nsel layers of an OASIS file (polygons, rectangles, path outlines) in
   batches, without holding the file's shapes in memory (layoutdb.cpp).  cb(ud, k, np, n, nv, xy): np shapes
   of selection k with n[i] vertices, x and y in turn; k = -1: forget everything given so far.  It returns 0, or
   1 to stop.  Of a file with a hierarchy only layers with slanted shapes are given (every layer when
   a cell is placed at an angle that is no multiple of 90 degrees).  cell: NULL or "" for all top cells.
   *nshapes: shapes given, or met in the selected layers.  0 ok, 1 stopped by cb, 3 not OASIS, -2 no such
   cell, -1 error (errbuf). */
typedef int (*ldb_shape_cb)(void* ud, int k, int64_t np, const int32_t* n, int64_t nv, const int32_t* xy);
int ldb_stream_shapes(const char* path, const char* cell, int nsel, const int* layers, const int* dts,
                      ldb_shape_cb cb, void* ud, int64_t* nshapes, char* errbuf, size_t errbuf_sz);

/* Iterate geometry as polygons with explicit vertices (DBU coordinates).
   xs/ys have npts entries. For bbox-only elements, a 4-point closed rectangle is emitted.
   element_kind: 0=boundary/polygon,1=path,2=box/rect */
typedef void (*ldb_poly_cb)(void* ud, const char* cell, int layer, int datatype, int element_kind,
                            int npts, const int64_t* xs, const int64_t* ys);
int ldb_iterate_polygons(ldb_file_t* f, ldb_poly_cb cb, void* ud);
int ldb_iterate_polygons_flat(ldb_file_t* f, ldb_poly_cb cb, void* ud);
/* Flat polygons of the hierarchy below one cell (NULL/"": all top cells); -2: no such cell. */
int ldb_iterate_polygons_flat_cell(ldb_file_t* f, const char* cell, ldb_poly_cb cb, void* ud);

/* Iterate TEXT elements (DBU coordinates). str is UTF-8 (OASIS TEXT) or ASCII (GDSII STRING). */
typedef void (*ldb_text_cb)(void* ud, const char* cell, int layer, int texttype,
                            int64_t x, int64_t y, const char* str);
int ldb_iterate_texts(ldb_file_t* f, ldb_text_cb cb, void* ud);
int ldb_iterate_texts_flat(ldb_file_t* f, ldb_text_cb cb, void* ud);
/* 3) print cell hierarchy to FILE* as text */
int ldb_print_hierarchy(ldb_file_t* f, void* out_fp);
/* 4) print property name table */
int ldb_print_propnames(ldb_file_t* f, void* out_fp);

/* Property callback: target_kind 0=file,1=cell,2=element,3=instance */
typedef void (*ldb_property_cb)(void* ud, int target_kind, const char* cell, const char* propname, const char* propvalue);
int ldb_iterate_properties(ldb_file_t* f, ldb_property_cb cb, void* ud);

/* GDSII writer: a file read from GDSII is written back record for record (lossless);
   any other model (e.g. read from OASIS) is encoded as GDSII from the model. 0 on success. */
int ldb_write_gdsii(const ldb_file_t* f, const char* out_path, char* errbuf, size_t errbuf_sz);
/* Database units per micron (OASIS START unit, GDSII UNITS); 0 if unknown. */
double ldb_dbu_per_micron(const ldb_file_t* f);

/* OASIS writer options (oasis_writer.cpp, streaming writer oasis_writer.hpp). */
typedef struct {
    int strict;              /* 1: strict name tables, references by number, S_* properties (default 1) */
    int cblock_kb;           /* CBLOCK size in KiB of uncompressed records; 0 = no compression (default 4096) */
    int repetitions;         /* 1: find rectangle arrays and write them as repetitions (default 1) */
    int validation;          /* 0 none, 1 CRC32, 2 CHECKSUM32 (default 1) */
    int reencode;            /* 1: re-encode a model read from OASIS instead of copying its bytes (default 0) */
    int independent_cblocks; /* 1: every CBLOCK decodes without the previous one's modal state (default 0) */
    int deflate_level;       /* zlib level 1..9 (default 6) */
} ldb_oasis_write_opts_t;
void ldb_oasis_write_opts_default(ldb_oasis_write_opts_t* o);
int ldb_write_oasis_opts(const ldb_file_t* f, const char* out_path, const ldb_oasis_write_opts_t* o,
                         char* errbuf, size_t errbuf_sz);
/* OASIS writer with the default options */
int ldb_write_oasis(const ldb_file_t* f, const char* out_path, char* errbuf, size_t errbuf_sz);
/* in_path (GDSII or OASIS) as OASIS with to_dbu database units per micron, the same geometry in microns.
   Exact, or nothing: 2 = a coordinate is not on the new grid, *fit = a unit that suits all. 0 ok, -1 error */
int ldb_rescale_to_oasis(const char* in_path, const char* out_path, int64_t to_dbu, int64_t* fit,
                         char* errbuf, size_t errbuf_sz);
/* create synthetic GEAR-like curvilinear MULTIGON OASIS for 3DIC test */
int ldb_write_oasis_gear_multigon(const char* out_path, char* errbuf, size_t errbuf_sz);


/* Fast open of an OASIS file by its tables only (oasis_tables.cpp): unit, S_TOP_CELL,
   CELLNAME table with S_CELL_OFFSET / S_BOUNDING_BOX, LAYERNAME table. No geometry decode. */
typedef struct ldb_oas_info ldb_oas_info_t;
ldb_oas_info_t* ldb_oas_info_open(const char* path, char* errbuf, size_t errbuf_sz);
void   ldb_oas_info_close(ldb_oas_info_t* info);
int    ldb_oas_info_strict(const ldb_oas_info_t* info);      /* 1: strict CELLNAME table present */
int    ldb_oas_info_offsets_ok(const ldb_oas_info_t* info);  /* 1: every S_CELL_OFFSET hits its CELL */
double ldb_oas_info_unit(const ldb_oas_info_t* info);        /* database steps per micron */
double ldb_oas_info_open_ms(const ldb_oas_info_t* info);
int    ldb_oas_info_top(const ldb_oas_info_t* info, char* name, int len);
int    ldb_oas_info_n_layernames(const ldb_oas_info_t* info);
/* hi = -1 means unbounded */
int    ldb_oas_info_layername(const ldb_oas_info_t* info, int i, int64_t* l_lo, int64_t* l_hi,
                              int64_t* d_lo, int64_t* d_hi, int* is_text, char* name, int len);
int    ldb_oas_info_layer_name(const ldb_oas_info_t* info, int layer, int datatype, char* name, int len);
int    ldb_oas_info_n_cells(const ldb_oas_info_t* info);
/* bbox = x1,y1,x2,y2; bbox_flags = -1 when the cell has no S_BOUNDING_BOX; offset = -1 when no S_CELL_OFFSET */
int    ldb_oas_info_cell(const ldb_oas_info_t* info, int i, char* name, int len, int64_t* offset,
                         int* bbox_flags, int64_t* bbox);
/* file properties (after START, inside leading CBLOCKs too): name and values (numbers in
   decimal) joined by tabs; returns the value count, -1 for a bad index */
int    ldb_oas_info_n_fileprops(const ldb_oas_info_t* info);
int    ldb_oas_info_fileprop(const ldb_oas_info_t* info, int i, char* name, int len, char* values, int vlen);

/* MAGVIEWER sidecar index (oasis_sidecar.cpp) for flat OASIS files: random access by CBLOCK
   ("unit"), per-unit per-layer box counts and bboxes, modal-state snapshots where a unit
   depends on what came before it, and a per-layer density pyramid (box count + covered area
   per tile, 2x2 reduced per level). Layer and unit indices are 0-based. */
typedef struct ldb_mvi ldb_mvi_t;
/* 0 ok, 2 hierarchical file (not supported yet), -1 error; errbuf gets a one-line summary on success */
int        ldb_mvi_build(const char* oas_path, const char* mvi_path, int grid, char* errbuf, size_t errbuf_sz);
/* NULL when missing, stale (OASIS size/mtime changed) or invalid */
ldb_mvi_t* ldb_mvi_open(const char* oas_path, const char* mvi_path, char* errbuf, size_t errbuf_sz);
/* mvi_path NULL/"": <oas>.mvi, or $MAGVIEWER_CACHE_DIR / $TMPDIR when the directory is read-only */
ldb_mvi_t* ldb_mvi_open_or_build(const char* oas_path, const char* mvi_path, int grid, int* built,
                                 char* errbuf, size_t errbuf_sz);
void       ldb_mvi_close(ldb_mvi_t* m);
const char* ldb_mvi_path(const ldb_mvi_t* m);
int        ldb_mvi_info(const ldb_mvi_t* m, double* unit, int64_t* bbox, int64_t* tile, int* nx, int* ny,
                        int* nlevels, int* nlayers, int64_t* nunits, int64_t* total_boxes, int64_t* n_dependent,
                        double* build_s);
int        ldb_mvi_layer(const ldb_mvi_t* m, int i, int64_t* layer, int64_t* datatype, int64_t* count, int64_t* bbox);
/* level 0 = finest; counts/coverage point into the mapped sidecar (row-major, ax*ay);
   coverage = covered area / tile area (can exceed 1 where shapes overlap) */
int        ldb_mvi_density(const ldb_mvi_t* m, int i, int level, int* ax, int* ay,
                           const uint64_t** counts, const float** coverage);
/* units with boxes of layer i (i < 0: any) meeting the window; returns the count, writes up to cap ids */
int64_t    ldb_mvi_units_in(const ldb_mvi_t* m, int i, int64_t x1, int64_t y1, int64_t x2, int64_t y2,
                            int64_t* ids, int64_t cap);
/* boxes of layer i (i < 0: all) in unit u, and their bbox */
int64_t    ldb_mvi_unit_boxes(const ldb_mvi_t* m, int64_t u, int i, int64_t* bbox);
/* parallel decode of units -> int32 x1,y1,x2,y2 per box; returns boxes, -(needed) if cap too small,
   INT64_MIN on error; unit_off (n+1, optional) = first box of each unit */
int64_t    ldb_mvi_decode(const ldb_mvi_t* m, const int64_t* units, int64_t n, int i, int32_t* xyxy, int64_t cap,
                          int64_t* unit_off, char* errbuf, size_t errbuf_sz);

/* Hierarchical boolean (rectilinear, correctness-first; conservative I0 hierarchy preservation).
   op: "AND"|"OR"|"NOT"|"XOR". Returns 0 on success. */
int ldb_hierbool_file(const char* in_path, const char* out_path, const char* op,
                      int a_layer, int a_dt, int b_layer, int b_dt,
                      int out_layer, int out_dt, char* errbuf, size_t errbuf_sz);
/* HPLAN context-variant hierarchical AND/OR/NOT/XOR (hier_engine.hpp): exact for orthogonal
   placements (8 orientations, integer magnification, arrays); emits a hierarchical result whose
   flattening equals the flat Boolean.  opts: "verify=1;json=plan.json;preserve=CellA,CellB;inline=0;report=1"
   (also read from env HIERBOOL_OPTS).  rc: 0 ok, 3 accuracy guard, 4 verify mismatch, 5 engine limit. */
int ldb_hierbool_ex(const char* in_path, const char* out_path, const char* op,
                    int a_layer, int a_dt, int b_layer, int b_dt, int out_layer, int out_dt,
                    const char* opts, char* errbuf, size_t errbuf_sz);
/* Exact POLYGON / EDGE topological selector (INTERACT, INSIDE, ..., COINCIDENT_OUTSIDE_EDGE; POLY_
   prefix accepted) evaluated hierarchically (src/db/hier_topo.hpp).  rc: 0 ok, 3 accuracy guard
   (caller falls back), 4 verify mismatch, 5 engine error, -2 bad op. opts_kv as ldb_hierbool_ex. */
int ldb_hiertopo_ex(const char* in_path, const char* out_path, const char* op,
                    int a_layer, int a_dt, int b_layer, int b_dt, int out_layer, int out_dt,
                    const char* opts_kv, char* errbuf, size_t errbuf_sz);
/* DIMENSIONAL checks WIDTH | SPACE | ENCLOSURE (A = layer / outer, B = inner), hierarchical, all
   thresholds ds[0..nds) in one pass; threshold k -> out_layer/out_dt+k (ENCLOSURE zero-length
   markers -> out_dt+100+k).  rc as ldb_hiertopo_ex. */
int ldb_hierdim_ex(const char* in_path, const char* out_path, const char* op,
                   int a_layer, int a_dt, int b_layer, int b_dt, int out_layer, int out_dt,
                   const int64_t* ds, int nds, const char* opts_kv, char* errbuf, size_t errbuf_sz);
/* Flat DIMENSIONAL check on box lists; threshold k -> cb layer k (zero-length strips: 100 + k). */
int ldb_dim_flat(const char* op, const int64_t* a, int64_t na, const int64_t* b, int64_t nb,
                 const int64_t* ds, int nds, ldb_box_cb cb, void* ud);
int ldb_is_dim_op(const char* op);
/* Hierarchical hook with a value range: DIM checks threshold lo; polygon / edge predicates
   (AREA, PERIMETER, BBOX_MIN, BBOX_MAX, RECT, EDGE_LENGTH and NOT_*) select [lo, hi). */
/* The hierarchical operations (ldb_hierbool_ex, ldb_hiertopo_ex, ldb_hierdim_ex, ldb_hierop_file2)
 * keep their last input file open between calls (HIERBOOL_FILE_CACHE=0 disables).  This frees it. */
void ldb_hier_cache_clear(void);
/* Let a loader hand its open file to the hierarchical operations instead of closing it:
   ldb_hier_adopt_want(1) once, then per file ldb_hier_adopt_ok(f) before ldb_flat_plan_create
   (1: call it with consume = 0) and ldb_hier_adopt(f) in place of ldb_close(f). */
void ldb_hier_adopt_want(int on);
int ldb_hier_adopt_ok(ldb_file_t* f);
void ldb_hier_adopt(ldb_file_t* f);
int ldb_hierop_file2(const char* in_path, const char* out_path, const char* op,
                     int a_layer, int a_dt, int b_layer, int b_dt, int out_layer, int out_dt,
                     int64_t lo, int64_t hi, char* errbuf, size_t errbuf_sz);
/* The same operation with its result in memory instead of in a file: the flat boxes of the result as
   int32 x1,y1,x2,y2.  rc as ldb_hierop_file2; 6: only the file form can do this (legacy operations,
   HIERBOOL_OPTS that write a plan or verify).  Free the result with ldb_hier_result_free. */
typedef struct ldb_hier_result ldb_hier_result_t;
int ldb_hierop_mem(const char* in_path, const char* op, int a_layer, int a_dt, int b_layer, int b_dt,
                   int64_t lo, int64_t hi, ldb_hier_result_t** res, char* errbuf, size_t errbuf_sz);
/* The same operation on boxes instead of layers of the file (flat_kernel.hpp): a / b hold na / nb
   boxes of four int32, or are null for the layer a_layer:a_dt / b_layer:b_dt of in_path.  keep_*: 0
   when nothing will use that operand again.  6: not run (operation, size, memory). */
int ldb_flat_op_mem(const char* in_path, const char* op, int a_layer, int a_dt, const int32_t* a, int64_t na, int keep_a,
                    int b_layer, int b_dt, const int32_t* b, int64_t nb, int keep_b, int64_t lo, int64_t hi, ldb_hier_result_t** res);
/* 1: worth a call of ldb_flat_op_mem for operands of n boxes together */
int ldb_flat_op_wanted(const char* op, int64_t n);
/* 1: the file is open for these operations */
int ldb_hier_file_kept(const char* in_path);
/* Drops the kept merged form of a layer of the open file. */
void ldb_flat_forget(int layer, int dt);
/* Box-level selector or edge selector (op: K_TOPO_* of commonmodule.f90) of A against B, box by
   box as given.  6: not such an operation. */
int ldb_box_select(const int32_t* a, int64_t na, const int32_t* b, int64_t nb, int op, ldb_hier_result_t** res);
/* 1: no two boxes of the result overlap (0: not known) */
int ldb_hier_result_disjoint(const ldb_hier_result_t* r);
int64_t ldb_hier_result_count(const ldb_hier_result_t* r);
int ldb_hier_result_fill(ldb_hier_result_t* r, int32_t* xyxy, int64_t cap);   /* once */
void ldb_hier_result_free(ldb_hier_result_t* r);
/* Polygons and nets of a layer stack of a file, hierarchical (hier_connect.hpp): members 0, 2, ...
   are routing layers, 1, 3, ... the cut layers between them; a cut joins the routing polygons under
   and over it that it overlaps with positive area.  Boxes of one layer are one polygon when they
   share a segment or an area; boxes that meet only in a point are not (PNUM, POLY_*).
   stats (8 + 2 n numbers): nets, polygons, cells, placement elements, references, pair classes,
   pair uses, unions, then per member its flat polygons, then per member its flat boxes.
   rc 0; 3: not for this file (accuracy guard, undefined cells); 5: engine error. */
typedef struct ldb_hiernet ldb_hiernet_t;
int ldb_hierconnect(const char* in_path, const int* layers, const int* datatypes, int n,
                    ldb_hiernet_t** res, int64_t* stats, char* errbuf, size_t errbuf_sz);
/* out[2i], out[2i+1]: polygon and net number of the shape of member k that covers the pixel
   (xy[2i], xy[2i+1]) .. +1 of the flattened design; -1: none.  Equal numbers, equal polygon / net;
   a number is offset(placement path of the holder cell) + node of that cell. */
int ldb_hiernet_at(const ldb_hiernet_t* h, int k, const int64_t* xy, int64_t n, int64_t* out);
/* 0: counts and partitions equal those of a flat union-find; 1: not; 2: more than max_boxes */
int ldb_hiernet_verify(const ldb_hiernet_t* h, int64_t max_boxes, char* errbuf, size_t errbuf_sz);
void ldb_hiernet_free(ldb_hiernet_t* h);
int ldb_poly_pred_flat(const char* op, const int64_t* a, int64_t na, int64_t lo, int64_t hi,
                       ldb_box_cb cb, void* ud, int64_t* npoly);
/* 1 if op names a polygon / edge topological selector, else 0. */
int ldb_is_topo_op(const char* op);
/* Flat exact selector on box lists (4*n int64 x1,y1,x2,y2); output boxes through cb. */
int ldb_poly_topo_flat(const char* op, const int64_t* a, int64_t na, const int64_t* b, int64_t nb,
                       ldb_box_cb cb, void* ud, int64_t* npoly);
int ldb_hierop_file(const char* in_path, const char* out_path, const char* op,
                      int a_layer, int a_dt, int b_layer, int b_dt,
                      int out_layer, int out_dt, int64_t dist, char* errbuf, size_t errbuf_sz);

#ifdef __cplusplus
}
#endif

#endif
