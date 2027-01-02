! File    : magviewer.f90
! Author  : Sandeep Koranne (C) 2026
! Purpose : Fortran 2018 OpenGL/GLFW viewer for Magic, GDSII, OASIS, KLBIN and SNAP layouts
!           backed by CompressedSpatialIndex (16-bit quantized R-tree over compact layers:
!           Morton centre key + shape id, 128-key bit-packed blocks, LRU chunk cache).
!           Flat OASIS streams and compacts layer by layer. MAGVIEWER_COMPACT=0 restores the
!           legacy BoxCodec chunks. Plan and roadmap: MAGVIEWER_TODO.md.
!
!  UI:  layer list with names (OASIS LAYERNAME, else layer/datatype such as 67/20), minimap,
!       status bar (cursor in um, um/pixel, boxes drawn, frame ms), performance HUD, key map
!       on '?'. Small C helpers in viewer_gl.c (input queue, bitmap text, screenshots).
!  Env: MAGVIEWER_SIZE=WxH            window size (default 1600x900)
!       MAGVIEWER_SCREENSHOT=out.ppm  write the first complete frame and exit (or the last
!                                     benchmark frame with MAGVIEWER_BENCH)
!       MAGVIEWER_BENCH=1             scripted zoom/pan path; prints per-step query/draw ms
!       MAGVIEWER_BENCH=redraw        20 redraws of the start view (draw cost without queries)
!       MAGVIEWER_EGL=1               create the GL context through EGL (X servers without GLX)
!       MAGVIEWER_GL=auto|core|legacy renderer: OpenGL 3.3 core (default), fixed-function fallback
!                                     (Linux only; auto falls back when 3.3 is unavailable)
!       MAGVIEWER_HUD=1, MAGVIEWER_HELP=1  start with the HUD / key-map overlay shown
!       MAGVIEWER_UI=0                no menus / layer panel / assistant bar (Dear ImGui, viewer_ui.cpp)
!       MAGVIEWER_LLM=file.json       assistant endpoints (default ~/.magviewer/llm.json, then
!                                     ~/.juliaxls/llm.json); Ollama or OpenAI-compatible, tool calling
!       MAGVIEWER_MCP=0, MAGVIEWER_MCP_PORT=8791  MCP server on 127.0.0.1 (bearer token in
!                                     ~/.magviewer/mcp_token) for Claude Code: Assistant > Connect
!       MAGVIEWER_PROMPT='...'        send one assistant prompt after the first frame (tests)
!       MAGVIEWER_VIEW=x1,y1,x2,y2    start view in um (tests, benchmarks)
!       MAGVIEWER_KEYS='g 3 ?'        key presses injected after the first frame (tests);
!                                     tokens: a letter/digit/symbol, PgUp, PgDn, Esc, S-<x> (Shift)
!       MAGVIEWER_SIDECAR=0           flat OASIS: load everything (the Phase 1 path) instead of
!                                     opening through the sidecar index (file.oas.mvi)
!       MAGVIEWER_FRAME_BOXES=N       sidecar mode: draw geometry when at most N boxes are in
!                                     view, else the density pyramid (default 3000000)
!       MAGVIEWER_CACHE_GB=G          sidecar mode: decoded tile cache budget (default 4)
!  Flat OASIS opens through the sidecar (built on first open, about 3 s per billion boxes):
!  nothing is loaded up front; zoomed out the view is drawn from the density pyramid, zoomed
!  in from CBLOCKs decoded on demand (viewer_tiles.f90).
!  Headless load/query check without a display: test_viewer_index.exe, or --headless.
!  Hierarchical files (OASIS/GDS with placements) open in CELL VIEW: the top cell's own shapes,
!  each placement as an outline (layer INSTANCES) with a right-triangle marker at its origin
!  whose legs show the transform (R0..R270, MX..), and a hover line with the placement's
!  instance name (S_GDS_PROPERTY 61, e.g. the DEF component from db_def2oas), cell, origin and
!  orientation ('i' prints it). Layers that only occur inside cells are listed "(in cells)".
!  CLI: --flatten (expand the hierarchy while reading), --cell NAME (view another cell).
!  --errors FILE.oas overlays an error OASIS (db_netxcheck / MAGPARSER exec netxcheck: layer
!  1000, NETX_ERROR properties) on the layout: SHORT red, OPEN orange, GAP yellow, PIN_CONFLICT
!  magenta, UNCONNECTED_PIN cyan; each marker is drawn at least a few pixels wide. The hover line
!  shows the error under the cursor (both net names); n / N go to the next / previous error, e
!  hides or shows the markers.

module DrawUsingOpenGL
  use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64
  use, intrinsic :: iso_c_binding
  use, intrinsic :: iso_fortran_env, only: int32, real64
  use CommonModule,                 only: K_COORDINATE_KIND
  use GeometryModule,               only: Box, box_grow, reset_to_infinity, is_valid, operator(+)
  use CompressedSpatialIndexModule, only: CompressedSpatialIndex, ChunkLRUCache, K_CSI_DEFAULT_CACHE
  use SystemInformationModule,      only: ReadProcessMemoryUsage
  use ViewerFontModule,             only: FONT_BITS, FONT_W, FONT_H
  use ViewerTileSourceModule,       only: TiledLayout
  use LayoutDBLoaderModule,         only: LayoutPlacements, PlacementAt, OrientName, PlacementInstName, &
                                          PlacementsMemoryBytes, LayoutViewInfo, ViewerLoadBreakdown
  use layoutdb_f_api,               only: ldb_peak_rss_bytes_c
  use PsOverlayModule,              only: ps_overlay_loaded, ps_overlay_draw, ps_overlay_ntraps, &
                                          ps_overlay_bbox, &
                                          ps_overlay_set_offset, ps_overlay_bump_offset, &
                                          ps_overlay_offset_distance, ps_overlay_report
  implicit none
  private

  !> Cell view of a hierarchical file: the viewed cell's placements (orientation markers,
  !> hover); null otherwise. hover = placement under the cursor (0: none).
  type(LayoutPlacements), pointer, public :: placements => null()
  integer(int64) :: hover = 0_int64

  !> Sidecar-backed geometry source (flat OASIS); null when layers come from indices.
  type(TiledLayout), pointer, public :: tiled => null()
  !> Density images (sidecar mode): main view rebuilt when stale, minimap when its size or
  !> the visible layers change.
  integer(int8), allocatable :: density_img(:), minimap_img(:)
  logical :: density_stale = .true.
  !> Bounding box of the whole layout (all layers and placements, before the 2% fit margin),
  !> drawn as a white frame so empty regions that still count towards the extent are visible.
  real(c_double) :: chip_box(4) = 0.0_c_double
  logical :: have_chip_box = .false.
  integer :: minimap_side = -1
  logical, allocatable :: minimap_vis(:)

  !> Error markers (--errors): boxes in the layout's database units, kind = datatype on layer
  !> 1000 (0 SHORT, 1 OPEN, 2 GAP, 3 PIN_CONFLICT, 4 SHORT_SHAPE, 5 UNCONNECTED_PIN), one text
  !> line each (from the NETX_ERROR property). err_cur: the error n / N went to last.
  integer, public :: n_err = 0
  real(c_double), allocatable :: err_box(:,:)
  integer, allocatable :: err_kind(:)
  character(len=480), allocatable :: err_text(:)
  integer :: err_cur = 0, err_hover = 0
  logical :: err_on = .true.
  character(len=512), public :: err_file = ''

  !> PostScript curve overlay (--ps FILE.ps, ps_overlay.f90): the spans are kept as curves and
  !> flattened for the frame, and `v` shows nurbs_offset of them computed in memory.
  logical, public :: ps_on = .true., ps_offset_on = .false.
  !> Optional eBeam multibeam frame grid overlay (um, set via MAGVIEWER_FRAME_UM).
  real(c_double), public :: frame_grid_um = 0.0_c_double
  logical, public :: show_frame_grid = .false.

  !> Cell list (hierarchical files): names, current root, depth (-1 = cell view/outlines, >=0 = flatten depth).
  character(len=256), allocatable, public :: cell_list(:)
  integer, public :: n_cells_total = 0
  integer, public :: cur_cell_idx = 0
  character(len=256), public :: cur_cell = ''
  integer, public :: view_depth = -1
  logical, public :: view_flattened = .false.
  logical, public :: reload_req = .false.
  logical, public :: have_cell_list = .false.
  character(len=320), allocatable, public :: cell_disp(:)
  integer, allocatable, public :: cell_disp_idx(:)   ! index into cell_list, 0 for none
  integer, allocatable, public :: cell_disp_depth(:)
  integer, public :: n_cell_disp = 0
  logical, public :: is_datalake = .false.
  character(len=256), public :: dl_design = '', dl_writer = ''
  integer, public :: dl_schema = 0
  logical, public :: show_props = .false.
  type(c_ptr), public :: g_window = c_null_ptr

  !> Data-lake nets (DEF_NETREC / DEF_NET). Names live in oas_nets.cpp RadixTrie (zero FFI string copy).
  !> flags bit 0 special,1 clock,2 power,3 ground,4 critical.
  integer, public :: n_nets = 0
  integer, allocatable :: net_flags(:)
  logical, allocatable :: net_sel(:)
  logical, public :: nets_loaded = .false.
  type(CompressedSpatialIndex), allocatable, target :: net_layer_indices(:)
  logical, public :: net_filter_active = .false.
  integer :: n_net_hl = 0
  logical, public :: net_hl_dirty = .true.
  logical, public :: nets_show_special = .true., nets_show_clock = .true.
  logical, public :: nets_show_power = .true., nets_show_ground = .true., nets_show_signal = .true.
  logical, public :: nets_show_critical_only = .false.
  integer, public :: net_cur = 0
  character(len=512), public :: net_file = ''

  integer, parameter, public :: K_MAX_OPENGL_CAPACITY = 4000000   ! boxes of one layer in one view
  real(c_double) :: dbu_per_px = 1.0_c_double                      ! of the view being prepared
  logical :: limit_told = .false.
  real(c_double), parameter  :: K_AUTO_LOD_ZOOM_RATIO = 0.015_c_double


  ! Layers with polygons and curves, drawn as they are (viewer_curves.cpp)
  interface
     integer(c_int) function viewer_curves_open(path, err, errn) bind(C, name="viewer_curves_open")
       import :: c_int, c_char
       character(kind=c_char), intent(in)    :: path(*)
       character(kind=c_char), intent(inout) :: err(*)
       integer(c_int), value :: errn
     end function viewer_curves_open
     subroutine viewer_curves_root(cell, depth) bind(C, name="viewer_curves_root")
       import :: c_int, c_char
       character(kind=c_char), intent(in) :: cell(*)
       integer(c_int), value :: depth
     end subroutine viewer_curves_root
     integer(c_int) function viewer_curves_slot(layer, dt) bind(C, name="viewer_curves_slot")
       import :: c_int
       integer(c_int), value :: layer, dt
     end function viewer_curves_slot
     integer(c_int) function viewer_curves_query(slot, x1, y1, x2, y2, px) bind(C, name="viewer_curves_query")
       import :: c_int, c_double
       integer(c_int), value :: slot
       real(c_double), value :: x1, y1, x2, y2, px
     end function viewer_curves_query
     subroutine viewer_curves_draw(slot, r, g, b, a, outline) bind(C, name="viewer_curves_draw")
       import :: c_int, c_float
       integer(c_int), value :: slot, outline
       real(c_float), value  :: r, g, b, a
     end subroutine viewer_curves_draw
     integer(c_int) function viewer_curves_full(slot) bind(C, name="viewer_curves_full")
       import :: c_int
       integer(c_int), value :: slot
     end function viewer_curves_full
  end interface
  public :: viewer_curves_open, viewer_curves_root, viewer_curves_slot

  ! Renderer (viewer_gl.c): OpenGL 3.3 core on macOS, fixed-function GL elsewhere
  interface
     subroutine viewer_gfx_init() bind(C, name="viewer_gfx_init")
     end subroutine viewer_gfx_init
     subroutine viewer_gfx_free_slots() bind(C, name="viewer_gfx_free_slots")
     end subroutine viewer_gfx_free_slots
     subroutine viewer_gfx_set_viewport(x, y, w, h) bind(C, name="viewer_gfx_set_viewport")
       import :: c_int
       integer(c_int), value :: x, y, w, h
     end subroutine viewer_gfx_set_viewport
     subroutine viewer_gfx_set_ortho(left, right, bottom, top) bind(C, name="viewer_gfx_set_ortho")
       import :: c_double
       real(c_double), value :: left, right, bottom, top
     end subroutine viewer_gfx_set_ortho
     subroutine viewer_gfx_clear(r, g, b, a) bind(C, name="viewer_gfx_clear")
       import :: c_float
       real(c_float), value :: r, g, b, a
     end subroutine viewer_gfx_clear
     subroutine viewer_gfx_set_color(r, g, b, a) bind(C, name="viewer_gfx_set_color")
       import :: c_float
       real(c_float), value :: r, g, b, a
     end subroutine viewer_gfx_set_color
     !> nbox boxes of 8 ints (x1,y1 x2,y1 x2,y2 x1,y2) in the current colour; outline /= 0: edges
     !> slot > 0: keep the boxes in GPU buffer `slot`, uploaded again only when gen or nbox change
     subroutine viewer_gfx_draw_boxes(slot, gen, verts, nbox, outline) bind(C, name="viewer_gfx_draw_boxes")
       import :: c_int
       integer(c_int), value :: slot, gen
       integer(c_int), intent(in) :: verts(*)
       integer(c_int), value :: nbox, outline
     end subroutine viewer_gfx_draw_boxes
     subroutine viewer_gfx_fill_rect(x1, y1, x2, y2) bind(C, name="viewer_gfx_fill_rect")
       import :: c_double
       real(c_double), value :: x1, y1, x2, y2
     end subroutine viewer_gfx_fill_rect
     !> xy: 3*ntri (x, y) pairs
     subroutine viewer_gfx_draw_triangles(xy, ntri) bind(C, name="viewer_gfx_draw_triangles")
       import :: c_double, c_int
       real(c_double), intent(in) :: xy(*)
       integer(c_int), value :: ntri
     end subroutine viewer_gfx_draw_triangles
     subroutine viewer_gfx_draw_line_loop(xy, n, width) bind(C, name="viewer_gfx_draw_line_loop")
       import :: c_double, c_int, c_float
       real(c_double), intent(in) :: xy(*)
       integer(c_int), value :: n
       real(c_float), value :: width
     end subroutine viewer_gfx_draw_line_loop
     subroutine viewer_gfx_draw_segments(xy, n) bind(C, name="viewer_gfx_draw_segments")
       import :: c_double, c_int
       real(c_double), intent(in) :: xy(*)
       integer(c_int), value :: n
     end subroutine viewer_gfx_draw_segments
  end interface
  interface
     integer(c_int32_t) function fnx_markers_open(path, unit) bind(C, name="fnx_markers_open")
       import :: c_char, c_int32_t, c_double
       character(kind=c_char), intent(in) :: path(*)
       real(c_double), intent(out) :: unit
     end function fnx_markers_open
     integer(c_int32_t) function fnx_marker(i, box, layer, datatype, text, tlen) bind(C, name="fnx_marker")
       import :: c_char, c_int32_t, c_int64_t
       integer(c_int32_t), value :: i
       integer(c_int64_t), intent(out) :: box(4)
       integer(c_int32_t), intent(out) :: layer, datatype
       character(kind=c_char), intent(out) :: text(*)
       integer(c_int32_t), value :: tlen
     end function fnx_marker
     integer(c_int32_t) function fnx_info(path, schema, design, dlen, writer, wlen) bind(C, name="fnx_info")
       import :: c_char, c_int32_t
       character(kind=c_char), intent(in) :: path(*)
       integer(c_int32_t), intent(out) :: schema
       character(kind=c_char), intent(out) :: design(*), writer(*)
       integer(c_int32_t), value :: dlen, wlen
     end function fnx_info
     subroutine fnx_markers_close() bind(C, name="fnx_markers_close")
     end subroutine fnx_markers_close
     integer(c_int32_t) function fnx_error(buf, n) bind(C, name="fnx_error")
       import :: c_char, c_int32_t
       character(kind=c_char), intent(out) :: buf(*)
       integer(c_int32_t), value :: n
     end function fnx_error
  end interface
  interface
     integer(c_int32_t) function oas_nets_open(path) bind(C, name="oas_nets_open")
       import :: c_char, c_int32_t
       character(kind=c_char), intent(in) :: path(*)
     end function oas_nets_open
     integer(c_int32_t) function oas_nets_count() bind(C, name="oas_nets_count")
       import :: c_int32_t
     end function oas_nets_count
     type(c_ptr) function oas_nets_name_c(i) bind(C, name="oas_nets_name")
       import :: c_ptr, c_int32_t
       integer(c_int32_t), value :: i
     end function oas_nets_name_c
     type(c_ptr) function oas_nets_use_c(i) bind(C, name="oas_nets_use")
       import :: c_ptr, c_int32_t
       integer(c_int32_t), value :: i
     end function oas_nets_use_c
     integer(c_int32_t) function oas_nets_flags(i) bind(C, name="oas_nets_flags")
       import :: c_int32_t
       integer(c_int32_t), value :: i
     end function oas_nets_flags
     integer(c_int64_t) function oas_nets_id(i) bind(C, name="oas_nets_id")
       import :: c_int32_t, c_int64_t
       integer(c_int32_t), value :: i
     end function oas_nets_id
     integer(c_int32_t) function oas_nets_nconn(i) bind(C, name="oas_nets_nconn")
       import :: c_int32_t
       integer(c_int32_t), value :: i
     end function oas_nets_nconn
     subroutine oas_nets_category_counts(out6) bind(C, name="oas_nets_category_counts")
       import :: c_int32_t
       integer(c_int32_t), intent(out) :: out6(6)
     end subroutine oas_nets_category_counts
     integer(c_int64_t) function oas_nets_memory_bytes(out_trie_b, out_trie_n) bind(C, name="oas_nets_memory_bytes")
       import :: c_int64_t
       integer(c_int64_t), intent(out) :: out_trie_b, out_trie_n
     end function oas_nets_memory_bytes
     subroutine oas_nets_close() bind(C, name="oas_nets_close")
     end subroutine oas_nets_close
     integer(c_int32_t) function oas_nets_error(buf, n) bind(C, name="oas_nets_error")
       import :: c_char, c_int32_t
       character(kind=c_char), intent(out) :: buf(*)
       integer(c_int32_t), value :: n
     end function oas_nets_error
     integer(c_int32_t) function oas_nets_mark_critical_file(path) bind(C, name="oas_nets_mark_critical_file")
       import :: c_char, c_int32_t
       character(kind=c_char), intent(in) :: path(*)
     end function oas_nets_mark_critical_file
     integer(c_int32_t) function oas_nets_mark_critical_cmd(cmd, oas_path) bind(C, name="oas_nets_mark_critical_cmd")
       import :: c_char, c_int32_t
       character(kind=c_char), intent(in) :: cmd(*), oas_path(*)
     end function oas_nets_mark_critical_cmd
     integer(c_int32_t) function oas_nets_shape_boxes(path, net_name, out4, maxn) bind(C, name="oas_nets_shape_boxes")
       import :: c_char, c_int32_t, c_int64_t
       character(kind=c_char), intent(in) :: path(*), net_name(*)
       integer(c_int64_t), intent(out) :: out4(*)
       integer(c_int32_t), value :: maxn
     end function oas_nets_shape_boxes
     integer(c_int32_t) function oas_nets_shape_boxes_mask(path, sel_mask, nmask, out4, maxn) bind(C, name="oas_nets_shape_boxes_mask")
       import :: c_char, c_int32_t, c_int64_t
       character(kind=c_char), intent(in) :: path(*)
       integer(c_int32_t), intent(in) :: sel_mask(*)
       integer(c_int32_t), value :: nmask, maxn
       integer(c_int64_t), intent(out) :: out4(*)
     end function oas_nets_shape_boxes_mask
     integer(c_int32_t) function oas_nets_build_highlight_mask(path, sel_mask, nmask) bind(C, name="oas_nets_build_highlight_mask")
       import :: c_char, c_int32_t
       character(kind=c_char), intent(in) :: path(*)
       integer(c_int32_t), intent(in) :: sel_mask(*)
       integer(c_int32_t), value :: nmask
     end function oas_nets_build_highlight_mask
     integer(c_int32_t) function oas_nets_highlight_bucket_count(bucket) bind(C, name="oas_nets_highlight_bucket_count")
       import :: c_int32_t
       integer(c_int32_t), value :: bucket
     end function oas_nets_highlight_bucket_count
     integer(c_int32_t) function oas_nets_copy_highlight_bucket_quads(bucket, out8, max_boxes) &
          bind(C, name="oas_nets_copy_highlight_bucket_quads")
       import :: c_int32_t, c_int
       integer(c_int32_t), value :: bucket, max_boxes
       integer(c_int), intent(out) :: out8(*)
     end function oas_nets_copy_highlight_bucket_quads
     type(c_ptr) function oas_nets_top_cell_c() bind(C, name="oas_nets_top_cell")
       import :: c_ptr
     end function oas_nets_top_cell_c
     integer(c_int32_t) function oas_nets_build_layer_boxes(path, sel_mask, nmask, hier_mode, &
          layer_pairs, n_layers, non_signal_only) bind(C, name="oas_nets_build_layer_boxes")
       import :: c_char, c_int32_t
       character(kind=c_char), intent(in) :: path(*)
       integer(c_int32_t), intent(in) :: sel_mask(*), layer_pairs(*)
       integer(c_int32_t), value :: nmask, hier_mode, n_layers, non_signal_only
     end function oas_nets_build_layer_boxes
     integer(c_int32_t) function oas_nets_layer_box_count(layer_slot) bind(C, name="oas_nets_layer_box_count")
       import :: c_int32_t
       integer(c_int32_t), value :: layer_slot
     end function oas_nets_layer_box_count
     integer(c_int32_t) function oas_nets_copy_layer_boxes_i32(layer_slot, out_xyxy4, max_boxes) &
          bind(C, name="oas_nets_copy_layer_boxes_i32")
       import :: c_int32_t
       integer(c_int32_t), value :: layer_slot, max_boxes
       integer(c_int32_t), intent(out) :: out_xyxy4(*)
     end function oas_nets_copy_layer_boxes_i32
  end interface


  ! GLFW 3 (direct bindings; the window is an opaque C pointer)
  interface
     integer(c_int) function glfwInit() bind(C, name="glfwInit")
       import :: c_int
     end function glfwInit
     subroutine glfwTerminate() bind(C, name="glfwTerminate")
     end subroutine glfwTerminate
     type(c_ptr) function glfwCreateWindow(w, h, title, mon, share) bind(C, name="glfwCreateWindow")
       import :: c_ptr, c_int, c_char
       integer(c_int), value :: w, h
       character(kind=c_char), intent(in) :: title(*)
       type(c_ptr), value :: mon, share
     end function glfwCreateWindow
     subroutine glfwDestroyWindow(win) bind(C, name="glfwDestroyWindow")
       import :: c_ptr
       type(c_ptr), value :: win
     end subroutine glfwDestroyWindow
     subroutine glfwMakeContextCurrent(win) bind(C, name="glfwMakeContextCurrent")
       import :: c_ptr
       type(c_ptr), value :: win
     end subroutine glfwMakeContextCurrent
     integer(c_int) function glfwWindowShouldClose(win) bind(C, name="glfwWindowShouldClose")
       import :: c_ptr, c_int
       type(c_ptr), value :: win
     end function glfwWindowShouldClose
     subroutine glfwGetWindowSize(win, w, h) bind(C, name="glfwGetWindowSize")
       import :: c_ptr, c_int
       type(c_ptr), value :: win
       integer(c_int), intent(out) :: w, h
     end subroutine glfwGetWindowSize
     integer(c_int) function glfwGetKey(win, key) bind(C, name="glfwGetKey")
       import :: c_ptr, c_int
       type(c_ptr), value :: win
       integer(c_int), value :: key
     end function glfwGetKey
     subroutine glfwGetCursorPos(win, x, y) bind(C, name="glfwGetCursorPos")
       import :: c_ptr, c_double
       type(c_ptr), value :: win
       real(c_double), intent(out) :: x, y
     end subroutine glfwGetCursorPos
     subroutine glfwSwapBuffers(win) bind(C, name="glfwSwapBuffers")
       import :: c_ptr
       type(c_ptr), value :: win
     end subroutine glfwSwapBuffers
     subroutine glfwPollEvents() bind(C, name="glfwPollEvents")
     end subroutine glfwPollEvents
     subroutine glfwWaitEventsTimeout(t) bind(C, name="glfwWaitEventsTimeout")
       import :: c_double
       real(c_double), value :: t
     end subroutine glfwWaitEventsTimeout
     subroutine viewer_glfw_errors() bind(C, name="viewer_glfw_errors")
     end subroutine viewer_glfw_errors
     !> Window + current context; picks the core or legacy renderer (MAGVIEWER_GL). Null on failure.
     type(c_ptr) function viewer_create_window(w, h, title) bind(C, name="viewer_create_window")
       import :: c_ptr, c_int, c_char
       integer(c_int), value :: w, h
       character(kind=c_char), intent(in) :: title(*)
     end function viewer_create_window
     integer(c_int) function viewer_input_script(s, n) bind(C, name="viewer_input_script")
       import :: c_char, c_int
       character(kind=c_char), intent(in) :: s(*)
       integer(c_int), value :: n
     end function viewer_input_script
  end interface

  ! Menus, prompt bar, language model and MCP server (viewer_ui.cpp); canvas = window between them
  interface
     integer(c_int) function viewer_ui_init(win) bind(C, name="viewer_ui_init")
       import :: c_ptr, c_int
       type(c_ptr), value :: win
     end function viewer_ui_init
     subroutine viewer_ui_shutdown() bind(C, name="viewer_ui_shutdown")
     end subroutine viewer_ui_shutdown
     subroutine viewer_ui_new_frame() bind(C, name="viewer_ui_new_frame")
     end subroutine viewer_ui_new_frame
     subroutine viewer_ui_render() bind(C, name="viewer_ui_render")
     end subroutine viewer_ui_render
     integer(c_int) function viewer_ui_kbd_captured() bind(C, name="viewer_ui_kbd_captured")
       import :: c_int
     end function viewer_ui_kbd_captured
     subroutine viewer_canvas_size(win, w, h) bind(C, name="viewer_canvas_size")
       import :: c_ptr, c_int
       type(c_ptr), value :: win
       integer(c_int), intent(out) :: w, h
     end subroutine viewer_canvas_size
     subroutine viewer_cursor_pos(win, x, y) bind(C, name="viewer_cursor_pos")
       import :: c_ptr, c_double
       type(c_ptr), value :: win
       real(c_double), intent(out) :: x, y
     end subroutine viewer_cursor_pos
     subroutine viewer_ui_set_info(file, nf, cell, nc, x1, y1, x2, y2, total_boxes, load_s) bind(C, name="viewer_ui_set_info")
       import :: c_char, c_int, c_double, c_long_long
       character(kind=c_char), intent(in) :: file(*), cell(*)
       integer(c_int), value :: nf, nc
       real(c_double), value :: x1, y1, x2, y2, load_s
       integer(c_long_long), value :: total_boxes
     end subroutine viewer_ui_set_info
     subroutine viewer_ui_set_layer_count(n) bind(C, name="viewer_ui_set_layer_count")
       import :: c_int
       integer(c_int), value :: n
     end subroutine viewer_ui_set_layer_count
     subroutine viewer_ui_set_layer(i, label, n, r, g, b, visible) bind(C, name="viewer_ui_set_layer")
       import :: c_int, c_char, c_float
       integer(c_int), value :: i, n, visible
       character(kind=c_char), intent(in) :: label(*)
       real(c_float), value :: r, g, b
     end subroutine viewer_ui_set_layer
     subroutine viewer_ui_set_net_count(n) bind(C, name="viewer_ui_set_net_count")
       import :: c_int
       integer(c_int), value :: n
     end subroutine viewer_ui_set_net_count
     subroutine viewer_ui_sync_net_sel(sel, n) bind(C, name="viewer_ui_sync_net_sel")
       import :: c_int
       integer(c_int), intent(in) :: sel(*)
       integer(c_int), value :: n
     end subroutine viewer_ui_sync_net_sel
     subroutine viewer_ui_set_net(i, name, nn, use, nu, flags, nconn, selected) bind(C, name="viewer_ui_set_net")
       import :: c_int, c_char
       integer(c_int), value :: i, nn, nu, flags, nconn, selected
       character(kind=c_char), intent(in) :: name(*), use(*)
     end subroutine viewer_ui_set_net
     subroutine viewer_ui_set_net_filters(sp, ck, pw, gd, sg, co, crit_count) bind(C, name="viewer_ui_set_net_filters")
       import :: c_int
       integer(c_int), value :: sp, ck, pw, gd, sg, co, crit_count
     end subroutine viewer_ui_set_net_filters
     subroutine viewer_ui_set_view(x1, y1, x2, y2, um_per_px, cx, cy, in_view, boxes, frame_ms, hover, nh) &
          bind(C, name="viewer_ui_set_view")
       import :: c_double, c_int, c_long_long, c_char
       real(c_double), value :: x1, y1, x2, y2, um_per_px, cx, cy, frame_ms
       integer(c_int), value :: in_view, nh
       integer(c_long_long), value :: boxes
       character(kind=c_char), intent(in) :: hover(*)
     end subroutine viewer_ui_set_view
     integer(c_int) function viewer_ui_next_command(kind, a, s, slen, ns) bind(C, name="viewer_ui_next_command")
       import :: c_int, c_double, c_char
       integer(c_int), intent(out) :: kind, ns
       real(c_double), intent(out) :: a(4)
       character(kind=c_char), intent(out) :: s(*)
       integer(c_int), value :: slen
     end function viewer_ui_next_command
     subroutine viewer_ui_command_done(id, text, n) bind(C, name="viewer_ui_command_done")
       import :: c_int, c_char
       integer(c_int), value :: id, n
       character(kind=c_char), intent(in) :: text(*)
     end subroutine viewer_ui_command_done
  end interface

  ! C helpers (viewer_gl.c): input queue, bitmap text, screenshot
  interface
     subroutine viewer_input_install(win) bind(C, name="viewer_input_install")
       import :: c_ptr
       type(c_ptr), value :: win
     end subroutine viewer_input_install
     integer(c_int) function viewer_input_next(etype, code, mods, action, x, y) bind(C, name="viewer_input_next")
       import :: c_int, c_double
       integer(c_int), intent(out) :: etype, code, mods, action
       real(c_double), intent(out) :: x, y
     end function viewer_input_next
     subroutine viewer_text_set_font(bits) bind(C, name="viewer_text_set_font")
       import :: c_int8_t
       integer(c_int8_t), intent(in) :: bits(*)
     end subroutine viewer_text_set_font
     subroutine viewer_draw_text(x, y, s, n) bind(C, name="viewer_draw_text")
       import :: c_float, c_char, c_int
       real(c_float), value :: x, y
       character(kind=c_char), intent(in) :: s(*)
       integer(c_int), value :: n
     end subroutine viewer_draw_text
     integer(c_int) function viewer_screenshot_ppm(path, w, h) bind(C, name="viewer_screenshot_ppm")
       import :: c_char, c_int
       character(kind=c_char), intent(in) :: path(*)
       integer(c_int), value :: w, h
     end function viewer_screenshot_ppm
     subroutine viewer_draw_rgb(x, y, w, h, rgb) bind(C, name="viewer_draw_rgb")
       import :: c_int, c_int8_t
       integer(c_int), value :: x, y, w, h
       integer(c_int8_t), intent(in) :: rgb(*)
     end subroutine viewer_draw_rgb
     subroutine viewer_finish() bind(C, name="viewer_finish")
     end subroutine viewer_finish
     subroutine viewer_swap_interval(n) bind(C, name="viewer_swap_interval")
       import :: c_int
       integer(c_int), value :: n
     end subroutine viewer_swap_interval
  end interface


  ! GLFW key and mouse constants
  integer(c_int), parameter :: GLFW_PRESS             = 1_c_int
  integer(c_int), parameter :: GLFW_MOUSE_BUTTON_LEFT = 0_c_int
  integer(c_int), parameter :: GLFW_MOD_SHIFT         = 1_c_int
  integer(c_int), parameter :: GLFW_MOD_CONTROL       = 2_c_int
  integer(c_int), parameter :: GLFW_KEY_0             = 48_c_int
  integer(c_int), parameter :: GLFW_KEY_9             = 57_c_int
  integer(c_int), parameter :: GLFW_KEY_COMMA         = 44_c_int
  integer(c_int), parameter :: GLFW_KEY_PERIOD        = 46_c_int
  integer(c_int), parameter :: GLFW_KEY_MINUS         = 45_c_int
  integer(c_int), parameter :: GLFW_KEY_EQUAL         = 61_c_int
  integer(c_int), parameter :: GLFW_KEY_A             = 65_c_int
  integer(c_int), parameter :: GLFW_KEY_E             = 69_c_int
  integer(c_int), parameter :: GLFW_KEY_F             = 70_c_int
  integer(c_int), parameter :: GLFW_KEY_G             = 71_c_int
  integer(c_int), parameter :: GLFW_KEY_H             = 72_c_int
  integer(c_int), parameter :: GLFW_KEY_I             = 73_c_int
  integer(c_int), parameter :: GLFW_KEY_N             = 78_c_int
  integer(c_int), parameter :: GLFW_KEY_O             = 79_c_int
  integer(c_int), parameter :: GLFW_KEY_P             = 80_c_int
  integer(c_int), parameter :: GLFW_KEY_Q             = 81_c_int
  integer(c_int), parameter :: GLFW_KEY_R             = 82_c_int
  integer(c_int), parameter :: GLFW_KEY_S             = 83_c_int
  integer(c_int), parameter :: GLFW_KEY_T             = 84_c_int
  integer(c_int), parameter :: GLFW_KEY_X             = 88_c_int
  integer(c_int), parameter :: GLFW_KEY_V             = 86_c_int
  integer(c_int), parameter :: GLFW_KEY_Z             = 90_c_int
  integer(c_int), parameter :: GLFW_KEY_C             = 67_c_int
  integer(c_int), parameter :: GLFW_KEY_LEFT_BRACKET  = 91_c_int
  integer(c_int), parameter :: GLFW_KEY_RIGHT_BRACKET = 93_c_int
  integer(c_int), parameter :: GLFW_KEY_ESCAPE        = 256_c_int
  integer(c_int), parameter :: GLFW_KEY_RIGHT         = 262_c_int
  integer(c_int), parameter :: GLFW_KEY_LEFT          = 263_c_int
  integer(c_int), parameter :: GLFW_KEY_DOWN          = 264_c_int
  integer(c_int), parameter :: GLFW_KEY_UP            = 265_c_int
  integer(c_int), parameter :: GLFW_KEY_PAGE_UP       = 266_c_int
  integer(c_int), parameter :: GLFW_KEY_PAGE_DOWN     = 267_c_int

  ! Layout of the left column (pixels)
  integer(c_int), parameter :: K_UI_WIDTH  = 280_c_int
  integer(c_int), parameter :: K_ROW_H     = 17_c_int
  integer(c_int), parameter :: K_HEADER_H  = 22_c_int
  integer(c_int), parameter :: K_STATUS_H  = 18_c_int
  integer(c_int), parameter, public :: K_CELL_W    = 240_c_int

  integer, parameter :: K_NHELP = 37
  character(len=80), parameter :: HELP_LINES(K_NHELP) = [character(len=80) :: &
       'MAGVIEWER keys', &
       '  arrows                 pan (hold)', &
       '  = z / - x              zoom in / out (hold)', &
       '  mouse wheel            zoom about the cursor (over the layer list: scroll)', &
       '  f  or Ctrl-A           fit the whole layout', &
       '  1 .. 9, 0              toggle layer 1 .. 10 (Shift: show only that layer)', &
       '  a                      all layers on', &
       '  click layer row        toggle layer (Shift-click: solo)', &
       '  click ALL / NONE       all layers on / off', &
       '  PageUp / PageDown      scroll the layer list', &
       '  r                      tree mode (R-tree MBRs) / geometry', &
       '  s / t                  tree depth - / +', &
       '  o                      outlines on / off', &
       '  g                      performance HUD on / off', &
       '  p                      print performance report to the terminal', &
       '  /                      print cursor position (um and database units)', &
       '  i                      print the placement under the cursor (cell view)', &
       '  h                      key map overlay on / off', &
       '  n / N                  next / previous error (--errors FILE.oas)', &
       '  e                      error markers on / off', &
       '  c                      PostScript curves on / off (--ps CURVES.ps)', &
       '  v                      their offset on / off (nurbs_offset, computed in memory)', &
       '  [ / ]                  offset distance - / +', &
       '  Ctrl+0..9              hierarchy depth 0..9 (hierarchical files)', &
       '  < / >                  hierarchy depth - / + (Shift+, / Shift+.)', &
       '  click cell (right)     set root cell (hierarchical files)', &
       '  ?                      print this key map to the terminal', &
       '  q or Esc               quit', &
       '', &
       'Status bar: cursor x y (um) | um per pixel | boxes drawn | frame ms', &
       'HUD: fps, frame / query / draw ms (last, avg, p95), boxes, chunk cache,', &
       '     resident memory. Load phases are in the p report.', &
       'Env: MAGVIEWER_SIZE=WxH  MAGVIEWER_SCREENSHOT=f.ppm  MAGVIEWER_BENCH=1', &
       '     MAGVIEWER_COMPACT=0 (legacy chunks)', &
       'Layer names: OASIS LAYERNAME table when present, else layer/datatype.', &
       'Cell view: triangle at each placement origin, long leg = +x, short = +y.', &
       '']

  type :: Point2D
     real(c_double) :: x = 0.0_c_double
     real(c_double) :: y = 0.0_c_double
  end type Point2D

  type :: CameraState
     real(c_double) :: win_w  = 1.0_c_double
     real(c_double) :: win_h  = 1.0_c_double
     real(c_double) :: pan_x  = 0.0_c_double
     real(c_double) :: pan_y  = 0.0_c_double
     real(c_double) :: zoom   = 1.0_c_double
     real(c_double) :: left   = 0.0_c_double
     real(c_double) :: right  = 1.0_c_double
     real(c_double) :: bottom = 0.0_c_double
     real(c_double) :: top    = 1.0_c_double
   contains
     procedure :: update_bounds   => cam_update_bounds
     procedure :: fit_to_mbr      => cam_fit_to_mbr
     procedure :: to_view_box     => cam_to_view_box
     procedure :: screen_to_world => cam_screen_to_world
     procedure :: zoom_about      => cam_zoom_about
  end type CameraState

  type, public :: DrawnLayer
     character(len=64)                      :: name        = ''   ! loader name, e.g. L67_D20
     character(len=64)                      :: label       = ''   ! shown, e.g. "li1  67/20"
     type(CompressedSpatialIndex), pointer  :: index       => null()
     type(CompressedSpatialIndex), pointer  :: base_index  => null()
     type(ChunkLRUCache)                    :: chunk_cache
     logical                                :: visible     = .true.
     real(c_float)                          :: color(3)    = [0.8_c_float, 0.3_c_float, 0.3_c_float]
     real(c_float)                          :: alpha       = 0.5_c_float
     integer(c_int), allocatable            :: vbo_verts(:)
     integer                                :: vbo_count   = 0
     integer                                :: vbo_gen     = 0      !< bumped on every refill (GPU buffer cache key)
     logical                                :: cache_valid = .false.
     logical                                :: density     = .false.  ! drawn from the density image
     logical                                :: outline_only = .false. ! placement outlines (cell view)
     logical                                :: is_overlay  = .false.  ! secondary project file (e.g. metal fill)
     integer(c_int)                         :: curves      = -1       ! slot in viewer_curves.cpp, -1: boxes
   contains
     procedure :: destroy => drawn_layer_destroy
  end type DrawnLayer

  !> Load-phase and frame statistics (filled by the program and the render loop).
  integer, parameter :: K_RING = 512
  integer, parameter, public :: K_MAX_PROJ_FILES = 16
  type, public :: ViewerStats
     character(len=512) :: file = ''
     character(len=32)  :: format = ''
     integer(int64)     :: file_bytes = -1_int64
     character(len=512) :: project_file    = ''
     character(len=128) :: project_backend = ''
     character(len=256) :: project_title   = ''
     integer            :: n_project_files = 0
     character(len=512) :: proj_paths(K_MAX_PROJ_FILES)  = ''
     character(len=64)  :: proj_tags(K_MAX_PROJ_FILES)   = ''
     real(real64)       :: proj_mb(K_MAX_PROJ_FILES)     = 0.0_real64
     integer            :: proj_layers(K_MAX_PROJ_FILES) = 0
     integer(int64)     :: proj_boxes(K_MAX_PROJ_FILES)  = 0_int64
     integer            :: strict = -1          ! OASIS strict tables: 1 yes, 0 no, -1 n/a
     real(real64)       :: probe_s = 0.0_real64
     real(real64)       :: tables_ms = -1.0_real64
     real(real64)       :: curves_s = 0.0_real64
     real(real64)       :: read_s = 0.0_real64, index_s = 0.0_real64, load_s = 0.0_real64
     real(real64)       :: ui_setup_s = 0.0_real64, overlays_s = 0.0_real64, nets_s = 0.0_real64
     real(real64)       :: open_total_s = 0.0_real64
     type(ViewerLoadBreakdown) :: bd
     real(real64)       :: unit_per_um = 1000.0_real64   ! database steps per micron
     integer(int64)     :: t0_ticks = 0         ! program start (system_clock)
     integer            :: n_indexed_layers = 0, n_extra_layers = 0
     integer            :: n_file_cells = 0, n_top_cells = 0
     integer(int64)     :: total_boxes = 0, flat_boxes = 0
     real(real64)       :: index_mb = 0.0_real64, uncomp_mb = 0.0_real64
     real(real64)       :: tree_mb = 0.0_real64, chunk_mb = 0.0_real64
     real(real64)       :: extent_w_um = 0.0_real64, extent_h_um = 0.0_real64
     real(real64)       :: first_frame_s = -1.0_real64
     integer(int64)     :: frames = 0
     real(real64)       :: frame_ms(K_RING) = 0.0_real64, query_ms(K_RING) = 0.0_real64, &
                           draw_ms(K_RING) = 0.0_real64
     integer(int64)     :: boxes_drawn = 0
     character(len=128) :: view = ''   ! hierarchical files: 'CELL <name>' or 'FLAT <name>'
  end type ViewerStats
  type(ViewerStats), public :: vstats

  public :: SimpleWindow, UpdateVisibleLayerCaches, PrintKeyMap, PrintPerfReport, wall_seconds
  public :: LoadErrorMarkers, LoadNets, CloseNets, fnx_info

contains

  ! ------------------------------------------------------------------
  ! CameraState methods
  ! ------------------------------------------------------------------
  pure subroutine cam_screen_to_world(this, screen, world)
    class(CameraState), intent(in) :: this
    type(Point2D), intent(in)      :: screen
    type(Point2D), intent(out)     :: world
    world%x = this%left + (screen%x / max(1.0_c_double, this%win_w)) * (this%right - this%left)
    world%y = this%top  - (screen%y / max(1.0_c_double, this%win_h)) * (this%top - this%bottom)
  end subroutine cam_screen_to_world

  pure subroutine cam_update_bounds(this)
    class(CameraState), intent(inout) :: this
    real(c_double) :: cx, cy, half_w, half_h
    cx = (this%win_w * 0.5_c_double) + this%pan_x
    cy = (this%win_h * 0.5_c_double) + this%pan_y
    half_w = (this%win_w * 0.5_c_double) * this%zoom
    half_h = (this%win_h * 0.5_c_double) * this%zoom
    this%left   = cx - half_w
    this%right  = cx + half_w
    this%bottom = cy - half_h
    this%top    = cy + half_h
  end subroutine cam_update_bounds

  pure subroutine cam_fit_to_mbr(this, mbr)
    class(CameraState), intent(inout) :: this
    type(Box), intent(in)             :: mbr
    real(c_double) :: w, h, cx, cy, zx, zy
    w  = max(1.0_c_double, real(mbr%x2, c_double) - real(mbr%x1, c_double))
    h  = max(1.0_c_double, real(mbr%y2, c_double) - real(mbr%y1, c_double))
    cx = 0.5_c_double * (real(mbr%x1, c_double) + real(mbr%x2, c_double))
    cy = 0.5_c_double * (real(mbr%y1, c_double) + real(mbr%y2, c_double))
    zx = w / max(1.0_c_double, this%win_w)
    zy = h / max(1.0_c_double, this%win_h)
    this%zoom  = max(zx, zy) * 1.1_c_double
    this%pan_x = cx - (this%win_w * 0.5_c_double)
    this%pan_y = cy - (this%win_h * 0.5_c_double)
    call this%update_bounds()
  end subroutine cam_fit_to_mbr

  pure function cam_to_view_box(this) result(v)
    class(CameraState), intent(in) :: this
    type(Box) :: v
    real(c_double) :: lo, hi
    lo = -real(huge(v%x1) - 1, c_double)
    hi =  real(huge(v%x1) - 1, c_double)
    v%x1 = floor(max(lo, min(hi, this%left)),   kind=K_COORDINATE_KIND)
    v%y1 = floor(max(lo, min(hi, this%bottom)), kind=K_COORDINATE_KIND)
    v%x2 = ceiling(max(lo, min(hi, this%right)), kind=K_COORDINATE_KIND)
    v%y2 = ceiling(max(lo, min(hi, this%top)),   kind=K_COORDINATE_KIND)
  end function cam_to_view_box


  !> Zoom by factor (new zoom = zoom * factor) keeping the world point under screen (sx, sy) fixed.
  pure subroutine cam_zoom_about(this, factor, sx, sy)
    class(CameraState), intent(inout) :: this
    real(c_double), intent(in) :: factor, sx, sy
    real(c_double) :: wx, wy, z2, cx, cy
    wx = this%left + sx * this%zoom
    wy = this%top  - sy * this%zoom
    z2 = max(1.0e-4_c_double, this%zoom * factor)
    cx = wx + 0.5_c_double * this%win_w * z2 - sx * z2
    cy = wy - 0.5_c_double * this%win_h * z2 + sy * z2
    this%zoom  = z2
    this%pan_x = cx - 0.5_c_double * this%win_w
    this%pan_y = cy - 0.5_c_double * this%win_h
    call this%update_bounds()
  end subroutine cam_zoom_about

  real(real64) function wall_seconds()
    integer(int64) :: t, r
    call system_clock(t, r)
    wall_seconds = real(t, real64) / real(max(1_int64, r), real64)
  end function wall_seconds

  real(real64) function since_ms(t0)
    real(real64), intent(in) :: t0
    since_ms = 1000.0_real64 * (wall_seconds() - t0)
  end function since_ms

  !> Text at pixel (x, y) (lower-left of the first glyph) in the current pixel projection.
  subroutine draw_text(x, y, s)
    real, intent(in) :: x, y
    character(len=*), intent(in) :: s
    if (len_trim(s) == 0) return
    call viewer_draw_text(real(x, c_float), real(y, c_float), s, int(len_trim(s), c_int))
  end subroutine draw_text

  subroutine fill_rect(x1, y1, x2, y2)
    real, intent(in) :: x1, y1, x2, y2
    call viewer_gfx_fill_rect(real(x1, c_double), real(y1, c_double), real(x2, c_double), real(y2, c_double))
  end subroutine fill_rect

  !> Pixel projection over the viewport (x0, y0, w, h); y grows upward.
  subroutine pixel_projection(x0, y0, w, h)
    integer(c_int), intent(in) :: x0, y0, w, h
    call viewer_gfx_set_viewport(x0, y0, w, h)
    call viewer_gfx_set_ortho(0.0_c_double, real(w, c_double), 0.0_c_double, real(h, c_double))
  end subroutine pixel_projection

  !> Mean and 95th percentile of the last min(n, K_RING) samples.
  subroutine ring_stats(v, n, avg, p95)
    real(real64), intent(in) :: v(K_RING)
    integer(int64), intent(in) :: n
    real(real64), intent(out) :: avg, p95
    real(real64) :: tmp(K_RING), t
    integer :: m, i, j
    m = int(min(n, int(K_RING, int64)))
    avg = 0.0_real64; p95 = 0.0_real64
    if (m <= 0) return
    tmp(1:m) = v(1:m)
    avg = sum(tmp(1:m)) / real(m, real64)
    do i = 2, m                                    ! insertion sort, m <= 512
       t = tmp(i); j = i - 1
       do while (j >= 1)
          if (tmp(j) <= t) exit
          tmp(j + 1) = tmp(j); j = j - 1
       end do
       tmp(j + 1) = t
    end do
    p95 = tmp(max(1, min(m, ceiling(0.95_real64 * real(m, real64)))))
  end subroutine ring_stats

  subroutine record_frame(frame_ms, query_ms, draw_ms)
    real(real64), intent(in) :: frame_ms, query_ms, draw_ms
    integer :: k
    vstats%frames = vstats%frames + 1
    k = int(mod(vstats%frames - 1, int(K_RING, int64))) + 1
    vstats%frame_ms(k) = frame_ms
    vstats%query_ms(k) = query_ms
    vstats%draw_ms(k)  = draw_ms
  end subroutine record_frame

  subroutine PrintKeyMap()
    integer :: i
    do i = 1, K_NHELP
       write(*,'(A)') trim(HELP_LINES(i))
    end do
  end subroutine PrintKeyMap

  subroutine PrintPerfReport(n_layers, layers)
    integer, intent(in) :: n_layers
    type(DrawnLayer), intent(in) :: layers(:)
    real(real64) :: fa, fp, qa, qp, da, dp, ratio_c, pl_mb, net_mb, db_mb, trie_mb
    integer(int64) :: vm_kb, rss_kb, peak_rss_b, hits, misses
    integer(int64) :: pl_arr_b, pl_pool_b, pl_grid_b, net_tot_b, net_trie_b, net_trie_n
    integer(c_int32_t) :: cats(6)
    integer :: i
    call ring_stats(vstats%frame_ms, vstats%frames, fa, fp)
    call ring_stats(vstats%query_ms, vstats%frames, qa, qp)
    call ring_stats(vstats%draw_ms,  vstats%frames, da, dp)
    hits = 0; misses = 0
    do i = 1, n_layers
       hits = hits + layers(i)%chunk_cache%hits
       misses = misses + layers(i)%chunk_cache%misses
    end do
    if (associated(tiled)) then
       hits = hits + tiled%hits; misses = misses + tiled%misses
    end if
    call ReadProcessMemoryUsage(vm_kb, rss_kb)
    peak_rss_b = int(ldb_peak_rss_bytes_c(), int64)

    write(*,'(A)') '---------------- MAGVIEWER performance ----------------'
    if (vstats%n_project_files > 0) then
       write(*,'(A,A,A,A,A,I0,A,A,A)') '  project         ', trim(vstats%project_file), '  (', &
            trim(vstats%project_backend), ', ', vstats%n_project_files, ' files: ', &
            trim(vstats%project_title), ')'
       do i = 1, min(vstats%n_project_files, K_MAX_PROJ_FILES)
          write(*,'(A,I0,A,A,A,A,A,F0.2,A,I0,A,I0,A)') '  project[', i, ':', trim(vstats%proj_tags(i)), '] ', &
               trim(vstats%proj_paths(i)), '  (', vstats%proj_mb(i), ' MB, ', &
               vstats%proj_layers(i), ' layers, ', vstats%proj_boxes(i), ' boxes)'
       end do
    end if
    if (vstats%file_bytes >= 0_int64) then
       write(*,'(A,A,A,F0.2,A)') '  file            ', trim(vstats%file), '  (', &
            real(vstats%file_bytes, real64) / 1048576.0_real64, ' MB)'
    else
       write(*,'(A,A)') '  file            ', trim(vstats%file)
    end if
    if (vstats%strict >= 0) then
       write(*,'(A,A,A,I0,A,F0.1,A,F9.3,A)') '  format          ', trim(vstats%format), &
            '  strict tables=', vstats%strict, '  unit=', vstats%unit_per_um, &
            ' dbu/um  (tables read in ', vstats%tables_ms, ' ms)'
    else
       write(*,'(A,A,A,F0.1,A)') '  format          ', trim(vstats%format), &
            '  unit=', vstats%unit_per_um, ' dbu/um'
    end if
    if (is_datalake) then
       write(*,'(A,I0,A,A,A,A)') '  datalake        DEF2OASIS schema ', dl_schema, &
            '  design=', trim(dl_design), '  writer=', trim(dl_writer)
    end if
    if (len_trim(vstats%view) > 0) then
       write(*,'(A,A)') '  view            ', trim(vstats%view)
    end if
    if (vstats%extent_w_um > 0.0_real64 .or. vstats%n_file_cells > 0) then
       if (associated(placements) .and. placements%n > 0_int64) then
          write(*,'(A,F0.2,A,F0.2,A,I0,A,I0,A,I0,A)') '  design          ', &
               vstats%extent_w_um, ' x ', vstats%extent_h_um, ' um  cells ', vstats%n_file_cells, &
               '  placements ', placements%n, ' (', placements%n_named, ' named)'
       else
          write(*,'(A,F0.2,A,F0.2,A,I0)') '  design          ', &
               vstats%extent_w_um, ' x ', vstats%extent_h_um, ' um  cells ', max(1, vstats%n_file_cells)
       end if
    end if
    if (n_nets > 0) then
       cats = 0_c_int32_t
       call oas_nets_category_counts(cats)
       write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)') '  nets            ', n_nets, &
            '  (power ', cats(3), ', ground ', cats(4), ', clock ', cats(2), &
            ', signal ', cats(1), ', critical ', cats(6), ')'
    end if
    write(*,'(A,F9.2,A,F9.2,A,F9.2,A,F9.2,A)') '  load            read ', vstats%read_s, &
         ' s  index ', vstats%index_s, ' s  nets ', vstats%nets_s, &
         ' s  open total ', max(vstats%load_s, vstats%open_total_s), ' s'
    if (vstats%bd%open_s > 0.0_real64 .or. vstats%bd%geom_s > 0.0_real64) then
       write(*,'(A,F7.2,A,F7.2,A,F7.2,A,F7.2,A,F7.2,A,F7.2,A)') &
            '  load steps      db_open ', vstats%bd%open_s, ' s  summary ', vstats%bd%summary_s, &
            ' s  geom ', vstats%bd%geom_s, ' s  place ', vstats%bd%place_iter_s, &
            ' s  grid ', vstats%bd%place_grid_s, ' s  index ', vstats%index_s, ' s'
    end if
    ratio_c = 1.0_real64
    if (vstats%index_mb > 0.0_real64) ratio_c = vstats%uncomp_mb / vstats%index_mb
    if (vstats%flat_boxes > vstats%total_boxes) then
       write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,F9.1,A,F0.2,A)') '  data            layers ', n_layers, &
            ' (', vstats%n_indexed_layers, ' indexed, ', vstats%n_extra_layers, &
            ' in cells)  boxes ', vstats%total_boxes, ' (flat ', vstats%flat_boxes, &
            ')  index ', vstats%index_mb, ' MB (', ratio_c, 'x)'
    else
       write(*,'(A,I0,A,I0,A,F10.1,A,F0.2,A)') '  data            layers ', n_layers, &
            '  boxes ', vstats%total_boxes, '  index ', vstats%index_mb, ' MB (', ratio_c, 'x)'
    end if
    if (vstats%first_frame_s >= 0.0_real64) then
       write(*,'(A,F9.2,A)') '  first frame     ', vstats%first_frame_s, ' s after start'
    end if
    write(*,'(A,I0)') '  frames          ', vstats%frames
    if (vstats%frames > 0_int64) then
       write(*,'(A,3F10.2)') '  frame ms        last/avg/p95 ', &
            vstats%frame_ms(int(mod(max(0_int64, vstats%frames - 1), int(K_RING, int64))) + 1), fa, fp
       write(*,'(A,3F10.2)') '  query ms        last/avg/p95 ', &
            vstats%query_ms(int(mod(max(0_int64, vstats%frames - 1), int(K_RING, int64))) + 1), qa, qp
       write(*,'(A,3F10.2)') '  draw ms         last/avg/p95 ', &
            vstats%draw_ms(int(mod(max(0_int64, vstats%frames - 1), int(K_RING, int64))) + 1), da, dp
    end if
    write(*,'(A,I0)') '  boxes drawn     ', vstats%boxes_drawn
    write(*,'(A,I0,A,I0)') '  chunk cache     hits ', hits, '  misses ', misses
    if (associated(tiled)) then
       write(*,'(A,A)') '  sidecar         ', tiled%side%path
       write(*,'(A,I0,A,I0,A,F8.2,A,F8.3,A)') '                  units ', tiled%side%n_units, '  dependent ', &
            tiled%side%n_dependent, '  built in ', tiled%side%build_s, ' s  opened in ', tiled%side%open_s, ' s'
       write(*,'(A,I0,A,F9.1,A,F9.1,A,I0)') '  tile cache      tiles ', tiled%n_tiles, '  ', &
            real(tiled%bytes, real64) / 1048576.0_real64, ' MB of ', real(tiled%budget, real64) / 1048576.0_real64, &
            ' MB  frame budget ', tiled%frame_boxes
       write(*,'(A,A,A,I0,A,F9.2,A)') '  last frame      ', merge('geometry', 'density ', tiled%geometry), &
            '  boxes in view ', tiled%estimate, '  decode ', tiled%decode_ms, ' ms'
    end if
    write(*,'(A,F10.1,A,F10.1,A,F10.1,A)') '  memory          VmRSS ', real(rss_kb, real64) / 1024.0_real64, &
         ' MB  PeakRSS ', real(peak_rss_b, real64) / 1048576.0_real64, &
         ' MB  VmSize ', real(vm_kb, real64) / 1024.0_real64, ' MB'
    pl_mb = 0.0_real64; net_mb = 0.0_real64; db_mb = 0.0_real64; trie_mb = 0.0_real64
    if (associated(placements) .and. placements%n > 0_int64) then
       call PlacementsMemoryBytes(placements, pl_arr_b, pl_pool_b, pl_grid_b)
       pl_mb = real(pl_arr_b + pl_pool_b + pl_grid_b, real64) / 1048576.0_real64
    end if
    if (n_nets > 0) then
       net_trie_b = 0_c_int64_t; net_trie_n = 0_c_int64_t
       net_tot_b  = int(oas_nets_memory_bytes(net_trie_b, net_trie_n), int64)
       net_mb     = real(net_tot_b + int(n_nets, int64) * 8_int64, real64) / 1048576.0_real64
    end if
    if (vstats%bd%ldb_bytes > 0_int64) then
       db_mb   = real(vstats%bd%ldb_bytes,  real64) / 1048576.0_real64
       trie_mb = real(vstats%bd%trie_bytes, real64) / 1048576.0_real64
    end if
    if (pl_mb > 0.0_real64 .or. net_mb > 0.0_real64 .or. db_mb > 0.0_real64) then
       write(*,'(A,F0.1,A,F0.1,A,F0.1,A,F0.1,A,F0.1,A)') &
            '  mem breakdown   index ', vstats%index_mb, ' MB  placements ', pl_mb, &
            ' MB  nets ', net_mb, ' MB  transient_db ', db_mb, ' MB (RadixTrie ', trie_mb, ' MB)'
    end if
    write(*,'(A)') '--------------------------------------------------------'
  end subroutine PrintPerfReport

  ! ------------------------------------------------------------------
  ! DrawnLayer cleanup & cache updates
  ! ------------------------------------------------------------------
  subroutine drawn_layer_destroy(this)
    class(DrawnLayer), intent(inout) :: this
    call this%chunk_cache%destroy()
    if (allocated(this%vbo_verts)) deallocate(this%vbo_verts)
    this%vbo_count   = 0
    this%cache_valid = .false.
    nullify(this%index)
    nullify(this%base_index)
  end subroutine drawn_layer_destroy


  subroutine InvalidateLayerCaches(n_layers, layers)
    integer, intent(in)             :: n_layers
    type(DrawnLayer), intent(inout) :: layers(:)
    integer :: i
    do i = 1, n_layers
       layers(i)%cache_valid = .false.
    end do
  end subroutine InvalidateLayerCaches

  !> Parallel per-layer vertex buffer rebuild from CompressedSpatialIndex.
  !> Each layer owns its own vertex buffer and LRU chunk cache (lock-free).
  subroutine UpdateVisibleLayerCaches(n_layers, layers, current_view, tree_mode, target_depth, min_span)
    integer, intent(in)                    :: n_layers, target_depth
    type(DrawnLayer), intent(inout)        :: layers(:)
    type(Box), intent(in)                  :: current_view
    logical, intent(in)                    :: tree_mode
    integer(K_COORDINATE_KIND), intent(in) :: min_span
    integer :: i
    integer(K_COORDINATE_KIND) :: eff_span

    if (associated(tiled) .and. .not. net_filter_active) then
       call UpdateTiledLayerCaches(n_layers, layers, current_view, min_span)
       return
    end if
    !$omp parallel do default(none) &
    !$omp shared(n_layers, layers, current_view, tree_mode, target_depth, min_span, dbu_per_px, net_filter_active) &
    !$omp private(i, eff_span) schedule(dynamic, 1)
    do i = 1, n_layers
       if (.not. layers(i)%visible) cycle
       if (layers(i)%cache_valid) cycle
       if (.not. associated(layers(i)%index)) then
          layers(i)%vbo_count   = 0
          layers(i)%cache_valid = .true.
          cycle
       end if
       if (layers(i)%curves >= 0 .and. .not. tree_mode .and. .not. net_filter_active) then
          layers(i)%vbo_count   = viewer_curves_query(layers(i)%curves, real(current_view%x1, c_double), &
               real(current_view%y1, c_double), real(current_view%x2, c_double), real(current_view%y2, c_double), dbu_per_px)
          layers(i)%cache_valid = .true.
          cycle
       end if
       if (layers(i)%index%is_empty()) then
          layers(i)%vbo_count   = 0
          layers(i)%cache_valid = .true.
          cycle
       end if
       eff_span = min_span
       if (net_filter_active .and. layers(i)%index%n_boxes <= 600000_int64) eff_span = 0_K_COORDINATE_KIND
       if (tree_mode) then
          call layers(i)%index%query_mbrs_to_quads(current_view, target_depth, eff_span, &
               layers(i)%vbo_verts, layers(i)%vbo_count, K_MAX_OPENGL_CAPACITY)
       else
          call layers(i)%index%query_boxes_to_quads(current_view, eff_span, &
               layers(i)%chunk_cache, layers(i)%vbo_verts, layers(i)%vbo_count, K_MAX_OPENGL_CAPACITY)
       end if
       layers(i)%cache_valid = .true.
       layers(i)%vbo_gen = layers(i)%vbo_gen + 1
    end do
    !$omp end parallel do
    if (limit_told) return
    do i = 1, n_layers
       if (.not. layers(i)%visible) cycle
       if (layers(i)%curves >= 0 .and. .not. net_filter_active) then
          if (viewer_curves_full(layers(i)%curves) == 0) cycle
       else if (layers(i)%vbo_count < K_MAX_OPENGL_CAPACITY) then
          cycle
       end if
       write(*,'(A,A,A)') 'WARNING: MAGVIEWER: too many shapes of ', trim(layers(i)%label), &
            ' in this view, some are not drawn; zoom in to see all'
       limit_told = .true.
       exit
    end do
  end subroutine UpdateVisibleLayerCaches

  !> Sidecar mode: density pyramid when the view holds more boxes than the frame budget,
  !> otherwise geometry from the decoded tiles. All layers are refreshed together (one mode).
  subroutine UpdateTiledLayerCaches(n_layers, layers, current_view, min_span)
    integer, intent(in)                    :: n_layers
    type(DrawnLayer), intent(inout)        :: layers(:)
    type(Box), intent(in)                  :: current_view
    integer(K_COORDINATE_KIND), intent(in) :: min_span
    logical :: vis(n_layers), geometry
    integer :: i
    if (all(layers(1:n_layers)%cache_valid .or. .not. layers(1:n_layers)%visible)) return
    vis = layers(1:n_layers)%visible
    geometry = tiled%choose_mode(vis, current_view, 2.0_real64 * real(max(1, min_span), real64), &
         K_MAX_OPENGL_CAPACITY)
    if (geometry) call tiled%prepare(vis, current_view)
    density_stale = .true.
    !$omp parallel do default(shared) private(i) schedule(dynamic, 1)
    do i = 1, n_layers
       if (.not. vis(i)) cycle
       layers(i)%density = .not. geometry
       layers(i)%vbo_count = 0
       if (geometry) call tiled%geometry_quads(i, current_view, min_span, layers(i)%vbo_verts, &
            layers(i)%vbo_count, K_MAX_OPENGL_CAPACITY)
       layers(i)%cache_valid = .true.
       layers(i)%vbo_gen = layers(i)%vbo_gen + 1
    end do
    !$omp end parallel do
    ! The choice went by an estimate: a full buffer means boxes were left out, so show density.
    if (geometry .and. any(vis .and. layers(1:n_layers)%vbo_count >= K_MAX_OPENGL_CAPACITY)) then
       tiled%geometry = .false.
       do i = 1, n_layers
          if (.not. vis(i)) cycle
          layers(i)%density = .true.; layers(i)%vbo_count = 0; layers(i)%vbo_gen = layers(i)%vbo_gen + 1
       end do
    end if
  end subroutine UpdateTiledLayerCaches


  ! ------------------------------------------------------------------
  ! OpenGL Render Passes
  ! ------------------------------------------------------------------
  subroutine RenderMainViewport(n_layers, layers, ui_width, main_width, win_h, cam, tree_mode, outlines)
    integer, intent(in)                  :: n_layers
    type(DrawnLayer), intent(in), target :: layers(:)
    integer(c_int), intent(in)           :: ui_width, main_width, win_h
    type(CameraState), intent(in)        :: cam
    logical, intent(in)                  :: tree_mode, outlines
    integer :: i, k, ns
    integer(c_int) :: nb
    real(c_double) :: wsum

    call viewer_gfx_set_viewport(ui_width, 0_c_int, main_width, win_h)
    call viewer_gfx_set_ortho(cam%left, cam%right, cam%bottom, cam%top)

    if (associated(tiled) .and. .not. net_filter_active) then
       if (any(layers(1:n_layers)%density .and. layers(1:n_layers)%visible)) then
          if (density_stale) then
             call tiled%density_image(layers(1:n_layers)%visible, layer_colors(n_layers, layers), &
                  cam%left, cam%bottom, cam%zoom, int(main_width), int(win_h), density_img)
             density_stale = .false.
          end if
          call viewer_draw_rgb(ui_width, 0_c_int, main_width, win_h, density_img)
          call RenderFrameGrid(cam)
          call RenderChipBox()
          call RenderErrorMarkers(cam)
          call ps_overlay_draw(cam%zoom / max(vstats%unit_per_um, 1.0_real64), .true., .true.)
          return
       end if
    end if
    do i = 1, n_layers
       if (.not. layers(i)%visible) cycle
       if (layers(i)%curves >= 0 .and. .not. tree_mode .and. .not. net_filter_active) then
          call viewer_curves_draw(layers(i)%curves, layers(i)%color(1), layers(i)%color(2), layers(i)%color(3), &
               layers(i)%alpha, merge(1_c_int, 0_c_int, outlines))
          cycle
       end if
       if (layers(i)%vbo_count <= 0 .or. .not. allocated(layers(i)%vbo_verts)) cycle

       nb = int(layers(i)%vbo_count, c_int)

       if (layers(i)%outline_only .and. .not. tree_mode) then
          call viewer_gfx_set_color(layers(i)%color(1), layers(i)%color(2), layers(i)%color(3), 0.9_c_float)
          call viewer_gfx_draw_boxes(int(i, c_int), int(layers(i)%vbo_gen, c_int), layers(i)%vbo_verts, nb, 1_c_int)
          cycle
       end if
       if (tree_mode) then
          call viewer_gfx_set_color(layers(i)%color(1), layers(i)%color(2), layers(i)%color(3), 0.75_c_float)
       else if (net_filter_active) then
          call viewer_gfx_set_color(layers(i)%color(1), layers(i)%color(2), layers(i)%color(3), &
               max(0.72_c_float, layers(i)%alpha))
       else
          call viewer_gfx_set_color(layers(i)%color(1), layers(i)%color(2), layers(i)%color(3), layers(i)%alpha)
       end if
       call viewer_gfx_draw_boxes(int(i, c_int), int(layers(i)%vbo_gen, c_int), layers(i)%vbo_verts, nb, 0_c_int)

       if (net_filter_active .and. .not. tree_mode .and. layers(i)%vbo_count <= 600000) then
          ! Ensure sub-pixel power rails, straps, clock branches, and vias rasterize cleanly at full-chip zoom
          call viewer_gfx_set_color(layers(i)%color(1), layers(i)%color(2), layers(i)%color(3), 0.90_c_float)
          call viewer_gfx_draw_boxes(int(i, c_int), int(layers(i)%vbo_gen, c_int), layers(i)%vbo_verts, nb, 1_c_int)
       else if (outlines) then
          ! Outline only when boxes are at least ~4 pixels wide on average (sampled), otherwise
          ! the edges of millions of tiny boxes hide the fill.
          ns = min(64, layers(i)%vbo_count)
          wsum = 0.0_c_double
          do k = 0, ns - 1
             wsum = wsum + abs(real(layers(i)%vbo_verts(8*k + 3) - layers(i)%vbo_verts(8*k + 1), c_double))
          end do
          if (ns > 0 .and. wsum / real(max(1, ns), c_double) >= 4.0_c_double * cam%zoom) then
             call viewer_gfx_set_color(0.6_c_float * layers(i)%color(1), 0.6_c_float * layers(i)%color(2), &
                  0.6_c_float * layers(i)%color(3), 1.0_c_float)
             call viewer_gfx_draw_boxes(int(i, c_int), int(layers(i)%vbo_gen, c_int), layers(i)%vbo_verts, nb, 1_c_int)
          end if
       end if
    end do
    if (associated(placements) .and. .not. net_filter_active) then
       if (any(layers(1:n_layers)%outline_only .and. layers(1:n_layers)%visible)) call RenderPlacementMarkers(cam)
    end if
    call RenderFrameGrid(cam)
    call RenderChipBox()
    call RenderErrorMarkers(cam)
    if (ps_overlay_loaded() .and. ps_on) &
         call ps_overlay_draw(real(cam%zoom, real64), .true., ps_offset_on)
  end subroutine RenderMainViewport

  function cptr_to_fstr(p, maxn) result(s)
    type(c_ptr), intent(in) :: p
    integer, intent(in), optional :: maxn
    character(len=256) :: s
    character(kind=c_char), pointer :: c(:)
    integer :: i, n, lim
    s = ''
    if (.not. c_associated(p)) return
    lim = 256; if (present(maxn)) lim = maxn
    call c_f_pointer(p, c, [lim])
    n = 0
    do i = 1, lim
       if (c(i) == c_null_char) exit
       n = i
    end do
    do i = 1, min(n, len(s))
       s(i:i) = c(i)
    end do
  end function cptr_to_fstr

  subroutine DestroyNetLayerIndices()
    integer :: i
    if (allocated(net_layer_indices)) then
       do i = 1, size(net_layer_indices)
          call net_layer_indices(i)%destroy()
       end do
       deallocate(net_layer_indices)
    end if
  end subroutine DestroyNetLayerIndices

  subroutine CloseNets()
    call oas_nets_close()
    call DestroyNetLayerIndices()
    n_nets = 0
    n_net_hl = 0
    net_filter_active = .false.
    nets_loaded = .false.
  end subroutine CloseNets

  subroutine LoadNets(path)
    character(len=*), intent(in) :: path
    integer(c_int32_t) :: n, i, cats(6)
    character(kind=c_char, len=512) :: eb
    character(len=1024) :: cmd
    integer :: ln, nc
    if (nets_loaded .and. trim(net_file) == trim(path)) return
    net_file = trim(path)
    nets_loaded = .true.
    n = oas_nets_open(trim(path) // c_null_char)
    if (n < 0) then
       ln = oas_nets_error(eb, int(len(eb), c_int32_t))
       write(*,'(A,A)') 'NETS: no net list: ', eb(1:max(0, min(int(ln), len(eb))))
       n_nets = 0
       return
    end if
    if (allocated(net_flags)) deallocate(net_flags, net_sel)
    allocate(net_flags(max(1,n)), net_sel(max(1,n)))
    n_nets = n
    net_sel = .false.
    net_hl_dirty = .true.
    net_filter_active = .false.
    n_net_hl = 0
    call DestroyNetLayerIndices()
    do i = 0, n - 1
       net_flags(i+1) = int(oas_nets_flags(i))
    end do
    ! Optional STA critical-net marking: MAGVIEWER_STA_CMD may contain %s for the OASIS path.
    call get_environment_variable('MAGVIEWER_STA_CMD', cmd, length=ln)
    if (ln > 0 .and. n > 0) then
       nc = int(oas_nets_mark_critical_cmd(trim(cmd)//c_null_char, trim(path)//c_null_char))
       if (nc >= 0) then
          do i = 0, n - 1
             net_flags(i+1) = int(oas_nets_flags(i))
          end do
          write(*,'(A,I0,A)') 'NETS: STA marked ', nc, ' critical nets'
       else
          ln = oas_nets_error(eb, int(len(eb), c_int32_t))
          write(*,'(A,A)') 'NETS: STA command failed: ', eb(1:max(0,min(int(ln),len(eb))))
       end if
    end if
    ! Keep oas_nets open: names stay in oas_nets.cpp's compact RadixTrie instead of 352 MB of fixed strings
    if (n_nets > 0) then
       cats = 0_c_int32_t
       call oas_nets_category_counts(cats)
       write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'NETS: loaded ', n_nets, &
            ' nets from data lake (power ', cats(3), ', ground ', cats(4), &
            ', clock ', cats(2), ', signal ', cats(1), ', critical ', cats(6), ')'
    end if
    call PublishNets()
  end subroutine LoadNets

  logical function NetVisibleByFilter(i) result(v)
    integer, intent(in) :: i
    integer :: f
    v = .false.
    if (i < 1 .or. i > n_nets) return
    f = net_flags(i)
    if (nets_show_critical_only .and. iand(f, 16) == 0) return
    if (iand(f, 4) /= 0) then; v = nets_show_power; return; end if
    if (iand(f, 8) /= 0) then; v = nets_show_ground; return; end if
    if (iand(f, 2) /= 0) then; v = nets_show_clock; return; end if
    if (iand(f, 1) /= 0) then; v = nets_show_special; return; end if
    v = nets_show_signal
  end function NetVisibleByFilter

  !> Enforce filter cascade: 1) HIERARCHY (cur_cell, view_depth, view_flattened) ->
  !> 2) LAYER visibility (layers(i)%visible) -> 3) NET purpose / selection.
  !> Builds a per-layer CompressedSpatialIndex for each layer slot when net filtering is active,
  !> or restores each layer's unfiltered base_index when all nets are shown.
  subroutine SyncNetLayerFilter(n_layers, layers)
    integer, intent(in)             :: n_layers
    type(DrawnLayer), intent(inout) :: layers(:)
    integer :: i, k, nsel, n_active_nets, f, ll, dd
    logical :: want_filter, allow
    integer(c_int32_t) :: got, bcnt, copied, hier_mode, non_sig_only
    integer(c_int32_t), allocatable :: mask(:), lpairs(:), xyxy(:)
    type(Box), allocatable :: lboxes(:)
    character(kind=c_char, len=1024) :: cpath
    character(len=256) :: top_nm
    real(real64) :: t0

    if (.not. net_hl_dirty) return
    net_hl_dirty = .false.
    n_net_hl = 0

    nsel = 0
    if (nets_loaded .and. n_nets > 0 .and. allocated(net_sel)) then
       do i = 1, n_nets
          if (net_sel(i)) nsel = nsel + 1
       end do
    end if

    want_filter = nets_loaded .and. n_nets > 0 .and. len_trim(net_file) > 0 .and. (nsel > 0 .or. &
         (.not. nets_show_signal) .or. (.not. nets_show_power) .or. (.not. nets_show_ground) .or. &
         (.not. nets_show_clock)  .or. (.not. nets_show_special) .or. nets_show_critical_only)

    if (.not. want_filter) then
       net_filter_active = .false.
       do i = 1, n_layers
          if (.not. associated(layers(i)%index, layers(i)%base_index)) then
             layers(i)%index => layers(i)%base_index
             call layers(i)%chunk_cache%clear()
             layers(i)%cache_valid = .false.
          end if
       end do
       call DestroyNetLayerIndices()
       minimap_side = -1
       density_stale = .true.
       return
    end if

    ! Stage 1: HIERARCHY is most important.
    top_nm = cptr_to_fstr(oas_nets_top_cell_c())
    if (len_trim(top_nm) > 0 .and. len_trim(cur_cell) > 0 .and. trim(cur_cell) /= trim(top_nm)) then
       if (nsel > 0 .or. nets_show_critical_only) then
          ! Viewing a subcell while specific top-cell net(s) are selected: subcell owns 0 of those net shapes.
          call DestroyNetLayerIndices()
          allocate(net_layer_indices(max(1, n_layers)))
          net_filter_active = .true.
          do i = 1, n_layers
             layers(i)%index => net_layer_indices(i)
             call layers(i)%chunk_cache%clear()
             layers(i)%cache_valid = .false.
          end do
          minimap_side = -1
          return
       else
          ! Viewing a standalone subcell with only purpose filtering (e.g. Hide Signal Nets):
          ! library cells have no signal-net records, so show the subcell's own layers normally.
          net_filter_active = .false.
          do i = 1, n_layers
             layers(i)%index => layers(i)%base_index
             call layers(i)%chunk_cache%clear()
             layers(i)%cache_valid = .false.
          end do
          call DestroyNetLayerIndices()
          minimap_side = -1
          return
       end if
    end if

    if (view_depth == 0) then
       hier_mode = 1_c_int32_t       ! depth 0: own shapes only (no subcells, no INSTANCES)
    else if (view_depth >= 1 .or. view_flattened) then
       hier_mode = 2_c_int32_t       ! depth >= 1 or --flatten: expand VIA_* placements onto child layers
    else
       hier_mode = 0_c_int32_t       ! cell view: own shapes on (layer,dt) + VIA_* outlines on INSTANCES
    end if

    ! Stage 3 mask (Stage 2 LAYER visibility is enforced per-layer by layers(i)%visible)
    allocate(mask(n_nets), lpairs(2 * max(1, n_layers)))
    mask = 0_c_int32_t
    non_sig_only  = 1_c_int32_t
    n_active_nets = 0
    do i = 1, n_nets
       f = net_flags(i)
       if (nsel > 0) then
          allow = net_sel(i)
          if (allow .and. (.not. nets_show_signal) .and. iand(f, 15) == 0) allow = .false.
          if (allow .and. nets_show_critical_only  .and. iand(f, 16) == 0) allow = .false.
       else
          allow = NetVisibleByFilter(i)
       end if
       if (allow) then
          mask(i) = 1_c_int32_t
          n_active_nets = n_active_nets + 1
          if (iand(f, 31) == 0) non_sig_only = 0_c_int32_t
       end if
    end do

    do i = 1, n_layers
       if (layers(i)%is_overlay) then
          lpairs(2*i - 1) = -999999_c_int32_t
          lpairs(2*i)     = -999999_c_int32_t
       else if (parse_ld_name(layers(i)%name, ll, dd)) then
          lpairs(2*i - 1) = int(ll, c_int32_t)
          lpairs(2*i)     = int(dd, c_int32_t)
       else if (layers(i)%outline_only .or. trim(layers(i)%name) == 'INSTANCES') then
          lpairs(2*i - 1) = -1_c_int32_t
          lpairs(2*i)     = -1_c_int32_t
       else
          lpairs(2*i - 1) = -999999_c_int32_t
          lpairs(2*i)     = -999999_c_int32_t
       end if
    end do

    call DestroyNetLayerIndices()
    allocate(net_layer_indices(max(1, n_layers)))

    t0  = wall_seconds()
    got = 0_c_int32_t
    if (n_active_nets > 0) then
       cpath = trim(net_file) // c_null_char
       got = oas_nets_build_layer_boxes(cpath, mask, int(n_nets, c_int32_t), &
                                        hier_mode, lpairs, int(n_layers, c_int32_t), non_sig_only)
    end if

    do i = 1, n_layers
       if (layers(i)%is_overlay) then
          ! Secondary project overlays (e.g. floating SKY130 metal fill) have no datalake net IDs;
          ! keep their own base_index so their visibility is controlled by their Layers checkbox.
          if (.not. associated(layers(i)%index, layers(i)%base_index)) then
             layers(i)%index => layers(i)%base_index
             call layers(i)%chunk_cache%clear()
             layers(i)%cache_valid = .false.
          end if
          cycle
       end if
       if (got > 0_c_int32_t) then
          bcnt = oas_nets_layer_box_count(int(i - 1, c_int32_t))
       else
          bcnt = 0_c_int32_t
       end if
       if (bcnt > 0_c_int32_t) then
          allocate(xyxy(4 * int(bcnt)), lboxes(int(bcnt)))
          copied = oas_nets_copy_layer_boxes_i32(int(i - 1, c_int32_t), xyxy, bcnt)
          do k = 1, int(copied)
             lboxes(k) = Box(int(xyxy(4*k - 3), K_COORDINATE_KIND), &
                             int(xyxy(4*k - 2), K_COORDINATE_KIND), &
                             int(xyxy(4*k - 1), K_COORDINATE_KIND), &
                             int(xyxy(4*k),     K_COORDINATE_KIND))
          end do
          if (copied > 0_c_int32_t) then
             call net_layer_indices(i)%build_auto(lboxes, int(copied, int64))
             n_net_hl = n_net_hl + int(copied)
          end if
          deallocate(xyxy, lboxes)
       end if
       layers(i)%index => net_layer_indices(i)
       call layers(i)%chunk_cache%clear()
       layers(i)%cache_valid = .false.
    end do

    net_filter_active = .true.
    minimap_side = -1
    density_stale = .true.
    write(*,'(A,I0,A,I0,A,I0,A,F0.3,A)') 'NETS: filtered ', n_net_hl, ' shape(s) across layers from ', &
         n_active_nets, ' active net(s) (hier_mode=', hier_mode, ') in ', wall_seconds() - t0, ' s'
  end subroutine SyncNetLayerFilter

  !> Read the error OASIS `path` (markers in its own units, scaled to the layout's).
  subroutine LoadErrorMarkers(path)
    character(len=*), intent(in) :: path
    real(c_double) :: unit, sc
    integer(c_int32_t) :: n, i, l, dt, ln
    integer(c_int64_t) :: b(4)
    character(kind=c_char, len=480) :: t
    character(kind=c_char, len=512) :: eb
    integer :: cnt(0:5), k
    n = fnx_markers_open(trim(path) // c_null_char, unit)
    if (n < 0) then
       ln = fnx_error(eb, int(len(eb), c_int32_t))
       write(*,'(A,A)') 'ERROR: --errors: ', eb(1:max(0, min(int(ln), len(eb))))
       return
    end if
    sc = vstats%unit_per_um / max(1.0e-9_c_double, unit)
    if (allocated(err_box)) deallocate(err_box, err_kind, err_text)
    allocate(err_box(4, max(1, n)), err_kind(max(1, n)), err_text(max(1, n)))
    n_err = 0; cnt = 0
    do i = 0, n - 1
       t = ''
       ln = fnx_marker(i, b, l, dt, t, int(len(t), c_int32_t))
       if (ln < 0) cycle
       n_err = n_err + 1
       err_box(:, n_err) = real(b, c_double) * sc
       err_kind(n_err) = int(dt)
       if (l /= 1000_c_int32_t .or. dt < 0 .or. dt > 5) err_kind(n_err) = 0
       k = index(t, c_null_char); if (k > 0) t(k:) = ' '
       err_text(n_err) = t
       cnt(err_kind(n_err)) = cnt(err_kind(n_err)) + 1
    end do
    call fnx_markers_close()
    err_file = path
    write(*,'(A,A,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'INFO: MAGVIEWER errors ', trim(path), ': ', n_err, &
         ' markers (SHORT ', cnt(0), ', OPEN ', cnt(1), ', GAP ', cnt(2), ', PIN_CONFLICT ', cnt(3), &
         ', UNCONNECTED_PIN ', cnt(5), ', short shapes ', cnt(4), '); n / N: next / previous, e: on / off'
  end subroutine LoadErrorMarkers

  !> Marker colour by kind.
  subroutine err_color(k, alpha)
    integer, intent(in) :: k
    real(c_float), intent(in) :: alpha
    select case (k)
    case (0); call viewer_gfx_set_color(1.00_c_float, 0.10_c_float, 0.10_c_float, alpha)
    case (1); call viewer_gfx_set_color(1.00_c_float, 0.55_c_float, 0.00_c_float, alpha)
    case (2); call viewer_gfx_set_color(1.00_c_float, 1.00_c_float, 0.20_c_float, alpha)
    case (3); call viewer_gfx_set_color(1.00_c_float, 0.20_c_float, 1.00_c_float, alpha)
    case (4); call viewer_gfx_set_color(1.00_c_float, 0.45_c_float, 0.45_c_float, alpha)
    case default; call viewer_gfx_set_color(0.20_c_float, 1.00_c_float, 1.00_c_float, alpha)
    end select
  end subroutine err_color

  !> Marker i as drawn: grown about its centre to at least `px` pixels (zoom = dbu per pixel).
  pure subroutine err_draw_box(i, zoom, px, x1, y1, x2, y2)
    integer, intent(in) :: i
    real(c_double), intent(in) :: zoom, px
    real(c_double), intent(out) :: x1, y1, x2, y2
    real(c_double) :: m, c
    m = px * zoom
    x1 = err_box(1, i); y1 = err_box(2, i); x2 = err_box(3, i); y2 = err_box(4, i)
    if (x2 - x1 < m) then
       c = 0.5_c_double * (x1 + x2); x1 = c - 0.5_c_double * m; x2 = c + 0.5_c_double * m
    end if
    if (y2 - y1 < m) then
       c = 0.5_c_double * (y1 + y2); y1 = c - 0.5_c_double * m; y2 = c + 0.5_c_double * m
    end if
  end subroutine err_draw_box

  !> Grow or shrink the PostScript overlay's offset by one step and report it. The offset is
  !> recomputed by nurbs_offset on the spans; nothing is written to disk.
  subroutine PsOffsetStep(steps)
    integer, intent(in) :: steps
    integer(int32) :: ost
    if (.not. ps_overlay_loaded()) then
       write(*,'(A)') 'MAGVIEWER: no curves (--ps FILE.ps)'
       return
    end if
    call ps_overlay_bump_offset(int(steps, int32), ost)
    ps_offset_on = .true.
    if (ost /= 0) then
       write(*,'(A,F0.4)') 'MAGVIEWER: offset failed at d = ', ps_overlay_offset_distance()
    else
       write(*,'(A,F0.4,A,I0,A)') 'MAGVIEWER: offset d = ', ps_overlay_offset_distance(), ' (', &
            ps_overlay_ntraps(), ' curved trapezoids)'
    end if
  end subroutine PsOffsetStep

  !> Error markers on top of the layout: OPEN bounding boxes as outlines, the rest filled and
  !> outlined (short shapes outlined only), at least 7 pixels; the hovered and the current
  !> error get a white frame.
  subroutine RenderErrorMarkers(cam)
    type(CameraState), intent(in) :: cam
    integer :: i, pass, drawn
    real(c_double) :: x1, y1, x2, y2
    integer, parameter :: K_MAX_DRAWN = 20000
    if (n_err <= 0 .or. .not. err_on) return
    drawn = 0
    do pass = 1, 2           ! short shapes and open boxes below, the exact errors on top
       do i = 1, n_err
          if ((pass == 1) .neqv. (err_kind(i) == 4 .or. err_kind(i) == 1)) cycle
          call err_draw_box(i, cam%zoom, 7.0_c_double, x1, y1, x2, y2)
          if (x2 < cam%left .or. x1 > cam%right .or. y2 < cam%bottom .or. y1 > cam%top) cycle
          drawn = drawn + 1
          if (drawn > K_MAX_DRAWN) exit
          if (err_kind(i) /= 4 .and. err_kind(i) /= 1) then
             call err_color(err_kind(i), 0.55_c_float)
             call viewer_gfx_fill_rect(x1, y1, x2, y2)
          end if
          call err_color(err_kind(i), 1.0_c_float)
          call viewer_gfx_draw_line_loop([x1, y1, x2, y1, x2, y2, x1, y2], 4_c_int, &
               merge(1.0_c_float, 2.0_c_float, err_kind(i) == 4 .or. err_kind(i) == 1))
       end do
    end do
    do pass = 1, 2
       i = merge(err_hover, err_cur, pass == 1)
       if (i < 1 .or. i > n_err) cycle
       call err_draw_box(i, cam%zoom, 11.0_c_double, x1, y1, x2, y2)
       call viewer_gfx_set_color(1.0_c_float, 1.0_c_float, 1.0_c_float, 1.0_c_float)
       call viewer_gfx_draw_line_loop([x1, y1, x2, y1, x2, y2, x1, y2], 4_c_int, 2.0_c_float)
    end do
  end subroutine RenderErrorMarkers

  !> The error under (x, y): the smallest drawn marker containing it, exact errors before
  !> short shapes and open boxes (0: none).
  integer function ErrorAt(x, y, zoom)
    real(c_double), intent(in) :: x, y, zoom
    integer :: i
    real(c_double) :: x1, y1, x2, y2, a, best
    integer :: rank, best_rank
    ErrorAt = 0
    if (n_err <= 0 .or. .not. err_on) return
    best = huge(1.0_c_double); best_rank = 9
    do i = 1, n_err
       call err_draw_box(i, zoom, 7.0_c_double, x1, y1, x2, y2)
       if (x < x1 .or. x > x2 .or. y < y1 .or. y > y2) cycle
       rank = merge(1, 0, err_kind(i) == 4 .or. err_kind(i) == 1)
       a = (x2 - x1) * (y2 - y1)
       if (rank < best_rank .or. (rank == best_rank .and. a < best)) then
          ErrorAt = i; best = a; best_rank = rank
       end if
    end do
  end function ErrorAt

  !> n / N: the next / previous error that is not a short's shape (dir +1 / -1); 0 if none.
  integer function NextError(dir)
    integer, intent(in) :: dir
    integer :: k, i
    NextError = 0
    do k = 1, n_err
       i = modulo(err_cur - 1 + dir * k, n_err) + 1
       if (err_kind(i) /= 4) then
          NextError = i; return
       end if
    end do
  end function NextError

  !> White frame around the layout's bounding box (current world projection).
  subroutine RenderChipBox()
    if (.not. have_chip_box) return
    call viewer_gfx_set_color(1.0_c_float, 1.0_c_float, 1.0_c_float, 1.0_c_float)
    call viewer_gfx_draw_line_loop([chip_box(1), chip_box(2), chip_box(3), chip_box(2), &
         chip_box(3), chip_box(4), chip_box(1), chip_box(4)], 4_c_int, 2.0_c_float)
  end subroutine RenderChipBox

  !> Placement (0,0) markers: a right triangle in the placed cell's coordinates with the long
  !> leg on +x and the short leg on +y, transformed with the placement, so R90 / MX / ... can
  !> be read off it. Drawn when the marker is at least 4 pixels; the hovered placement is
  !> outlined.
  subroutine RenderPlacementMarkers(cam)
    type(CameraState), intent(in) :: cam
    type(Box) :: v
    integer(int64) :: gx0, gx1, gy0, gy1, gx, gy, b, k, i, bxi, byi, drawn
    real(c_double) :: a
    real(c_double) :: px(3), py(3)
    real(c_double), allocatable :: tri(:)
    integer :: o
    integer, parameter :: K_MAX_MARKERS = 200000
    v = cam%to_view_box()
    associate(pl => placements)
      if (pl%n <= 0_int64) return
      gx0 = max(0_int64, (int(v%x1, int64) - pl%gx0) / pl%gs)
      gy0 = max(0_int64, (int(v%y1, int64) - pl%gy0) / pl%gs)
      gx1 = min(int(pl%gnx - 1, int64), (int(v%x2, int64) - pl%gx0) / pl%gs)
      gy1 = min(int(pl%gny - 1, int64), (int(v%y2, int64) - pl%gy0) / pl%gs)
      drawn = 0
      allocate(tri(6 * K_MAX_MARKERS))
      outer: do gy = gy0, gy1
         do gx = gx0, gx1
            b = gy * pl%gnx + gx + 1
            do k = pl%gstart(b), pl%gstart(b + 1) - 1
               i = pl%gitems(k)
               ! a placement spans several buckets: draw it from the first one in view only
               bxi = max(gx0, (pl%bx1(i) - pl%gx0) / pl%gs)
               byi = max(gy0, (pl%by1(i) - pl%gy0) / pl%gs)
               if (bxi /= gx .or. byi /= gy) cycle
               a = real(pl%tri(i), c_double)
               if (a < 4.0_c_double * cam%zoom) cycle
               o = int(pl%orient(i))
               if (o < 0) cycle
               call marker_xy(o, 0.0_c_double, 0.0_c_double, px(1), py(1))
               call marker_xy(o, a, 0.0_c_double, px(2), py(2))
               call marker_xy(o, 0.0_c_double, 0.5_c_double * a, px(3), py(3))
               px = px + real(pl%ox(i), c_double); py = py + real(pl%oy(i), c_double)
               tri(6*drawn+1:6*drawn+6) = [px(1), py(1), px(2), py(2), px(3), py(3)]
               drawn = drawn + 1
               if (drawn >= K_MAX_MARKERS) exit outer
            end do
         end do
      end do outer
      call viewer_gfx_set_color(1.0_c_float, 0.85_c_float, 0.2_c_float, 0.55_c_float)
      if (drawn > 0) call viewer_gfx_draw_triangles(tri, int(drawn, c_int))
      if (hover > 0_int64 .and. hover <= pl%n) then
         i = hover
         call viewer_gfx_set_color(0.3_c_float, 1.0_c_float, 1.0_c_float, 1.0_c_float)
         call viewer_gfx_draw_line_loop(real([pl%bx1(i), pl%by1(i), pl%bx2(i), pl%by1(i), &
              pl%bx2(i), pl%by2(i), pl%bx1(i), pl%by2(i)], c_double), 4_c_int, 2.0_c_float)
      end if
    end associate
  contains
    !> (x, y) in the placed cell -> offset in the parent: mirror about x first, then rotate.
    subroutine marker_xy(code, x, y, ox, oy)
      integer, intent(in) :: code
      real(c_double), intent(in) :: x, y
      real(c_double), intent(out) :: ox, oy
      real(c_double) :: yy
      yy = merge(-y, y, code >= 4)
      select case (mod(code, 4))
      case (0); ox = x;   oy = yy
      case (1); ox = -yy; oy = x
      case (2); ox = -x;  oy = -yy
      case default; ox = yy; oy = -x
      end select
    end subroutine marker_xy
  end subroutine RenderPlacementMarkers

  !> One line describing placement i (hover line, 'i' key).
  function placement_line(i) result(line)
    integer(int64), intent(in) :: i
    character(len=320) :: line
    character(len=256) :: nm
    associate(pl => placements)
      nm = PlacementInstName(pl, i)
      if (len_trim(nm) == 0) nm = '(unnamed)'
      write(line, '(A,A,A,A,A,F0.3,A,F0.3,A,A)') 'placement ', trim(nm), '  cell ', &
           trim(pl%cell_names(pl%cell(i))), '  at (', real(pl%ox(i), real64) / vstats%unit_per_um, ', ', &
           real(pl%oy(i), real64) / vstats%unit_per_um, ') um  ', trim(OrientName(int(pl%orient(i))))
    end associate
  end function placement_line

  !> 'D' density, 'G' geometry (sidecar mode), 'I' index.
  character(len=1) function bench_mode()
    bench_mode = 'I'
    if (associated(tiled)) bench_mode = merge('G', 'D', tiled%geometry)
  end function bench_mode

  !> Layer colours as a (3, n) array for the density compositor.
  function layer_colors(n_layers, layers) result(c)
    integer, intent(in) :: n_layers
    type(DrawnLayer), intent(in) :: layers(:)
    real(c_float) :: c(3, n_layers)
    integer :: i
    do i = 1, n_layers
       c(:, i) = layers(i)%color
    end do
  end function layer_colors

  subroutine RenderMinimap(mbr, current_view, ui_width, bot_h, n_layers, layers)
    type(Box), intent(in)      :: mbr, current_view
    integer(c_int), intent(in) :: ui_width, bot_h
    integer, intent(in)        :: n_layers
    type(DrawnLayer), intent(in) :: layers(:)
    integer(c_int) :: side
    real(c_double) :: mbr_w, mbr_h, mbr_cx, mbr_cy, half_dim
    real(c_double) :: cur_w, cur_h, min_sz, cx, cy, draw_w, draw_h
    real(c_double) :: ix1, iy1, ix2, iy2

    side = max(1_c_int, min(ui_width, bot_h))
    call viewer_gfx_set_viewport(0_c_int, 0_c_int, side, side)

    mbr_w    = max(1.0_c_double, real(mbr%x2, c_double) - real(mbr%x1, c_double))
    mbr_h    = max(1.0_c_double, real(mbr%y2, c_double) - real(mbr%y1, c_double))
    mbr_cx   = 0.5_c_double * (real(mbr%x1, c_double) + real(mbr%x2, c_double))
    mbr_cy   = 0.5_c_double * (real(mbr%y1, c_double) + real(mbr%y2, c_double))
    half_dim = 0.5_c_double * max(mbr_w, mbr_h) * 1.05_c_double
    call viewer_gfx_set_ortho(mbr_cx - half_dim, mbr_cx + half_dim, mbr_cy - half_dim, mbr_cy + half_dim)

    if (associated(tiled) .and. .not. net_filter_active) then           ! whole design from the density pyramid
       if (minimap_side /= side .or. .not. allocated(minimap_vis)) then
          minimap_side = -1
       else if (size(minimap_vis) /= n_layers) then
          minimap_side = -1
       else if (any(minimap_vis .neqv. layers(1:n_layers)%visible)) then
          minimap_side = -1
       end if
       if (minimap_side < 0) then
          call tiled%density_image(layers(1:n_layers)%visible, layer_colors(n_layers, layers), &
               mbr_cx - half_dim, mbr_cy - half_dim, 2.0_c_double * half_dim / real(side, c_double), &
               int(side), int(side), minimap_img)
          minimap_side = side
          minimap_vis = layers(1:n_layers)%visible
       end if
       call viewer_draw_rgb(0_c_int, 0_c_int, side, side, minimap_img)
    else
       call viewer_gfx_set_color(0.1_c_float, 0.1_c_float, 0.1_c_float, 1.0_c_float)
       call viewer_gfx_fill_rect(real(mbr%x1, c_double), real(mbr%y1, c_double), real(mbr%x2, c_double), real(mbr%y2, c_double))
    end if

    cur_w  = real(current_view%x2, c_double) - real(current_view%x1, c_double)
    cur_h  = real(current_view%y2, c_double) - real(current_view%y1, c_double)
    min_sz = (mbr_w + mbr_h) * 0.025_c_double
    cx     = 0.5_c_double * (real(current_view%x1, c_double) + real(current_view%x2, c_double))
    cy     = 0.5_c_double * (real(current_view%y1, c_double) + real(current_view%y2, c_double))
    draw_w = max(cur_w, min_sz)
    draw_h = max(cur_h, min_sz)
    ix1 = max(real(mbr%x1, c_double), cx - 0.5_c_double * draw_w); ix2 = min(real(mbr%x2, c_double), cx + 0.5_c_double * draw_w)
    iy1 = max(real(mbr%y1, c_double), cy - 0.5_c_double * draw_h); iy2 = min(real(mbr%y2, c_double), cy + 0.5_c_double * draw_h)

    call viewer_gfx_set_color(1.0_c_float, 1.0_c_float, 0.0_c_float, 1.0_c_float)
    call viewer_gfx_draw_line_loop([ix1, iy1, ix2, iy1, ix2, iy2, ix1, iy2], 4_c_int, 1.0_c_float)
  end subroutine RenderMinimap


  !> Layer list: header with ALL / NONE buttons, then one row per layer (swatch + name).
  !> list_top is the window height of the list area (pixels from the bottom of the window).
  subroutine RenderLayerPanel(n_layers, layers, active_layer, scroll, ui_width, y0, list_h)
    integer, intent(in)          :: n_layers, active_layer, scroll
    type(DrawnLayer), intent(in) :: layers(:)
    integer(c_int), intent(in)   :: ui_width, y0, list_h
    integer :: i, row, nrows
    real :: yt, w
    character(len=40) :: hdr

    call pixel_projection(0_c_int, y0, ui_width, list_h)
    w = real(ui_width)
    call viewer_gfx_set_color(0.12_c_float, 0.12_c_float, 0.14_c_float, 1.0_c_float)
    call fill_rect(0.0, 0.0, w, real(list_h))

    ! header
    yt = real(list_h) - real(K_HEADER_H)
    call viewer_gfx_set_color(0.30_c_float, 0.30_c_float, 0.34_c_float, 1.0_c_float)
    call fill_rect(2.0, yt + 2.0, w * 0.5 - 1.0, real(list_h) - 2.0)
    call fill_rect(w * 0.5 + 1.0, yt + 2.0, w - 2.0, real(list_h) - 2.0)
    call viewer_gfx_set_color(1.0_c_float, 1.0_c_float, 1.0_c_float, 1.0_c_float)
    write(hdr, '(A,I0,A)') 'ALL (', n_layers, ')'
    call draw_text(8.0, yt + 6.0, trim(hdr))
    call draw_text(w * 0.5 + 8.0, yt + 6.0, 'NONE')

    nrows = int((list_h - K_HEADER_H) / K_ROW_H)
    do row = 1, nrows
       i = scroll + row
       if (i > n_layers) exit
       yt = real(list_h) - real(K_HEADER_H) - real(row * K_ROW_H)
       if (i == active_layer) then
          call viewer_gfx_set_color(0.22_c_float, 0.22_c_float, 0.28_c_float, 1.0_c_float)
          call fill_rect(0.0, yt, w, yt + real(K_ROW_H))
       end if
       if (layers(i)%visible) then
          call viewer_gfx_set_color(layers(i)%color(1), layers(i)%color(2), layers(i)%color(3), 1.0_c_float)
       else
          call viewer_gfx_set_color(0.25_c_float * layers(i)%color(1), 0.25_c_float * layers(i)%color(2), &
               0.25_c_float * layers(i)%color(3), 1.0_c_float)
       end if
       call fill_rect(6.0, yt + 3.0, 26.0, yt + real(K_ROW_H) - 3.0)
       if (layers(i)%visible) then
          call viewer_gfx_set_color(0.95_c_float, 0.95_c_float, 0.95_c_float, 1.0_c_float)
       else
          call viewer_gfx_set_color(0.45_c_float, 0.45_c_float, 0.45_c_float, 1.0_c_float)
       end if
       write(hdr, '(I3)') i
       call draw_text(30.0, yt + 3.0, hdr(1:3))
       call draw_text(62.0, yt + 3.0, layers(i)%label(1:min(len_trim(layers(i)%label), &
            max(1, (ui_width - 66_c_int) / FONT_W))))
    end do
    if (scroll > 0 .or. scroll + nrows < n_layers) then
       call viewer_gfx_set_color(0.6_c_float, 0.6_c_float, 0.6_c_float, 1.0_c_float)
       write(hdr, '(I0,A,I0,A,I0)') scroll + 1, '-', min(n_layers, scroll + nrows), ' of ', n_layers
       call draw_text(w - 8.0 * real(len_trim(hdr)) - 6.0, 2.0, trim(hdr))
    end if
  end subroutine RenderLayerPanel

  !> Right-side cell list / hierarchy panel.
  subroutine RenderCellPanel(x0, win_h, scroll)
    integer(c_int), intent(in) :: x0, win_h
    integer, intent(in) :: scroll
    integer :: i, row, nrows, ci
    real :: yt, w
    character(len=64) :: hdr
    character(len=320) :: line

    call pixel_projection(x0, 0_c_int, K_CELL_W, win_h)
    w = real(K_CELL_W)
    call viewer_gfx_set_color(0.10_c_float, 0.12_c_float, 0.10_c_float, 1.0_c_float)
    call fill_rect(0.0, 0.0, w, real(win_h))

    yt = real(win_h) - real(K_HEADER_H)
    call viewer_gfx_set_color(0.20_c_float, 0.32_c_float, 0.20_c_float, 1.0_c_float)
    call fill_rect(2.0, yt + 2.0, w - 2.0, real(win_h) - 2.0)
    call viewer_gfx_set_color(1.0_c_float, 1.0_c_float, 1.0_c_float, 1.0_c_float)
    write(hdr, '(A,I0,A)') 'CELLS (', n_cells_total, ')'
    call draw_text(6.0, yt + 6.0, trim(hdr))

    yt = real(win_h) - real(2*K_HEADER_H)
    call viewer_gfx_set_color(0.18_c_float, 0.18_c_float, 0.22_c_float, 1.0_c_float)
    call fill_rect(2.0, yt + 2.0, w - 2.0, real(win_h - K_HEADER_H) - 2.0)
    call viewer_gfx_set_color(0.9_c_float, 0.9_c_float, 0.7_c_float, 1.0_c_float)
    if (view_depth < 0) then
       line = 'view: cell+outlines'
    else
       write(line, '(A,I0)') 'depth: ', view_depth
    end if
    call draw_text(6.0, yt + 6.0, trim(line))

    nrows = max(1, int((win_h - 2*K_HEADER_H) / K_ROW_H))
    do row = 1, nrows
       i = scroll + row
       if (i > n_cell_disp) exit
       yt = real(win_h) - real(2*K_HEADER_H) - real(row * K_ROW_H)
       ci = cell_disp_idx(i)
       if (ci == cur_cell_idx .and. cur_cell_idx > 0) then
          call viewer_gfx_set_color(0.20_c_float, 0.35_c_float, 0.20_c_float, 1.0_c_float)
          call fill_rect(0.0, yt, w, yt + real(K_ROW_H))
       end if
       if (cell_disp_depth(i) == 0) then
          call viewer_gfx_set_color(1.0_c_float, 0.9_c_float, 0.5_c_float, 1.0_c_float)
       else
          call viewer_gfx_set_color(0.85_c_float, 0.85_c_float, 0.85_c_float, 1.0_c_float)
       end if
       line = cell_disp(i)
       call draw_text(4.0, yt + 3.0, line(1:min(len_trim(line), max(1, int(w-8.0)/FONT_W))))
    end do
  end subroutine RenderCellPanel

  !> Status bar along the bottom of the main view and the optional HUD / key-map overlays.
  subroutine RenderOverlays(n_layers, layers, ui_width, main_width, win_h, cam, mouse_world, in_view, &
                            show_hud, show_help, tree_mode)
    integer, intent(in)           :: n_layers
    type(DrawnLayer), intent(in)  :: layers(:)
    integer(c_int), intent(in)    :: ui_width, main_width, win_h
    type(CameraState), intent(in) :: cam
    type(Point2D), intent(in)     :: mouse_world
    logical, intent(in)           :: in_view, show_hud, show_help, tree_mode
    character(len=160) :: line
    real(real64) :: u, fa, fp, qa, qp, da, dp, last
    integer(int64) :: vm_kb, rss_kb, hits, misses
    integer :: i, k

    call pixel_projection(ui_width, 0_c_int, main_width, win_h)
    u = vstats%unit_per_um
    call viewer_gfx_set_color(0.0_c_float, 0.0_c_float, 0.0_c_float, 0.70_c_float)
    call fill_rect(0.0, 0.0, real(main_width), real(K_STATUS_H))
    k = int(mod(max(0_int64, vstats%frames - 1), int(K_RING, int64))) + 1
    last = vstats%frame_ms(k)
    if (in_view) then
       write(line, '(A,F12.3,A,F12.3,A,ES9.2,A,I0,A,F7.1,A,A)') 'x ', mouse_world%x / u, '  y ', &
            mouse_world%y / u, ' um | ', cam%zoom / u, ' um/px | boxes ', vstats%boxes_drawn, &
            ' | ', last, ' ms', merge(' | TREE', '       ', tree_mode)
    else
       write(line, '(A,ES9.2,A,I0,A,F7.1,A)') 'um/px ', cam%zoom / u, ' | boxes ', vstats%boxes_drawn, &
            ' | ', last, ' ms   (? keys)'
    end if
    if (associated(tiled) .and. .not. net_filter_active) then
       if (.not. tiled%geometry) line = trim(line) // ' | density'
    end if
    if (net_filter_active) line = trim(line) // ' | net-filtered'
    if (len_trim(vstats%view) > 0) line = trim(line) // ' | ' // trim(vstats%view)
    call viewer_gfx_set_color(0.9_c_float, 0.9_c_float, 0.6_c_float, 1.0_c_float)
    call draw_text(6.0, 3.0, trim(adjustl(line)))
    if (associated(placements) .and. hover > 0_int64 .and. in_view) then
       call viewer_gfx_set_color(0.0_c_float, 0.0_c_float, 0.0_c_float, 0.70_c_float)
       call fill_rect(0.0, real(K_STATUS_H), real(main_width), real(2 * K_STATUS_H))
       call viewer_gfx_set_color(0.4_c_float, 1.0_c_float, 1.0_c_float, 1.0_c_float)
       call draw_text(6.0, real(K_STATUS_H) + 3.0, trim(placement_line(hover)))
    end if
    k = err_hover
    if (k < 1 .or. .not. in_view) k = err_cur
    if (k >= 1 .and. k <= n_err .and. err_on) then
       i = merge(2, 1, associated(placements) .and. hover > 0_int64 .and. in_view)
       call viewer_gfx_set_color(0.0_c_float, 0.0_c_float, 0.0_c_float, 0.80_c_float)
       call fill_rect(0.0, real(i * K_STATUS_H), real(main_width), real((i + 1) * K_STATUS_H))
       call err_color(err_kind(k), 1.0_c_float)
       call draw_text(6.0, real(i * K_STATUS_H) + 3.0, trim(err_text(k)))
    end if

    if (is_datalake) then
       call viewer_gfx_set_color(0.0_c_float, 0.0_c_float, 0.0_c_float, 0.78_c_float)
       call fill_rect(4.0, real(win_h) - 74.0, 560.0, real(win_h) - 4.0)
       call viewer_gfx_set_color(0.30_c_float, 1.00_c_float, 0.50_c_float, 1.0_c_float)
       write(line,'(A,I0,A,A)') 'DATALAKE  DEF2OASIS schema ', dl_schema, '  design: ', trim(dl_design)
       call draw_text(10.0, real(win_h) - 20.0, trim(line))
       call viewer_gfx_set_color(0.90_c_float, 0.90_c_float, 0.90_c_float, 1.0_c_float)
       write(line,'(A,A)') 'writer: ', trim(dl_writer)
       call draw_text(10.0, real(win_h) - 36.0, trim(line))
       write(line,'(A,I0,A,I0,A,I0)') 'cells: ', n_cells_total, '  nets: ', n_nets, '  errors: ', n_err
       call draw_text(10.0, real(win_h) - 52.0, trim(line))
       write(line,'(A)') 'file props: DEF2OASIS; top-cell: DEF_*; nets: DEF_NETREC/DEF_NET  (b: browser)'
       call draw_text(10.0, real(win_h) - 68.0, trim(line))
    end if

    if (show_props) then
       block
         integer :: nc_sig, nc_clk, nc_pwr, nc_gnd, nc_spc, nc_crit, pi
         real :: py
         nc_sig=0; nc_clk=0; nc_pwr=0; nc_gnd=0; nc_spc=0; nc_crit=0
         do pi=1,n_nets
            if (iand(net_flags(pi),1) /= 0) nc_spc = nc_spc + 1
            if (iand(net_flags(pi),2) /= 0) nc_clk = nc_clk + 1
            if (iand(net_flags(pi),4) /= 0) nc_pwr = nc_pwr + 1
            if (iand(net_flags(pi),8) /= 0) nc_gnd = nc_gnd + 1
            if (iand(net_flags(pi),16) /= 0) nc_crit = nc_crit + 1
            if (net_flags(pi) == 0) nc_sig = nc_sig + 1
         end do
         call viewer_gfx_set_color(0.0_c_float, 0.0_c_float, 0.0_c_float, 0.85_c_float)
         call fill_rect(4.0, real(win_h) - 260.0, 620.0, real(win_h) - 80.0)
         call viewer_gfx_set_color(0.5_c_float, 0.9_c_float, 1.0_c_float, 1.0_c_float)
         call draw_text(10.0, real(win_h) - 96.0, 'OASIS / DATALAKE PROPERTY BROWSER (b to hide)')
         call viewer_gfx_set_color(0.9_c_float, 0.9_c_float, 0.9_c_float, 1.0_c_float)
         py = real(win_h) - 114.0
         write(line,'(A,L1)') 'is_datalake: ', is_datalake; call draw_text(10.0, py, trim(line)); py=py-16.0
         write(line,'(A,I0)') 'DEF2OASIS schema: ', dl_schema; call draw_text(10.0, py, trim(line)); py=py-16.0
         write(line,'(A,A)') 'design: ', trim(dl_design); call draw_text(10.0, py, trim(line)); py=py-16.0
         write(line,'(A,A)') 'writer: ', trim(dl_writer); call draw_text(10.0, py, trim(line)); py=py-16.0
         write(line,'(A,A)') 'root cell: ', trim(vstats%view); call draw_text(10.0, py, trim(line)); py=py-16.0
         write(line,'(A,I0)') 'cells: ', n_cells_total; call draw_text(10.0, py, trim(line)); py=py-16.0
         write(line,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0)') 'nets: ', n_nets, '  sig=', nc_sig, ' clk=', nc_clk, &
              ' pwr=', nc_pwr, ' gnd=', nc_gnd, ' spec=', nc_spc
         call draw_text(10.0, py, trim(line)); py=py-16.0
         write(line,'(A,I0)') 'critical nets: ', nc_crit
         call draw_text(10.0, py, trim(line)); py=py-16.0
         if (n_nets == 0) then
            call draw_text(10.0, py, 'net list: (none found / not a DEF2OASIS net lake)  [INFO only]'); py=py-16.0
         end if
         call draw_text(10.0, py, 'breadcrumbs: missing sidecar paths reported as INFO (not error)')
       end block
    end if

    if (show_hud) then
       call ring_stats(vstats%frame_ms, vstats%frames, fa, fp)
       call ring_stats(vstats%query_ms, vstats%frames, qa, qp)
       call ring_stats(vstats%draw_ms,  vstats%frames, da, dp)
       hits = 0; misses = 0
       do i = 1, n_layers
          hits = hits + layers(i)%chunk_cache%hits
          misses = misses + layers(i)%chunk_cache%misses
       end do
       if (associated(tiled)) then
          hits = hits + tiled%hits; misses = misses + tiled%misses
       end if
       call ReadProcessMemoryUsage(vm_kb, rss_kb)
       call viewer_gfx_set_color(0.0_c_float, 0.0_c_float, 0.0_c_float, 0.70_c_float)
       call fill_rect(real(main_width) - 330.0, real(win_h) - 156.0, real(main_width) - 4.0, real(win_h) - 4.0)
       call viewer_gfx_set_color(0.6_c_float, 1.0_c_float, 0.6_c_float, 1.0_c_float)
       write(line, '(A,F6.1,A,F7.2,A,F7.2)') 'fps', 1000.0_real64 / max(0.01_real64, fa), &
            '  load s', vstats%load_s, '  1st s', vstats%first_frame_s
       call draw_text(real(main_width) - 324.0, real(win_h) - 20.0, trim(line))
       write(line, '(A,3F8.1)') 'frame ms l/a/95', last, fa, fp
       call draw_text(real(main_width) - 324.0, real(win_h) - 36.0, trim(line))
       write(line, '(A,3F8.1)') 'query ms l/a/95', vstats%query_ms(k), qa, qp
       call draw_text(real(main_width) - 324.0, real(win_h) - 52.0, trim(line))
       write(line, '(A,3F8.1)') 'draw  ms l/a/95', vstats%draw_ms(k), da, dp
       call draw_text(real(main_width) - 324.0, real(win_h) - 68.0, trim(line))
       write(line, '(A,I0)') 'boxes drawn ', vstats%boxes_drawn
       call draw_text(real(main_width) - 324.0, real(win_h) - 84.0, trim(line))
       write(line, '(A,I0,A,I0)') 'cache hit ', hits, ' miss ', misses
       call draw_text(real(main_width) - 324.0, real(win_h) - 100.0, trim(line))
       write(line, '(A,F9.1,A,F8.1,A)') 'RSS ', real(rss_kb, real64) / 1024.0_real64, ' MB  index ', &
            vstats%index_mb, ' MB'
       call draw_text(real(main_width) - 324.0, real(win_h) - 116.0, trim(line))
       write(line, '(A,I0)') 'frames ', vstats%frames
       call draw_text(real(main_width) - 324.0, real(win_h) - 132.0, trim(line))
       if (associated(tiled)) then
          if (tiled%geometry) then
             write(line, '(A,I0,A,F7.1,A,F7.0,A)') 'tiles ', tiled%n_tiles, '  decode ', tiled%decode_ms, &
                  ' ms  ', real(tiled%bytes, real64) / 1048576.0_real64, ' MB'
          else
             write(line, '(A,I0,A,ES9.2)') 'density level ', tiled%level, '  in view ', real(tiled%estimate, real64)
          end if
          call draw_text(real(main_width) - 324.0, real(win_h) - 148.0, trim(line))
       end if
    end if

    if (show_help) then
       call viewer_gfx_set_color(0.0_c_float, 0.0_c_float, 0.05_c_float, 0.85_c_float)
       call fill_rect(20.0, real(win_h) - 30.0 - real(K_NHELP * 15), 680.0, real(win_h) - 20.0)
       call viewer_gfx_set_color(1.0_c_float, 1.0_c_float, 1.0_c_float, 1.0_c_float)
       do i = 1, K_NHELP
          call draw_text(28.0, real(win_h) - 22.0 - real(i * 15), trim(HELP_LINES(i)))
       end do
    end if
  end subroutine RenderOverlays

  !> Perceptually uniform Inferno-inspired dose colormap for t in [0, 1].
  pure subroutine inferno_rgb(t_in, rgb)
    real(c_float), intent(in)  :: t_in
    real(c_float), intent(out) :: rgb(3)
    real(c_float), parameter :: lut(3, 6) = reshape([ &
         0.10_c_float, 0.05_c_float, 0.25_c_float, &
         0.38_c_float, 0.08_c_float, 0.48_c_float, &
         0.72_c_float, 0.19_c_float, 0.36_c_float, &
         0.93_c_float, 0.42_c_float, 0.16_c_float, &
         0.98_c_float, 0.72_c_float, 0.15_c_float, &
         0.99_c_float, 0.98_c_float, 0.65_c_float], [3, 6])
    real(c_float) :: t, u
    integer :: k
    t = max(0.0_c_float, min(1.0_c_float, t_in))
    u = t * 5.0_c_float
    k = min(5, max(1, int(u) + 1))
    u = u - real(k - 1, c_float)
    rgb = (1.0_c_float - u) * lut(:, k) + u * lut(:, k + 1)
  end subroutine inferno_rgb

  !> Parse L<layer>_D<dtype> layer names inside DrawUsingOpenGL for dose-map detection.
  logical function parse_ld_name(nm, l, d)
    character(len=*), intent(in) :: nm
    integer, intent(out) :: l, d
    integer :: p, ios
    character(len=64) :: t
    parse_ld_name = .false.; l = -1; d = -1
    t = adjustl(nm)
    if (t(1:1) == 'L') then
       p = index(t, '_D')
       if (p <= 2) return
       read(t(2:p-1), *, iostat=ios) l; if (ios /= 0) return
       read(t(p+2:), *, iostat=ios) d; if (ios /= 0) return
       parse_ld_name = (l >= 0 .and. d >= 0)
    end if
  end function parse_ld_name

  !> Draw eBeam multibeam frame boundaries (MAGVIEWER_FRAME_UM) across the visible layout.
  subroutine RenderFrameGrid(cam)
    type(CameraState), intent(in) :: cam
    real(c_double) :: step, x0, x1, y0, y1, xv, yv
    integer(int64) :: ix0, ix1, iy0, iy1, nx, ny, k
    real(c_double), allocatable :: segs(:)
    integer :: nseg
    if (.not. show_frame_grid .or. frame_grid_um <= 0.0_c_double) return
    step = frame_grid_um * max(1.0_c_double, vstats%unit_per_um)
    if (step / max(1.0e-9_c_double, cam%zoom) < 4.0_c_double) return
    x0 = max(cam%left, merge(chip_box(1), cam%left, have_chip_box))
    x1 = min(cam%right, merge(chip_box(3), cam%right, have_chip_box))
    y0 = max(cam%bottom, merge(chip_box(2), cam%bottom, have_chip_box))
    y1 = min(cam%top, merge(chip_box(4), cam%top, have_chip_box))
    if (x1 <= x0 .or. y1 <= y0) return
    ix0 = ceiling(x0 / step, int64); ix1 = floor(x1 / step, int64)
    iy0 = ceiling(y0 / step, int64); iy1 = floor(y1 / step, int64)
    nx = max(0_int64, ix1 - ix0 + 1_int64)
    ny = max(0_int64, iy1 - iy0 + 1_int64)
    if (nx + ny <= 0_int64 .or. nx + ny > 2048_int64) return
    allocate(segs(4 * int(nx + ny)))
    nseg = 0
    do k = ix0, ix1
       xv = real(k, c_double) * step
       nseg = nseg + 1
       segs(4*nseg-3:4*nseg) = [xv, y0, xv, y1]
    end do
    do k = iy0, iy1
       yv = real(k, c_double) * step
       nseg = nseg + 1
       segs(4*nseg-3:4*nseg) = [x0, yv, x1, yv]
    end do
    call viewer_gfx_set_color(0.35_c_float, 0.85_c_float, 1.00_c_float, 0.35_c_float)
    call viewer_gfx_draw_segments(segs, int(nseg, c_int))
  end subroutine RenderFrameGrid

  !> Visible-box count of the last query (quads in the vertex buffers).
  integer(int64) function drawn_boxes(n_layers, layers)
    integer, intent(in) :: n_layers
    type(DrawnLayer), intent(in) :: layers(:)
    integer :: i
    drawn_boxes = 0
    do i = 1, n_layers
       if (layers(i)%visible) drawn_boxes = drawn_boxes + int(layers(i)%vbo_count, int64)
    end do
  end function drawn_boxes

  subroutine set_all(layers, n, v)
    type(DrawnLayer), intent(inout) :: layers(:)
    integer, intent(in) :: n
    logical, intent(in) :: v
    integer :: i
    do i = 1, n
       layers(i)%visible = v
    end do
  end subroutine set_all

  subroutine toggle_or_solo(layers, n, idx, solo)
    type(DrawnLayer), intent(inout) :: layers(:)
    integer, intent(in) :: n, idx
    logical, intent(in) :: solo
    integer :: i
    if (idx < 1 .or. idx > n) return
    if (solo) then
       do i = 1, n
          layers(i)%visible = (i == idx)
       end do
    else
       layers(idx)%visible = .not. layers(idx)%visible
    end if
  end subroutine toggle_or_solo

  logical function env_set(name, val)
    character(len=*), intent(in) :: name
    character(len=*), intent(out) :: val
    integer :: l, st
    val = ''
    call get_environment_variable(name, val, l, st)
    env_set = (st == 0 .and. l > 0)
  end function env_set

  subroutine SimpleWindow(n_layers, layers, win_x_in, win_y_in)
    integer, intent(in)             :: n_layers
    type(DrawnLayer), intent(inout) :: layers(:)
    real, intent(in)                :: win_x_in, win_y_in

    type(Box)         :: mbr, current_view
    type(c_ptr)       :: window
    type(CameraState) :: cam
    type(Point2D)     :: mouse_screen, mouse_world, msv

    integer :: ierr, idx, active_layer, target_depth, scroll, nrows_vis, bench_step, bench_n, li, cell_scroll, j
    integer(c_int) :: live_win_x, live_win_y, prev_win_x, prev_win_y
    integer(c_int) :: ui_width, main_width, list_h, side, etype, code, mods, action, cell_w_eff
    integer(c_int) :: win_w0, win_h0
    real(c_double) :: mbr_span, max_zoom, ex, ey
    real(real64)   :: tf0, tq0, tq, td0, td
    logical :: tree_mode, dirty, should_quit, any_input, outlines, show_hud, show_help, in_view
    logical :: bench, bench_redraw, shot_pending, shift
    character(len=512) :: shot_path, envv, keys_script
    logical :: keys_pending
    character(len=24)  :: bench_kind
    integer(K_COORDINATE_KIND) :: min_span
    integer(c_int) :: ui_on, cmd_id, cmd_kind, cmd_ns
    real(c_double) :: cmd_a(4)
    character(len=1024) :: cmd_s
    character(len=320)  :: cmd_out, hover_txt

    if (n_layers <= 0) then
       write(*,'(A)') 'INFO: MAGVIEWER has 0 layers to display.'
       return
    end if

    ui_width     = K_UI_WIDTH
    active_layer = 1
    target_depth = 2
    tree_mode    = .false.
    outlines     = .true.
    show_hud     = .false.
    show_help    = .false.
    scroll       = 0
    cell_scroll  = 0
    prev_win_x   = -1_c_int
    prev_win_y   = -1_c_int
    win_w0 = int(win_x_in, c_int); win_h0 = int(win_y_in, c_int)
    if (env_set('MAGVIEWER_SIZE', envv)) then
       idx = index(envv, 'x')
       if (idx > 1) then
          read(envv(1:idx-1), *, iostat=ierr) win_w0
          read(envv(idx+1:), *, iostat=ierr) win_h0
       end if
    end if
    bench = env_set('MAGVIEWER_BENCH', envv)
    if (bench) bench = (envv(1:1) /= '0')
    bench_redraw = bench .and. envv(1:6) == 'redraw'   ! fixed view, 20 redraws (GPU draw cost alone)
    shot_pending = env_set('MAGVIEWER_SCREENSHOT', shot_path)
    if (env_set('MAGVIEWER_HUD', envv)) show_hud = (envv(1:1) /= '0')
    keys_pending = env_set('MAGVIEWER_KEYS', keys_script)
    if (env_set('MAGVIEWER_HELP', envv)) show_help = (envv(1:1) /= '0')
    if (env_set('MAGVIEWER_FRAME_UM', envv)) then
       read(envv, *, iostat=ierr) frame_grid_um
       if (ierr == 0 .and. frame_grid_um > 0.0_c_double) show_frame_grid = .true.
    end if
    bench_step = 0
    bench_n = merge(20, 57, bench_redraw)

    ! Global MBR from the compressed index roots
    call reset_to_infinity(mbr)
    if (associated(tiled)) mbr = tiled%mbr()
    do idx = 1, n_layers
       if (associated(layers(idx)%index)) then
          if (.not. layers(idx)%index%is_empty()) mbr = mbr + layers(idx)%index%layer_mbr
       end if
    end do
    if (.not. is_valid(mbr) .and. ps_overlay_loaded()) then
       block
         real(real64) :: px1, py1, px2, py2, pad
         call ps_overlay_bbox(px1, py1, px2, py2)
         pad = max(0.0_real64, ps_overlay_offset_distance()) + &
               0.05_real64 * max(px2 - px1, py2 - py1, 1.0_real64)
         mbr%x1 = int(floor(px1 - pad), K_COORDINATE_KIND)
         mbr%y1 = int(floor(py1 - pad), K_COORDINATE_KIND)
         mbr%x2 = int(ceiling(px2 + pad), K_COORDINATE_KIND)
         mbr%y2 = int(ceiling(py2 + pad), K_COORDINATE_KIND)
       end block
    end if
    if (.not. is_valid(mbr)) then
       mbr%x1 = 0; mbr%y1 = 0; mbr%x2 = 1000; mbr%y2 = 1000
    else
       chip_box = real([mbr%x1, mbr%y1, mbr%x2, mbr%y2], c_double)
       have_chip_box = .true.
       mbr_span = max(real(mbr%x2 - mbr%x1, c_double), real(mbr%y2 - mbr%y1, c_double)) * 0.02_c_double
       call box_grow(mbr, int(max(1.0_c_double, mbr_span), kind=K_COORDINATE_KIND), &
            int(max(1.0_c_double, mbr_span), kind=K_COORDINATE_KIND))
    end if

    ! Palette (golden-angle hues, or Inferno ramp for eBeam dose-class layers L/D0..Dk)
    block
      integer :: lnum, dnum, dom_layer, dom_count, dmin, dmax, l_arr(n_layers), d_arr(n_layers)
      logical :: has_ld(n_layers), force_dose
      dom_layer = -1; dom_count = 0; dmin = huge(1); dmax = -1
      force_dose = env_set('MAGVIEWER_DOSE_CMAP', envv) .and. envv(1:1) /= '0'
      do idx = 1, n_layers
         has_ld(idx) = parse_ld_name(layers(idx)%name, l_arr(idx), d_arr(idx))
      end do
      ! Find most frequent layer number across datatypes (eBeam dose maps: >=16 datatypes on one layer)
      do idx = 1, n_layers
         if (.not. has_ld(idx)) cycle
         lnum = l_arr(idx)
         j = count(has_ld .and. l_arr == lnum)
         if (j > dom_count) then
            dom_count = j; dom_layer = lnum
         end if
      end do
      if (dom_count >= 16 .or. (force_dose .and. dom_count >= 2)) then
         do idx = 1, n_layers
            if (has_ld(idx) .and. l_arr(idx) == dom_layer) then
               dmin = min(dmin, d_arr(idx)); dmax = max(dmax, d_arr(idx))
            end if
         end do
         write(*,'(A,I0,A,I0,A,I0,A,I0,A)') 'INFO: MAGVIEWER dose colormap (Inferno) on layer ', &
              dom_layer, ' (', dom_count, ' dose classes, D', dmin, '..D', dmax, ')'
      else
         dom_layer = -1
      end if
      do idx = 1, n_layers
         if (dom_layer >= 0 .and. has_ld(idx) .and. l_arr(idx) == dom_layer) then
            call inferno_rgb(real(d_arr(idx) - dmin, c_float) / real(max(1, dmax - dmin), c_float), layers(idx)%color)
         else if (layers(idx)%is_overlay) then
            layers(idx)%color(1) = 0.65_c_float + 0.35_c_float * sin(real(idx, c_float) * 2.39996_c_float + 0.90_c_float)
            layers(idx)%color(2) = 0.65_c_float + 0.35_c_float * sin(real(idx, c_float) * 2.39996_c_float + 2.99_c_float)
            layers(idx)%color(3) = 0.65_c_float + 0.35_c_float * sin(real(idx, c_float) * 2.39996_c_float + 5.08_c_float)
            layers(idx)%alpha    = 0.65_c_float
         else
            layers(idx)%color(1) = 0.55_c_float + 0.45_c_float * sin(real(idx, c_float) * 2.39996_c_float)
            layers(idx)%color(2) = 0.55_c_float + 0.45_c_float * sin(real(idx, c_float) * 2.39996_c_float + 2.09_c_float)
            layers(idx)%color(3) = 0.55_c_float + 0.45_c_float * sin(real(idx, c_float) * 2.39996_c_float + 4.18_c_float)
         end if
         if (layers(idx)%outline_only) layers(idx)%color = [0.80_c_float, 0.80_c_float, 0.80_c_float]
         layers(idx)%cache_valid = .false.
         call layers(idx)%chunk_cache%init(K_CSI_DEFAULT_CACHE)
      end do
    end block

    if (.not. c_associated(g_window)) then
       call viewer_glfw_errors()
       if (glfwInit() == 0_c_int) error stop 'Error whilst initialising GLFW (is DISPLAY set?)'
       g_window = viewer_create_window(win_w0, win_h0, 'MAGVIEWER - ' // trim(vstats%file) // c_null_char)
       if (.not. c_associated(g_window)) then
          call glfwTerminate()
          error stop 'Error whilst creating GLFW window'
       end if
       call viewer_input_install(g_window)
       call viewer_text_set_font(FONT_BITS)
       if (bench) call viewer_swap_interval(0_c_int)
       call viewer_gfx_init()
       ui_on = viewer_ui_init(g_window)
    end if
    window = g_window
    call PublishLayoutInfo(n_layers, layers, mbr)
    if (nets_loaded) call PublishNets()

    cell_w_eff = merge(K_CELL_W, 0_c_int, have_cell_list)
    cam%win_w = max(1.0_c_double, real(win_w0 - ui_width - cell_w_eff, c_double))
    cam%win_h = max(1.0_c_double, real(win_h0, c_double))
    call cam%fit_to_mbr(mbr)
    if (env_set('MAGVIEWER_VIEW', envv)) then        ! start view x1,y1,x2,y2 in um
       block
         real(c_double) :: v(4)
         type(Box) :: vb
         read(envv, *, iostat=ierr) v
         if (ierr == 0) then
            v = v * vstats%unit_per_um
            vb = Box(int(v(1), K_COORDINATE_KIND), int(v(2), K_COORDINATE_KIND), &
                     int(v(3), K_COORDINATE_KIND), int(v(4), K_COORDINATE_KIND))
            call cam%fit_to_mbr(vb)
         end if
       end block
    end if
    dirty = .true.
    write(*,'(A)') 'INFO: MAGVIEWER window open; press ? in the window for the key map.'

    do while (glfwWindowShouldClose(window) == 0_c_int)
       tf0 = wall_seconds()
       call viewer_canvas_size(window, live_win_x, live_win_y)   ! window minus menu and prompt bars
       cell_w_eff  = merge(K_CELL_W, 0_c_int, have_cell_list)
       main_width  = max(1_c_int, live_win_x - ui_width - cell_w_eff)
       side        = max(1_c_int, min(ui_width, live_win_y / 3_c_int))
       list_h      = max(K_HEADER_H + K_ROW_H, live_win_y - side)
       nrows_vis   = int((list_h - K_HEADER_H) / K_ROW_H)
       any_input   = .false.
       should_quit = .false.

       if (live_win_x /= prev_win_x .or. live_win_y /= prev_win_y) then
          cam%win_w  = real(main_width, c_double)
          cam%win_h  = real(max(1_c_int, live_win_y), c_double)
          prev_win_x = live_win_x
          prev_win_y = live_win_y
          dirty      = .true.
       end if

       call viewer_cursor_pos(window, mouse_screen%x, mouse_screen%y)
       in_view = mouse_screen%x >= real(ui_width, c_double) .and. mouse_screen%x < real(ui_width + main_width, c_double) &
                 .and. mouse_screen%y >= 0.0_c_double .and. mouse_screen%y < real(live_win_y, c_double)
       msv%x = mouse_screen%x - real(ui_width, c_double)
       msv%y = mouse_screen%y

       ! --- held keys: continuous pan / zoom (not while typing in the prompt bar) ---
       if (viewer_ui_kbd_captured() == 0) then
          if (glfwGetKey(window, GLFW_KEY_DOWN)  == GLFW_PRESS) then
             cam%pan_y = cam%pan_y + 5.0_c_double * cam%zoom; dirty = .true.; any_input = .true.
          end if
          if (glfwGetKey(window, GLFW_KEY_UP)    == GLFW_PRESS) then
             cam%pan_y = cam%pan_y - 5.0_c_double * cam%zoom; dirty = .true.; any_input = .true.
          end if
          if (glfwGetKey(window, GLFW_KEY_RIGHT) == GLFW_PRESS) then
             cam%pan_x = cam%pan_x - 5.0_c_double * cam%zoom; dirty = .true.; any_input = .true.
          end if
          if (glfwGetKey(window, GLFW_KEY_LEFT)  == GLFW_PRESS) then
             cam%pan_x = cam%pan_x + 5.0_c_double * cam%zoom; dirty = .true.; any_input = .true.
          end if
          if (glfwGetKey(window, GLFW_KEY_MINUS) == GLFW_PRESS .or. &
              glfwGetKey(window, GLFW_KEY_X)     == GLFW_PRESS) then
             cam%zoom = cam%zoom * 1.02_c_double; dirty = .true.; any_input = .true.
          end if
          if (glfwGetKey(window, GLFW_KEY_Z)     == GLFW_PRESS .or. &
              glfwGetKey(window, GLFW_KEY_EQUAL) == GLFW_PRESS) then
             cam%zoom = max(1.0e-4_c_double, cam%zoom / 1.02_c_double); dirty = .true.; any_input = .true.
          end if
       end if

       ! --- scripted key presses (MAGVIEWER_KEYS) after the first frame, for tests ---
       if (keys_pending .and. vstats%frames >= 1) then
          ierr = viewer_input_script(keys_script, int(len_trim(keys_script), c_int))
          keys_pending = .false.
       end if

       ! --- discrete events from the C queue ---
       do while (viewer_input_next(etype, code, mods, action, ex, ey) /= 0)
          shift = iand(mods, GLFW_MOD_SHIFT) /= 0
          select case (etype)
          case (1)                                   ! key press / repeat
             if (action /= 1 .and. .not. (code == GLFW_KEY_PAGE_UP .or. code == GLFW_KEY_PAGE_DOWN)) cycle
             select case (code)
             case (GLFW_KEY_ESCAPE, GLFW_KEY_Q)
                should_quit = .true.
             case (GLFW_KEY_F)
                call cam%fit_to_mbr(mbr); dirty = .true.
             case (GLFW_KEY_A)
                if (iand(mods, GLFW_MOD_CONTROL) /= 0) then
                   call cam%fit_to_mbr(mbr)
                else
                   call set_all(layers, n_layers, .true.)
                end if
                dirty = .true.
             case (GLFW_KEY_R)
                tree_mode = .not. tree_mode; dirty = .true.
                write(*,'(A,L1)') 'MAGVIEWER: tree_mode = ', tree_mode
             case (GLFW_KEY_S)
                target_depth = max(0, target_depth - 1); dirty = .true.
                write(*,'(A,I0)') 'MAGVIEWER: target_depth = ', target_depth
             case (GLFW_KEY_T)
                target_depth = target_depth + 1; dirty = .true.
                write(*,'(A,I0)') 'MAGVIEWER: target_depth = ', target_depth
             case (GLFW_KEY_O)
                outlines = .not. outlines
             case (GLFW_KEY_G)
                show_hud = .not. show_hud
             case (GLFW_KEY_H)
                show_help = .not. show_help
             case (GLFW_KEY_C)
                ps_on = .not. ps_on
                if (.not. ps_overlay_loaded()) write(*,'(A)') 'MAGVIEWER: no curves (--ps FILE.ps)'
             case (GLFW_KEY_V)
                ps_offset_on = .not. ps_offset_on
                if (ps_offset_on .and. ps_overlay_ntraps() <= 0_int64) call PsOffsetStep(1)
             case (GLFW_KEY_LEFT_BRACKET)
                call PsOffsetStep(-1)
             case (GLFW_KEY_RIGHT_BRACKET)
                call PsOffsetStep(1)
             case (GLFW_KEY_E)
                err_on = .not. err_on
                if (n_err == 0) write(*,'(A)') 'MAGVIEWER: no error markers (--errors FILE.oas)'
             case (GLFW_KEY_N)
                idx = NextError(merge(-1, 1, shift))
                if (idx > 0) then
                   err_cur = idx; err_on = .true.
                   call GoToError(idx); dirty = .true.
                else
                   write(*,'(A)') 'MAGVIEWER: no error markers (--errors FILE.oas)'
                end if
             case (GLFW_KEY_I)
                if (associated(placements) .and. hover > 0_int64) then
                   write(*,'(A,A)') 'MAGVIEWER: ', trim(placement_line(hover))
                else
                   write(*,'(A)') 'MAGVIEWER: no placement under the cursor'
                end if
             case (GLFW_KEY_P)
                call PrintPerfReport(n_layers, layers)
             case (GLFW_KEY_PAGE_UP)
                scroll = max(0, scroll - max(1, nrows_vis - 1))
             case (GLFW_KEY_PAGE_DOWN)
                scroll = max(0, min(n_layers - nrows_vis, scroll + max(1, nrows_vis - 1)))
             case (GLFW_KEY_0:GLFW_KEY_9)
                if (iand(mods, GLFW_MOD_CONTROL) /= 0 .and. have_cell_list) then
                   view_depth = code - GLFW_KEY_0
                   reload_req = .true.; should_quit = .true.
                   write(*,'(A,I0)') 'MAGVIEWER: hierarchy depth = ', view_depth
                else
                   idx = code - GLFW_KEY_0
                   if (idx == 0) idx = 10
                   call toggle_or_solo(layers, n_layers, idx, shift)
                   active_layer = idx; dirty = .true.
                end if
             case (GLFW_KEY_COMMA)  ! '<'
                if (shift .and. have_cell_list) then
                   if (view_depth < 0) view_depth = 1
                   view_depth = max(0, view_depth - 1)
                   reload_req = .true.; should_quit = .true.
                   write(*,'(A,I0)') 'MAGVIEWER: hierarchy depth = ', view_depth
                end if
             case (GLFW_KEY_PERIOD) ! '>'
                if (shift .and. have_cell_list) then
                   if (view_depth < 0) then
                      view_depth = 0
                   else
                      view_depth = view_depth + 1
                   end if
                   reload_req = .true.; should_quit = .true.
                   write(*,'(A,I0)') 'MAGVIEWER: hierarchy depth = ', view_depth
                end if
             end select
          case (2)                                   ! character
             if (code == iachar('?')) then
                call PrintKeyMap()
             else if (code == iachar('b') .or. code == iachar('B')) then
                show_props = .not. show_props
             else if (code == iachar('/')) then
                if (in_view) then
                   call cam%screen_to_world(msv, mouse_world)
                   write(*,'(A,F14.4,A,F14.4,A,F16.1,A,F16.1,A)') 'MAGVIEWER: cursor x ', &
                        mouse_world%x / vstats%unit_per_um, ' um  y ', mouse_world%y / vstats%unit_per_um, &
                        ' um  (', mouse_world%x, ', ', mouse_world%y, ' dbu)'
                end if
             end if
          case (3)                                   ! scroll wheel
             if (ex >= real(ui_width, c_double) .and. ex < real(ui_width + main_width, c_double)) then
                call cam%zoom_about(merge(0.8_c_double, 1.25_c_double, code > 0), &
                     ex - real(ui_width, c_double), ey)
                dirty = .true.; any_input = .true.
             else if (ex >= real(ui_width + main_width, c_double) .and. have_cell_list) then
                cell_scroll = max(0, min(max(0, n_cell_disp - 5), cell_scroll - 3 * code))
             else
                scroll = max(0, min(max(0, n_layers - nrows_vis), scroll - 3 * code))
             end if
          case (4)                                   ! mouse button
             if (code == GLFW_MOUSE_BUTTON_LEFT .and. action == 1 .and. ex < real(ui_width, c_double) &
                 .and. ey < real(list_h, c_double)) then
                if (ey < real(K_HEADER_H, c_double)) then
                   call set_all(layers, n_layers, ex < 0.5_c_double * real(ui_width, c_double))
                else
                   idx = scroll + int((ey - real(K_HEADER_H, c_double)) / real(K_ROW_H, c_double)) + 1
                   call toggle_or_solo(layers, n_layers, idx, shift)
                   if (idx <= n_layers) active_layer = idx
                end if
                dirty = .true.
             else if (code == GLFW_MOUSE_BUTTON_LEFT .and. action == 1 .and. have_cell_list &
                      .and. ex >= real(ui_width + main_width, c_double)) then
                idx = cell_scroll + int((ey - real(2*K_HEADER_H, c_double)) / real(K_ROW_H, c_double)) + 1
                if (ey >= real(2*K_HEADER_H, c_double) .and. idx >= 1 .and. idx <= n_cell_disp) then
                   j = cell_disp_idx(idx)
                   if (j >= 1 .and. j <= n_cells_total) then
                      cur_cell = trim(cell_list(j))
                      cur_cell_idx = j
                      view_depth = -1
                      reload_req = .true.; should_quit = .true.
                      write(*,'(A,A)') 'MAGVIEWER: root cell -> ', trim(cur_cell)
                   end if
                end if
             end if
          end select
       end do

       ! --- commands from the menus, the language model and MCP clients (viewer_ui.cpp) ---
       do
          cmd_id = viewer_ui_next_command(cmd_kind, cmd_a, cmd_s, int(len(cmd_s), c_int), cmd_ns)
          if (cmd_id == 0_c_int) exit
          cmd_out = 'ok'
          select case (int(cmd_kind))
          case (20)  ! net purpose filter (canvas + list): a1=index (0 signal,1 clock,2 power,3 ground,4 special,5 critical-only), a2=on/off
             select case (nint(cmd_a(1)))
             case (0)
                nets_show_signal = cmd_a(2) > 0.5_c_double
                if (nets_show_signal) then
                   cmd_out = 'signal nets shown'
                else
                   cmd_out = 'signal nets hidden'
                end if
             case (1); nets_show_clock = cmd_a(2) > 0.5_c_double
             case (2); nets_show_power = cmd_a(2) > 0.5_c_double
             case (3); nets_show_ground = cmd_a(2) > 0.5_c_double
             case (4); nets_show_special = cmd_a(2) > 0.5_c_double
             case (5); nets_show_critical_only = cmd_a(2) > 0.5_c_double
             end select
             net_hl_dirty = .true.
             call PublishNets()
          case (23)  ! select/isolate net category on visible layers: a1=category (1 clock,2 power,3 ground,4 special,5 critical,98 clear sel,99 reset all), a2=1/0, a3=1 solo
             li = nint(cmd_a(1))
             if (li == 99) then
                net_sel = .false.
                nets_show_signal = .true.; nets_show_clock = .true.; nets_show_power = .true.
                nets_show_ground = .true.; nets_show_special = .true.; nets_show_critical_only = .false.
                cmd_out = 'showing all nets'
             else if (li == 98) then
                net_sel = .false.
                cmd_out = 'cleared net selection'
             else
                block
                  logical :: turn_on, solo_cat
                  integer :: nchanged
                  turn_on  = cmd_a(2) > 0.5_c_double
                  solo_cat = cmd_a(3) > 0.5_c_double
                  if (solo_cat) net_sel = .false.
                  nchanged = 0
                  do j = 1, n_nets
                     select case (li)
                     case (1)
                        if (iand(net_flags(j), 2) /= 0) then; net_sel(j) = turn_on; nchanged = nchanged + 1; end if
                     case (2)
                        if (iand(net_flags(j), 4) /= 0) then; net_sel(j) = turn_on; nchanged = nchanged + 1; end if
                     case (3)
                        if (iand(net_flags(j), 8) /= 0) then; net_sel(j) = turn_on; nchanged = nchanged + 1; end if
                     case (4)
                        if (iand(net_flags(j), 1) /= 0 .and. iand(net_flags(j), 14) == 0) then
                           net_sel(j) = turn_on; nchanged = nchanged + 1
                        end if
                     case (5)
                        if (iand(net_flags(j), 16) /= 0) then; net_sel(j) = turn_on; nchanged = nchanged + 1; end if
                     end select
                  end do
                  if (turn_on) then
                     write(cmd_out, '(A,I0,A)') 'selected ', nchanged, ' net(s) on visible layer(s)'
                  else
                     write(cmd_out, '(A,I0,A)') 'unselected ', nchanged, ' net(s)'
                  end if
                end block
             end if
             net_hl_dirty = .true.
             call PublishNets()
          case (21)  ! net select: a1=index(0-based), a2=select
             li = nint(cmd_a(1)) + 1
             if (li >= 1 .and. li <= n_nets) then
                net_sel(li) = cmd_a(2) > 0.5_c_double
                net_cur = li
                net_hl_dirty = .true.
                block
                  character(len=256) :: nnm, nus
                  nnm = cptr_to_fstr(oas_nets_name_c(int(li - 1, c_int32_t)))
                  nus = cptr_to_fstr(oas_nets_use_c(int(li - 1, c_int32_t)))
                  if (iand(net_flags(li),16) /= 0) then
                     write(cmd_out,'(A,A,A,A,A)') 'net ', trim(nnm), ' use=', trim(nus), ' [CRITICAL]'
                  else
                     write(cmd_out,'(A,A,A,A)') 'net ', trim(nnm), ' use=', trim(nus)
                  end if
                end block
                call PublishNets()
             else
                cmd_out = 'error: no such net'
             end if
          case (22)  ! run STA: a1=1 means path in cmd_s, else use MAGVIEWER_STA_CMD
             if (n_nets <= 0) then
                cmd_out = 'error: no nets loaded (open a DEF2OASIS data-lake .oas)'
             else
                block
                   integer(c_int32_t) :: nc2
                   character(kind=c_char, len=512) :: eb2
                   character(len=1024) :: scmd
                   integer :: ln2
                   if (nint(cmd_a(1)) == 1 .and. cmd_ns > 0) then
                      nc2 = oas_nets_mark_critical_file(trim(cmd_s(1:cmd_ns)) // c_null_char)
                   else
                      call get_environment_variable('MAGVIEWER_STA_CMD', scmd, length=ln2)
                      if (ln2 <= 0) then
                         cmd_out = 'error: set MAGVIEWER_STA_CMD (command; %s = OASIS path) or pass a critical-nets file'
                         call viewer_ui_command_done(cmd_id, trim(cmd_out), int(len_trim(cmd_out), c_int))
                         cycle
                      end if
                      nc2 = oas_nets_mark_critical_cmd(trim(scmd)//c_null_char, trim(net_file)//c_null_char)
                   end if
                   if (nc2 < 0) then
                      ln2 = int(oas_nets_error(eb2, int(len(eb2), c_int32_t)))
                      cmd_out = 'error: STA mark failed: ' // eb2(1:max(0,min(ln2,len(eb2))))
                   else
                      block
                         integer(c_int32_t) :: ii
                         do ii = 0_c_int32_t, int(n_nets-1, c_int32_t)
                            net_flags(ii+1) = int(oas_nets_flags(ii))
                         end do
                      end block
                      write(cmd_out,'(A,I0,A)') 'marked ', nc2, ' critical nets'
                      net_hl_dirty = .true.
                      call PublishNets()
                   end if
                end block
             end if
          case (1)                                       ! set view x1 y1 x2 y2
             block
               real(c_double) :: u
               type(Box) :: vb
               u = vstats%unit_per_um
               vb = Box(clamp_coord(min(cmd_a(1), cmd_a(3)) * u), clamp_coord(min(cmd_a(2), cmd_a(4)) * u), &
                        clamp_coord(max(cmd_a(1), cmd_a(3)) * u), clamp_coord(max(cmd_a(2), cmd_a(4)) * u))
               call cam%fit_to_mbr(vb); dirty = .true.
             end block
          case (2)                                       ! fit
             call cam%fit_to_mbr(mbr); dirty = .true.
          case (3)                                       ! zoom by factor (> 1: in) about the centre
             if (cmd_a(1) > 0.0_c_double) then
                call cam%zoom_about(1.0_c_double / cmd_a(1), 0.5_c_double * cam%win_w, 0.5_c_double * cam%win_h)
                dirty = .true.
             else
                cmd_out = 'error: factor must be > 0'
             end if
          case (4)                                       ! centre at x y
             cam%pan_x = cmd_a(1) * vstats%unit_per_um - 0.5_c_double * cam%win_w
             cam%pan_y = cmd_a(2) * vstats%unit_per_um - 0.5_c_double * cam%win_h
             call cam%update_bounds(); dirty = .true.
          case (5)                                       ! layer a1 visible a2
             li = nint(cmd_a(1))
             if (li >= 1 .and. li <= n_layers) then
                if (cmd_a(2) > 0.5_c_double) then
                   layers(li)%visible = .true.
                else
                   layers(li)%visible = .false.
                end if
                dirty = .true.
             else
                cmd_out = 'error: no such layer'
             end if
          case (6)                                       ! all layers on / off
             if (cmd_a(1) > 0.5_c_double) then
                call set_all(layers, n_layers, .true.)
             else
                call set_all(layers, n_layers, .false.)
             end if
             dirty = .true.
          case (7)                                       ! solo
             li = nint(cmd_a(1))
             if (li >= 1 .and. li <= n_layers) then
                call toggle_or_solo(layers, n_layers, li, .true.)
                dirty = .true.
             else
                cmd_out = 'error: no such layer'
             end if
          case (8)                                       ! placement at x y
             if (.not. associated(placements)) then
                cmd_out = 'not a cell view: open a hierarchical file without --flatten to see placements'
             else
                block
                  integer(int64) :: hp
                  hp = PlacementAt(placements, int(cmd_a(1) * vstats%unit_per_um, int64), &
                                   int(cmd_a(2) * vstats%unit_per_um, int64))
                  if (hp > 0_int64) then
                     cmd_out = placement_line(hp)
                  else
                     cmd_out = 'no placement there'
                  end if
                end block
             end if
          case (10)
             should_quit = .true.
          case (11)                                      ! error overlay: a1 mode (1 index, 2 step, 3 at x y)
             if (n_err <= 0) then
                cmd_out = 'no error overlay: start MAGVIEWER with --errors FILE.oas'
             else
                li = 0
                select case (nint(cmd_a(1)))
                case (1); li = nint(cmd_a(2)); if (li < 1 .or. li > n_err) li = 0
                case (2); li = NextError(merge(-1, 1, cmd_a(2) < 0.0_c_double))
                case (3); li = ErrorAt(cmd_a(2) * vstats%unit_per_um, cmd_a(3) * vstats%unit_per_um, cam%zoom)
                end select
                if (li > 0) then
                   err_cur = li; err_on = .true.
                   call GoToError(li); dirty = .true.
                   write(cmd_out, '(A,I0,A,I0,A,A)') 'error ', li, ' of ', n_err, ': ', trim(err_text(li))
                else
                   cmd_out = 'no such error'
                end if
             end if
          case default
             cmd_out = 'error: unknown command'
          end select
          call viewer_ui_command_done(cmd_id, trim(cmd_out), int(len_trim(cmd_out), c_int))
       end do
       if (should_quit) exit

       ! --- scripted benchmark path ---
       if (bench) then
          bench_step = bench_step + 1
          ! fit, 8 zoom steps (x0.6) about a point inside a tile, 30 half-screen pans east,
          ! 10 north, 8 zoom steps out
          if (bench_redraw) then
             bench_kind = 'redraw'
          else if (bench_step == 1) then
             call cam%fit_to_mbr(mbr); bench_kind = 'fit'
          else if (bench_step <= 9) then
             call cam%zoom_about(0.6_c_double, 0.37_c_double * cam%win_w, 0.40_c_double * cam%win_h)
             bench_kind = 'zoom_in'
          else if (bench_step <= 39) then
             cam%pan_x = cam%pan_x + 0.5_c_double * cam%win_w * cam%zoom; bench_kind = 'pan_x'
          else if (bench_step <= 49) then
             cam%pan_y = cam%pan_y + 0.5_c_double * cam%win_h * cam%zoom; bench_kind = 'pan_y'
          else if (bench_step <= bench_n) then
             call cam%zoom_about(1.0_c_double / 0.6_c_double, 0.5_c_double * cam%win_w, &
                  0.5_c_double * cam%win_h)
             bench_kind = 'zoom_out'
          end if
          if (.not. bench_redraw) dirty = .true.
       end if

       max_zoom = max(1.0_c_double, &
            max(1.2_c_double * real(mbr%x2 - mbr%x1, c_double) / max(1.0_c_double, cam%win_w), &
                1.2_c_double * real(mbr%y2 - mbr%y1, c_double) / max(1.0_c_double, cam%win_h)))
       if (cam%zoom > max_zoom) cam%zoom = max_zoom
       call cam%update_bounds()
       call cam%screen_to_world(msv, mouse_world)
       hover = 0_int64
       if (associated(placements) .and. in_view) &
            hover = PlacementAt(placements, int(mouse_world%x, int64), int(mouse_world%y, int64))
       err_hover = 0
       if (in_view) err_hover = ErrorAt(mouse_world%x, mouse_world%y, cam%zoom)

       ! --- apply Hierarchy -> Layer -> Net filter before querying layer caches ---
       if (net_hl_dirty) then
          call SyncNetLayerFilter(n_layers, layers)
          dirty = .true.
       end if

       ! --- query (index -> vertex buffers) ---
       tq0 = wall_seconds()
       current_view = cam%to_view_box()
       if (dirty) then
          call InvalidateLayerCaches(n_layers, layers)
          dirty = .false.
       end if
       min_span = int(max(0.0_c_double, cam%zoom * 0.5_c_double), kind=K_COORDINATE_KIND)
       dbu_per_px = cam%zoom
       call UpdateVisibleLayerCaches(n_layers, layers, current_view, tree_mode, target_depth, min_span)
       tq = since_ms(tq0)
       vstats%boxes_drawn = drawn_boxes(n_layers, layers)

       ! --- draw ---
       td0 = wall_seconds()
       call PublishLayers(n_layers, layers)
       call viewer_ui_new_frame()                   ! menus and prompt bar for this frame
       call viewer_gfx_clear(0.08_c_float, 0.08_c_float, 0.10_c_float, 1.0_c_float)
       call RenderMainViewport(n_layers, layers, ui_width, main_width, live_win_y, cam, tree_mode, outlines)
       call RenderMinimap(mbr, current_view, ui_width, side, n_layers, layers)
       call RenderLayerPanel(n_layers, layers, active_layer, scroll, ui_width, side, list_h)
       call RenderOverlays(n_layers, layers, ui_width, main_width, live_win_y, cam, mouse_world, in_view, &
            show_hud, show_help, tree_mode)
       if (have_cell_list) call RenderCellPanel(ui_width + main_width, live_win_y, cell_scroll)
       hover_txt = ''
       if (associated(placements) .and. hover > 0_int64) hover_txt = placement_line(hover)
       if (err_hover > 0) hover_txt = trim(err_text(err_hover))
       block
         real(c_double) :: u
         u = vstats%unit_per_um
         call viewer_ui_set_view(cam%left / u, cam%bottom / u, cam%right / u, cam%top / u, cam%zoom / u, &
              mouse_world%x / u, mouse_world%y / u, merge(1_c_int, 0_c_int, in_view), &
              int(vstats%boxes_drawn, c_long_long), since_ms(tf0), trim(hover_txt), int(len_trim(hover_txt), c_int))
       end block
       call viewer_ui_render()                      ! screenshot requests, then menus / prompt bar on top
       if (bench) call viewer_finish()              ! only stall GPU pipeline during benchmark timing
       td = since_ms(td0)

       call record_frame(since_ms(tf0), tq, td)
       if (vstats%first_frame_s < 0.0_real64) then
          vstats%first_frame_s = wall_seconds() - real(vstats%t0_ticks, real64) / clock_rate_r()
          write(*,'(A,F9.3,A,F9.2,A,F9.2,A,I0,A)') 'PERF: first frame ', vstats%first_frame_s, &
               ' s after start (query ', tq, ' ms, draw ', td, ' ms, boxes ', vstats%boxes_drawn, ')'
          if (.not. bench) call PrintPerfReport(n_layers, layers)
       end if
       if (bench .and. bench_step <= bench_n) then
          write(*,'(A,I3,1X,A10,A,F10.3,A,F10.3,A,I10,A,ES10.3,A,A)') 'BENCH step ', bench_step, bench_kind, &
               ' query_ms ', tq, ' draw_ms ', td, ' boxes ', vstats%boxes_drawn, ' um_per_px ', &
               cam%zoom / vstats%unit_per_um, ' mode ', bench_mode()
       end if

       if (shot_pending .and. .not. keys_pending .and. ((.not. bench .and. vstats%frames >= 3) .or. (bench .and. bench_step >= bench_n))) then
          if (viewer_screenshot_ppm(trim(shot_path) // c_null_char, live_win_x, live_win_y) == 0) then
             write(*,'(A,A)') 'INFO: screenshot written to ', trim(shot_path)
          else
             write(*,'(A,A)') 'ERROR: screenshot failed: ', trim(shot_path)
          end if
          shot_pending = .false.
          should_quit = .true.
       end if
       call glfwSwapBuffers(window)
       if (bench .and. bench_step >= bench_n) then
          call PrintPerfReport(n_layers, layers)
          should_quit = .true.
       end if
       if (should_quit) exit

       if (any_input .or. bench) then
          call glfwPollEvents()
       else
          call glfwWaitEventsTimeout(0.05_c_double)
       end if
    end do

    do idx = 1, n_layers
       call layers(idx)%destroy()
    end do
    call viewer_gfx_free_slots()
    if (.not. reload_req) then
       call viewer_ui_shutdown()
       call glfwDestroyWindow(window)
       call glfwTerminate()
       g_window = c_null_ptr
    end if

  contains

    !> Zoom to error i (its box, at least 2 um or 40 times its size, around it) and print it.
    subroutine GoToError(i)
      integer, intent(in) :: i
      real(c_double) :: cx, cy, h
      type(Box) :: vb
      cx = 0.5_c_double * (err_box(1, i) + err_box(3, i)); cy = 0.5_c_double * (err_box(2, i) + err_box(4, i))
      h = max(1.0_c_double * vstats%unit_per_um, 6.0_c_double * max(err_box(3, i) - err_box(1, i), err_box(4, i) - err_box(2, i)))
      vb = Box(clamp_coord(cx - h), clamp_coord(cy - h), clamp_coord(cx + h), clamp_coord(cy + h))
      call cam%fit_to_mbr(vb)
      write(*,'(A,I0,A,I0,A,A)') 'MAGVIEWER: error ', i, ' of ', n_err, ': ', trim(err_text(i))
    end subroutine GoToError

    integer(K_COORDINATE_KIND) function clamp_coord(v)
      real(c_double), intent(in) :: v
      clamp_coord = int(max(-real(huge(clamp_coord) - 1, c_double), min(real(huge(clamp_coord) - 1, c_double), v)), &
           K_COORDINATE_KIND)
    end function clamp_coord
  end subroutine SimpleWindow

  !> Design facts for the assistant (once).
  subroutine PublishLayoutInfo(n_layers, layers, mbr)
    integer, intent(in) :: n_layers
    type(DrawnLayer), intent(in) :: layers(:)
    type(Box), intent(in) :: mbr
    real(c_double) :: u
    character(len=256) :: cell
    u = vstats%unit_per_um
    cell = vstats%view
    call viewer_ui_set_info(trim(vstats%file), int(len_trim(vstats%file), c_int), trim(cell), int(len_trim(cell), c_int), &
         mbr%x1 / u, mbr%y1 / u, mbr%x2 / u, mbr%y2 / u, int(vstats%total_boxes, c_long_long), real(vstats%load_s, c_double))
    call viewer_ui_set_layer_count(int(n_layers, c_int))
    call PublishLayers(n_layers, layers)
  end subroutine PublishLayoutInfo

  !> Layer names, colours and visibility for the Layers menu and the assistant (every frame).
  subroutine PublishLayers(n_layers, layers)
    integer, intent(in) :: n_layers
    type(DrawnLayer), intent(in) :: layers(:)
    integer :: i
    integer(c_int) :: vis_c
    do i = 1, n_layers
       if (layers(i)%visible) then
          vis_c = 1_c_int
       else
          vis_c = 0_c_int
       end if
       call viewer_ui_set_layer(int(i, c_int), trim(layers(i)%label), int(len_trim(layers(i)%label), c_int), &
            layers(i)%color(1), layers(i)%color(2), layers(i)%color(3), vis_c)
    end do
  end subroutine PublishLayers

  subroutine PublishNets()
    integer :: i, crit
    integer(c_int), allocatable :: sel_c(:)
    crit = 0
    allocate(sel_c(max(1, n_nets)))
    do i = 1, n_nets
       if (iand(net_flags(i), 16) /= 0) crit = crit + 1
       sel_c(i) = merge(1_c_int, 0_c_int, net_sel(i))
    end do
    call viewer_ui_sync_net_sel(sel_c, int(n_nets, c_int))
    call viewer_ui_set_net_filters(merge(1_c_int,0_c_int,nets_show_special), merge(1_c_int,0_c_int,nets_show_clock), &
         merge(1_c_int,0_c_int,nets_show_power), merge(1_c_int,0_c_int,nets_show_ground), &
         merge(1_c_int,0_c_int,nets_show_signal), merge(1_c_int,0_c_int,nets_show_critical_only), int(crit, c_int))
  end subroutine PublishNets

  real(real64) function clock_rate_r()
    integer(int64) :: r
    call system_clock(count_rate=r)
    clock_rate_r = real(max(1_int64, r), real64)
  end function clock_rate_r

end module DrawUsingOpenGL

program magviewer
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use, intrinsic :: iso_c_binding,   only: c_int, c_double, c_char, c_int32_t, c_int64_t, c_size_t, c_null_char, c_ptr, c_f_pointer, c_associated, c_null_ptr
  use DrawUsingOpenGL,              only: ps_offset_on, fnx_info, DrawnLayer, SimpleWindow, UpdateVisibleLayerCaches, K_MAX_OPENGL_CAPACITY, &
                                          vstats, K_MAX_PROJ_FILES, PrintKeyMap, PrintPerfReport, wall_seconds, tiled, placements, &
                                          LoadErrorMarkers, LoadNets, CloseNets, &
                                          cell_list, n_cells_total, cur_cell_idx, cur_cell, view_depth, view_flattened, reload_req, have_cell_list, &
                                          cell_disp, cell_disp_idx, cell_disp_depth, n_cell_disp, net_hl_dirty, &
                                          viewer_curves_open, viewer_curves_root, viewer_curves_slot, &
                                          is_datalake, dl_design, dl_writer, dl_schema, show_props, K_CELL_W
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64, output_unit
  use LayoutFilesModule,            only: OasisTables, SidecarLayer
  use PsOverlayModule,              only: ps_overlay_load, ps_overlay_report, ps_overlay_set_offset
  use ViewerTileSourceModule,       only: TiledLayout
  use CompressedSpatialIndexModule, only: CompressedSpatialIndex, K_CSI_DEFAULT_CACHE
  use LayoutDBLoaderModule,         only: LoadLayoutDBToCompressedIndex, viewer_last_read_s, viewer_last_index_s, &
                                          viewer_load_breakdown, ViewerLoadBreakdown, &
                                          LayoutViewInfo, PrintLayoutViewInfo, LayoutPlacements, ResetPlacements
  use layoutdb_f_api
  use DesignModule,                 only: Design, Layer, DESIGN_DIRECTION_INPUT, RestoreSnapToLayer, &
                                          ClearLayer, DeleteDesign
  use GeometryModule,               only: Box, reset_to_infinity, operator(+)
  use CommonModule,                 only: temporary_layers, K_COORDINATE_KIND
  use hash_mod,                     only: hash_nitems
  use MagicVLSILayoutParser,        only: parseMagicLayoutFile
  use SystemInformationModule,      only: ReadProcessMemoryUsage
  implicit none

  interface
     integer(c_int) function viewer_project_is_project_path(path) bind(C, name="viewer_project_is_project_path")
       import :: c_int, c_char
       character(kind=c_char), intent(in) :: path(*)
     end function viewer_project_is_project_path

     integer(c_int) function viewer_project_load(path, title_out, title_len, backend_out, backend_len, &
                                                 err_out, err_len) bind(C, name="viewer_project_load")
       import :: c_int, c_char
       character(kind=c_char), intent(in)  :: path(*)
       character(kind=c_char), intent(out) :: title_out(*), backend_out(*), err_out(*)
       integer(c_int), value               :: title_len, backend_len, err_len
     end function viewer_project_load

     integer(c_int) function viewer_project_entry(idx, path_out, path_len, alias_out, alias_len, &
                                                  role_out, role_len, cell_out, cell_len, &
                                                  flatten_out, visible_out, offset_x_um_out, offset_y_um_out) &
                                                  bind(C, name="viewer_project_entry")
       import :: c_int, c_double, c_char
       integer(c_int), value               :: idx, path_len, alias_len, role_len, cell_len
       character(kind=c_char), intent(out) :: path_out(*), alias_out(*), role_out(*), cell_out(*)
       integer(c_int), intent(out)         :: flatten_out, visible_out
       real(c_double), intent(out)         :: offset_x_um_out, offset_y_um_out
     end function viewer_project_entry

     subroutine viewer_project_clear() bind(C, name="viewer_project_clear")
     end subroutine viewer_project_clear
  end interface

  type :: ProjectOverlayData
     character(len=512) :: path  = ''
     character(len=64)  :: alias = ''
     character(len=64)  :: role  = ''
     character(len=256) :: cell  = ''
     integer            :: flatten = 1
     logical            :: visible = .true.
     real(real64)       :: ox_um = 0.0_real64, oy_um = 0.0_real64
     integer(int64)     :: file_bytes = -1_int64
     integer            :: nlayers = 0
     type(OasisTables)  :: tables
     type(CompressedSpatialIndex), allocatable :: indices(:)
     character(len=64), allocatable :: layer_names(:)
  end type ProjectOverlayData


  integer :: narg, iarg, ios, extpos, j, ch, max_layers, num_layers, i
  integer(int64) :: total_boxes, total_tree_b, total_chunk_b, total_comp_b, total_uncomp_b
  integer(int64) :: vm_kb, rss_kb, t_start, t_end, clock_rate
  integer(int64) :: t_open_begin, t_step0, t_step1, ps_spans_loaded
  integer(int64) :: vis_lod, vis_full, vis_zoom1, vis_zoom2, total_hits, total_misses
  real(real64)   :: t_load_s, t_lod_ms, t_full_ms, t_zoom1_ms, t_zoom2_ms, ratio
  integer        :: n_loaded_layers, n_layernames_cnt, n_table_cells_cnt
  character(len=512) :: arg, filename
  character(len=16)  :: fext
  logical :: is_layoutdb, is_single_layer, use_hier, headless_info, ps_only
  type(OasisTables) :: tables
  type(TiledLayout), allocatable, target :: tiled_src
  type(SidecarLayer) :: sl
  character(len=256) :: lname
  character(len=32)  :: envv
  integer :: ll, dd, k, envl, envs
  logical :: use_sidecar
  type(Design), target :: load_design
  type(Layer),  target :: single_layer
  type(CompressedSpatialIndex), allocatable, target :: indices(:)
  character(len=64), allocatable :: layer_names(:)
  type(DrawnLayer), allocatable  :: drawn_layers(:)
  type(Box) :: global_mbr, zoom_view
  type(LayoutViewInfo) :: vinfo
  type(LayoutPlacements), target :: pls
  character(len=256)   :: view_cell
  character(len=512)   :: errors_path, ps_path
  real(real64)         :: ps_offset_d
  integer, allocatable :: order(:)
  type(CompressedSpatialIndex), allocatable, target :: empty_idx(:)
  integer :: n_extra, n_total, ia, ib, n_curves, n_proj_entries, ip, n_ov_layers, ov_row
  logical :: is_project, cli_use_hier, cli_has_cell, ov_hier
  character(len=64) :: primary_tag
  type(ProjectOverlayData), target :: ov_data(K_MAX_PROJ_FILES)
  character(kind=c_char, len=256) :: c_proj_title, c_proj_backend, c_proj_cell
  character(kind=c_char, len=512) :: c_proj_err, c_proj_path
  character(kind=c_char, len=64)  :: c_proj_alias, c_proj_role
  integer(c_int) :: c_proj_flat, c_proj_vis, c_npe
  real(c_double) :: c_proj_ox, c_proj_oy, c_ov_u
  real(real64)   :: ov_unit, ov_scale, ov_read_sum, ov_idx_sum
  integer(int64) :: ov_dx, ov_dy
  type(Box)      :: ov_mbr
  character(kind=c_char, len=512) :: curves_err
  integer(K_COORDINATE_KIND) :: cx, cy, qw, qh, min_span

  call system_clock(count_rate=clock_rate)
  call system_clock(count=vstats%t0_ticks)

  narg = command_argument_count()
  if (narg < 1) then
     write(*,'(A)') 'Usage: MAGVIEWER.exe <layout.mag|layout.gds|layout.oas|project.json|project.duckdb|' // &
          'layer.bin|layer.snap|curves.ps> [max_layers] [--flatten] [--cell NAME] [--errors ERRORS.oas] ' // &
          '[--ps CURVES.ps [--ps-offset D]] [--info|--headless] [--keys]'
     write(*,'(A)') '  A PostScript/EPS file can also be opened standalone (MAGVIEWER.exe curves.ps or --ps curves.ps).'
     write(*,'(A)') '  GDS/OASIS with placements open as a cell view of the top cell (its own shapes,' // &
          ' placements as outlines);'
     write(*,'(A)') '  --flatten (alias --hier, -H) expands the hierarchy while reading; --cell NAME' // &
          ' views (or flattens from) another cell.'
     write(*,'(A)') '  --errors ERRORS.oas overlays the error markers of db_netxcheck / MAGPARSER exec netxcheck' // &
          ' (n / N next / previous error, e on / off).'
     stop 1
  end if

  filename      = ''
  max_layers    = 256
  use_hier      = .false.
  headless_info = .false.
  view_cell     = ''
  errors_path   = ''
  ps_path       = ''
  ps_offset_d   = 0.0_real64
  is_project    = .false.
  n_proj_entries = 0
  primary_tag   = 'design'
  cli_use_hier  = .false.
  cli_has_cell  = .false.

  iarg = 0
  do while (iarg < narg)
     iarg = iarg + 1
     call get_command_argument(iarg, arg, status=ios)
     if (ios /= 0) cycle
     if (arg(1:7) == '--cell=') then
        view_cell = arg(8:)
        cli_has_cell = .true.
        cycle
     end if
     select case (trim(arg))
     case ('--flatten', '-flatten', '--flat', '--hier', '-H')
        use_hier = .true.
        cli_use_hier = .true.
     case ('--cell', '-cell')
        iarg = iarg + 1
        call get_command_argument(iarg, view_cell, status=ios)
        cli_has_cell = .true.
        if (ios /= 0 .or. len_trim(view_cell) == 0) then
           write(*,'(A)') 'ERROR: --cell needs a cell name'
           stop 2
        end if
     case ('--errors', '-errors')
        iarg = iarg + 1
        call get_command_argument(iarg, errors_path, status=ios)
        if (ios /= 0 .or. len_trim(errors_path) == 0) then
           write(*,'(A)') 'ERROR: --errors needs an error OASIS file (db_netxcheck / exec netxcheck)'
           stop 2
        end if
     case ('--ps', '-ps')
        iarg = iarg + 1
        call get_command_argument(iarg, ps_path, status=ios)
        if (ios /= 0 .or. len_trim(ps_path) == 0) then
           write(*,'(A)') 'ERROR: --ps needs a PostScript or EPS file of curves'
           stop 2
        end if
     case ('--ps-offset', '-ps-offset')
        iarg = iarg + 1
        call get_command_argument(iarg, arg, status=ios)
        if (ios /= 0) then
           write(*,'(A)') 'ERROR: --ps-offset needs a distance in layout units'
           stop 2
        end if
        read(arg, *, iostat=ios) ps_offset_d
        if (ios /= 0) then
           write(*,'(A)') 'ERROR: --ps-offset needs a number'
           stop 2
        end if
     case ('--info', '--headless')
        headless_info = .true.
     case ('--keys', '-?', '--help')
        call PrintKeyMap()
        stop 0
     case default
        if (len_trim(filename) == 0) then
           filename = trim(arg)
        else
           read(arg, *, iostat=ios) max_layers
           if (ios /= 0 .or. max_layers <= 0) then
              write(*,'(A,A)') 'ERROR: invalid max_layers argument: ', trim(arg)
              stop 2
           end if
        end if
     end select
  end do

  ! Determine file format from lowercase extension; allow standalone .ps/.eps or --ps without a layout.
  fext = ''
  if (len_trim(filename) > 0) then
     extpos = index(trim(filename), '.', back=.true.)
     if (extpos > 0) fext = filename(extpos + 1:)
     do j = 1, len_trim(fext)
        ch = iachar(fext(j:j))
        if (ch >= iachar('A') .and. ch <= iachar('Z')) fext(j:j) = achar(ch + 32)
     end do
     if ((trim(fext) == 'ps' .or. trim(fext) == 'eps') .and. len_trim(ps_path) == 0) then
        ps_path  = trim(filename)
        filename = ''
     end if
  end if

  ps_only = (len_trim(filename) == 0 .and. len_trim(ps_path) > 0)
  if (len_trim(filename) == 0 .and. .not. ps_only) then
     write(*,'(A)') 'ERROR: missing input layout or PostScript filename.'
     stop 2
  end if

  ! Multifile JSON / DuckDB project manifest (.json, .duckdb, .db):
  ! Entry 1 is the primary design layout (preserving cell hierarchy + datalake Nets);
  ! Entries 2..N are overlaid onto the same world coordinate frame (e.g. separate SKY130 metal fill OASIS).
  if (.not. ps_only .and. viewer_project_is_project_path(trim(filename) // c_null_char) == 1_c_int) then
     c_proj_title = ''; c_proj_backend = ''; c_proj_err = ''
     c_npe = viewer_project_load(trim(filename) // c_null_char, &
                                 c_proj_title, int(len(c_proj_title), c_int), &
                                 c_proj_backend, int(len(c_proj_backend), c_int), &
                                 c_proj_err, int(len(c_proj_err), c_int))
     if (c_npe <= 0_c_int) then
        j = index(c_proj_err, c_null_char); if (j > 0) c_proj_err(j:) = ' '
        write(*,'(A,A,A,A)') 'ERROR: MAGVIEWER project load failed for ', trim(filename), ': ', trim(c_proj_err)
        stop 2
     end if
     j = index(c_proj_title,   c_null_char); if (j > 0) c_proj_title(j:)   = ' '
     j = index(c_proj_backend, c_null_char); if (j > 0) c_proj_backend(j:) = ' '
     is_project             = .true.
     n_proj_entries         = min(int(c_npe), K_MAX_PROJ_FILES)
     vstats%project_file    = trim(filename)
     vstats%project_title   = trim(c_proj_title)
     vstats%project_backend = trim(c_proj_backend)
     vstats%n_project_files = n_proj_entries
     write(*,'(A,A,A,A,A,I0,A,A,A)') 'INFO: MAGVIEWER project opened: ', trim(filename), ' (', &
          trim(vstats%project_backend), ', ', n_proj_entries, ' files, title="', &
          trim(vstats%project_title), '")'

     do ip = 1, n_proj_entries
        c_proj_path = ''; c_proj_alias = ''; c_proj_role = ''; c_proj_cell = ''
        c_proj_flat = -1_c_int; c_proj_vis = 1_c_int; c_proj_ox = 0.0_c_double; c_proj_oy = 0.0_c_double
        if (viewer_project_entry(int(ip - 1, c_int), &
             c_proj_path, int(len(c_proj_path), c_int), c_proj_alias, int(len(c_proj_alias), c_int), &
             c_proj_role, int(len(c_proj_role), c_int), c_proj_cell, int(len(c_proj_cell), c_int), &
             c_proj_flat, c_proj_vis, c_proj_ox, c_proj_oy) /= 0_c_int) then
           write(*,'(A,I0)') 'ERROR: failed reading project entry ', ip
           stop 2
        end if
        j = index(c_proj_path,  c_null_char); if (j > 0) c_proj_path(j:)  = ' '
        j = index(c_proj_alias, c_null_char); if (j > 0) c_proj_alias(j:) = ' '
        j = index(c_proj_role,  c_null_char); if (j > 0) c_proj_role(j:)  = ' '
        j = index(c_proj_cell,  c_null_char); if (j > 0) c_proj_cell(j:)  = ' '
        vstats%proj_paths(ip) = trim(c_proj_path)
        vstats%proj_tags(ip)  = trim(c_proj_alias)
        inquire(file=trim(c_proj_path), size=vm_kb, iostat=ios)
        if (ios == 0 .and. vm_kb >= 0_int64) vstats%proj_mb(ip) = real(vm_kb, real64) / 1048576.0_real64
        write(*,'(A,I0,A,A,A,A,A,F0.2,A)') 'INFO:   project[', ip, ':', trim(c_proj_alias), '] = ', &
             trim(c_proj_path), ' (', vstats%proj_mb(ip), ' MB)'
        if (ip == 1) then
           filename    = trim(c_proj_path)
           primary_tag = trim(c_proj_alias)
           if (.not. cli_has_cell .and. len_trim(c_proj_cell) > 0) view_cell = trim(c_proj_cell)
           if (.not. cli_use_hier .and. c_proj_flat >= 0_c_int)    use_hier  = (c_proj_flat /= 0_c_int)
        else
           ov_data(ip)%path    = trim(c_proj_path)
           ov_data(ip)%alias   = trim(c_proj_alias)
           ov_data(ip)%role    = trim(c_proj_role)
           ov_data(ip)%cell    = trim(c_proj_cell)
           ov_data(ip)%flatten = int(c_proj_flat)
           ov_data(ip)%visible = (c_proj_vis /= 0_c_int)
           ov_data(ip)%ox_um   = real(c_proj_ox, real64)
           ov_data(ip)%oy_um   = real(c_proj_oy, real64)
           if (ios == 0) ov_data(ip)%file_bytes = vm_kb
        end if
     end do
     call viewer_project_clear()

     ! Update primary file extension from Entry 1
     fext = ''
     extpos = index(trim(filename), '.', back=.true.)
     if (extpos > 0) fext = filename(extpos + 1:)
     do j = 1, len_trim(fext)
        ch = iachar(fext(j:j))
        if (ch >= iachar('A') .and. ch <= iachar('Z')) fext(j:j) = achar(ch + 32)
     end do
  end if

  if (ps_only) then
     block
       integer(int32) :: pst
       integer(int64) :: pns
       vstats%file        = trim(ps_path)
       vstats%format      = 'PostScript'
       vstats%unit_per_um = 1.0_real64
       call ps_overlay_load(trim(ps_path), 1.0_real64, pst, pns)
       if (pst /= 0) then
          write(*,'(A,A,A,I0)') 'ERROR: MAGVIEWER could not read curves from ', trim(ps_path), ', status ', pst
          stop 2
       end if
       write(*,'(A,I0,A,A)') 'INFO: MAGVIEWER loaded ', pns, ' curve span(s) from ', trim(ps_path)
       if (ps_offset_d /= 0.0_real64) then
          call ps_overlay_set_offset(ps_offset_d, pst)
          ps_offset_on = .true.
          if (pst /= 0) write(*,'(A,F0.4)') 'INFO: MAGVIEWER could not offset the curves by ', ps_offset_d
       end if
       call ps_overlay_report(output_unit)
       if (headless_info) stop 0
       allocate(empty_idx(1), drawn_layers(1))
       drawn_layers(1)%name    = 'PS_CURVES'
       drawn_layers(1)%label   = 'PostScript curves'
       drawn_layers(1)%index   => empty_idx(1)
       drawn_layers(1)%visible = .true.
       call SimpleWindow(1, drawn_layers, 1600.0, 900.0)
       call drawn_layers(1)%destroy()
       call empty_idx(1)%destroy()
       deallocate(drawn_layers, empty_idx)
       stop 0
     end block
  end if

  is_layoutdb = (trim(fext) == 'oas' .or. trim(fext) == 'oasis' .or. &
                 trim(fext) == 'gds' .or. trim(fext) == 'gds2'  .or. trim(fext) == 'gdsii')
  is_single_layer = (trim(fext) == 'bin' .or. trim(fext) == 'snap' .or. trim(fext) == 'snaz') &
                    .or. ((.not. is_layoutdb) .and. max_layers == 1)

  vstats%file = trim(filename)
  vstats%format = trim(fext)
  vstats%file_bytes = -1_int64
  inquire(file=trim(filename), size=vstats%file_bytes, iostat=ios)
  if (ios /= 0) vstats%file_bytes = -1_int64
  call system_clock(count=t_open_begin)
  vstats%probe_s   = 0.0_real64
  vstats%tables_ms = -1.0_real64
  vstats%curves_s  = 0.0_real64
  n_layernames_cnt  = 0
  n_table_cells_cnt = 0

  ! a DEF2OASIS data lake (db_def2oasis) opens on its design, not on one of the unused LEF
  ! abstract cells that are top cells too
  if (trim(fext) == 'oas' .or. trim(fext) == 'oasis') then
     block
       character(kind=c_char, len=256) :: dn, wn
       integer(c_int32_t) :: sch
       call system_clock(count=t_step0)
       dn = ''; wn = ''
       if (fnx_info(trim(filename) // c_null_char, sch, dn, int(len(dn), c_int32_t), wn, int(len(wn), c_int32_t)) == 1) then
          j = index(dn, c_null_char); if (j > 0) dn(j:) = ' '
          j = index(wn, c_null_char); if (j > 0) wn(j:) = ' '
          is_datalake = (sch > 0_c_int32_t)
          dl_schema = int(sch); dl_design = trim(dn); dl_writer = trim(wn)
          if (is_datalake) then
             write(*,'(A,I0,A)') 'INFO: DEF2OASIS data lake detected (schema ', sch, ')'
             write(*,'(A,A)') 'INFO:   design : ', trim(dl_design)
             write(*,'(A,A)') 'INFO:   writer : ', trim(dl_writer)
             if (len_trim(view_cell) == 0 .and. len_trim(dn) > 0) then
                view_cell = trim(dn)
                write(*,'(A)') 'INFO: viewing data-lake design cell (--cell to choose another)'
             end if
          end if
       end if
       call system_clock(count=t_step1)
       vstats%probe_s = real(t_step1 - t_step0, real64) / real(max(1_int64, clock_rate), real64)
     end block
  end if
  if (trim(fext) == 'oas' .or. trim(fext) == 'oasis') then
     vstats%format = 'OASIS'
     if (tables%open(trim(filename))) then
        vstats%strict     = merge(1, 0, tables%strict())
        vstats%tables_ms  = tables%open_ms()
        n_layernames_cnt  = tables%n_layernames()
        n_table_cells_cnt = tables%n_cells()
        if (tables%unit() > 0.0_real64) vstats%unit_per_um = tables%unit()
        write(*,'(A,I0,A,A,A,I0,A,F10.3,A,F8.1)') 'INFO: OASIS tables: strict=', vstats%strict, ' top=', &
             tables%top(), ' layernames=', n_layernames_cnt, ' read in ', vstats%tables_ms, &
             ' ms, unit/um=', vstats%unit_per_um
     end if
  else if (is_layoutdb) then
     vstats%format = 'GDSII'
     block
       real(c_double) :: units
       call system_clock(count=t_step0)
       if (fdef_layout_dbu(trim(filename)//c_null_char, units) == 0) then
          if (units > 0) vstats%unit_per_um = units
       end if
       call system_clock(count=t_step1)
       vstats%probe_s = real(t_step1 - t_step0, real64) / real(max(1_int64, clock_rate), real64)
     end block
  else if (.not. is_single_layer) then
     vstats%format = 'Magic'
  end if

  n_curves = 0
  if (is_layoutdb .and. .not. headless_info) then
     call system_clock(count=t_step0)
     curves_err = ''
     n_curves = int(viewer_curves_open(trim(filename) // c_null_char, curves_err, int(len(curves_err), c_int)))
     call system_clock(count=t_step1)
     vstats%curves_s = real(t_step1 - t_step0, real64) / real(max(1_int64, clock_rate), real64)
     j = index(curves_err, c_null_char)
     if (n_curves < 0 .and. j > 1) write(*,'(A,A)') 'INFO: MAGVIEWER ', curves_err(1:j-1)
     if (n_curves > 0) write(*,'(A,I0,A)') 'INFO: MAGVIEWER draws ', n_curves, ' layer(s) as polygons and curves'
  end if

  cur_cell = view_cell
  view_depth = -1
  reload_req = .false.
  reload_loop: do
  view_cell = cur_cell
  if (n_cells_total > 0 .and. len_trim(cur_cell) > 0) then
     cur_cell_idx = 0
     do i=1,n_cells_total
        if (trim(cell_list(i)) == trim(cur_cell)) then; cur_cell_idx = i; exit; end if
     end do
  end if
  if (allocated(vinfo%layer)) deallocate(vinfo%layer)
  if (allocated(vinfo%dtype)) deallocate(vinfo%dtype)
  if (allocated(vinfo%own)) deallocate(vinfo%own)
  if (allocated(vinfo%flat)) deallocate(vinfo%flat)
  if (allocated(vinfo%cells)) deallocate(vinfo%cells)
  vinfo%hierarchical=.false.; vinfo%flattened=.false.; vinfo%cell=''; vinfo%placements=0_int64; vinfo%n_tops=0; vinfo%n=0
  call ResetPlacements(pls)
  placements => null()
  viewer_load_breakdown = ViewerLoadBreakdown()
  ps_spans_loaded = 0_int64
  vstats%ui_setup_s = 0.0_real64
  vstats%overlays_s = 0.0_real64
  vstats%nets_s     = 0.0_real64
  call system_clock(count=t_start)
  if (t_open_begin == 0_int64) t_open_begin = t_start
  call reset_to_infinity(global_mbr)

  ! Flat OASIS: open through the sidecar index (density pyramid + on-demand CBLOCK decode).
  use_sidecar = vstats%format == 'OASIS' .and. .not. use_hier .and. len_trim(view_cell) == 0 .and. n_curves <= 0
  if (use_sidecar .and. tables%is_open()) use_sidecar = tables%n_cells() <= 1
  call get_environment_variable('MAGVIEWER_SIDECAR', envv, envl, envs)
  if (envs == 0 .and. envl > 0) use_sidecar = use_sidecar .and. envv(1:1) /= '0'
  if (use_sidecar) then
     allocate(tiled_src)
     if (tiled_src%open(trim(filename))) then
        write(*,'(A,A,A,F8.3,A)') 'INFO: MAGVIEWER sidecar ', tiled_src%side%path, &
             merge(' built ', ' opened', tiled_src%side%built), tiled_src%side%open_s, ' s'
        if (tiled_src%side%built) write(*,'(A,A)') 'INFO: ', tiled_src%side%summary
        write(*,'(A,I0,A,I0,A,I0,A,I0,A,I0)') 'INFO: sidecar units=', tiled_src%side%n_units, ' dependent=', &
             tiled_src%side%n_dependent, ' layers=', tiled_src%side%n_layers, ' boxes=', &
             tiled_src%side%total_boxes, ' density levels=', tiled_src%side%n_levels
        tiled => tiled_src
        if (tiled_src%side%unit > 0.0_real64) vstats%unit_per_um = tiled_src%side%unit
     else
        write(*,'(A,A,A)') 'INFO: no sidecar (', tiled_src%side%error, '); loading the whole file'
        deallocate(tiled_src)
     end if
  end if

  if (associated(tiled)) then
     num_layers = tiled%n_layers()
     allocate(indices(max(1, num_layers)), layer_names(max(1, num_layers)))
     do i = 1, num_layers
        sl = tiled%layer(i)
        write(layer_names(i), '(A,I0,A,I0)') 'L', sl%layer, '_D', sl%datatype
     end do
     global_mbr = tiled%mbr()
     vstats%read_s = tiled%side%open_s
     vstats%index_s = 0.0_real64
  else if (is_single_layer) then
     call system_clock(count=t_step0)
     call RestoreSnapToLayer(single_layer, trim(filename))
     call system_clock(count=t_step1)
     vstats%read_s = real(t_step1 - t_step0, real64) / real(max(1_int64, clock_rate), real64)
     num_layers = 1
     allocate(indices(1), layer_names(1))
     layer_names(1) = trim(filename)
     call system_clock(count=t_step0)
     if (single_layer%n_used > 0_int64 .and. allocated(single_layer%layer_boxes)) then
        call indices(1)%build_auto(single_layer%layer_boxes, single_layer%n_used)
        global_mbr = indices(1)%layer_mbr
     end if
     call system_clock(count=t_step1)
     vstats%index_s = real(t_step1 - t_step0, real64) / real(max(1_int64, clock_rate), real64)
     call ClearLayer(single_layer)
  else if (is_layoutdb) then
     block
       logical :: khier
       khier = is_datalake .or. (tables%is_open() .and. tables%n_cells() > 1)
       if (use_hier) then
          write(*,'(A,A)') 'INFO: MAGVIEWER loading GDS/OASIS (flattening the hierarchy): ', trim(filename)
       else
          write(*,'(A,A)') 'INFO: MAGVIEWER loading GDS/OASIS (native compressed index): ', trim(filename)
       end if
       if (view_depth >= 0) then
          call LoadLayoutDBToCompressedIndex(trim(filename), max_layers, .true., &
               indices, layer_names, num_layers, global_mbr, view_cell=view_cell, info=vinfo, &
               hier_depth=view_depth, known_hier=khier)
       else if (.not. use_hier .and. .not. have_cell_list) then
          call LoadLayoutDBToCompressedIndex(trim(filename), max_layers, use_hier, &
               indices, layer_names, num_layers, global_mbr, view_cell=view_cell, info=vinfo, &
               placements=pls, known_hier=khier, on_fh=BuildCellListFromHandle)
       else
          call LoadLayoutDBToCompressedIndex(trim(filename), max_layers, use_hier, &
               indices, layer_names, num_layers, global_mbr, view_cell=view_cell, info=vinfo, &
               placements=pls, known_hier=khier)
       end if
     end block
     if (pls%n > 0_int64) placements => pls
     call PrintLayoutViewInfo(vinfo)
     if (len_trim(cur_cell) == 0 .and. len_trim(vinfo%cell) > 0) cur_cell = trim(vinfo%cell)
     if (n_cells_total > 0 .and. len_trim(cur_cell) > 0) then
        cur_cell_idx = 0
        do i=1,n_cells_total
           if (trim(cell_list(i)) == trim(cur_cell)) then; cur_cell_idx = i; exit; end if
        end do
     end if
     if (vinfo%hierarchical) then
        if (view_depth >= 0) then
           write(vstats%view, '(A,A,A,I0)') 'CELL ', trim(vinfo%cell), ' depth=', view_depth
        else if (vinfo%flattened) then
           vstats%view = 'FLAT ' // trim(vinfo%cell)
        else
           vstats%view = 'CELL ' // trim(vinfo%cell) // ' (placements as outlines, --flatten to expand)'
        end if
     end if
     vstats%read_s  = viewer_last_read_s
     vstats%index_s = viewer_last_index_s
     view_flattened = vinfo%flattened
  else
     view_flattened = .false.
     if (allocated(load_design%fileName)) deallocate(load_design%fileName)
     allocate(character(len=len_trim(filename)) :: load_design%fileName)
     load_design%fileName = trim(filename)
     load_design%design_direction = DESIGN_DIRECTION_INPUT
     temporary_layers = 2
     call system_clock(count=t_step0)
     call parseMagicLayoutFile(load_design, max_layers)
     call system_clock(count=t_step1)
     vstats%read_s = real(t_step1 - t_step0, real64) / real(max(1_int64, clock_rate), real64)
     num_layers = hash_nitems(load_design%ht)
     allocate(indices(max(1, num_layers)), layer_names(max(1, num_layers)))
     call system_clock(count=t_step0)
     do i = 1, num_layers
        layer_names(i) = trim(load_design%layerNames(i))
        if (load_design%layers(i)%n_used > 0_int64 .and. &
            allocated(load_design%layers(i)%layer_boxes)) then
           call indices(i)%build_auto(load_design%layers(i)%layer_boxes, load_design%layers(i)%n_used)
           global_mbr = global_mbr + indices(i)%layer_mbr
        end if
        call ClearLayer(load_design%layers(i))
     end do
     call system_clock(count=t_step1)
     vstats%index_s = real(t_step1 - t_step0, real64) / real(max(1_int64, clock_rate), real64)
     call DeleteDesign(load_design)
  end if

  call system_clock(count=t_end)
  t_load_s = real(t_end - t_start, real64) / real(max(1_int64, clock_rate), real64)
  vstats%bd = viewer_load_breakdown
  n_loaded_layers = num_layers

  ! Load secondary project overlay files (e.g. separate SKY130 metal fill OASIS) in world DBU
  n_ov_layers = 0
  if (is_project .and. n_proj_entries > 1) then
     ov_read_sum = 0.0_real64; ov_idx_sum = 0.0_real64
     do ip = 2, n_proj_entries
        ov_unit = vstats%unit_per_um
        if (ov_data(ip)%tables%open(trim(ov_data(ip)%path))) then
           if (ov_data(ip)%tables%unit() > 0.0_real64) ov_unit = ov_data(ip)%tables%unit()
        else if (fdef_layout_dbu(trim(ov_data(ip)%path)//c_null_char, c_ov_u) == 0) then
           if (c_ov_u > 0.0_c_double) ov_unit = real(c_ov_u, real64)
        end if
        ov_scale = vstats%unit_per_um / max(1.0e-9_real64, ov_unit)
        ov_dx    = nint(ov_data(ip)%ox_um * vstats%unit_per_um, int64)
        ov_dy    = nint(ov_data(ip)%oy_um * vstats%unit_per_um, int64)
        ov_hier  = (ov_data(ip)%flatten /= 0)
        write(*,'(A,I0,A,A,A,A)') 'INFO: MAGVIEWER loading project overlay [', ip, ':', &
             trim(ov_data(ip)%alias), ']: ', trim(ov_data(ip)%path)
        call LoadLayoutDBToCompressedIndex(trim(ov_data(ip)%path), max_layers, ov_hier, &
             ov_data(ip)%indices, ov_data(ip)%layer_names, ov_data(ip)%nlayers, ov_mbr, &
             view_cell=trim(ov_data(ip)%cell), coord_scale=ov_scale, dx_dbu=ov_dx, dy_dbu=ov_dy)
        ov_read_sum = ov_read_sum + viewer_last_read_s
        ov_idx_sum  = ov_idx_sum  + viewer_last_index_s
        n_ov_layers = n_ov_layers + max(0, ov_data(ip)%nlayers)
        vstats%proj_layers(ip) = max(0, ov_data(ip)%nlayers)
        vstats%proj_boxes(ip)  = 0_int64
        do k = 1, ov_data(ip)%nlayers
           if (.not. ov_data(ip)%indices(k)%is_empty()) &
                vstats%proj_boxes(ip) = vstats%proj_boxes(ip) + ov_data(ip)%indices(k)%n_boxes
        end do
     end do
     call system_clock(count=t_end)
     t_load_s = real(t_end - t_start, real64) / real(max(1_int64, clock_rate), real64)
     vstats%read_s  = vstats%read_s  + ov_read_sum
     vstats%index_s = vstats%index_s + ov_idx_sum
     n_loaded_layers = num_layers + n_ov_layers
  end if

  call system_clock(count=t_step0)

  ! Aggregate compressed index statistics
  total_boxes    = 0_int64
  total_tree_b   = 0_int64
  total_chunk_b  = 0_int64
  total_comp_b   = 0_int64
  total_uncomp_b = 0_int64
  call reset_to_infinity(global_mbr)

  ! Cell view of a hierarchical file: layers that occur only inside placed cells get an
  ! (empty) row, so the list shows every layer of the design, marked "in cells".
  n_extra = 0
  n_total = num_layers
  if (vinfo%hierarchical .and. .not. vinfo%flattened .and. .not. associated(tiled)) then
     j = 0      ! counted aside: layer_index_of bounds its search by n_total - n_extra
     do k = 1, vinfo%n
        if (layer_index_of(vinfo%layer(k), vinfo%dtype(k)) == 0) j = j + 1
     end do
     n_extra = j
  end if
  n_total = num_layers + n_extra
  allocate(empty_idx(max(1, n_extra)), order(max(1, n_total)))
  ! rows in layer/datatype order (INSTANCES last); the sidecar keeps its own order
  do i = 1, n_total
     order(i) = i
  end do
  if (.not. associated(tiled)) then
     do i = 2, n_total
        j = order(i)
        k = i - 1
        do while (k >= 1)
           if (.not. row_before(j, order(k))) exit
           order(k + 1) = order(k)
           k = k - 1
        end do
        order(k + 1) = j
     end do
  end if

  allocate(drawn_layers(max(1, n_total + n_ov_layers)))
  do ia = 1, n_total
     ib = order(ia)
     if (ib > num_layers) then
        call extra_layer(ib - num_layers, ll, dd)
        write(drawn_layers(ia)%name, '(A,I0,A,I0)') 'L', ll, '_D', dd
        lname = tables%layer_name(int(ll, int64), int(dd, int64))
        write(drawn_layers(ia)%label, '(I0,A,I0,A)') ll, '/', dd, '  (in cells)'
        if (len_trim(lname) > 0) drawn_layers(ia)%label = trim(lname) // '  ' // trim(drawn_layers(ia)%label)
        if (is_project) drawn_layers(ia)%label = trim(drawn_layers(ia)%label) // '  [' // trim(primary_tag) // ']'
        drawn_layers(ia)%base_index => empty_idx(ib - num_layers)
        drawn_layers(ia)%index      => drawn_layers(ia)%base_index
        drawn_layers(ia)%visible    = .true.
     end if
  end do
  do ia = 1, n_total
     i = order(ia)
     if (i > num_layers) cycle
     call fill_row(ia, i)
     if (is_project) drawn_layers(ia)%label = trim(drawn_layers(ia)%label) // '  [' // trim(primary_tag) // ']'
  end do
  if (is_project) then
     vstats%proj_layers(1) = n_total
     vstats%proj_boxes(1)  = total_boxes
  end if
  if (is_project .and. n_ov_layers > 0) then
     ov_row = n_total
     do ip = 2, n_proj_entries
        do k = 1, ov_data(ip)%nlayers
           ov_row = ov_row + 1
           drawn_layers(ov_row)%name       = trim(ov_data(ip)%layer_names(k))
           drawn_layers(ov_row)%label      = trim(ov_data(ip)%layer_names(k))
           if (parse_ld(ov_data(ip)%layer_names(k), ll, dd)) then
              lname = ov_data(ip)%tables%layer_name(int(ll, int64), int(dd, int64))
              if (len_trim(lname) == 0) lname = tables%layer_name(int(ll, int64), int(dd, int64))
              write(drawn_layers(ov_row)%label, '(I0,A,I0)') ll, '/', dd
              if (len_trim(lname) > 0) drawn_layers(ov_row)%label = trim(lname) // '  ' // trim(drawn_layers(ov_row)%label)
           end if
           drawn_layers(ov_row)%label      = trim(drawn_layers(ov_row)%label) // '  [' // trim(ov_data(ip)%alias) // ']'
           drawn_layers(ov_row)%base_index => ov_data(ip)%indices(k)
           drawn_layers(ov_row)%index      => drawn_layers(ov_row)%base_index
           drawn_layers(ov_row)%visible    = ov_data(ip)%visible
           drawn_layers(ov_row)%is_overlay = .true.
           if (.not. ov_data(ip)%indices(k)%is_empty()) then
              total_boxes    = total_boxes    + ov_data(ip)%indices(k)%n_boxes
              total_tree_b   = total_tree_b   + ov_data(ip)%indices(k)%tree_bytes()
              total_chunk_b  = total_chunk_b  + ov_data(ip)%indices(k)%chunk_bytes()
              total_comp_b   = total_comp_b   + ov_data(ip)%indices(k)%memory_bytes()
              total_uncomp_b = total_uncomp_b + ov_data(ip)%indices(k)%uncompressed_bytes()
              global_mbr     = global_mbr     + ov_data(ip)%indices(k)%layer_mbr
           end if
        end do
     end do
  end if
  num_layers = n_total + n_ov_layers
  if (n_curves > 0) then
     j = view_depth                                    ! of the view without --flatten: the cell's own shapes
     if (j < 0 .and. vinfo%hierarchical .and. .not. vinfo%flattened) j = 0
     call viewer_curves_root(trim(vinfo%cell) // c_null_char, int(j, c_int))
     do i = 1, n_total
        if (parse_ld(drawn_layers(i)%name, ll, dd)) drawn_layers(i)%curves = viewer_curves_slot(int(ll, c_int), int(dd, c_int))
     end do
  end if

  if (associated(tiled)) global_mbr = tiled%mbr()
  if (total_comp_b > 0_int64) then
     ratio = real(total_uncomp_b, real64) / real(total_comp_b, real64)
  else
     ratio = 1.0_real64
  end if
  call ReadProcessMemoryUsage(vm_kb, rss_kb)

  write(*,'(A,I0,A,I0,A,F8.3,A)') 'INFO: MAGVIEWER ready: layers=', num_layers, &
       ' total_boxes=', total_boxes, ' load+index=', t_load_s, ' s'
  write(*,'(A,4I12)') 'INFO: Global MBR: ', global_mbr%x1, global_mbr%y1, global_mbr%x2, global_mbr%y2
  write(*,'(A,F8.2,A,F8.2,A,F8.2,A,F8.2,A,F6.2,A)') &
       'INFO: SpatialIndex RAM: uncompressed=', real(total_uncomp_b, real64) / 1048576.0_real64, &
       ' MB | compressed=', real(total_comp_b, real64) / 1048576.0_real64, &
       ' MB (qRTree=', real(total_tree_b, real64) / 1048576.0_real64, &
       ' MB, chunks=', real(total_chunk_b, real64) / 1048576.0_real64, &
       ' MB) | ratio=', ratio, 'x'
  write(*,'(A,F8.2,A,F8.2,A)') 'INFO: Process Memory: VmSize=', real(vm_kb, real64) / 1024.0_real64, &
       ' MB | VmRSS=', real(rss_kb, real64) / 1024.0_real64, ' MB'

  write(*,'(A)') 'INFO: layer list (as shown in the viewer):'
  do i = 1, num_layers
     write(*,'(A,I4,2X,A)') '  ', i, trim(drawn_layers(i)%label)
  end do
  call system_clock(count=t_step1)
  vstats%ui_setup_s = real(t_step1 - t_step0, real64) / real(max(1_int64, clock_rate), real64)

  if (len_trim(errors_path) > 0 .or. len_trim(ps_path) > 0) then
     call system_clock(count=t_step0)
     if (len_trim(errors_path) > 0) call LoadErrorMarkers(trim(errors_path))
     if (len_trim(ps_path) > 0) then
        block
          integer(int32) :: pst
          integer(int64) :: pns
          ! the file's own units: a PostScript point is the unit, so a curve drawn at layout scale
          ! lands on the layout
          call ps_overlay_load(trim(ps_path), 1.0_real64, pst, pns)
          if (pst /= 0) then
             write(*,'(A,A,A,I0)') 'INFO: MAGVIEWER could not read curves from ', trim(ps_path), ', status ', pst
          else
             ps_spans_loaded = pns
             write(*,'(A,I0,A,A)') 'INFO: MAGVIEWER loaded ', pns, ' curve span(s) from ', trim(ps_path)
             if (ps_offset_d /= 0.0_real64) then
                call ps_overlay_set_offset(ps_offset_d, pst)
                ps_offset_on = .true.
                if (pst /= 0) write(*,'(A,F0.4)') 'INFO: MAGVIEWER could not offset the curves by ', ps_offset_d
             end if
             call ps_overlay_report(output_unit)
          end if
        end block
     end if
     call system_clock(count=t_step1)
     vstats%overlays_s = real(t_step1 - t_step0, real64) / real(max(1_int64, clock_rate), real64)
  end if

  ! Load data-lake net list for OASIS (DEF_NETREC): streams top cell only via S_CELL_OFFSET.
  if (vstats%format == 'OASIS') then
     call system_clock(count=t_step0)
     call LoadNets(trim(filename))
     call system_clock(count=t_step1)
     vstats%nets_s = real(t_step1 - t_step0, real64) / real(max(1_int64, clock_rate), real64)
  end if

  call system_clock(count=t_step1)
  vstats%load_s           = t_load_s
  if (vstats%read_s <= 0.0_real64) vstats%read_s = t_load_s
  vstats%n_indexed_layers = n_loaded_layers
  vstats%n_extra_layers   = n_extra
  vstats%n_file_cells     = max(n_cells_total, max(n_table_cells_cnt, vstats%bd%file_cells))
  vstats%n_top_cells      = max(vinfo%n_tops, vstats%bd%file_tops)
  vstats%total_boxes      = total_boxes
  vstats%flat_boxes       = 0_int64
  do i = 1, vinfo%n
     vstats%flat_boxes = vstats%flat_boxes + vinfo%flat(i)
  end do
  vstats%index_mb         = real(total_comp_b,   real64) / 1048576.0_real64
  vstats%uncomp_mb        = real(total_uncomp_b, real64) / 1048576.0_real64
  vstats%tree_mb          = real(total_tree_b,   real64) / 1048576.0_real64
  vstats%chunk_mb         = real(total_chunk_b,  real64) / 1048576.0_real64
  vstats%extent_w_um      = real(max(0_int64, int(global_mbr%x2, int64) - int(global_mbr%x1, int64)), real64) / &
                            max(1.0e-9_real64, vstats%unit_per_um)
  vstats%extent_h_um      = real(max(0_int64, int(global_mbr%y2, int64) - int(global_mbr%y1, int64)), real64) / &
                            max(1.0e-9_real64, vstats%unit_per_um)
  vstats%open_total_s     = real(t_step1 - t_open_begin, real64) / real(max(1_int64, clock_rate), real64)

  if (headless_info) then
     do i = 1, num_layers
        call drawn_layers(i)%chunk_cache%init(K_CSI_DEFAULT_CACHE)
     end do

     ! 1. Full-chip LOD query (quantized R-Tree MBRs only, 0 chunk decompressions)
     call system_clock(count=t_start)
     drawn_layers(1:num_layers)%cache_valid = .false.
     min_span = int(max(1_int64, (int(global_mbr%x2, int64) - int(global_mbr%x1, int64)) / 1400_int64), &
                    kind=K_COORDINATE_KIND)
     call UpdateVisibleLayerCaches(num_layers, drawn_layers, global_mbr, .true., 2, min_span)
     call system_clock(count=t_end)
     t_lod_ms = 1000.0_real64 * real(t_end - t_start, real64) / real(max(1_int64, clock_rate), real64)
     vis_lod = sum([(int(drawn_layers(i)%vbo_count, int64), i = 1, num_layers)])

     ! 2. Full-chip detail query with sub-pixel culling
     call system_clock(count=t_start)
     drawn_layers(1:num_layers)%cache_valid = .false.
     call UpdateVisibleLayerCaches(num_layers, drawn_layers, global_mbr, .false., 2, min_span)
     call system_clock(count=t_end)
     t_full_ms = 1000.0_real64 * real(t_end - t_start, real64) / real(max(1_int64, clock_rate), real64)
     vis_full = sum([(int(drawn_layers(i)%vbo_count, int64), i = 1, num_layers)])

     ! 3. Zoomed-in 1/16th-chip detail query (cold vs warm LRU cache)
     cx = int((int(global_mbr%x1, int64) + int(global_mbr%x2, int64)) / 2_int64, K_COORDINATE_KIND)
     cy = int((int(global_mbr%y1, int64) + int(global_mbr%y2, int64)) / 2_int64, K_COORDINATE_KIND)
     qw = int(max(1_int64, (int(global_mbr%x2, int64) - int(global_mbr%x1, int64)) / 8_int64), K_COORDINATE_KIND)
     qh = int(max(1_int64, (int(global_mbr%y2, int64) - int(global_mbr%y1, int64)) / 8_int64), K_COORDINATE_KIND)
     zoom_view%x1 = cx - qw; zoom_view%x2 = cx + qw
     zoom_view%y1 = cy - qh; zoom_view%y2 = cy + qh

     do i = 1, num_layers
        call drawn_layers(i)%chunk_cache%clear()
     end do
     call system_clock(count=t_start)
     drawn_layers(1:num_layers)%cache_valid = .false.
     call UpdateVisibleLayerCaches(num_layers, drawn_layers, zoom_view, .false., 2, 0_K_COORDINATE_KIND)
     call system_clock(count=t_end)
     t_zoom1_ms = 1000.0_real64 * real(t_end - t_start, real64) / real(max(1_int64, clock_rate), real64)
     vis_zoom1 = sum([(int(drawn_layers(i)%vbo_count, int64), i = 1, num_layers)])

     call system_clock(count=t_start)
     drawn_layers(1:num_layers)%cache_valid = .false.
     call UpdateVisibleLayerCaches(num_layers, drawn_layers, zoom_view, .false., 2, 0_K_COORDINATE_KIND)
     call system_clock(count=t_end)
     t_zoom2_ms = 1000.0_real64 * real(t_end - t_start, real64) / real(max(1_int64, clock_rate), real64)
     vis_zoom2 = sum([(int(drawn_layers(i)%vbo_count, int64), i = 1, num_layers)])

     total_hits   = sum([(drawn_layers(i)%chunk_cache%hits,   i = 1, num_layers)])
     total_misses = sum([(drawn_layers(i)%chunk_cache%misses, i = 1, num_layers)])
     call ReadProcessMemoryUsage(vm_kb, rss_kb)

     write(*,'(A,I0,A,F8.2,A)') 'INFO: Headless LOD full-chip:     quads=', vis_lod,   ' time=', t_lod_ms,   ' ms'
     write(*,'(A,I0,A,F8.2,A)') 'INFO: Headless Detail full-chip:  quads=', vis_full,  ' time=', t_full_ms,  ' ms'
     write(*,'(A,I0,A,F8.2,A)') 'INFO: Headless Zoom 1/16 (cold):  quads=', vis_zoom1, ' time=', t_zoom1_ms, ' ms'
     write(*,'(A,I0,A,F8.2,A)') 'INFO: Headless Zoom 1/16 (warm):  quads=', vis_zoom2, ' time=', t_zoom2_ms, ' ms'
     write(*,'(A,I0,A,I0,A,F8.2,A)') 'INFO: Chunk LRU cache: hits=', total_hits, ' misses=', total_misses, &
          ' | Post-render VmRSS=', real(rss_kb, real64) / 1024.0_real64, ' MB'

     vstats%first_frame_s = vstats%open_total_s + t_full_ms / 1000.0_real64
     vstats%frames        = 1_int64
     vstats%frame_ms(1)   = t_full_ms
     vstats%query_ms(1)   = t_full_ms
     vstats%draw_ms(1)    = 0.0_real64
     vstats%boxes_drawn   = vis_full
     call PrintPerfReport(num_layers, drawn_layers)

     do i = 1, num_layers
        call drawn_layers(i)%destroy()
        if (i <= size(indices)) call indices(i)%destroy()
     end do
     if (is_project .and. n_proj_entries > 1) then
        do ip = 2, n_proj_entries
           if (allocated(ov_data(ip)%indices)) then
              do k = 1, size(ov_data(ip)%indices)
                 call ov_data(ip)%indices(k)%destroy()
              end do
              deallocate(ov_data(ip)%indices)
           end if
           if (allocated(ov_data(ip)%layer_names)) deallocate(ov_data(ip)%layer_names)
           call ov_data(ip)%tables%close()
        end do
     end if
     call CloseNets()
     stop 0
  end if

  vstats%load_s = t_load_s
  if (vstats%read_s <= 0.0_real64) vstats%read_s = t_load_s
  vstats%total_boxes = total_boxes
  vstats%index_mb = real(total_comp_b, real64) / 1048576.0_real64

  call SimpleWindow(num_layers, drawn_layers, 1600.0, 900.0)
  if (.not. reload_req) then
     call tables%close()
     call CloseNets()
  end if

  do i = 1, size(indices)
     call indices(i)%destroy()
  end do
  if (is_project .and. n_proj_entries > 1) then
     do ip = 2, n_proj_entries
        if (allocated(ov_data(ip)%indices)) then
           do k = 1, size(ov_data(ip)%indices)
              call ov_data(ip)%indices(k)%destroy()
           end do
           deallocate(ov_data(ip)%indices)
        end if
        if (allocated(ov_data(ip)%layer_names)) deallocate(ov_data(ip)%layer_names)
        call ov_data(ip)%tables%close()
     end do
  end if
  if (allocated(indices)) deallocate(indices)
  if (allocated(layer_names)) deallocate(layer_names)
  if (allocated(drawn_layers)) deallocate(drawn_layers)
  if (allocated(order)) deallocate(order)
  if (allocated(empty_idx)) deallocate(empty_idx)
  if (allocated(tiled_src)) then
     call tiled_src%close()
     deallocate(tiled_src)
  end if
  placements => null()
  tiled => null()
  if (.not. reload_req) exit reload_loop
  reload_req = .false.
  net_hl_dirty = .true.
  t_open_begin = 0_int64
  call system_clock(count=vstats%t0_ticks)
  vstats%first_frame_s = -1.0_real64
  vstats%frames   = 0_int64
  vstats%probe_s   = 0.0_real64
  vstats%tables_ms = -1.0_real64
  vstats%curves_s  = 0.0_real64
  write(*,'(A,A,A,I0)') 'INFO: reloading cell ', trim(cur_cell), ' depth=', view_depth
  end do reload_loop

contains

  !> One loaded layer (loader index i) into layer-list row ia.
  subroutine fill_row(ia, i)
    integer, intent(in) :: ia, i
    drawn_layers(ia)%name    = trim(layer_names(i))
    drawn_layers(ia)%label   = trim(layer_names(i))
    ! Layer label: OASIS LAYERNAME when present, else layer/datatype (from names like L67_D20).
    if (parse_ld(layer_names(i), ll, dd)) then
       lname = tables%layer_name(int(ll, int64), int(dd, int64))
       write(drawn_layers(ia)%label, '(I0,A,I0)') ll, '/', dd
       if (len_trim(lname) > 0) drawn_layers(ia)%label = trim(lname) // '  ' // trim(drawn_layers(ia)%label)
    else if (trim(layer_names(i)) == 'INSTANCES') then
       drawn_layers(ia)%label = 'placements (outlines)'
       drawn_layers(ia)%outline_only = .true.
    end if
    drawn_layers(ia)%base_index => indices(i)
    drawn_layers(ia)%index      => drawn_layers(ia)%base_index
    drawn_layers(ia)%visible    = .true.
    if (associated(tiled)) then
       sl = tiled%layer(i)
       total_boxes = total_boxes + sl%count
    else if (.not. indices(i)%is_empty()) then
       total_boxes    = total_boxes    + indices(i)%n_boxes
       total_tree_b   = total_tree_b   + indices(i)%tree_bytes()
       total_chunk_b  = total_chunk_b  + indices(i)%chunk_bytes()
       total_comp_b   = total_comp_b   + indices(i)%memory_bytes()
       total_uncomp_b = total_uncomp_b + indices(i)%uncompressed_bytes()
       global_mbr     = global_mbr     + indices(i)%layer_mbr
    end if
  end subroutine fill_row

  !> Loader index of layer l/d, 0 when it was not loaded.
  integer function layer_index_of(l, d)
    integer, intent(in) :: l, d
    integer :: m, l2, d2
    layer_index_of = 0
    do m = 1, n_total - n_extra
       if (m > size(layer_names)) exit
       if (parse_ld(layer_names(m), l2, d2)) then
          if (l2 == l .and. d2 == d) then
             layer_index_of = m
             return
          end if
       end if
    end do
  end function layer_index_of

  !> The m-th summary layer that has no loaded layer (hierarchy-only layer).
  subroutine extra_layer(m, l, d)
    integer, intent(in)  :: m
    integer, intent(out) :: l, d
    integer :: q, c
    c = 0; l = -1; d = -1
    do q = 1, vinfo%n
       if (layer_index_of(vinfo%layer(q), vinfo%dtype(q)) /= 0) cycle
       c = c + 1
       if (c == m) then
          l = vinfo%layer(q); d = vinfo%dtype(q)
          return
       end if
    end do
  end subroutine extra_layer

  !> Sort key of a row candidate: loaded layers 1..n_loaded, extras after.
  subroutine row_key(r, l, d)
    integer, intent(in)  :: r
    integer, intent(out) :: l, d
    if (r > n_total - n_extra) then
       call extra_layer(r - (n_total - n_extra), l, d)
    else if (.not. parse_ld(layer_names(r), l, d)) then
       l = huge(1); d = huge(1)          ! INSTANCES and unnamed layers last
    end if
  end subroutine row_key

  logical function row_before(ra, rb)
    integer, intent(in) :: ra, rb
    integer :: la, da, lb, db
    call row_key(ra, la, da)
    call row_key(rb, lb, db)
    row_before = la < lb .or. (la == lb .and. da < db)
  end function row_before

  !> Layer and datatype from a loader layer name such as "L67_D20" (or "67/20", "67:20").
  logical function parse_ld(nm, l, d)
    character(len=*), intent(in) :: nm
    integer, intent(out) :: l, d
    integer :: p, q, ios
    character(len=64) :: t
    parse_ld = .false.; l = -1; d = -1
    t = adjustl(nm)
    if (t(1:1) == 'L') then
       p = index(t, '_D')
       if (p <= 2) return
       read(t(2:p-1), *, iostat=ios) l; if (ios /= 0) return
       read(t(p+2:), *, iostat=ios) d; if (ios /= 0) return
    else
       q = scan(t, '/:')
       if (q <= 1) return
       read(t(1:q-1), *, iostat=ios) l; if (ios /= 0) return
       read(t(q+1:), *, iostat=ios) d; if (ios /= 0) return
    end if
    parse_ld = (l >= 0 .and. d >= 0)
  end function parse_ld

  subroutine BuildCellListFromHandle(fh)
    type(c_ptr), intent(in) :: fh
    type(c_ptr) :: pn
    integer(c_int) :: nc, nt
    integer :: i, j, topi
    character(len=256) :: nm
    integer, allocatable :: top_idx(:)
    logical, allocatable :: seen(:)

    have_cell_list = .false.; n_cells_total = 0; n_cell_disp = 0
    if (allocated(cell_list)) deallocate(cell_list)
    if (allocated(cell_disp)) deallocate(cell_disp)
    if (allocated(cell_disp_idx)) deallocate(cell_disp_idx)
    if (allocated(cell_disp_depth)) deallocate(cell_disp_depth)

    if (.not. c_associated(fh)) return
    if (ldb_is_hierarchical_c(fh) == 0_c_int) return
    nc = ldb_cell_count_c(fh)
    nt = ldb_top_cell_count_c(fh)
    if (nc <= 0) return
    allocate(cell_list(nc))
    do i=1,nc
       pn = ldb_cell_name_c(fh, int(i-1,c_int))
       cell_list(i) = cstr_ptr(pn)
    end do
    n_cells_total = nc
    allocate(top_idx(max(1,nt))); top_idx=0
    do i=1,nt
       pn = ldb_top_cell_name_c(fh, int(i-1,c_int))
       nm = cstr_ptr(pn)
       do j=1,nc
          if (trim(cell_list(j)) == trim(nm)) then; top_idx(i)=j; exit; end if
       end do
    end do
    allocate(cell_disp(max(1,nc*4)), cell_disp_idx(max(1,nc*4)), cell_disp_depth(max(1,nc*4)))
    allocate(seen(nc)); seen=.false.
    n_cell_disp = 0
    do i=1,max(1,nt)
       topi = top_idx(i); if (topi <= 0) cycle
       call dfs_cell(topi, 0, fh, nc, seen)
    end do
    do i=1,nc
       if (.not. seen(i)) call dfs_cell(i, 0, fh, nc, seen)
    end do
    have_cell_list = n_cell_disp > 0
  end subroutine BuildCellListFromHandle

  recursive subroutine dfs_cell(ci, depth, fh, nc, seen)
    integer, intent(in) :: ci, depth, nc
    type(c_ptr), intent(in) :: fh
    logical, intent(inout) :: seen(:)
    integer :: r, nr2, c2, jj
    character(len=256) :: rn
    type(c_ptr) :: pr2
    if (ci < 1 .or. ci > nc) return
    if (n_cell_disp >= size(cell_disp_idx)) return
    n_cell_disp = n_cell_disp + 1
    cell_disp_idx(n_cell_disp) = ci
    cell_disp_depth(n_cell_disp) = depth
    if (seen(ci)) then
       cell_disp(n_cell_disp) = repeat('  ', min(depth,20))//'+ '//trim(cell_list(ci))//'  (*)'
       return
    end if
    seen(ci) = .true.
    if (depth == 0) then
       cell_disp(n_cell_disp) = trim(cell_list(ci))//'  [TOP]'
    else
       cell_disp(n_cell_disp) = repeat('  ', min(depth,20))//'+ '//trim(cell_list(ci))
    end if
    nr2 = int(ldb_cell_ref_count_c(fh, int(ci-1,c_int)))
    do r=0,nr2-1
       pr2 = ldb_cell_ref_name_c(fh, int(ci-1,c_int), int(r,c_int))
       rn = cstr_ptr(pr2)
       c2 = 0
       do jj=1,nc
          if (trim(cell_list(jj)) == trim(rn)) then; c2=jj; exit; end if
       end do
       if (c2 > 0) call dfs_cell(c2, depth+1, fh, nc, seen)
    end do
  end subroutine dfs_cell

  function cstr_ptr(p) result(s)
    type(c_ptr), intent(in) :: p
    character(len=256) :: s
    character(kind=c_char), pointer :: ca(:)
    integer :: i,n
    s = ''
    if (.not. c_associated(p)) return
    call c_f_pointer(p, ca, [256])
    n = 0
    do i=1,256
       if (ca(i) == c_null_char) exit
       n = i
    end do
    do i=1,n
       s(i:i) = ca(i)
    end do
  end function cstr_ptr

end program magviewer
