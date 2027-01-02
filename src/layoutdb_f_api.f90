! Fortran ISO_C_BINDING interface to src/db layoutdb (GDSII/OASIS reader)
module layoutdb_f_api
  use iso_c_binding
  implicit none

  integer(c_int), parameter :: LDB_OPEN_DEFAULT_F    = 0
  integer(c_int), parameter :: LDB_OPEN_STRICT_F     = 1
  integer(c_int), parameter :: LDB_OPEN_PROPERTY_F   = 2
  integer(c_int), parameter :: LDB_OPEN_LOW_MEMORY_F = 4
  integer(c_int), parameter :: LDB_OPEN_SHAPES_F     = 8
  integer(c_int), parameter :: LDB_OPEN_GEOMETRY_ONLY_F = 16   !> boxes + placements only

  type, bind(C) :: ldb_extent_c
     integer(c_int64_t) :: xmin, ymin, xmax, ymax
     integer(c_int)     :: valid
  end type ldb_extent_c

  type, bind(C) :: ldb_open_opts_c_t
     integer(c_int32_t) :: flags
     integer(c_int64_t) :: large_cell_box_threshold
  end type ldb_open_opts_c_t

  interface
     function ldb_open_c(path, errbuf, errbuf_sz) bind(C, name="ldb_open")
       import :: c_ptr, c_char, c_size_t
       type(c_ptr) :: ldb_open_c
       character(kind=c_char), dimension(*), intent(in) :: path
       character(kind=c_char), dimension(*), intent(inout) :: errbuf
       integer(c_size_t), value :: errbuf_sz
     end function ldb_open_c

     function ldb_open_opts_c(path, opts, errbuf, errbuf_sz) bind(C, name="ldb_open_opts")
       import :: c_ptr, c_char, c_size_t, ldb_open_opts_c_t
       type(c_ptr) :: ldb_open_opts_c
       character(kind=c_char), dimension(*), intent(in) :: path
       type(ldb_open_opts_c_t), intent(in) :: opts
       character(kind=c_char), dimension(*), intent(inout) :: errbuf
       integer(c_size_t), value :: errbuf_sz
     end function ldb_open_opts_c

     subroutine ldb_close_c(f) bind(C, name="ldb_close")
       import :: c_ptr
       type(c_ptr), value :: f
     end subroutine ldb_close_c

     !> hand a loaded file to the hierarchical operations instead of closing it (layoutdb.h)
     subroutine ldb_hier_adopt_want_c(on) bind(C, name="ldb_hier_adopt_want")
       import :: c_int
       integer(c_int), value :: on
     end subroutine ldb_hier_adopt_want_c

     function ldb_hier_adopt_ok_c(f) bind(C, name="ldb_hier_adopt_ok")
       import :: c_ptr, c_int
       integer(c_int) :: ldb_hier_adopt_ok_c
       type(c_ptr), value :: f
     end function ldb_hier_adopt_ok_c

     subroutine ldb_hier_adopt_c(f) bind(C, name="ldb_hier_adopt")
       import :: c_ptr
       type(c_ptr), value :: f
     end subroutine ldb_hier_adopt_c

     function ldb_format_c(f) bind(C, name="ldb_format")
       import :: c_ptr, c_int
       integer(c_int) :: ldb_format_c
       type(c_ptr), value :: f
     end function ldb_format_c

     function ldb_is_strict_c(f) bind(C, name="ldb_is_strict")
       import :: c_ptr, c_int
       integer(c_int) :: ldb_is_strict_c
       type(c_ptr), value :: f
     end function ldb_is_strict_c

     function ldb_memory_bytes_c(f) bind(C, name="ldb_memory_bytes")
       import :: c_ptr, c_size_t
       integer(c_size_t) :: ldb_memory_bytes_c
       type(c_ptr), value :: f
     end function ldb_memory_bytes_c

     function ldb_str_pool_stats_c(f, out_strings, out_nodes) bind(C, name="ldb_str_pool_stats")
       import :: c_ptr, c_size_t
       integer(c_size_t) :: ldb_str_pool_stats_c
       type(c_ptr), value :: f
       integer(c_size_t), intent(out) :: out_strings, out_nodes
     end function ldb_str_pool_stats_c

     function ldb_peak_rss_bytes_c() bind(C, name="ldb_peak_rss_bytes")
       import :: c_size_t
       integer(c_size_t) :: ldb_peak_rss_bytes_c
     end function ldb_peak_rss_bytes_c

     function ldb_iterate_boxes_c(f, cb, ud) bind(C, name="ldb_iterate_boxes")
       import :: c_ptr, c_funptr, c_int
       integer(c_int) :: ldb_iterate_boxes_c
       type(c_ptr), value :: f
       type(c_funptr), value :: cb
       type(c_ptr), value :: ud
     end function ldb_iterate_boxes_c

     function ldb_stream_batches_c(path, cb, ud, errbuf, errsz) bind(C, name="ldb_stream_batches")
       import :: c_ptr, c_funptr, c_int, c_char, c_size_t
       integer(c_int) :: ldb_stream_batches_c
       character(kind=c_char), intent(in) :: path(*)
       type(c_funptr), value :: cb
       type(c_ptr), value :: ud
       character(kind=c_char) :: errbuf(*)
       integer(c_size_t), value :: errsz
     end function ldb_stream_batches_c

     function ldb_print_hierarchy_c(f, out_fp) bind(C, name="ldb_print_hierarchy")
       import :: c_ptr, c_int
       integer(c_int) :: ldb_print_hierarchy_c
       type(c_ptr), value :: f
       type(c_ptr), value :: out_fp
     end function ldb_print_hierarchy_c

     function ldb_print_propnames_c(f, out_fp) bind(C, name="ldb_print_propnames")
       import :: c_ptr, c_int
       integer(c_int) :: ldb_print_propnames_c
       type(c_ptr), value :: f
       type(c_ptr), value :: out_fp
     end function ldb_print_propnames_c

     function ldb_attach_library_c(f, lib) bind(C, name="ldb_attach_library")
       import :: c_ptr, c_int
       integer(c_int) :: ldb_attach_library_c
       type(c_ptr), value :: f
       type(c_ptr), value :: lib
     end function ldb_attach_library_c

     function ldb_iterate_boxes_hier_c(f, top_cell, depth, cb, ud) bind(C, name="ldb_iterate_boxes_hier")
       import :: c_ptr, c_funptr, c_int, c_char
       integer(c_int) :: ldb_iterate_boxes_hier_c
       type(c_ptr), value :: f
       character(kind=c_char), dimension(*), intent(in) :: top_cell
       integer(c_int), value :: depth
       type(c_funptr), value :: cb
       type(c_ptr), value :: ud
     end function ldb_iterate_boxes_hier_c

     subroutine ldb_hier_reject_layer_c(f, layer, datatype) bind(C, name="ldb_hier_reject_layer")
       import :: c_ptr, c_int
       type(c_ptr), value :: f
       integer(c_int), value :: layer, datatype
     end subroutine ldb_hier_reject_layer_c

     function ldb_extent_whole_hier_c(f, top_cell, out_ext) bind(C, name="ldb_extent_whole_hier")
       import :: c_ptr, c_int, c_char, ldb_extent_c
       integer(c_int) :: ldb_extent_whole_hier_c
       type(c_ptr), value :: f
       character(kind=c_char), dimension(*), intent(in) :: top_cell
       type(ldb_extent_c), intent(out) :: out_ext
     end function ldb_extent_whole_hier_c

     function ldb_top_cell_count_c(f) bind(C, name="ldb_top_cell_count")
       import :: c_ptr, c_int
       integer(c_int) :: ldb_top_cell_count_c
       type(c_ptr), value :: f
     end function ldb_top_cell_count_c

     function ldb_top_cell_name_c(f, i) bind(C, name="ldb_top_cell_name")
       import :: c_ptr, c_int
       type(c_ptr) :: ldb_top_cell_name_c
       type(c_ptr), value :: f
       integer(c_int), value :: i
     end function ldb_top_cell_name_c

     function ldb_cell_count_c(f) bind(C, name="ldb_cell_count")
       import :: c_ptr, c_int
       integer(c_int) :: ldb_cell_count_c
       type(c_ptr), value :: f
     end function ldb_cell_count_c

     function ldb_cell_name_c(f, i) bind(C, name="ldb_cell_name")
       import :: c_ptr, c_int
       type(c_ptr) :: ldb_cell_name_c
       type(c_ptr), value :: f
       integer(c_int), value :: i
     end function ldb_cell_name_c

     function ldb_cell_ref_count_c(f, i) bind(C, name="ldb_cell_ref_count")
       import :: c_ptr, c_int
       integer(c_int) :: ldb_cell_ref_count_c
       type(c_ptr), value :: f
       integer(c_int), value :: i
     end function ldb_cell_ref_count_c

     function ldb_cell_ref_name_c(f, i, j) bind(C, name="ldb_cell_ref_name")
       import :: c_ptr, c_int
       type(c_ptr) :: ldb_cell_ref_name_c
       type(c_ptr), value :: f
       integer(c_int), value :: i, j
     end function ldb_cell_ref_name_c

     function ldb_is_hierarchical_c(f) bind(C, name="ldb_is_hierarchical")
       import :: c_ptr, c_int
       integer(c_int) :: ldb_is_hierarchical_c
       type(c_ptr), value :: f
     end function ldb_is_hierarchical_c

     function ldb_iterate_cell_view_c(f, cell, cb, ud) bind(C, name="ldb_iterate_cell_view")
       import :: c_ptr, c_funptr, c_int, c_char
       integer(c_int) :: ldb_iterate_cell_view_c
       type(c_ptr), value :: f
       character(kind=c_char), dimension(*), intent(in) :: cell
       type(c_funptr), value :: cb
       type(c_ptr), value :: ud
     end function ldb_iterate_cell_view_c

     function ldb_layer_summary_hier_c(f, cell, cb, ud) bind(C, name="ldb_layer_summary_hier")
       import :: c_ptr, c_funptr, c_int, c_char
       integer(c_int) :: ldb_layer_summary_hier_c
       type(c_ptr), value :: f
       character(kind=c_char), dimension(*), intent(in) :: cell
       type(c_funptr), value :: cb
       type(c_ptr), value :: ud
     end function ldb_layer_summary_hier_c

     function ldb_cell_placements_c(f, cell) bind(C, name="ldb_cell_placements")
       import :: c_ptr, c_char, c_int64_t
       integer(c_int64_t) :: ldb_cell_placements_c
       type(c_ptr), value :: f
       character(kind=c_char), dimension(*), intent(in) :: cell
     end function ldb_cell_placements_c

     !> Layer-major flatten plan (db/layoutdb_hier.h, db/layoutdb_flatplan.cpp)
     function ldb_flat_plan_create_c(f, top_cell, consume, consumed) bind(C, name="ldb_flat_plan_create")
       import :: c_ptr, c_char, c_int
       type(c_ptr) :: ldb_flat_plan_create_c
       type(c_ptr), value :: f
       character(kind=c_char), dimension(*), intent(in) :: top_cell
       integer(c_int), value :: consume
       integer(c_int), intent(out) :: consumed
     end function ldb_flat_plan_create_c

     function ldb_flat_plan_nlayers_c(p) bind(C, name="ldb_flat_plan_nlayers")
       import :: c_ptr, c_int
       integer(c_int) :: ldb_flat_plan_nlayers_c
       type(c_ptr), value :: p
     end function ldb_flat_plan_nlayers_c

     function ldb_flat_plan_layer_c(p, i, layer, datatype, nboxes) bind(C, name="ldb_flat_plan_layer")
       import :: c_ptr, c_int, c_int64_t
       integer(c_int) :: ldb_flat_plan_layer_c
       type(c_ptr), value :: p
       integer(c_int), value :: i
       integer(c_int), intent(out) :: layer, datatype
       integer(c_int64_t), intent(out) :: nboxes
     end function ldb_flat_plan_layer_c

     function ldb_flat_plan_fill_i32_c(p, i, dst, n, ext, bad) bind(C, name="ldb_flat_plan_fill_i32")
       import :: c_ptr, c_int, c_int64_t
       integer(c_int) :: ldb_flat_plan_fill_i32_c
       type(c_ptr), value :: p
       integer(c_int), value :: i
       type(c_ptr), value :: dst
       integer(c_int64_t), value :: n
       integer(c_int64_t), intent(out) :: ext(4), bad(5)
     end function ldb_flat_plan_fill_i32_c

     subroutine ldb_flat_plan_free_c(p) bind(C, name="ldb_flat_plan_free")
       import :: c_ptr
       type(c_ptr), value :: p
     end subroutine ldb_flat_plan_free_c

     function ldb_last_error_c() bind(C, name="ldb_last_error")
       import :: c_ptr
       type(c_ptr) :: ldb_last_error_c
     end function ldb_last_error_c

     function ldb_iterate_placements_c(f, cell, cb, ud) bind(C, name="ldb_iterate_placements")
       import :: c_ptr, c_funptr, c_int, c_char
       integer(c_int) :: ldb_iterate_placements_c
       type(c_ptr), value :: f
       character(kind=c_char), dimension(*), intent(in) :: cell
       type(c_funptr), value :: cb
       type(c_ptr), value :: ud
     end function ldb_iterate_placements_c

     function ldb_hierbool_file_c(in_path, out_path, op, a_layer, a_dt, b_layer, b_dt, out_layer, out_dt, errbuf, errbuf_sz) &
          bind(C, name="ldb_hierbool_file")
       import :: c_int, c_char, c_size_t
       integer(c_int) :: ldb_hierbool_file_c
       character(kind=c_char), dimension(*), intent(in) :: in_path, out_path, op
       integer(c_int), value :: a_layer, a_dt, b_layer, b_dt, out_layer, out_dt
       character(kind=c_char), dimension(*), intent(inout) :: errbuf
       integer(c_size_t), value :: errbuf_sz
     end function ldb_hierbool_file_c
  end interface

  interface
     !> database units per micron of a GDSII/OASIS file; nonzero result: cannot tell
     integer(c_int32_t) function fdef_layout_dbu( path, dbu ) bind(C, name='fdef_layout_dbu')
       use, intrinsic :: iso_c_binding, only: c_int32_t, c_char, c_double
       character(kind=c_char), intent(in) :: path(*)
       real(c_double), intent(out) :: dbu
     end function fdef_layout_dbu

     !> a GDSII/OASIS file as OASIS with to_dbu database units per micron; 2: not exact, fit = a unit that is
     integer(c_int) function ldb_rescale_to_oasis_c( in_path, out_path, to_dbu, fit, errbuf, errsz ) &
          bind(C, name='ldb_rescale_to_oasis')
       use, intrinsic :: iso_c_binding, only: c_int, c_int64_t, c_char, c_size_t
       character(kind=c_char), intent(in) :: in_path(*), out_path(*)
       integer(c_int64_t), value :: to_dbu
       integer(c_int64_t), intent(out) :: fit
       character(kind=c_char), intent(inout) :: errbuf(*)
       integer(c_size_t), value :: errsz
     end function ldb_rescale_to_oasis_c
  end interface

end module layoutdb_f_api
