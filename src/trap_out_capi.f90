! File   : trap_out_capi.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: The one Fortran declaration of the ldb_trapset_* C API (db/trap_out.cpp): canonical
!          trapezoid set -> exact polygons, boundary loops and per-polygon measures. The
!          trapezoids are passed as type(Trapezoid), which is bind(c) and matches the C++
!          struct Trap { int32_t y1, y2; Side l, r; } that the C side reads (const int32_t*).
!          (Before this module, trap_morph, trap_pred, trap_pnum and anyangle_ops each declared
!          their own copies, with two different types for the record argument.)
module TrapOutCapiModule
  use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_int8_t, c_int64_t, c_double
  use TrapezoidModule, only: Trapezoid
  implicit none
  private
  public :: ldb_trapset_polys_part
  public :: ldb_trapset_polys, ldb_trapset_polys_count, ldb_trapset_polys_get, ldb_trapset_polys_free
  public :: ldb_trapset_loops, ldb_trapset_loops_poly_off, ldb_trapset_measure

  interface
     !> Hole-free (keyhole-bridged) exact lattice polygons of n canonical trapezoids.
     !> stats(1:8): stats(7) = anomalies.
     function ldb_trapset_polys(n, rec, stats) result(h) bind(c, name='ldb_trapset_polys')
       import :: c_ptr, c_int64_t, Trapezoid
       integer(c_int64_t), value :: n
       type(Trapezoid), intent(in) :: rec(*)
       integer(c_int64_t), intent(out) :: stats(*)
       type(c_ptr) :: h
     end function ldb_trapset_polys
     !> The polygons of a part of a set; open(i) = 1 for the trapezoids of polygons that go on
     !> outside the part, which are left out. threads: 0 = all.
     function ldb_trapset_polys_part(n, rec, stats, threads, open) result(h) bind(c, name='ldb_trapset_polys_part')
       import :: c_ptr, c_int, c_int8_t, c_int64_t, Trapezoid
       integer(c_int64_t), value :: n
       type(Trapezoid), intent(in) :: rec(*)
       integer(c_int64_t), intent(out) :: stats(*)
       integer(c_int), value :: threads
       integer(c_int8_t), intent(out) :: open(*)
       type(c_ptr) :: h
     end function ldb_trapset_polys_part
     !> Unbridged oriented boundary loops (outer CCW, holes CW) of the PNUM polygons lab(1:n).
     function ldb_trapset_loops(n, rec, lab, np, stats) result(h) bind(c, name='ldb_trapset_loops')
       import :: c_ptr, c_int64_t, Trapezoid
       integer(c_int64_t), value :: n, np
       type(Trapezoid), intent(in) :: rec(*)
       integer(c_int64_t), intent(in) :: lab(*)
       integer(c_int64_t), intent(out) :: stats(*)
       type(c_ptr) :: h
     end function ldb_trapset_loops
     !> Loop offsets per polygon of a ldb_trapset_loops result (np + 1 entries).
     subroutine ldb_trapset_loops_poly_off(h, poff) bind(c, name='ldb_trapset_loops_poly_off')
       import :: c_ptr, c_int64_t
       type(c_ptr), value :: h
       integer(c_int64_t), intent(out) :: poff(*)
     end subroutine ldb_trapset_loops_poly_off
     function ldb_trapset_polys_count(h, nvert) result(n) bind(c, name='ldb_trapset_polys_count')
       import :: c_ptr, c_int64_t
       type(c_ptr), value :: h
       integer(c_int64_t), intent(out) :: nvert
       integer(c_int64_t) :: n
     end function ldb_trapset_polys_count
     subroutine ldb_trapset_polys_get(h, poff, xs, ys) bind(c, name='ldb_trapset_polys_get')
       import :: c_ptr, c_int64_t
       type(c_ptr), value :: h
       integer(c_int64_t), intent(out) :: poff(*), xs(*), ys(*)
     end subroutine ldb_trapset_polys_get
     subroutine ldb_trapset_polys_free(h) bind(c, name='ldb_trapset_polys_free')
       import :: c_ptr
       type(c_ptr), value :: h
     end subroutine ldb_trapset_polys_free
     !> Per-polygon vertices, holes (-1: failed), perimeter; stats(1) = anomalies; rc 0 = ok.
     function ldb_trapset_measure(n, rec, lab, np, nvert, holes, perim, stats) result(rc) &
          bind(c, name='ldb_trapset_measure')
       import :: c_int, c_int64_t, c_double, Trapezoid
       integer(c_int64_t), value :: n, np
       type(Trapezoid), intent(in) :: rec(*)
       integer(c_int64_t), intent(in) :: lab(*)
       integer(c_int64_t), intent(out) :: nvert(*), holes(*)
       real(c_double), intent(out) :: perim(*)
       integer(c_int64_t), intent(out) :: stats(*)
       integer(c_int) :: rc
     end function ldb_trapset_measure
  end interface

end module TrapOutCapiModule
