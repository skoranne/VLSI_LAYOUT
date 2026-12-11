! File   : drc_sky130.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: sky130 periphery BEOL DRC for MAGPARSER (`exec drc`), a thin Fortran front end of the
!          C++ engine src/db/drc_engine.cpp (checks in drc_checks.cpp), whose target is the
!          observable behaviour of the open_pdks sky130A_mr.drc deck rule by rule (per-rule counts
!          and edge pairs identical, validated black-box by src/regress/drc/run_drc.py; rule table
!          in src/db/DRC_SKY130.md).
!
!   exec drc <db> [rules=sky130] [source=file|layers] [only=m1.2,via.4a] [markers=out.oas]
!                 [csv=out.csv] [threads=N] [quiet=1] [assert_violations=N] [layer=gds ...]
!
! source=file (default when the design was read from a GDSII/OASIS file): the engine reads the
!   file itself (flat, raw polygons kept as polygons), i.e. the shapes the reference deck sees.
! source=layers: the boxes of the MAGPARSER layers <db>:<gds> are checked instead (a CTR-derived
!   layer can be mapped in with e.g. met1=99:0). Polygons arrive as boxes here, so rules that
!   depend on the original input shapes can differ slightly from source=file.
module DRCSky130Module
  use iso_c_binding, only: c_char, c_int32_t, c_int64_t, c_double, c_null_char
  use iso_fortran_env, only: int64
  implicit none
  private
  public :: DRC_NLAYER, DRC_LAYER_NAME, DRC_LAYER_GDS, DrcParams, DrcParseArgs, DrcUsage
  public :: fdrc_create, fdrc_add_boxes, fdrc_load_file, fdrc_run, fdrc_destroy

  integer, parameter :: DRC_NLAYER = 13
  character(len=9), parameter :: DRC_LAYER_NAME(DRC_NLAYER) = [character(len=9) :: 'li1', 'licon', 'mcon', &
       'met1', 'via', 'met2', 'via2', 'met3', 'via3', 'met4', 'via4', 'met5', 'areaid_ce']
  character(len=5), parameter :: DRC_LAYER_GDS(DRC_NLAYER) = [character(len=5) :: '67:20', '66:44', '67:44', &
       '68:20', '68:44', '69:20', '69:44', '70:20', '70:44', '71:20', '71:44', '72:20', '81:2']

  type :: DrcParams
     character(len=:), allocatable :: source       ! 'file' | 'layers' | '' (auto)
     character(len=:), allocatable :: opts         ! passed to drc_run (markers=, csv=, only=, ...)
     integer(int64) :: assert_violations = -1
  end type DrcParams

  interface
     integer(c_int64_t) function fdrc_create( dbu_um ) bind(C, name='fdrc_create')
       import :: c_int64_t, c_double
       real(c_double), value :: dbu_um
     end function fdrc_create
     subroutine fdrc_add_boxes( h, layer, xyxy, n ) bind(C, name='fdrc_add_boxes')
       import :: c_int64_t, c_char, c_int32_t
       integer(c_int64_t), value :: h
       character(kind=c_char), intent(in) :: layer(*)
       integer(c_int32_t), intent(in) :: xyxy(*)
       integer(c_int64_t), value :: n
     end subroutine fdrc_add_boxes
     integer(c_int64_t) function fdrc_load_file( h, path ) bind(C, name='fdrc_load_file')
       import :: c_int64_t, c_char
       integer(c_int64_t), value :: h
       character(kind=c_char), intent(in) :: path(*)
     end function fdrc_load_file
     integer(c_int64_t) function fdrc_run( h, opts ) bind(C, name='fdrc_run')
       import :: c_int64_t, c_char
       integer(c_int64_t), value :: h
       character(kind=c_char), intent(in) :: opts(*)
     end function fdrc_run
     subroutine fdrc_destroy( h ) bind(C, name='fdrc_destroy')
       import :: c_int64_t
       integer(c_int64_t), value :: h
     end subroutine fdrc_destroy
  end interface

contains

  subroutine DrcUsage()
    write(*,'(A)') 'usage: exec drc <db> [rules=sky130] [source=file|layers] [only=id,...] [markers=out.oas]'
    write(*,'(A)') '                [csv=out.csv] [threads=N] [mem_mb=1024] [quiet=1] [assert_violations=N] [<layer>=<gds> ...]'
    write(*,'(A)') '  layers: li1 licon mcon met1 via met2 via2 met3 via3 met4 via4 met5 areaid_ce'
  end subroutine DrcUsage

  !> parse the key=value words after <db>; layer overrides (met1=99:0) go to gds(:)
  subroutine DrcParseArgs( args, p, gds, status, msg )
    character(len=*), intent(in) :: args
    type(DrcParams), intent(out) :: p
    character(len=32), intent(inout) :: gds(DRC_NLAYER)
    integer, intent(out) :: status
    character(len=:), allocatable, intent(out) :: msg
    character(len=:), allocatable :: rest, w, k, v
    integer :: sp, eq, l, ios
    logical :: hit
    status = 0
    msg = ''
    p%source = ''
    p%opts = ''
    rest = trim(adjustl(args))
    do while( len_trim(rest) > 0 )
       sp = index( rest, ' ' )
       if( sp == 0 ) sp = len(rest) + 1
       w = rest(1:sp-1)
       rest = trim(adjustl(rest(min(sp, len(rest)+1):)))
       eq = index( w, '=' )
       if( eq <= 1 ) then
          status = 1
          msg = 'exec drc: expected key=value, got '//w
          return
       end if
       k = w(1:eq-1)
       v = w(eq+1:)
       select case (k)
       case ('rules')
          if( v /= 'sky130' .and. v /= 'sky130A' ) then
             status = 1
             msg = 'exec drc: only rules=sky130 is available'
             return
          end if
       case ('source')
          if( v /= 'file' .and. v /= 'layers' ) then
             status = 1
             msg = 'exec drc: source must be file or layers'
             return
          end if
          p%source = v
       case ('assert_violations')
          read(v, *, iostat=ios) p%assert_violations
          if( ios /= 0 ) then
             status = 1
             msg = 'exec drc: bad assert_violations value '//v
             return
          end if
       case ('markers', 'csv', 'only', 'threads', 'quiet', 'mem_mb')
          p%opts = p%opts//' '//k//'='//v
       case default
          hit = .false.
          do l = 1, DRC_NLAYER
             if( k == trim(DRC_LAYER_NAME(l)) ) then
                gds(l) = v
                hit = .true.
             end if
          end do
          if( .not. hit ) then
             status = 1
             msg = 'exec drc: unknown key '//k
             return
          end if
       end select
    end do
  end subroutine DrcParseArgs

end module DRCSky130Module
