!===============================================================================
! MAG_PARSER - Magic VLSI Layout File Parser
!===============================================================================
!
! This program serves as a specialized parser for Magic VLSI layout files,
! process ".mag" format files used in VLSI design.
!
! parser reads Magic layout files and extracts geometric information
! about circuit components, including their coordinates, dimensions, and
! hierarchical relationships within the layout.
!
! Key Features:
!   - Parses Magic ".mag" files with standard Magic layout format
!   - Supports hierarchical layout structures
!   - Extracts geometric data for circuit components
!   - Handles Magic-specific syntax and formatting conventions
!   - Provides error handling for malformed input files
!
! File Format Support:
!   - Input file: INV.mag (Magic layout file)
!   - Output: Geometry data extraction and processing
!
! Usage:
!   MAGPARSER.exe <control.ctr> <max_layers> [--flat|--hier]
!   - Execution is HIERARCHICAL by default (OASIS designs: Booleans, POLY_* selectors and
!     predicates, DIM_* checks run on the cell hierarchy, falling back to flat when ineligible).
!   - --flat (or MAGPARSER_EXECUTION=flat, or `var execution flat` in the CTR) forces flat.
!
! Dependencies:
!   - MagicVLSILayoutParser module (contains parseMagicLayoutFile subroutine)
!
! Author: Sandeep Koranne and Qwen3-Coder running on GB10 Blackwell DGX Spark
! Date: October 2025
! Version: 1.0
!
!===============================================================================

! program mag_parser
!   use MagicVLSILayoutParser
!   implicit none  
!   ! Modern Fort parser for INV.mag file format
!   call parseMagicLayoutFile("INV.mag",10)
! end program mag_parser

!=====================================================================
!  mag_parser.f90
!  Simple driver that calls the MagicVLSILayoutParser module.
!  It accepts the input file name and the maximum number of layers
!  as command‑line arguments.
!=====================================================================
program mag_parser
  use MagicVLSILayoutParser               ! <-- your parser module
  use DesignModule
  use ControlModule
  use CommonModule, only: profiling_enabled
  use ProfilerModule
  use DeviceRegistryModule, only: DevicePrintStats
  use version_mod, only: commit_hash
  use RPCServerModule, only: RPCServe
  implicit none

  !-----------------------------------------------------------------
  !  Local variables
  !-----------------------------------------------------------------
  character(len=256)            :: filename      ! name of the .mag file
  integer                       :: maxLayers     ! maximum layer count
  integer                       :: narg          ! # of arguments on the command line
  integer                       :: iostat        ! I/O status for reading the integer argument
  character(len=256)            :: arg_string    ! temporary buffer for the 2nd argument
  character(len=*), parameter   :: default_file = "INV.mag"
  integer,          parameter   :: default_max  = 10
  interface
     subroutine magparser_heap_policy() bind(c, name='magparser_heap_policy')   !> heap_policy.c
     end subroutine magparser_heap_policy
  end interface
  call magparser_heap_policy()
  write(*,*) 'MAGPARSER.exe by Sandeep Koranne (C) All rights reserved.'
  write(*,*) 'Released under MIT License. See the README and LICENSE '
  write(*,*) 'https://github.com/skoranne/VLSI_LAYOUT/'
  write(*,*) 'Release: ', commit_hash
  !-----------------------------------------------------------------
  !  Get the number of arguments supplied on the command line
  !-----------------------------------------------------------------
  narg = command_argument_count()

  !> cluster RPC server mode (cluster/mp): MAGPARSER.exe --rpc-serve HOST:PORT
  if (narg == 2) then
     call get_command_argument(1, arg_string)
     if (trim(arg_string) == '--rpc-serve') then
        call get_command_argument(2, arg_string)
        call RPCServe(trim(arg_string))
        stop
     end if
  end if

  !> execution mode: hierarchical by default; MAGPARSER_EXECUTION=flat|hierarchical, then the
  !> options --flat / --hier after <file> <max_layers> (the CTR `var execution` overrides both)
  block
    character(len=32) :: ev
    integer :: evlen, evstat, ia
    call get_environment_variable( 'MAGPARSER_EXECUTION', ev, evlen, evstat )
    if( evstat == 0 .and. evlen > 0 ) then
       select case( trim(ev) )
       case( 'flat', 'FLAT' );                             call SetExecutionMode( .false. )
       case( 'hier', 'hierarchical', 'HIER', 'HIERARCHICAL' ); call SetExecutionMode( .true. )
       case default; write(*,*) 'WARNING: MAGPARSER_EXECUTION must be flat or hierarchical: ', trim(ev)
       end select
    end if
    do ia = 3, narg
       call get_command_argument( ia, arg_string )
       select case( trim(arg_string) )
       case( '--flat' );                    call SetExecutionMode( .false. )
       case( '--hier', '--hierarchical' );  call SetExecutionMode( .true. )
       case default
          write(*,*) 'ERROR: unknown option ', trim(arg_string), ' (expected --flat or --hier)'
          stop 1
       end select
    end do
    if( narg > 2 ) narg = 2
  end block

  select case (narg)
  case (0)                     ! No arguments → use defaults
     error stop " MAGPARSER.exe CONTROL_FILE MAX_LAYERS"
     filename = default_file
     maxLayers = default_max

  case (2)                     ! Two arguments: <file> <maxLayers>
     ! ---- first argument: file name ---------------------------------
     call get_command_argument(1, filename, status=iostat)   ! allocates automatically
     if (iostat /= 0) then
        write (*,*) "ERROR: 1st argument must be a filename."
        stop 2
     end if
     write (*,*) 'Reading filename: ', trim(filename)
     ! ---- second argument: integer (max number of layers) ----------
     call get_command_argument(2, arg_string, status=iostat)
     if (iostat /= 0) then
        write (*,*) "ERROR: 2nd argument must be an integer."
        stop 2
     end if
     read (arg_string, *, iostat=iostat) maxLayers
     if (iostat /= 0 .or. maxLayers < 0) then
        write (*,*) "ERROR: maxLayers must be a non‑negative integer."
        stop 3
     end if

  case default                ! Anything else → print usage and quit
     write (*,*) "Usage: MAGPARSER.exe file_name max_layers [--flat|--hier]"
     write (*,*) "  file_name   : name of the Magic .mag file (default = '"// &
          trim(default_file)//"')"
     write (*,*) "  max_layers  : maximum number of layers to read (default = ", &
          default_max, ")"
     stop 1
  end select

  !-----------------------------------------------------------------
  !  Call the actual parser (the routine you already have)
  !-----------------------------------------------------------------
  !call parseMagicLayoutFile(load_design, trim(filename), maxLayers)
  call ParseControlFile( trim(filename), maxLayers )
  
  if (profiling_enabled) then
     call PrintProfileSummary()
  end if
  call PrintPhaseSummary()  !> wall-clock phase table (MAGPARSER_PHASE_TIMERS=1)
  call DevicePrintStats()   !> GPU residency summary (MAGPARSER_GPU_RESIDENCY_STATS=1)
  
  !-----------------------------------------------------------------
  !  Normal program termination
  !-----------------------------------------------------------------
  if (ctr_errors > 0) then
     write (*, '(A,I0,A)') 'MAGPARSER: ', ctr_errors, ' error(s), see the ERROR lines above'
     flush(6)
     stop 1
  end if
  !> stdout first: the runtime's own STOP text goes to stderr, and with both in one file it landed
  !> inside a buffered stdout line (a regression that reads "ASSERT_ZERO fail ... Line: n" lost it)
  flush(6)
  stop
end program mag_parser
