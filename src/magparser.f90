! File    : magparser.f90
! Author  : Sandeep Koranne (C) All rights.reserved.
! Purpose : Implementation of MAGIC VLSI format parser
!
! Modern Fortran parser for INV.mag file format
! This program reads and parses Magic VLSI layout files containing geometric
! definitions and component information. The parser extracts rectangle
! coordinates and label information from various sections (nwell, nmos, pmos,
! ndiff, pdiff, poly, metal1, labels) and stores them in a structured Box type.
!
! File format structure:
! - Magic file identifier
! - Technology timestamp
! - Section headers enclosed in << >> brackets
! - Rectangle definitions: "rect x1 y1 x2 y2"
! - Label definitions: "rlabel layer x1 y1 x2 y2 z label_name"
!
! The parser handles:
! - Section boundary detection
! - Coordinate parsing for rectangles
! - Label extraction with layer information
! - Error handling for malformed input
! - Dynamic memory allocation for box storage
!
! Sample input file structure:
! magic
! tech sky130A
! timestamp 1733796373
! << nwell >>
! rect -25 65 90 185 << labels >>
! rlabel metal1 -30 -45 102 -30 1 VGND
! << end >>

! magic
! tech sky130A
! timestamp 1733796373
! << nwell >>
! rect -25 65 90 185
! << nmos >>
! rect 20 -50 40 25
! << pmos >>
! rect 20 90 40 165
! << ndiff >>
! rect -10 -50 20 25
! rect 40 -50 70 25
! << pdiff >>
! rect -5 90 20 165
! rect 40 90 70 165
! << poly >>
! rect 20 165 40 180
! rect 20 25 40 90
! rect 20 -65 40 -50
! << metal1 >>
! rect -25 145 90 160
! rect -30 -45 102 -30
! << labels >>
! rlabel metal1 -30 -45 102 -30 1 VGND
! rlabel metal1 -25 145 90 160 1 VPWR
! << end >>
module MagicVLSILayoutParser
  use CommonModule
  use hash_mod
  use DesignModule
  use GeometryModule
  use RTreeBuilder
  use HDFDataModule
  use KLDataModule
  use PNumMergeModule
  use PropOasisModule, only: OasisWriter, OasisPropOpen, OasisPropAddLayer, OasisPropClose, ParseLayerDatatype
  use SystemInformationModule
  use MortonSortModule
  use MortonSortOMT
  use PolygonFractureModule
  use SerializationModule
  use iso_c_binding
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  implicit none
  private
  public:: parseMagicLayoutFile, writeMagicLayoutFile, writeSingleLayer, PostProcessDesign
  public:: TempFileRegister, TempFileForget, TempFileUnlink, TempFilesCleanup, TempFileRegistered
  interface
     integer(c_int) function c_unlink_mp(path) bind(C, name="unlink")
       import :: c_int, c_char
       character(kind=c_char), intent(in) :: path(*)
     end function c_unlink_mp
     integer(c_int) function c_atexit_mp(f) bind(C, name="atexit")
       import :: c_int, c_funptr
       type(c_funptr), value :: f
     end function c_atexit_mp
     function gzopen(path, mode) bind(C, name="gzopen")
       import :: c_ptr, c_char
       type(c_ptr) :: gzopen
       character(kind=c_char), intent(in) :: path(*)
       character(kind=c_char), intent(in) :: mode(*)
     end function gzopen

     function gzgets(file, buf, len) bind(C, name="gzgets")
       import :: c_ptr, c_char, c_int
       type(c_ptr) :: gzgets
       type(c_ptr), value :: file
       character(kind=c_char), intent(out) :: buf(*)
       integer(c_int), value :: len
     end function gzgets

     function gzclose(file) bind(C, name="gzclose")
       import :: c_ptr, c_int
       integer(c_int) :: gzclose
       type(c_ptr), value :: file
     end function gzclose
  end interface

  integer :: MAX_N = 10
  !> Streamed load (compact mode): KLBIN layers of an input MAG are not read by the parser but
  !> one at a time by PostProcessDesign, which loads, checks/heals, measures and compacts each
  !> layer before reading the next, so the load peak is one layer instead of the whole design.
  logical, allocatable, save :: klbin_deferred(:)
  integer, parameter :: M = 16                ! max entries per node
  integer, parameter :: MAX_CHILD = M         ! internal nodes have ≤ M children
  !> Temporary files of this run (m4/TRS expansions of the CTR, layer spill files): removed
  !> by TempFilesCleanup at the end of ParseControlFile and, through atexit, on every other
  !> exit (error stop included), so a failed run leaves nothing behind in /tmp or temp_folder.
  character(len=1024), allocatable, save :: tmp_files(:)
  integer, save :: n_tmp_files = 0
  logical, save :: tmp_atexit_set = .false.
contains

  !> Remember a temporary file for deletion at exit (idempotent).
  subroutine TempFileRegister( path )
    character(len=*), intent(in) :: path
    character(len=1024), allocatable :: grown(:)
    integer :: i, rc
    if( len_trim(path) == 0 ) return
    if( .not. tmp_atexit_set ) then
       rc = c_atexit_mp( c_funloc( tmp_files_atexit ) )
       tmp_atexit_set = .true.
    end if
    if( .not. allocated( tmp_files ) ) allocate( tmp_files(16) )
    do i = 1, n_tmp_files
       if( tmp_files(i) == path ) return
    end do
    if( n_tmp_files == size( tmp_files ) ) then
       allocate( grown( 2*n_tmp_files ) )
       grown(1:n_tmp_files) = tmp_files(1:n_tmp_files)
       call move_alloc( grown, tmp_files )
    end if
    n_tmp_files = n_tmp_files + 1
    tmp_files(n_tmp_files) = path
  end subroutine TempFileRegister

  !> Delete a file now (no error if it does not exist) and drop it from the registry.
  subroutine TempFileUnlink( path )
    character(len=*), intent(in) :: path
    integer(c_int) :: rc
    if( len_trim(path) == 0 ) return
    rc = c_unlink_mp( trim(path)//c_null_char )
    call TempFileForget( path )
  end subroutine TempFileUnlink

  subroutine TempFileForget( path )
    character(len=*), intent(in) :: path
    integer :: i
    do i = 1, n_tmp_files
       if( tmp_files(i) == path ) then
          tmp_files(i) = tmp_files(n_tmp_files)
          n_tmp_files = n_tmp_files - 1
          return
       end if
    end do
  end subroutine TempFileForget

  logical function TempFileRegistered( path )
    character(len=*), intent(in) :: path
    integer :: i
    TempFileRegistered = .false.
    do i = 1, n_tmp_files
       if( tmp_files(i) == path ) then
          TempFileRegistered = .true.
          return
       end if
    end do
  end function TempFileRegistered

  !> Delete every registered temporary file.
  subroutine TempFilesCleanup()
    integer :: i
    integer(c_int) :: rc
    do i = 1, n_tmp_files
       rc = c_unlink_mp( trim(tmp_files(i))//c_null_char )
    end do
    n_tmp_files = 0
  end subroutine TempFilesCleanup

  subroutine tmp_files_atexit() bind(C)
    call TempFilesCleanup()
  end subroutine tmp_files_atexit

  subroutine parseMagicLayoutFile(load_design, MAX_LAYERS, filter_ht, filter_prefix)
    implicit none
    ! Parses Magic VLSI layout files with component sections and rectangle definitions
    type(Design), intent(inout), target :: load_design
    integer, intent(in) :: MAX_LAYERS
    type(hash_type), intent(in), optional :: filter_ht
    character(len=*), intent(in), optional :: filter_prefix
    type(hash_type), pointer :: ht
    logical :: use_filter, want_layer
    integer :: skipped_unused, filter_dummy
    character(len=1024), dimension(:), pointer :: layerNames(:)
    type(Layer), pointer :: layers(:)
    type(Box)          :: tempBox
    character(len=1024) :: line
    character(len=:), allocatable :: fileName
    character(len=200) :: section_name
    character(len=200) :: dummy
    integer :: i
    integer :: x1, y1, x2, y2
    integer :: line_number
    integer :: layer_count, current_layer_id
    logical :: found_section
    integer :: layer_id
    logical :: ins,ok
    integer :: ascale, bscale
    integer :: mag_unit, ios
    integer, parameter :: INIT_ALLOC = 4
    !> fileName processing logic for HDF5
    integer :: dot_pos
    ! Deferred-length allocatable strings (Modern Fortran feature)
    ! These automatically resize to fit the data assigned to them.
    character(len=:), allocatable :: prefix
    type(Box), pointer            :: DESIGN_EXTENT
    integer            :: NUM_LAYERS
    fileName = load_design%fileName
    ascale = 1
    bscale = 1
    line_number = 0
    layer_count = 1
    found_section = .false.
    current_layer_id = 1
    NUM_LAYERS = 0
    use_filter = present(filter_ht) .and. present(filter_prefix) .and. &
         ( load_design%design_direction == DESIGN_DIRECTION_INPUT )
    skipped_unused = 0

    ! Initialize the layer structure by allocating memory for box arrays
    ! This loop iterates through all possible layers in the hash table
    ! For each layer (from 1 to MAX_LAYERS), array of Box objects
    ! The allocation occurs at initialization time, making subsequent box insertions
    ! into layers very fast as they simply require array indexing rather than memory allocation
    call ResetPeakMemory()
    call StartMarkTime("ReadDB")
    write (*,*) '+-----------------------------------------------------------------+'
    allocate(load_design%layers(MAX_LAYERS))
    allocate(load_design%layerNames(MAX_LAYERS))
    ht => load_design%ht
    layerNames => load_design%layerNames
    layers => load_design%layers
    DESIGN_EXTENT => load_design%DESIGN_EXTENT
    do i = 1, MAX_LAYERS
       allocate(layers(i)%layer_boxes(INIT_ALLOC))
       layers(i)%n_used  = 0
       layers(i)%n_alloc = 4
    end do
    call DESIGN_EXTENT%reset_to_infinity()
    call hash_create(ht,MAX_LAYERS)
    !write(*,*) '+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
    !write(*,*)
    ! Open and parse the file
    open(newunit=mag_unit, file=fileName, status='old', action='read')
    dot_pos = index( trim( fileName ), '.', back = .true. )
    if( dot_pos == 0 ) error stop 'ERROR: MAG file name has no suffix'   !> index() returns 0, never < 0
    prefix = fileName( 1 : dot_pos - 1 )
    print *, "The file is NOT a gzipped file, w/prefix: ", prefix
    mag_file_processing_loop:do
       read(mag_unit, '(A)', iostat=ios) line
       if( ios /= 0 ) then
          if( .not. is_iostat_end(ios) ) then
             write(*,'(3A,I0)') 'ERROR: cannot read ', trim(fileName), ' after line ', line_number
             error stop 'ERROR: MAG read error'
          end if
          exit mag_file_processing_loop
       end if
       line_number = line_number + 1

       ! Skip empty lines and comments
       if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
       if (line(1:8) == 'magscale') then
          read(line, *, iostat=ios) dummy, ascale, bscale
          if( ios /= 0 ) call bad_line('magscale')
          write(*,*) 'MAGIC is using scaling parameters: ', ascale, ' ', bscale
          cycle
       end if

       ! Check for section headers
       if (line(1:9) == '<< end >>') then
          exit mag_file_processing_loop
       end if
       if (line(1:2) == '<<') then
          section_name = trim(line(4:len_trim(line)-2))
          section_name = trim(section_name)
          if( section_name == "labels" ) cycle
          if( section_name == "end" ) cycle
          if( use_filter ) then
             call hash_get( filter_ht, trim(filter_prefix)//trim(section_name), filter_dummy, want_layer )
             if( .not. want_layer ) then
                skipped_unused = skipped_unused + 1
                found_section = .false.
                cycle
             end if
          end if
          !> A section may be repeated: append to the layer it names.  Registering a second layer
          !> under the same name dropped every box of the first one.
          call hash_get( ht, trim(section_name), layer_id, ok )
          if( ok ) then
             write(*,*) 'INFO: repeated layer section (appended): ', trim(section_name)
             current_layer_id = layer_id
             found_section = .true.
             cycle
          end if
          !> More sections than max_layers: skip this section (and its rects) instead of
          !> indexing layers/layerNames out of bounds.
          if( layer_count > MAX_LAYERS ) then
             write(*,*) 'WARNING: layer section ', trim(section_name), ' skipped (exceeds max_layers=', &
                  MAX_LAYERS, '; raise max_layers)'
             found_section = .false.
             cycle
          end if
          write (*,'(3A10,I5)') 'Layer = ', section_name, ' = id: ', layer_count
          call hash_put( ht, section_name, layer_count, ins )
          layerNames(layer_count) = trim(adjustl(section_name))
          current_layer_id = layer_count
          layer_count = layer_count + 1
          found_section = .true.
          cycle
       end if

       ! Parse rectangle definitions
       if (line(1:4) == 'rect' .and. found_section) then
          !write (*,*) line
          ! Parse rectangle coordinates
          read(line, *, iostat=ios) dummy, x1, y1, x2, y2
          !> an unchecked failure stored the previous rect's coordinates again
          if( ios /= 0 ) call bad_line('rect')
          associate( resolved_layer => layers(current_layer_id) )
            tempBox%x1 = x1
            tempBox%y1 = y1
            tempBox%x2 = x2
            tempBox%y2 = y2
            call addBoxToLayer( resolved_layer, tempBox )
            ! Raw rect input: mark layer as needing sort/tree/pnum/heal processing.
            resolved_layer%layerState = LAYER_STATE_NONE
          end associate
       end if
       !> INSPECT, ALLOCATE, RESOLVE, LOAD
       if (line(1:5) == 'KLBIN' .and. found_section) then
          !write (*,*) line
          call hash_get( ht, trim(section_name), layer_id, ok )            
          !> Layer beyond max_layers (not registered): skip instead of indexing with garbage.
          if( .not. ok .or. layer_id < 1 .or. layer_id > size(layers) ) then
             write(*,*) 'WARNING: KLBIN section ', trim(section_name), ' skipped (layer not loaded; raise max_layers)'
             cycle
          end if
          !if( allocated( layers(layer_id)%item ) ) deallocate( layers(layer_id)%item )
          !allocate( Layer :: layers(layer_id) )
          associate( resolved_layer => layers(layer_id) )
            ! Parse rectangle coordinates
            section_name = trim(line(7:len_trim(line)))
            if( load_design%design_direction == DESIGN_DIRECTION_INPUT ) then
               if( allocated( resolved_layer%layer_boxes ) ) deallocate( resolved_layer%layer_boxes )
               !call LoadKLBin( section_name, resolved_layer%layer_boxes )
               if( stream_load_enabled() ) then
                  if( .not. allocated( klbin_deferred ) ) then
                     allocate( klbin_deferred( size(layers) ) )
                     klbin_deferred = .false.
                  end if
                  klbin_deferred( layer_id ) = .true.     !> read later by PostProcessDesign
               else
                  call RestoreSnapToLayer( resolved_layer, section_name )
               end if
               !resolved_layer%n_used = size( resolved_layer%layer_boxes )
               !resolved_layer%n_alloc = resolved_layer%n_used
               !write(*,'(A,A8,A30)') 'Input  Request KLBIN: ', layerNames(layer_id), ' => ', section_name
            else if( load_design%design_direction == DESIGN_DIRECTION_OUTPUT ) then
               !> an output layer that already exists on disk is read on its first use as an operand
               inquire( file=trim(adjustl(section_name)), exist=resolved_layer%on_disk )
            end if
            allocate( resolved_layer%fileName, source= trim(adjustl(section_name)))
          end associate
       end if
       if ( line(1:4) == 'SNAP' .and. found_section) then
          !write (*,*) line
          call hash_get( ht, trim(section_name), layer_id, ok )
          if( .not. ok .or. layer_id < 1 .or. layer_id > size(layers) ) then
             write(*,*) 'WARNING: SNAP section ', trim(section_name), ' skipped (layer not loaded; raise max_layers)'
             cycle
          end if
          associate( resolved_layer => layers(layer_id) )
            section_name = trim(line(6:len_trim(line))) !>>> ROOKIE <<<
            if( load_design%design_direction == DESIGN_DIRECTION_INPUT ) then
               call RestoreSnapToLayer( resolved_layer, section_name )
               resolved_layer%n_alloc = resolved_layer%n_used
               !write(*,'(A,A8,A30)') 'Input  Request SNAP: ', layerNames(layer_id), ' => ', section_name
            else if( load_design%design_direction == DESIGN_DIRECTION_OUTPUT ) then
               inquire( file=trim(adjustl(section_name)), exist=resolved_layer%on_disk )
            end if
            allocate( resolved_layer%fileName, source= trim(adjustl(section_name)))
          end associate
       end if
       if (line(1:5) == 'DSNAP' .and. found_section) then
          !write (*,*) line
          call hash_get( ht, trim(section_name), layer_id, ok )
          if( .not. ok .or. layer_id < 1 .or. layer_id > size(layers) ) then
             write(*,*) 'WARNING: DSNAP section ', trim(section_name), ' skipped (layer not loaded; raise max_layers)'
             cycle
          end if
          ! Parse rectangle coordinates
          section_name = trim(line(7:len_trim(line)))
          if( load_design%design_direction == DESIGN_DIRECTION_INPUT ) then
             call RestoreSnapToDLayer( load_design%layers(layer_id), section_name )
             layers(layer_id)%n_alloc = layers(layer_id)%n_used
             !write(*,'(A,A8,A30)') 'Input  Request SNAP: ', layerNames(layer_id), ' => ', section_name
          else if( load_design%design_direction == DESIGN_DIRECTION_OUTPUT ) then
             !write(*,'(A,A10,A30)') 'Output Request SNAP: ', trim(layerNames(layer_id)), ' => ', trim(adjustl(section_name))
          end if
          allocate( layers(layer_id)%fileName, source= trim(adjustl(section_name)))
       end if
    end do mag_file_processing_loop
    close(mag_unit)
    !> The hash holds every layer *name* seen in the file, including sections skipped
    !> because they exceed MAX_LAYERS; only layers(1:MAX_LAYERS) exist.  Indexing past
    !> that read garbage Layer records (huge n_used -> multi-GB GPU sort -> system OOM).
    NUM_LAYERS = min( hash_nitems( load_design%ht ), MAX_LAYERS )
    ! Print parsed results
    write(*,*) 'Parsed ', hash_nitems(ht), ' layer(s).'
    if( skipped_unused > 0 ) then
       write(*,'(A,I0,A)') 'INFO: DAG demand-load skipped ', skipped_unused, ' unused layer(s).'
    end if
    call StopMarkTime("ReadDB")
    call PostProcessDesign(load_design, MAX_LAYERS, NUM_LAYERS, use_filter)
  contains
    subroutine bad_line(what)
      character(len=*), intent(in) :: what
      write(*,'(4A,I0,2A)') 'ERROR: ', trim(fileName), ': malformed ', what//' record, line ', line_number, ': ', trim(line)
      error stop 'ERROR: malformed MAG record'
    end subroutine bad_line
  end subroutine parseMagicLayoutFile

  subroutine PostProcessDesign(load_design, MAX_LAYERS, NUM_LAYERS, use_filter)
    type(Design), intent(inout), target :: load_design
    integer, intent(in) :: MAX_LAYERS, NUM_LAYERS
    logical, intent(in) :: use_filter
    type(Layer), pointer :: layers(:)
    character(len=1024), dimension(:), pointer :: layerNames(:)
    type(Box), pointer :: DESIGN_EXTENT
    type(Box), allocatable :: extents(:)
    real(kind=real64), allocatable :: overlap_areas(:), overlap_perimeter(:)
    real(kind=real64) :: area_by_union
    real :: t1, t2
    integer(kind=8) :: start_tick, end_tick, clock_rate
    real(kind=8) :: elapsed_time, elapsed_time2
    integer(kind=8) :: num_roots, num_rects
    integer :: i, j, env_len, env_status, nL, grp, ngroups, i0, i1
    logical :: defer

    if( load_design%design_direction /= DESIGN_DIRECTION_INPUT ) return
    layers => load_design%layers
    layerNames => load_design%layerNames
    DESIGN_EXTENT => load_design%DESIGN_EXTENT
    if( .not. DESIGN_EXTENT%is_valid() ) call DESIGN_EXTENT%reset_to_infinity()
    nL = min(NUM_LAYERS, MAX_LAYERS)
    if( associated(layers) ) nL = min(nL, size(layers))
    if( nL < 0 ) nL = 0
    allocate(extents(MAX_LAYERS))
    allocate(overlap_areas(MAX_LAYERS))
    allocate(overlap_perimeter(MAX_LAYERS))
    overlap_areas = 0.0_real64
    overlap_perimeter = 0.0_real64
    do i = 1, MAX_LAYERS
       call extents(i)%reset_to_infinity()
    end do
    call system_clock(count_rate=clock_rate)

    !> Streamed load: one group per layer (load, tree, PNum/heal, extent/area, compact) so that
    !> only one layer is ever expanded; otherwise one group holding all layers (as before).
    defer = .false.
    if( allocated( klbin_deferred ) ) defer = CompactLayersEnabled()
    ngroups = 1
    if( defer ) ngroups = nL
    group_loop: do grp = 1, ngroups
    i0 = 1; i1 = nL
    if( defer ) then
       i0 = grp; i1 = grp
       if( grp <= size( klbin_deferred ) ) then
          if( klbin_deferred(grp) .and. allocated( layers(grp)%fileName ) ) then
             call ResetPeakMemory()
             call StartMarkTime("StreamLoad")
             call RestoreSnapToLayer( layers(grp), layers(grp)%fileName )
             call StopMarkTime("StreamLoad")
          end if
       end if
    end if

    call ResetPeakMemory()
    call StartMarkTime("SortBuildRTree")
    call cpu_time(t1)
    call system_clock(count=start_tick)
    do i = i0, i1
       associate( resolved_layer => layers(i) )
         call BuildTree( resolved_layer )
       end associate
    end do
    call cpu_time(t2)
    call system_clock(count=end_tick)
    elapsed_time = real(end_tick - start_tick, kind=8) / real(clock_rate, kind=8)
    call StopMarkTime("SortBuildRTree")
    write (*,*) '+--------------------------------------------------+'
    call StartMarkTime("TreeCheckLoop")
    write (*,*) '+--------------------------------------------------+'
    write(*,'(A8,A12,A30)') 'Layer','Total','RTree CPU and REAL time'
    write (*,*) '+--------------------------------------------------+'
    tree_check_loop: do i = i0, i1
       associate( resolved_layer => layers(i) )
         if( resolved_layer%n_used == 0 ) cycle
         call system_clock(count=start_tick)
         call cpu_time(t1)
         env_status = 1
         call get_environment_variable( 'MAGPARSER_CONTROL_SELFTEST_TREE', length=env_len, status=env_status )
         if( env_status == 0 ) then
            write(*,*) 'ENV MAGPARSER_CONTROL_SELFTEST_TREE is ON'
            call SelfTestTheTree( resolved_layer%layer_boxes(1:resolved_layer%n_used), K_LEAF_CAPACITY, &
                 resolved_layer%tree%tree_nodes, resolved_layer%tree%root_index )
         end if
         call cpu_time(t2)
         call system_clock(count=end_tick)
         elapsed_time = real(end_tick - start_tick, kind=8) / real(clock_rate, kind=8)
         write(*,'(A8,I12,F12.2,F12.2)') layerNames(i), resolved_layer%n_used, &
              (t2-t1), elapsed_time
       end associate
    end do tree_check_loop
    write (*,*) '+--------------------------------------------------+'
    call StopMarkTime("TreeCheckLoop")
    call ResetPeakMemory()
    call StartMarkTime("PNumLoop")
    write (*,*) '+-----------------------------------------------------------------------------+'
    write(*,'(A8,3(A12),A5,A30)') 'Layer','Polygons','Rects','Total','ST','RTree CPU and REAL time'
    write (*,*) '+-----------------------------------------------------------------------------+'
    pnum_loop: do i = i0, i1
       block
         integer(kind=int64), allocatable :: area_overlap_roots(:)
         associate( resolved_layer => layers(i) )
           if( resolved_layer%n_used == 0 ) cycle
           call system_clock(count=start_tick)
           call cpu_time(t1)
           call BuildTree( resolved_layer )
           call PerformMerge( resolved_layer%pnumtable, resolved_layer%layer_boxes(1:resolved_layer%n_used), K_LEAF_CAPACITY, &
                resolved_layer%tree%tree_nodes, resolved_layer%tree%root_index, overlap_areas(i), overlap_perimeter(i))
           call cpu_time(t2)
           call system_clock(count=end_tick)
           elapsed_time = real(end_tick - start_tick, kind=8) / real(clock_rate, kind=8)
           num_roots = resolved_layer%pnumtable%count_roots()
           num_rects = count(resolved_layer%pnumtable%arr == 0)
           call LayerMark( resolved_layer, LAYER_STATE_PNUM )
           if( overlap_areas(i) > 0.0 ) then
              if( CertifyHealing( resolved_layer ) ) then
                 write(*,*) 'GPU Status = TRUE'
                 error stop "ERROR: INCORRECT GPU solution detected"
              else
                 call MergeHealLayer( resolved_layer )
              end if

              if( NeedsRTree( resolved_layer ) ) call BuildTree( resolved_layer )
              if( NeedsPNum( resolved_layer ) ) then
                 call PerformMerge( resolved_layer%pnumtable, resolved_layer%layer_boxes(1:resolved_layer%n_used), K_LEAF_CAPACITY, &
                      resolved_layer%tree%tree_nodes, resolved_layer%tree%root_index, overlap_areas(i), overlap_perimeter(i))
                 call LayerMark( resolved_layer, LAYER_STATE_PNUM )
              end if
              num_roots = resolved_layer%pnumtable%count_roots()
              num_rects = count(resolved_layer%pnumtable%arr == 0)
              if( abs(overlap_areas(i)) > K_SMALL_EPSILON ) then
                 write(*,'(A,I3,A8,A8,A,I12,A,I12,A,I2,A,F12.2,A,F12.2,A)') 'Layer: ', i, ' ', layerNames(i), ' has ', num_roots, &
                      ' non-rects ',num_rects , ' rects. STAT ',resolved_layer%layerState, &
                      ' |RTREE| = CPU ', (t2-t1), ' secs.', elapsed_time, ' REAL secs'
                 write(*,*) 'OVLP AREA = ', overlap_areas(i)
                 call LayerUnmark( resolved_layer, LAYER_STATE_HEAL )
                 error stop 'UNION failed.'
              else
                 call LayerMark( resolved_layer, LAYER_STATE_HEAL )
              end if
           else
              call LayerMark( resolved_layer, LAYER_STATE_HEAL )
           end if
           call system_clock(count=end_tick)
           elapsed_time2 = real(end_tick - start_tick, kind=8) / real(clock_rate, kind=8)
           write(*,'(A8,3(I12),I5,F12.2,F12.2)') layerNames(i), &
                num_roots, num_rects , resolved_layer%n_used, resolved_layer%layerState, &
                (t2-t1), elapsed_time2
         end associate
       end block
    end do pnum_loop
    write (*,*) '+-----------------------------------------------------------------------------+'
    call StopMarkTime("PNumLoop")

    call StartMarkTime("ExtentLoop")
    do i = i0, i1
       associate( resolved_layer => layers(i) )
         if( resolved_layer%is_compact ) then
            if( resolved_layer%compact%nblk > 0 ) then
               extents(i) = mbr_of_array( resolved_layer%compact%blk_mbr, resolved_layer%compact%nblk )
               if( allocated( resolved_layer%cextra ) ) then
                  block
                    integer :: ip
                    do ip = 1, size( resolved_layer%cextra )
                       if( resolved_layer%cextra(ip)%nblk > 0 ) then
                          extents(i) = extents(i) + mbr_of_array( resolved_layer%cextra(ip)%blk_mbr, &
                               resolved_layer%cextra(ip)%nblk )
                       end if
                    end do
                  end block
               end if
               if( extents(i)%is_valid() ) DESIGN_EXTENT = DESIGN_EXTENT + extents(i)
            end if
            cycle
         end if
         if( resolved_layer%n_used == 0 ) then
            cycle
         end if
         extents(i) = mbr_of_array( resolved_layer%layer_boxes, resolved_layer%n_used )
         if( .not. extents(i)%is_valid() ) error stop "ERROR: Layer EXTENT not valid, but layer not empty"
         DESIGN_EXTENT = DESIGN_EXTENT + extents(i)
         resolved_layer%area = 0.0
         if( .not. NeedsHealing( resolved_layer ) ) then
            do j = 1, resolved_layer%n_used
               resolved_layer%area = resolved_layer%area + box_area( resolved_layer%layer_boxes(j) )
               resolved_layer%perimeter = resolved_layer%perimeter + box_perimeter( resolved_layer%layer_boxes(j) )
            end do
            area_by_union = calculate_union_area_by_polygon( resolved_layer )
            if( resolved_layer%area /= area_by_union ) then
               write(*,*) 'Layer ',i, 'Layer State ', resolved_layer%layerState
               write(*,*) 'Union Area by SCANLINE: ', area_by_union, ' OVLP: ', resolved_layer%area
               error stop
            end if
            resolved_layer%perimeter = resolved_layer%perimeter - overlap_perimeter(i)
            if( resolved_layer%perimeter < 0.0 ) error stop "INCONSISTENT PERIMETER detected."
         else
            resolved_layer%area = calculate_union_area_by_polygon( resolved_layer )
         end if
       end associate
    end do
    call StopMarkTime("ExtentLoop")
    if( defer ) then
       call ResetPeakMemory()
       call StartMarkTime("CompactLayer")
       call LayerCompact( layers(grp) )
       call StopMarkTime("CompactLayer")
    end if
    end do group_loop
    if( allocated( klbin_deferred ) ) deallocate( klbin_deferred )
    if( .not. DESIGN_EXTENT%is_valid() .and. .not. use_filter ) then
       error stop 'Design EXTENT is not valid'
    end if

    write (*,*) '+-----------------------------------------------------------------+'
    write (*,*) '+                Layer Areas and Perimeters                       +'
    write (*,*) '+-----------------------------------------------------------------+'
    do i = 1, nL
       associate( resolved_layer => layers(i) )
         if( extents(i)%is_valid() ) then
            write(*,'(A1,A12,F18.8,A1,F18.8)') ' ', layerNames(i), &
                 resolved_layer%area*1e-6_real64, ' ', resolved_layer%perimeter*1e-3_real64
         else if( resolved_layer%n_used > 0 ) then
            write(*,*) 'ERROR: This is not expected: ', resolved_layer%n_used, ' ', extents(i)
            error stop
         else
            !write(*,*) 'Layer: ', layerNames(i), ' is EMPTY'
         end if
       end associate
    end do
    write (*,*) '+-----------------------------------------------------------------+'
    write(*,*) ''

    write (*,*) '+-------------------------- Design Extent ------------------------+'
    call DESIGN_EXTENT%print_box()
    write (*,*) '+---------------------------Layers Extent ------------------------+'
    do i = 1, MAX_LAYERS
       if( extents(i)%is_valid() ) call extents(i)%print_box()
    end do
    write (*,*) '+-----------------------------------------------------------------+'
    write(*,*) ''
    if( CompactLayersEnabled() ) then
       call ResetPeakMemory()
       call StartMarkTime("CompactLoad")
       do i = 1, nL
          call LayerCompact( layers(i) )
       end do
       call StopMarkTime("CompactLoad")
    end if
  end subroutine PostProcessDesign

  !> MAGPARSER_STREAM_LOAD=0 reads every KLBIN layer up front (the old load); default on in
  !> compact mode.
  logical function stream_load_enabled()
    character(len=8) :: ev
    integer :: evlen, evstat
    stream_load_enabled = CompactLayersEnabled()
    if( .not. stream_load_enabled ) return
    call get_environment_variable( 'MAGPARSER_STREAM_LOAD', ev, evlen, evstat )
    if( evstat == 0 .and. evlen > 0 ) stream_load_enabled = ( ev(1:1) /= '0' )
  end function stream_load_enabled

  subroutine ResizeLayer(boxes, newSize)
    type(Box), allocatable, intent(inout) :: boxes(:)
    integer(kind=int64), intent(in)  :: newSize
    type(Box), allocatable :: tmp(:)
    allocate(tmp(newSize))
    if (size(boxes)> 0) tmp(1:size(boxes)) = boxes(1:size(boxes))   ! copy old data
    call move_alloc(from=tmp, to=boxes)   ! replace the old array
  end subroutine ResizeLayer

  subroutine addBoxToLayer( input_layer, tempBox )
    type(Layer), intent(inout) :: input_layer
    type(Box), intent(in) :: tempBox
    integer(kind=8) :: newSize
    if( CheckBox( tempBox ) ) then
       stop "ERROR: box in valid"
    end if
    if (input_layer%n_used == input_layer%n_alloc) then                ! buffer full → grow
       newSize = max(1_int64, input_layer%n_alloc*2)                ! double the size
       call ResizeLayer(input_layer%layer_boxes, newSize)
       input_layer%n_alloc = newSize
    end if
    input_layer%n_used = input_layer%n_used + 1
    input_layer%layer_boxes(input_layer%n_used) = tempBox
  end subroutine addBoxToLayer

  !> Write a single output/memory layer to its backing store and clear it from RAM.
  subroutine writeSingleLayer(load_design, i, wrote)
    type(Design), intent(inout), target :: load_design
    integer, intent(in) :: i
    logical, intent(out) :: wrote
    integer :: pos
    wrote = .false.
    if( .not. allocated( load_design%layers ) ) return
    if( i < 1 .or. i > size( load_design%layers ) ) return
    call LayerExpand( load_design%layers(i) )   !> compact layers carry no Box array
    associate( resolved_layer => load_design%layers(i) )
      if( resolved_layer%n_used == 0 .and. .not. LayerIsAnyAngle( resolved_layer ) ) return
      !> trapezoids have no .snap/.bin form: a memory layer stays in memory, an output must be OASIS
      if( LayerIsAnyAngle( resolved_layer ) .and. load_design%design_direction == DESIGN_DIRECTION_MEMORY ) return
      if(.not. allocated( resolved_layer%fileName ) ) then
         write(*,*) 'Layer id: ', i, ' not assigned backing store.'
         error stop "ERROR: layer backing store name not allocated"
      end if
      if( load_design%design_direction == DESIGN_DIRECTION_MEMORY ) then
         write(*,*) 'INFO: Writing layer to FILE: ', resolved_layer%fileName
         call SaveLayerToSnap( resolved_layer, resolved_layer%fileName, K_COMPRESSION_METHOD_TO_USE )
         call ClearLayer( resolved_layer )
         resolved_layer%on_disk = .true.     !> spill file of this run: restored on next use
         call TempFileRegister( resolved_layer%fileName )
         wrote = .true.
         return
      end if
      if( LayerIsAnyAngle( resolved_layer ) .and. &
          index( resolved_layer%fileName, '.oas', back=.true. ) /= len_trim(resolved_layer%fileName)-3 ) then
         write(*,*) 'ERROR: any-angle layer cannot be written to ', resolved_layer%fileName
         error stop "any-angle output layers need a .oas file name"
      end if
      pos = index( resolved_layer%fileName, ".snap", back=.true. )
      if( pos > 0 .and. pos == len_trim(resolved_layer%fileName)-4 ) then
         call SaveLayerToSnap( resolved_layer, resolved_layer%fileName, K_COMPRESSION_METHOD_TO_USE )
         call ClearLayer( resolved_layer )
         resolved_layer%on_disk = .true.
         wrote = .true.
         return
      end if
      pos = index( resolved_layer%fileName, ".oas", back=.true. )
      if( pos > 0 .and. pos == len_trim(resolved_layer%fileName)-3 ) then
         block
           type(OasisWriter) :: ow
           integer(kind=int64) :: lno, dt
           logical :: ok
           integer :: st
           character(len=:), allocatable :: msg
           call ParseLayerDatatype( resolved_layer%fileName, lno, dt, ok )
           if( .not. ok ) call ParseLayerDatatype( trim(load_design%layerNames(i)), lno, dt, ok )
           if( .not. ok ) then
              lno = i; dt = 0
           end if
           call OasisPropOpen( ow, resolved_layer%fileName, 'TOP' )
           call OasisPropAddLayer( ow, resolved_layer, trim(load_design%layerNames(i)), lno, dt, st, msg )
           if( st == 0 ) call OasisPropClose( ow, st, msg )
           if( st /= 0 ) then
              write(*,*) 'ERROR: ', msg
              error stop "OASIS layer output failed"
           end if
         end block
         call ClearLayer( resolved_layer )
         resolved_layer%on_disk = .true.
         wrote = .true.
         return
      end if
      pos = index( resolved_layer%fileName, ".bin" )
      if( pos /= len_trim(resolved_layer%fileName)-3 ) then
         write(*,*) 'ERROR: File format not supported: ', resolved_layer%fileName
         error stop "DBOUT supports KLBIN (.bin), .snap and .oas; edit the output MAG file to fix"
      end if
      call WriteKLBin( resolved_layer%fileName, resolved_layer%layer_boxes, resolved_layer%n_used )
      call ClearLayer( resolved_layer )
      resolved_layer%on_disk = .true.
      wrote = .true.
    end associate
  end subroutine writeSingleLayer

  !> support for writing VLSI Magic format with binary payload of geometry data
  subroutine writeMagicLayoutFile(load_design)
    ! Write Magic VLSI layout files with component sections and rectangle definitions
    type(Design), intent(inout), target :: load_design
    integer :: i, deleted_layer_count
    logical :: wrote
    character(len=:), allocatable :: fn_lower
    integer :: fnl
    if( load_design%design_direction /= DESIGN_DIRECTION_OUTPUT ) then
       if( temporary_layers /= K_TEMPORARY_LAYER_DISK ) then
          error stop "Non-output DB being written out" !> I may relax this, but not good idea
       end if
    end if
    if( debug_verbosity > 1 ) then
       if( load_design%design_direction /= DESIGN_DIRECTION_MEMORY ) write(*,*) 'Writing DB: ', load_design%fileName
    end if
    deleted_layer_count = 0
    if( .not. allocated( load_design%layers ) ) return !> we have already flushed this db
    fn_lower = ''
    if( allocated( load_design%fileName ) ) fn_lower = trim(load_design%fileName)
    fnl = len_trim(fn_lower)
    if( fnl >= 4 ) then
       if( fn_lower(fnl-3:fnl) == '.oas' .or. (fnl >= 6 .and. fn_lower(fnl-5:fnl) == '.oasis') ) then
          call writeOASISDesign( load_design )
          return
       end if
    end if
    do i=1,min( hash_nitems( load_design%ht), size( load_design%layers ) ) !> skipped sections have no layers(i)
       call writeSingleLayer( load_design, i, wrote )
       if( wrote ) deleted_layer_count = deleted_layer_count + 1
    end do
    if( debug_verbosity > 1 ) then
       write(*,*) 'Written and delete : ', deleted_layer_count, ' layers.'
    end if
  end subroutine writeMagicLayoutFile

  subroutine writeOASISDesign( load_design )
    type(Design), intent(inout), target :: load_design
    type(OasisWriter) :: ow
    integer :: i, n, st, st2
    integer(kind=int64) :: lno, dt
    logical :: ok
    character(len=:), allocatable :: msg, m2, lname, cellname
    cellname = 'TOP'
    if( allocated( load_design%designName ) ) then
       if( len_trim(load_design%designName) > 0 ) cellname = trim(load_design%designName)
    end if
    n = min( hash_nitems( load_design%ht), size( load_design%layers ) )
    !> already flushed and nothing new since: do not replace the file by an empty one
    if( n > 0 ) then
       if( any( load_design%layers(1:n)%on_disk ) .and. &
           all( load_design%layers(1:n)%n_used == 0 .and. load_design%layers(1:n)%n_traps == 0 .and. &
                .not. load_design%layers(1:n)%is_compact ) ) return
       if( any( load_design%layers(1:n)%on_disk ) ) write(*,'(3A)') 'WARNING: ', trim(load_design%fileName), &
            ' is flushed again: it now holds only the layers written since the previous flush'
    end if
    call OasisPropOpen( ow, trim(load_design%fileName), trim(cellname) )
    st = 0; msg = ''
    do i = 1, n
       call LayerExpand( load_design%layers(i) )
       if( load_design%layers(i)%n_used == 0 .and. .not. LayerIsAnyAngle( load_design%layers(i) ) ) cycle
       lname = trim(load_design%layerNames(i))
       if( len(lname) > 4 ) then
          if( lname(1:4) == 'MTL_' ) lname = lname(5:)
       end if
       call ParseLayerDatatype( lname, lno, dt, ok )
       if( .not. ok .and. allocated( load_design%layers(i)%fileName ) ) &
            call ParseLayerDatatype( load_design%layers(i)%fileName, lno, dt, ok )
       if( .not. ok ) then
          lno = i; dt = 0
          write(*,'(A,A,A,I0,A)') 'WARNING: no layer/datatype for ', lname, ', using ', lno, '/0'
       end if
       call OasisPropAddLayer( ow, load_design%layers(i), lname, lno, dt, st, msg )
       call ClearLayer( load_design%layers(i) )  !> free memory as soon as layer is written to OASIS
       load_design%layers(i)%on_disk = .true.
       if( st /= 0 ) exit
    end do
    if( st == 0 ) then
       call OasisPropClose( ow, st, msg )
    else
       call OasisPropClose( ow, st2, m2 )
    end if
    if( st /= 0 ) then
       write(*,*) 'ERROR: ', msg
       error stop "OASIS output failed"
    end if
  end subroutine writeOASISDesign
end module MagicVLSILayoutParser
