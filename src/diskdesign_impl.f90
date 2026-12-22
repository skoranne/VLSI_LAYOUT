! File   : diskdesign_impl.f90
! Author : Sandeep Koranne (C) 2026.
! Purpose: Save/Restore SNAPPY compressed data

submodule (DesignModule) DiskDesignImplModule
  use iso_fortran_env, only: int64, real64
  use CommonModule
  use GeometryModule
  use MortonSortOMT
  use RTreeBuilderGPU
  use RTreeBuilder
  use GPUMergeModule
  use PNumMergeModule
  use KLDataModule
  use BoostPolygonAPIModule
  use SerializationModule
  use KLDataModule
  use BoxCodecModule
  use Utilities
  use ProfilerModule, only: get_cpu_time, RecordTime, PhaseBegin, PhaseEnd
  implicit none

  !> Disk based OOC (out of code) loading system

contains
  module subroutine BuildTree( input_layer )
    type(Layer), intent(inout), target :: input_layer
    real(kind=real64)           :: t_start, t_phase
    integer(kind=int64)         :: total_nodes, n_used

    if (profiling_enabled) t_start = get_cpu_time()

    ! If state claims R-tree is valid but the tree is missing, rebuild it.
    if( .not. NeedsRTree( input_layer ) ) then
       if( allocated(input_layer%tree%tree_nodes) .and. input_layer%tree%root_index > 0 ) then
          if (profiling_enabled) call RecordTime("BuildTree", get_cpu_time() - t_start)
          return
       end if
       ! Inconsistent state: fall through and rebuild.
    end if
    n_used = input_layer%n_used
    if( n_used <= 0 ) then
       input_layer%layerState = ior( input_layer%layerState, ior( LAYER_STATE_SORT, LAYER_STATE_RTREE ) )
       if (profiling_enabled) call RecordTime("BuildTree", get_cpu_time() - t_start)
       return
    end if
    if( .not. allocated( input_layer%layer_boxes ) ) error stop "BuildTree: n_used > 0 but layer_boxes not allocated"
    if( n_used > size( input_layer%layer_boxes, kind=int64 ) ) error stop "BuildTree: n_used exceeds layer_boxes capacity"
    if( NeedsSorting( input_layer ) ) call SortLayerBoxes( input_layer )
    ! Boxes may have been sorted above and the tree is replaced: drop device copies first.
    call LayerDeviceRelease( input_layer )
    if( allocated( input_layer%tree%tree_nodes ) ) deallocate( input_layer%tree%tree_nodes )
    input_layer%tree%root_index = 0
    total_nodes = CalculateTotalNodes( n_used, K_LEAF_CAPACITY )
    allocate( input_layer%tree%tree_nodes( total_nodes ) )
    t_phase = PhaseBegin('load.rtree')
    call BuildRTree( input_layer%layer_boxes(1:n_used), K_LEAF_CAPACITY, input_layer%tree%tree_nodes, input_layer%tree%root_index )
    call LayerMark( input_layer, LAYER_STATE_RTREE )
    call LayerTreeBuilt( input_layer )
    call PhaseEnd('load.rtree', t_phase, n_used)

    if (profiling_enabled) call RecordTime("BuildTree", get_cpu_time() - t_start)
  end subroutine BuildTree

  !> Sort layer_boxes(1:n_used) into the R-tree packing order (Morton on the device or host;
  !> OMT packing for non-offload builds when squares do not dominate) and mark the layer SORT.
  !> Shared by BuildTree and SaveLayerToSnap (which needs the order but not the tree).
  subroutine SortLayerBoxes( input_layer )
    type(Layer), intent(inout), target :: input_layer
    real(kind=real64)           :: t_phase
    integer(kind=int64)         :: num_squares, n_used, i
    logical                     :: dominated_by_squares, sorted_on_gpu
    dominated_by_squares = .false.
    n_used = input_layer%n_used
    num_squares = 0_int64
    do i = 1, n_used
       if ( input_layer%layer_boxes(i)%x1 < input_layer%layer_boxes(i)%x2 .and. &
            input_layer%layer_boxes(i)%y1 < input_layer%layer_boxes(i)%y2 .and. &
            (input_layer%layer_boxes(i)%x2 - input_layer%layer_boxes(i)%x1) == &
            (input_layer%layer_boxes(i)%y2 - input_layer%layer_boxes(i)%y1) ) then
          num_squares = num_squares + 1_int64
       end if
    end do
    if( num_squares*1.0_real64 / (n_used*1.0_real64) > K_SQUARE_DOMINATION_THRESHOLD ) then
       dominated_by_squares = .true.
    end if
    ! Large layers: Thrust Morton sort on the device (any shape mix; much faster than the
    ! host OMT packing). The device is used only when the offload policy allows it
    ! (GpuSortAllowed: not OMP_TARGET_OFFLOAD=DISABLED, device present, n large enough);
    ! a device failure (e.g. OOM on a shared GB10) falls back to the host sort below.
    sorted_on_gpu = .false.
    if( GpuSortAllowed( n_used ) ) then
       t_phase = PhaseBegin('load.sort_gpu')
       sorted_on_gpu = TrySortBoxesDirectGPU( input_layer%layer_boxes, n_used )
       call PhaseEnd('load.sort_gpu', t_phase, n_used)
    end if
    if( .not. sorted_on_gpu ) then
       t_phase = PhaseBegin('load.sort_cpu')
#if defined(MAGPARSER_OFFLOAD)
       ! Offload builds load in Morton order in both modes, as they always did (the GPU
       ! sort ran even under OMP_TARGET_OFFLOAD=DISABLED): same order, same R-trees,
       ! whether the sort ran on the device or here. Non-offload builds are unchanged.
       dominated_by_squares = .true.
#endif
       if( dominated_by_squares ) then
          call SortBoxesHost( input_layer%layer_boxes, n_used )
       else
          ! omt_pack sorts the slice in place without copying the full layer
          call omt_pack( input_layer%layer_boxes(1:n_used), K_LEAF_CAPACITY )
       end if
       call PhaseEnd('load.sort_cpu', t_phase, n_used)
    end if
    call LayerMark( input_layer, LAYER_STATE_SORT )
  end subroutine SortLayerBoxes

  module subroutine SaveLayerToSnap( input_layer, snap_filename, method_to_use )
    type(Layer), intent(inout), target :: input_layer
    character(*), intent(in)   :: snap_filename
    integer, intent(in)        :: method_to_use
    type(CompressedStream)     :: snappy_stream
    if( NeedsRTree( input_layer ) ) then
       !> make sure its TREE is empty
       if( allocated( input_layer%tree%tree_nodes ) ) error stop "ERROR: INCONSISTENT LAYER STATE during SAVE"
    end if
    !> The file holds the boxes in the order BuildTree would leave them, but not the R-tree
    !> (the layer is cleared after the save), so sort without building the tree: same file,
    !> no tree time or memory. A valid tree keeps the current order, as in BuildTree.
    if( input_layer%n_used <= 0 ) then
       input_layer%layerState = ior( input_layer%layerState, ior( LAYER_STATE_SORT, LAYER_STATE_RTREE ) )
    else if( NeedsRTree( input_layer ) .or. .not. allocated( input_layer%tree%tree_nodes ) &
         .or. input_layer%tree%root_index <= 0 ) then
       if( .not. allocated( input_layer%layer_boxes ) ) error stop "SaveLayerToSnap: n_used > 0 but layer_boxes not allocated"
       if( input_layer%n_used > size( input_layer%layer_boxes, kind=int64 ) ) &
            error stop "SaveLayerToSnap: n_used exceeds layer_boxes capacity"
       if( NeedsSorting( input_layer ) ) then
          call SortLayerBoxes( input_layer )
          !> boxes moved: device copies and any (stale) tree are invalid
          call LayerDeviceRelease( input_layer )
          if( allocated( input_layer%tree%tree_nodes ) ) deallocate( input_layer%tree%tree_nodes )
          input_layer%tree%root_index = 0
          call LayerUnmark( input_layer, LAYER_STATE_RTREE )
       end if
    end if
    snappy_stream%layer_properties = ior( snappy_stream%layer_properties, input_layer%layerState )
    snappy_stream%layer_properties = iand( snappy_stream%layer_properties, not(LAYER_STATE_RTREE) ) !> no point in saving
    if( .not. NeedsPNum( input_layer ) .and. allocated( input_layer%pnumtable%arr ) ) &
         snappy_stream%arr => input_layer%pnumtable%arr
    if( method_to_use == COMPRESSION_METHOD_SNAPPY .or. method_to_use == COMPRESSION_METHOD_ZLIB &
         .or. method_to_use == COMPRESSION_METHOD_ZSTD ) then
       !> ok
    else
       write(*,*) 'ERROR: unknown compression method: ', method_to_use, ' requested.'
       error stop
    end if
    call CompressBoxesToStream( input_layer%layer_boxes(1:input_layer%n_used), snappy_stream, method_to_use )
    call SaveCompressedStreamToDisk( snap_filename, snappy_stream )
  end subroutine SaveLayerToSnap

  module subroutine RestoreSnapToLayer( input_layer, snap_filename )
    type(Layer), intent(inout) :: input_layer
    character(*), intent(in)   :: snap_filename
    type(CompressedStream)     :: snappy_stream
    integer                    :: pos, iunit, ios
    logical                    :: is_klbin
    real(kind=real64)          :: tp
    !> for memory based layers we need an optimization that NO-FILE => EMPTY LAYER
    if( temporary_layers > 1 ) then
       open(newunit=iunit, file=snap_filename, status='old', access='stream', form='unformatted', iostat=ios)
       if (ios /= 0) then
          call ClearLayer( input_layer )
          return
       end if
       close(iunit)
    end if
    !> a KLBIN (non-compressed) file is recognised by its suffix, not by ".bin" anywhere in the path
    pos = len_trim( snap_filename )
    is_klbin = .false.
    if( pos >= 4 ) is_klbin = ( snap_filename(pos-3:pos) == '.bin' )
    if( is_klbin ) then
       if( allocated(input_layer%layer_boxes) )   deallocate(input_layer%layer_boxes)
       if( allocated(input_layer%pnumtable%arr) )  deallocate(input_layer%pnumtable%arr)
       if( allocated(input_layer%tree%tree_nodes) ) deallocate(input_layer%tree%tree_nodes)
       tp = PhaseBegin('load.klbin')
       call LoadKLBin( snap_filename, input_layer%layer_boxes)
       input_layer%n_used  = size(input_layer%layer_boxes, kind=int64)
       call PhaseEnd('load.klbin', tp, input_layer%n_used)
       input_layer%n_alloc = input_layer%n_used
       input_layer%tree%root_index = 0
       input_layer%layerState = LAYER_STATE_NONE
       call BuildTree( input_layer )
       return
    end if
    tp = PhaseBegin('load.snap')
    call RestoreCompressedStreamFromDisk( snap_filename, snappy_stream, keep_pnum=.true. )
    call DecompressStreamToBoxes( snappy_stream, input_layer%layer_boxes )
    input_layer%n_used  = size( input_layer%layer_boxes, kind=int64 )
    call PhaseEnd('load.snap', tp, input_layer%n_used)
    input_layer%n_alloc = input_layer%n_used
    if( input_layer%n_used /= snappy_stream%total_boxes) then
       write(*,*) 'ERROR: SNAP restoration failed for file: ', snap_filename
       error stop "ERROR: SNAP RESTORATION FAILED"
    end if
    input_layer%layerState = iand( snappy_stream%layer_properties, LAYER_STATE_EVERYTHING )
    !> install the PNUM table saved with the layer (the reader keeps the PNUM bit only for us)
    if( allocated( input_layer%pnumtable%arr ) ) deallocate( input_layer%pnumtable%arr )
    if( snappy_stream%pnum_len > 0 ) then
       allocate( input_layer%pnumtable%arr( snappy_stream%pnum_len ) )
       input_layer%pnumtable%arr = snappy_stream%arr
       deallocate( snappy_stream%arr )
    end if
    call BuildTree( input_layer )
  end subroutine RestoreSnapToLayer

  module subroutine RestoreSnapToDLayer( input_layer, snap_filename )
    type(Layer), intent(inout) :: input_layer
    character(*), intent(in)   :: snap_filename
    integer                    :: ios

    open(newunit = input_layer%iunit, file=snap_filename, status='old', access='stream', form='unformatted', iostat=ios)
    if (ios /= 0) then
       write(*,*) 'ERROR: Unable to open file: ', snap_filename, ' for reading.'
       error stop "Error opening file for reading."
    end if
    call PrintFileUnitInformation( input_layer%iunit )
  end subroutine RestoreSnapToDLayer
  
end submodule DiskDesignImplModule

