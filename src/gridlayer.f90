! File    : gridlayer.f90
! Author  : Sandeep Koranne (C) 2026
! Purpose : Better parallelism can be obtained by rows x cols grid

submodule (DesignModule) GridModule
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
  implicit none
contains
  module subroutine populate_grid_from_layer(this, base_layer, n_rows, n_cols, layout_bounds)
    class(GridLayer), intent(inout) :: this
    type(Layer),      intent(in)    :: base_layer
    integer(kind=int64), intent(in) :: n_rows, n_cols
    type(Box),        intent(in)    :: layout_bounds
    type(Layer)                     :: grid
    integer                         :: rows, cols
    type(Box)                       :: cell_box

    ! Dummies kept for interface compatibility (silences ifx remark #7712)
    associate(unused_ => layout_bounds); end associate
    ! 1. Initialize Grid dimensions
    this%rows = n_rows
    this%cols = n_cols
    call CreateGrid( base_layer, grid, int(n_rows), int(n_cols), 0) !> create over (was uninitialized rows/cols)
    ! 2. Allocate the internal 2D array of layers
    if (allocated(this%sub_layers)) deallocate(this%sub_layers)
    allocate(this%sub_layers(n_rows, n_cols))

    ! 3. Populate each sub_layer using FilterLayer
    !$omp parallel do collapse(2) default(none) &
    !$omp private(cols, rows, cell_box) &
    !$omp shared(n_cols, n_rows, grid, base_layer, this)
    do cols = 1, n_cols
       do rows = 1, n_rows
          ! Calculate spatial bounding box for this specific grid cell
          cell_box = grid%layer_boxes( (rows-1)*n_cols+cols )

          ! Extract the overlapping boxes from base_layer into the sub_layer
          call FilterLayer(base_layer, cell_box, this%sub_layers(rows, cols))
       end do
    end do
    !$omp end parallel do   

  end subroutine populate_grid_from_layer

  !> Only OR is implemented; any other opcode is a clear "not implemented" error (it used to
  !> run OR and then error stop unconditionally). No caller uses it today.
  module subroutine PerformOperation( gA, gB, gO, opcode )
    type(Layer), intent(inout) :: gA, gB, gO
    integer                        :: opcode

    select case(opcode)
    case(int(K_BOOST_CONTROL_OR))
       call CalculateOR( gA, gB, gO )
    case default
       write(*,'(A,I0,A)') 'ERROR: PerformOperation: opcode ', opcode, ' is not implemented (only OR)'
       error stop 'PerformOperation: opcode not implemented'
    end select
  end subroutine PerformOperation

  module subroutine populate_gridlayer_from_unit(this, base_layer)
    type(Layer), intent(inout) :: this
    type(GridLayer), intent(inout) :: base_layer
    ! Dummies kept for interface compatibility (silences ifx remark #7712)
    associate(unused_ => base_layer); end associate
    call AnalyzeUnit(this%iunit)
  end subroutine populate_gridlayer_from_unit


  
end submodule GridModule
