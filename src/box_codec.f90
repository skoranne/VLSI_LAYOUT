! File   : box_codec.f90
! Author : Sandeep Koranne (C) 2026
! Purpose: See notes below
! Given billions of type(Box) integer(kind=K_COORDINATE_KIND)
! x1,y2,x2,y2 end type in Modern Fortran we have written order
! statistics which finds unique WIDTH and HEIGHT in this array
! of boxes.

!         w1_count = count_distinct(unique_w)

!         h1_count = count_distinct(unique_h)

! ! =================================================

! !  BOX ORDER STATISTICS

! !  =================================================

! ! Total Boxes (N): 424548608

! ! Unique W/H Pairs (K): 2454

! ! Distinct Widths (W1): 541

! ! Distinct Heights (H1): 251

! !  -------------------------------------------------

! ! Min Width: 170

! ! Max Width: 10120

! ! Median Width (approx): 390

! Therefore we can devise a scheme for compression using the
! fact that the total number of UNIQUE WIDTH and HEIGHT is
! very low compared to the number of boxes. We have already
! integrated SNAPPY compression on the byte stream, but we
! want to integrate a simple ENCODER/DECODER step which uses a
! CODEC type which is something like this

! type CODEC

! integer(kind=K_COORDINATE_KIND) :: UNIQUE_W(:), UNIQUE_H(:)

! integer(kind=int64) :: current_W_index, current_H_index

! end

! Devise a plan and generate a compression subroutine
! CompressBoxesUsingCodec( boxes, codec, output_stream) which
! scans the boxes and writes a sequence of BYTES into
! output_stream which is int(kind=int_8). The logic can be
! something like

! int(kind=int8) :: INFOBYTE = 0x00 in modern fortran
! represents the usage of the CODEC internal state, 0 =
! current W index, 1 implies next byte sequence contains the
! new index, and codec index is updated. Same happens during
! read where we do NOT need to fill in the UNIQUE_W and
! UNIQUE_H. For writing also we dont need to fill these in
! apriori.

! WriteBox(b) : if IndexOf( width(b) ) == current_W_index, let
! the W slot
! Let us write another bit in the INFOBYTE when W==H (square)
! bit and in that we dont have to use and modify both W and H,
! we can update W only. Secondly lets use DELTA encoding in
! the anchors X and Y as its possible that X and Y are also
! same as before. Since INFOBYTE as 5 bits remaining, use
! these bits to incorporate these two optimizations.
! Generate idiomatic modern Fortran for this task.
module CompressionChunkManagerModule
   use CommonModule
   use GeometryModule
   use DesignModule
   use SnappyCompressionModule
   use iso_c_binding, only: c_char, c_int
   use iso_fortran_env, only : int32, int64, real64
   !use snappy_mod, only: Box, compress_box_array, decompress_box_array
   implicit none
   private
   public :: Chunk, CompressedChunks, compress, decompress, compress_to_chunks, decompress_from_chunks

   ! ---------------------------------------------------------
   ! Hardware/R-Tree Tuning Constants
   ! ---------------------------------------------------------
   integer(kind=int64), parameter :: LEAVES_PER_CHUNK = 4096_int64
   integer(kind=int64), parameter :: BOXES_PER_CHUNK  = K_LEAF_CAPACITY * LEAVES_PER_CHUNK

   ! ---------------------------------------------------------
   ! 1. The Individual Chunk Data Structure
   ! ---------------------------------------------------------
   type :: Chunk
      integer(kind=int64) :: num_boxes          ! Exact number of boxes in this chunk
      integer(kind=int64) :: compressed_size    ! Size of the byte array
      character(kind=c_char), allocatable :: data(:) ! The Snappy compressed bytes
   end type Chunk

   ! ---------------------------------------------------------
   ! 2. The Master 'CompressedChunks' Structure
   ! ---------------------------------------------------------
   type :: CompressedChunks
      integer(kind=int64) :: total_boxes
      integer(kind=int64) :: num_chunks
      type(Chunk), allocatable :: chunks(:)
   end type CompressedChunks

   ! ---------------------------------------------------------
   ! Interfaces to match your required API
   ! ---------------------------------------------------------
   interface compress
      module procedure compress_to_chunks
   end interface compress

   interface decompress
      module procedure decompress_from_chunks
   end interface decompress

contains

   ! ---------------------------------------------------------
   ! COMPRESS: Takes a massive Box array and populates 'cchunk'
   ! ---------------------------------------------------------
   subroutine compress_to_chunks(boxes, cchunk)
      ! Note: contiguous allows us to safely slice and pass to Snappy
      type(Box), intent(in), target, contiguous :: boxes(:)
      type(CompressedChunks), intent(inout) :: cchunk
      integer(kind=int64) :: current_start, current_end, i
      character(kind=c_char), allocatable :: tmp_bytes(:)
      cchunk%total_boxes = size(boxes, kind=int64)
      ! Integer math trick to calculate the exact number of chunks needed
      ! (Equivalent to ceiling(total_boxes / BOXES_PER_CHUNK))
      cchunk%num_chunks = (cchunk%total_boxes + BOXES_PER_CHUNK - 1_int64) / BOXES_PER_CHUNK
      if (allocated(cchunk%chunks)) deallocate(cchunk%chunks)
      allocate(cchunk%chunks(cchunk%num_chunks))
      current_start = 1_int64
      !$omp parallel do default(none) &
      !$omp shared(cchunk, boxes) &
      !$omp private(i, current_start, current_end, tmp_bytes)
      do i = 1_int64, cchunk%num_chunks
         ! Ensure the last chunk doesn't overrun the array bounds
         current_start = (i - 1_int64) * BOXES_PER_CHUNK + 1_int64
         current_end = min(current_start + BOXES_PER_CHUNK - 1_int64, cchunk%total_boxes)
         cchunk%chunks(i)%num_boxes = current_end - current_start + 1_int64
         ! Pass just the slice into your snappy_mod
         tmp_bytes = compress_box_array(boxes(current_start:current_end))
         cchunk%chunks(i)%compressed_size = size(tmp_bytes, kind=int64)
         call move_alloc(tmp_bytes, cchunk%chunks(i)%data)
      end do
      !$omp end parallel do
   end subroutine compress_to_chunks

   ! ---------------------------------------------------------
   ! DECOMPRESS: Takes 'cchunk' and restores the allocatable Box array
   ! ---------------------------------------------------------
   subroutine decompress_from_chunks(cchunk, boxes)
      type(CompressedChunks), intent(in) :: cchunk
      type(Box), allocatable, intent(out) :: boxes(:)

      integer(kind=int64) :: current_start, current_end, i
      type(Box), allocatable :: temp_boxes(:)

      ! 1. Allocate the master Fortran array to exactly the right size
      allocate(boxes(cchunk%total_boxes))

      ! 2. Open parallel region.
      ! 'temp_boxes' is made private so each thread gets its own unallocated array.
      !$omp parallel default(none) &
      !$omp shared(cchunk, boxes) &
      !$omp private(i, current_start, current_end, temp_boxes)

      ! Allocate the thread-local temporary buffer ONCE per thread
      ! (Assuming BOXES_PER_CHUNK is a module parameter)
      allocate(temp_boxes(BOXES_PER_CHUNK))

      ! 3. Distribute the loop iterations among threads
      !$omp do
      do i = 1_int64, cchunk%num_chunks
         current_start = ((i - 1_int64) * BOXES_PER_CHUNK) + 1_int64
         current_end = current_start + cchunk%chunks(i)%num_boxes - 1_int64

         if ((current_end - current_start + 1_int64) /= cchunk%chunks(i)%num_boxes) then
            print *, "CRITICAL MISMATCH at chunk ", i
         end if

         ! Decompress just this specific chunk into the thread's private array
         call decompress_box_array(cchunk%chunks(i)%data, temp_boxes)

         ! Copy the uncompressed data directly into its place in the master array
         boxes(current_start:current_end) = temp_boxes(1:cchunk%chunks(i)%num_boxes)
      end do
      !$omp end do

      ! Clean up the thread-local buffer before the thread exits
      deallocate(temp_boxes)

      !$omp end parallel
   end subroutine decompress_from_chunks
end module CompressionChunkManagerModule

module BoxCodecModule
  use CommonModule
  use GeometryModule
  use SnappyCompressionModule
  use, intrinsic :: iso_c_binding, only: c_int, c_long, c_size_t
  use, intrinsic :: iso_fortran_env, only: int8, int16, int32, int64
  implicit none
  integer(int64), parameter :: K_MAX_REF_INDEX = int(huge(0_int16), int64)   !> largest dictionary reference
  private
  public ::  BoxCodec, codec_init_concrete, CompressBoxesUsingCodec, DecompressBoxesUsingCodec
  public :: CompressedChunk, CompressedStream
  public :: CompressBoxesToStream, DecompressStreamToBoxes, ValidateCompressedStream
  public :: BOXES_PER_CHUNK, K_MAX_RAW_CHUNK_BYTES
  public :: COMPRESSION_METHOD_NONE, COMPRESSION_METHOD_SNAPPY, COMPRESSION_METHOD_ZLIB, COMPRESSION_METHOD_ZSTD
  ! L1-resident open-addressed hash table size (power of 2) for O(1) W/H lookup
  integer(int32), parameter :: K_CODEC_HASH_SIZE = 4096_int32
  integer(int32), parameter :: K_CODEC_HASH_MASK = 4095_int32

  type :: BoxCodec
     integer(int64), allocatable :: unique_w(:)
     integer(int64), allocatable :: unique_h(:)
     integer(int32), allocatable :: w_hash(:)
     integer(int32), allocatable :: h_hash(:)
     integer(int64) :: num_w = 0
     integer(int64) :: num_h = 0
     integer(int64) :: current_w_index = 0
     integer(int64) :: current_h_index = 0
     integer(int64) :: current_w = 0
     integer(int64) :: current_h = 0
     logical        :: has_current_w = .false.
     logical        :: has_current_h = .false.
     integer(K_COORDINATE_KIND) :: current_x = 0
     integer(K_COORDINATE_KIND) :: current_y = 0
     logical :: w_hash_valid = .true.
     logical :: h_hash_valid = .true.
   contains
     procedure :: init => codec_init
     procedure :: get_w_index => codec_get_w_index
     procedure :: get_h_index => codec_get_h_index
     procedure :: add_w => codec_add_w
     procedure :: add_h => codec_add_h
  end type BoxCodec

  ! Adjust this based on your L2/L3 cache sizes.
  ! 65536 boxes * 32 bytes = ~2MB uncompressed per chunk.
  integer(int64), parameter :: BOXES_PER_CHUNK = 65536_int64
  !> Raw (codec) bytes of one chunk are bounded: infobyte + 4 varints of <= 5 bytes each per
  !> box (21 B); the compressor's buffer is 40 B/box, which is also the reader's limit.
  integer(int64), parameter :: K_MAX_RAW_CHUNK_BYTES = BOXES_PER_CHUNK * 40_int64
  enum, bind(C)
     enumerator :: COMPRESSION_METHOD_NONE   = 0 !> this is simple BIN
     enumerator :: COMPRESSION_METHOD_SNAPPY = 1
     enumerator :: COMPRESSION_METHOD_ZLIB   = 2
     enumerator :: COMPRESSION_METHOD_ZSTD   = 3
  end enum
  type :: CompressedChunk
     integer(int64) :: num_boxes = 0
     integer(int64) :: raw_byte_size = 0
     integer(int64) :: compressed_size = 0
     integer(int8), allocatable :: data(:)
  end type CompressedChunk

  type :: CompressedStream
     integer(int64) :: total_boxes = 0
     integer(int64) :: num_chunks = 0
     type(CompressedChunk), allocatable :: chunks(:)
     integer :: compression_method = 1
     integer(kind=c_int) :: layer_properties = 0
     integer(kind=int64), pointer :: arr(:) => null()
     integer(kind=int64) :: pnum_len = 0      !> PNUM entries restored from a spill file (0 = none)
  end type CompressedStream

contains

  ! ==================================================================
  ! Codec Procedures (concrete init avoids ifx polymorphic RTTI writes
  ! inside OpenMP parallel compression/decompression loops)
  ! ==================================================================
  subroutine codec_init_concrete(this, capacity)
    type(BoxCodec), intent(inout) :: this
    integer, intent(in), optional :: capacity
    integer :: cap
    integer, parameter :: K_WH_CAPACITY = 1024 !> we expand, so this only impacts memory re-alloc
    cap = K_WH_CAPACITY
    if (present(capacity)) cap = capacity

    ! Only allocate the memory if it hasn't been allocated yet.
    ! This makes calling init() on subsequent chunks extremely fast.
    if (.not. allocated(this%unique_w)) allocate(this%unique_w(cap))
    if (.not. allocated(this%unique_h)) allocate(this%unique_h(cap))
    ! Tables may have grown for a previous chunk with many unique sizes; start each chunk small.
    if (allocated(this%w_hash)) then
       if (size(this%w_hash) /= K_CODEC_HASH_SIZE) deallocate(this%w_hash)
    end if
    if (allocated(this%h_hash)) then
       if (size(this%h_hash) /= K_CODEC_HASH_SIZE) deallocate(this%h_hash)
    end if
    if (.not. allocated(this%w_hash)) allocate(this%w_hash(0:K_CODEC_HASH_MASK))
    if (.not. allocated(this%h_hash)) allocate(this%h_hash(0:K_CODEC_HASH_MASK))

    ! Reset the state variables so the new chunk starts fresh
    this%w_hash = 0_int32
    this%h_hash = 0_int32
    this%w_hash_valid = .true.
    this%h_hash_valid = .true.
    this%num_w = 0
    this%num_h = 0
    this%current_w_index = 0
    this%current_h_index = 0
    this%current_w = 0
    this%current_h = 0
    this%has_current_w = .false.
    this%has_current_h = .false.

    ! Reset the anchor states for the delta optimization
    this%current_x = 0
    this%current_y = 0
  end subroutine codec_init_concrete

  subroutine codec_init(this, capacity)
    class(BoxCodec), intent(inout) :: this
    integer, intent(in), optional :: capacity
    select type (this)
    type is (BoxCodec)
       call codec_init_concrete(this, capacity)
    end select
  end subroutine codec_init

  pure function codec_hash_slot(val, mask) result(slot)
    integer(int64), intent(in) :: val
    integer(int32), intent(in) :: mask
    integer(int32) :: slot
    integer(int64) :: h
    h = val * 2654435761_int64
    h = ieor(h, shiftr(h, 16))
    slot = int(iand(h, int(mask, int64)), int32)
  end function codec_hash_slot

  !> Rebuild an open-addressed table at twice its size from the dictionary (insertion order is
  !> untouched, so dictionary indices -- and therefore the encoded bytes -- do not change).
  !> nsys/timing showed chunks with > 2048 unique widths/heights falling back to a linear
  !> dictionary scan per box when the old fixed 4096-slot table was simply disabled.
  subroutine codec_rehash(table, keys, nkeys)
    integer(int32), allocatable, intent(inout) :: table(:)
    integer(int64), intent(in) :: keys(:)
    integer(int64), intent(in) :: nkeys
    integer(int32) :: newsize, mask, slot
    integer(int64) :: i
    newsize = 2_int32 * int(size(table), int32)
    mask = newsize - 1_int32
    deallocate(table)
    allocate(table(0:mask))
    table = 0_int32
    do i = 1, nkeys
       slot = codec_hash_slot(keys(i), mask)
       do while (table(slot) /= 0_int32)
          slot = iand(slot + 1_int32, mask)
       end do
       table(slot) = int(i, int32)
    end do
  end subroutine codec_rehash

  ! Per-box dictionary lookups: the *_c procedures take type(BoxCodec) (no class(...) dummy, no
  ! type-bound dispatch), and CompressBoxesUsingCodec / DecompressBoxesUsingCodec call them
  ! directly; ifx otherwise writes polymorphic descriptor data on every call inside the OpenMP
  ! chunk loops. The type-bound names (get_w_index, add_w, ...) remain as thin wrappers.
  ! O(1) open-addressed L1 hash lookup (falls back to linear scan only if >2048 unique values)
  function codec_get_w_index_c(this, w) result(idx)
    type(BoxCodec), intent(in) :: this
    integer(int64), intent(in) :: w
    integer(int64) :: idx, i
    integer(int32) :: slot, entry_idx, mask
    idx = -1_int64
    if (this%w_hash_valid .and. allocated(this%w_hash)) then
       mask = int(size(this%w_hash), int32) - 1_int32
       slot = codec_hash_slot(w, mask)
       do
          entry_idx = this%w_hash(slot)
          if (entry_idx == 0_int32) return
          if (this%unique_w(entry_idx) == w) then
             idx = int(entry_idx, int64)
             return
          end if
          slot = iand(slot + 1_int32, mask)
       end do
    else
       do i = 1, this%num_w
          if (this%unique_w(i) == w) then
             idx = i
             return
          end if
       end do
    end if
  end function codec_get_w_index_c

  function codec_get_w_index(this, w) result(idx)
    class(BoxCodec), intent(in) :: this
    integer(K_COORDINATE_KIND), intent(in) :: w
    integer(int64) :: idx
    idx = -1_int64
    select type (this)
    type is (BoxCodec)
       idx = codec_get_w_index_c(this, int(w, int64))
    end select
  end function codec_get_w_index

  function codec_get_h_index_c(this, h) result(idx)
    type(BoxCodec), intent(in) :: this
    integer(int64), intent(in) :: h
    integer(int64) :: idx, i
    integer(int32) :: slot, entry_idx, mask
    idx = -1_int64
    if (this%h_hash_valid .and. allocated(this%h_hash)) then
       mask = int(size(this%h_hash), int32) - 1_int32
       slot = codec_hash_slot(h, mask)
       do
          entry_idx = this%h_hash(slot)
          if (entry_idx == 0_int32) return
          if (this%unique_h(entry_idx) == h) then
             idx = int(entry_idx, int64)
             return
          end if
          slot = iand(slot + 1_int32, mask)
       end do
    else
       do i = 1, this%num_h
          if (this%unique_h(i) == h) then
             idx = i
             return
          end if
       end do
    end if
  end function codec_get_h_index_c

  function codec_get_h_index(this, h) result(idx)
    class(BoxCodec), intent(in) :: this
    integer(K_COORDINATE_KIND), intent(in) :: h
    integer(int64) :: idx
    idx = -1_int64
    select type (this)
    type is (BoxCodec)
       idx = codec_get_h_index_c(this, int(h, int64))
    end select
  end function codec_get_h_index

  subroutine codec_add_w_c(this, w, idx)
    type(BoxCodec), intent(inout) :: this
    integer(int64), intent(in) :: w
    integer(int64), intent(out) :: idx
    integer(int64), allocatable :: temp(:)
    integer(int32) :: slot, mask

    if (this%num_w >= size(this%unique_w, kind=int64)) then
       ! Reallocate double capacity
       allocate(temp(size(this%unique_w, kind=int64) * 2))
       temp(1:this%num_w) = this%unique_w(1:this%num_w)
       call move_alloc(temp, this%unique_w)
    end if
    this%num_w = this%num_w + 1_int64
    this%unique_w(this%num_w) = w
    idx = this%num_w
    if (this%w_hash_valid .and. allocated(this%w_hash)) then
       if (2_int64 * this%num_w > size(this%w_hash, kind=int64)) then
          ! Load factor would exceed 1/2: grow (rehash includes the new key at index num_w).
          call codec_rehash(this%w_hash, this%unique_w, this%num_w)
       else
          mask = int(size(this%w_hash), int32) - 1_int32
          slot = codec_hash_slot(w, mask)
          do while (this%w_hash(slot) /= 0_int32)
             slot = iand(slot + 1_int32, mask)
          end do
          this%w_hash(slot) = int(idx, int32)
       end if
    end if
  end subroutine codec_add_w_c

  subroutine codec_add_w(this, w, idx)
    class(BoxCodec), intent(inout) :: this
    integer(K_COORDINATE_KIND), intent(in) :: w
    integer(int64), intent(out) :: idx
    idx = -1_int64
    select type (this)
    type is (BoxCodec)
       call codec_add_w_c(this, int(w, int64), idx)
    end select
  end subroutine codec_add_w

  subroutine codec_add_h_c(this, h, idx)
    type(BoxCodec), intent(inout) :: this
    integer(int64), intent(in) :: h
    integer(int64), intent(out) :: idx
    integer(int64), allocatable :: temp(:)
    integer(int32) :: slot, mask

    if (this%num_h >= size(this%unique_h, kind=int64)) then
       allocate(temp(size(this%unique_h, kind=int64) * 2))
       temp(1:this%num_h) = this%unique_h(1:this%num_h)
       call move_alloc(temp, this%unique_h)
    end if
    this%num_h = this%num_h + 1_int64
    this%unique_h(this%num_h) = h
    idx = this%num_h
    if (this%h_hash_valid .and. allocated(this%h_hash)) then
       if (2_int64 * this%num_h > size(this%h_hash, kind=int64)) then
          ! Load factor would exceed 1/2: grow (rehash includes the new key at index num_h).
          call codec_rehash(this%h_hash, this%unique_h, this%num_h)
       else
          mask = int(size(this%h_hash), int32) - 1_int32
          slot = codec_hash_slot(h, mask)
          do while (this%h_hash(slot) /= 0_int32)
             slot = iand(slot + 1_int32, mask)
          end do
          this%h_hash(slot) = int(idx, int32)
       end if
    end if
  end subroutine codec_add_h_c

  subroutine codec_add_h(this, h, idx)
    class(BoxCodec), intent(inout) :: this
    integer(K_COORDINATE_KIND), intent(in) :: h
    integer(int64), intent(out) :: idx
    idx = -1_int64
    select type (this)
    type is (BoxCodec)
       call codec_add_h_c(this, int(h, int64), idx)
    end select
  end subroutine codec_add_h

  pure function zigzag_encode64(val) result(res)
    integer(int64), intent(in) :: val
    integer(int64) :: res
    ! If val is negative, maps to (-val * 2) - 1; non-negative maps to val * 2
    res = ieor(shiftl(val, 1), merge(-1_int64, 0_int64, val < 0_int64))
  end function zigzag_encode64

  pure function zigzag_decode64(val) result(res)
    integer(int64), intent(in) :: val
    integer(int64) :: res
    ! shiftr: Logical right shift (fills upper bits with 0)
    res = ieor(shiftr(val, 1), -iand(val, 1_int64))
  end function zigzag_decode64

  subroutine write_varint(stream, pos, val)
    integer(int8), intent(inout) :: stream(:)
    integer(int64), intent(inout) :: pos
    integer(int64), intent(in) :: val
    integer(int64) :: temp
    integer(int8) :: byte_val

    temp = val
    do
       byte_val = int(iand(temp, 127_int64), int8)
       temp = shiftr(temp, 7) ! FORCE logical right shift to ensure termination

       if (temp == 0) then
          stream(pos) = byte_val
          pos = pos + 1_int64
          exit
       else
          stream(pos) = ibset(byte_val, 7) 
          pos = pos + 1_int64
       end if
    end do
  end subroutine write_varint

  subroutine read_varint(stream, pos, val)
    integer(int8), intent(in) :: stream(:)
    integer(int64), intent(inout) :: pos
    integer(int64), intent(out) :: val
    integer(int64) :: shift_amount
    integer(int8) :: byte_val

    val = 0_int64
    shift_amount = 0_int64
    do
       byte_val = stream(pos)
       pos = pos + 1
       val = ior(val, ishft(iand(int(byte_val, int64), 127_int64), shift_amount))
       if (.not. btest(byte_val, 7)) exit
       shift_amount = shift_amount + 7
    end do
  end subroutine read_varint

  subroutine append_int8(stream, pos, val)
    integer(int8), intent(inout) :: stream(:)
    integer(int64), intent(inout) :: pos
    integer(int8), intent(in) :: val
    stream(pos) = val
    pos = pos + 1
  end subroutine append_int8

  subroutine append_int16(stream, pos, val)
    integer(int8), intent(inout) :: stream(:)
    integer(int64), intent(inout) :: pos
    integer(int16), intent(in) :: val
    integer(int8) :: bytes(2)
    bytes = transfer(val, bytes)
    stream(pos : pos+1) = bytes
    pos = pos + 2
  end subroutine append_int16

  subroutine read_int8(stream, pos, val)
    integer(int8), intent(in) :: stream(:)
    integer(int64), intent(inout) :: pos
    integer(int8), intent(out) :: val
    val = stream(pos)
    pos = pos + 1
  end subroutine read_int8

  subroutine read_int16(stream, pos, val)
    integer(int8), intent(in) :: stream(:)
    integer(int64), intent(inout) :: pos
    integer(int16), intent(out) :: val
    integer(int8) :: bytes(2)
    bytes = stream(pos : pos+1)
    val = transfer(bytes, val)
    pos = pos + 2
  end subroutine read_int16

  ! ==================================================================
  ! Main Decompression Engine
  ! ==================================================================
  !> Decode num_boxes boxes from in_stream(1:stream_len). Every read is bounds-checked against
  !> stream_len and every dictionary index against the dictionary, so a corrupt or foreign
  !> payload is reported instead of reading out of bounds. ierr (optional): 0 ok, 1 stream
  !> overrun, 2 bad dictionary index, 3 value out of coordinate range. Without ierr an error
  !> ends the run (error stop).
  subroutine DecompressBoxesUsingCodec(in_stream, stream_len, num_boxes, boxes, local_codec, ierr)
    integer(int8), intent(in) :: in_stream(:)
    integer(int64), intent(in) :: stream_len, num_boxes
    type(Box), intent(inout) :: boxes(:)
    type(BoxCodec), intent(inout) :: local_codec
    integer, intent(out), optional :: ierr

    integer(int64) :: i, pos, dummy_idx, val64, slen
    integer(int8) :: infobyte
    integer(int64) :: dx, dy, w, h, cur_x, cur_y, nx2, ny2
    integer(int16) :: wire_idx
    integer :: err
    logical :: box_is_square
    integer(int64), parameter :: K_MAX_COORD = int(huge(0_K_COORDINATE_KIND), int64)
    integer(int64), parameter :: K_MIN_COORD = -K_MAX_COORD - 1_int64
    integer(int64), parameter :: K_MAX_SPAN  = K_MAX_COORD - K_MIN_COORD
    integer(int64), parameter :: K_MAX_ZZ    = 2_int64 * K_MAX_SPAN

    if (.not. allocated(local_codec%unique_w) .or. .not. allocated(local_codec%unique_h)) then
       call codec_init_concrete(local_codec)
    end if
    ! FORCE RESET STATE FOR THIS CHUNK (No reallocation)
    local_codec%num_w = 0
    local_codec%num_h = 0
    local_codec%current_w_index = 0
    local_codec%current_h_index = 0
    local_codec%current_w = 0
    local_codec%current_h = 0
    local_codec%has_current_w = .false.
    local_codec%has_current_h = .false.
    local_codec%current_x = 0
    local_codec%current_y = 0
    local_codec%w_hash_valid = .false.
    local_codec%h_hash_valid = .false.
    pos = 1_int64
    err = 0
    cur_x = 0_int64
    cur_y = 0_int64
    slen = min(stream_len, size(in_stream, kind=int64))
    if (num_boxes > size(boxes, kind=int64) .or. num_boxes < 0) err = 1

    do i = 1_int64, num_boxes
       if (err /= 0) exit
       ! Read INFOBYTE
       if (pos > slen) then
          err = 1; exit
       end if
       call read_int8(in_stream, pos, infobyte)
       box_is_square = btest(infobyte, 4)

       ! 1. Reconstruct Anchors (ZigZag Decode in int64, bounds-checked to int32)
       if (btest(infobyte, 5)) then
          call read_varint_checked(in_stream, slen, pos, val64, err)
          if (err /= 0) exit
          if (val64 < 0 .or. val64 > K_MAX_ZZ) then
             err = 3; exit
          end if
          dx = zigzag_decode64(val64)
          cur_x = cur_x + dx
          if (cur_x < K_MIN_COORD .or. cur_x > K_MAX_COORD) then
             err = 3; exit
          end if
          local_codec%current_x = int(cur_x, K_COORDINATE_KIND)
       end if

       if (btest(infobyte, 6)) then
          call read_varint_checked(in_stream, slen, pos, val64, err)
          if (err /= 0) exit
          if (val64 < 0 .or. val64 > K_MAX_ZZ) then
             err = 3; exit
          end if
          dy = zigzag_decode64(val64)
          cur_y = cur_y + dy
          if (cur_y < K_MIN_COORD .or. cur_y > K_MAX_COORD) then
             err = 3; exit
          end if
          local_codec%current_y = int(cur_y, K_COORDINATE_KIND)
       end if

       ! 2. Reconstruct Width
       if (btest(infobyte, 0)) then
          if (btest(infobyte, 1)) then
             call read_varint_checked(in_stream, slen, pos, val64, err)
             if (err /= 0) exit
             if (val64 < -K_MAX_SPAN .or. val64 > K_MAX_SPAN) then
                err = 3; exit
             end if
             w = val64
             if (local_codec%num_w < K_MAX_REF_INDEX) then
                call codec_add_w_c(local_codec, w, dummy_idx)
                local_codec%current_w_index = dummy_idx
             else
                local_codec%current_w_index = -1_int64
             end if
             local_codec%current_w = w
             local_codec%has_current_w = .true.
          else
             if (pos + 1 > slen) then
                err = 1; exit
             end if
             call read_int16(in_stream, pos, wire_idx)
             if (wire_idx < 1 .or. wire_idx > local_codec%num_w) then
                err = 2; exit
             end if
             w = local_codec%unique_w(wire_idx)
             local_codec%current_w_index = int(wire_idx, kind=int64)
             local_codec%current_w = w
             local_codec%has_current_w = .true.
          end if
       else
          if (.not. local_codec%has_current_w) then
             err = 2; exit
          end if
          w = local_codec%current_w
       end if

       ! 3. Reconstruct Height
       if (box_is_square) then
          h = w
       else
          if (btest(infobyte, 2)) then
             if (btest(infobyte, 3)) then
                call read_varint_checked(in_stream, slen, pos, val64, err)
                if (err /= 0) exit
                if (val64 < -K_MAX_SPAN .or. val64 > K_MAX_SPAN) then
                   err = 3; exit
                end if
                h = val64
                if (local_codec%num_h < K_MAX_REF_INDEX) then
                   call codec_add_h_c(local_codec, h, dummy_idx)
                   local_codec%current_h_index = dummy_idx
                else
                   local_codec%current_h_index = -1_int64
                end if
                local_codec%current_h = h
                local_codec%has_current_h = .true.
             else
                if (pos + 1 > slen) then
                   err = 1; exit
                end if
                call read_int16(in_stream, pos, wire_idx)
                if (wire_idx < 1 .or. wire_idx > local_codec%num_h) then
                   err = 2; exit
                end if
                h = local_codec%unique_h(wire_idx)
                local_codec%current_h_index = int(wire_idx, kind=int64)
                local_codec%current_h = h
                local_codec%has_current_h = .true.
             end if
          else
             if (.not. local_codec%has_current_h) then
                err = 2; exit
             end if
             h = local_codec%current_h
          end if
       end if

       ! 4. Finalize Box (checked against 32-bit coordinate bounds)
       nx2 = cur_x + w
       ny2 = cur_y + h
       if (nx2 < K_MIN_COORD .or. nx2 > K_MAX_COORD .or. &
           ny2 < K_MIN_COORD .or. ny2 > K_MAX_COORD) then
          err = 3; exit
       end if
       boxes(i)%x1 = int(cur_x, K_COORDINATE_KIND)
       boxes(i)%y1 = int(cur_y, K_COORDINATE_KIND)
       boxes(i)%x2 = int(nx2, K_COORDINATE_KIND)
       boxes(i)%y2 = int(ny2, K_COORDINATE_KIND)
    end do
    if (present(ierr)) then
       ierr = err
    else if (err /= 0) then
       error stop 'DecompressBoxesUsingCodec: corrupt box stream'
    end if
  end subroutine DecompressBoxesUsingCodec

  !> read_varint with an end-of-buffer check and at most 10 bytes (64 bits).
  subroutine read_varint_checked(stream, slen, pos, val, err)
    integer(int8), intent(in) :: stream(:)
    integer(int64), intent(in) :: slen
    integer(int64), intent(inout) :: pos
    integer(int64), intent(out) :: val
    integer, intent(inout) :: err
    integer(int64) :: shift_amount
    integer(int8) :: byte_val
    val = 0_int64
    shift_amount = 0_int64
    do
       if (pos > slen .or. shift_amount > 63) then
          err = 1
          return
       end if
       byte_val = stream(pos)
       pos = pos + 1
       val = ior(val, ishft(iand(int(byte_val, int64), 127_int64), int(shift_amount)))
       if (.not. btest(byte_val, 7)) exit
       shift_amount = shift_amount + 7
    end do
  end subroutine read_varint_checked
  ! =========================================================
  ! DYNAMIC STREAM BUFFER MANAGEMENT
  ! =========================================================
  subroutine ensure_capacity(stream, pos, needed, capacity)
    integer(int8), allocatable, intent(inout) :: stream(:)
    integer(int64), intent(in) :: pos, needed
    integer(int64), intent(inout) :: capacity
    integer(int8), allocatable :: temp(:)

    ! If the current position plus what we are about to write exceeds the buffer...
    if (pos + needed - 1_int64 > capacity) then
       ! Double the capacity to amortize allocation costs
       capacity = capacity * 2_int64 + needed
       allocate(temp(capacity))

       ! Copy existing data to the new temporary buffer
       if (pos > 1_int64) then
          temp(1 : pos-1_int64) = stream(1 : pos-1_int64)
       end if

       ! move_alloc safely transfers the allocation from 'temp' to 'stream'
       ! and automatically deallocates the old 'stream' memory.
       call move_alloc(from=temp, to=stream)
    end if
  end subroutine ensure_capacity
  ! ==================================================================
  ! Main Compression Engine
  ! ==================================================================
  subroutine CompressBoxesUsingCodec(boxes, codec_state, out_stream, bytes_written)
    type(Box), intent(in) :: boxes(:)
    type(BoxCodec), intent(inout) :: codec_state
    integer(int8), allocatable, intent(inout) :: out_stream(:)
    integer(int64), intent(out) :: bytes_written

    integer(int64) :: i, stream_cap
    integer(int8) :: infobyte
    integer(int64) :: w, h, dx, dy
    integer(int64) :: w_idx, h_idx
    integer(int16) :: wire_idx
    logical :: box_is_square

    if (.not. allocated(out_stream)) allocate(out_stream(1024 * 1024))
    stream_cap = size(out_stream, kind=int64)
    bytes_written = 1_int64

    ! Initialize only if buffers are not allocated (avoids double-zeroing per chunk)
    if (.not. allocated(codec_state%unique_w) .or. .not. allocated(codec_state%w_hash)) then
       call codec_init_concrete(codec_state)
    end if

    do i = 1, size(boxes, kind=int64)
       w = int(boxes(i)%x2, int64) - int(boxes(i)%x1, int64)
       h = int(boxes(i)%y2, int64) - int(boxes(i)%y1, int64)
       infobyte = 0_int8

       ! 1. Evaluate Shape (Square Optimization)
       box_is_square = (w == h)
       if (box_is_square) infobyte = ibset(infobyte, 4)

       ! 2. Evaluate Anchors (Delta / ZigZag Optimization in int64)
       dx = int(boxes(i)%x1, int64) - int(codec_state%current_x, int64)
       if (dx /= 0_int64) then
          infobyte = ibset(infobyte, 5)
          codec_state%current_x = boxes(i)%x1
       end if

       dy = int(boxes(i)%y1, int64) - int(codec_state%current_y, int64)
       if (dy /= 0_int64) then
          infobyte = ibset(infobyte, 6)
          codec_state%current_y = boxes(i)%y1
       end if

       ! 3. Evaluate Width (bounded dictionary: at most K_MAX_REF_INDEX entries)
       if (.not. codec_state%has_current_w .or. w /= codec_state%current_w) then
          w_idx = codec_get_w_index_c(codec_state, w)
          infobyte = ibset(infobyte, 0)
          if (w_idx <= 0 .or. w_idx > K_MAX_REF_INDEX) then
             infobyte = ibset(infobyte, 1)
             if (codec_state%num_w < K_MAX_REF_INDEX) then
                call codec_add_w_c(codec_state, w, w_idx)
             else
                w_idx = -1_int64
             end if
          end if
          codec_state%current_w_index = w_idx
          codec_state%current_w = w
          codec_state%has_current_w = .true.
       end if

       ! 4. Evaluate Height (Skipped entirely if Square)
       if (.not. box_is_square) then
          if (.not. codec_state%has_current_h .or. h /= codec_state%current_h) then
             h_idx = codec_get_h_index_c(codec_state, h)
             infobyte = ibset(infobyte, 2)
             if (h_idx <= 0 .or. h_idx > K_MAX_REF_INDEX) then
                infobyte = ibset(infobyte, 3)
                if (codec_state%num_h < K_MAX_REF_INDEX) then
                   call codec_add_h_c(codec_state, h, h_idx)
                else
                   h_idx = -1_int64
                end if
             end if
             codec_state%current_h_index = h_idx
             codec_state%current_h = h
             codec_state%has_current_h = .true.
          end if
       end if

       ! Ensure enough capacity for worst-case box (Infobyte + 4 VarInts of <=10 B each = 41 B)
       call ensure_capacity(out_stream, bytes_written, 48_int64, stream_cap)

       ! Write INFOBYTE
       call append_int8(out_stream, bytes_written, infobyte)

       ! Write Anchor Deltas (ZigZag VarInt)
       if (btest(infobyte, 5)) call write_varint(out_stream, bytes_written, zigzag_encode64(dx))
       if (btest(infobyte, 6)) call write_varint(out_stream, bytes_written, zigzag_encode64(dy))

       ! Write W Payload
       if (btest(infobyte, 0)) then
          if (btest(infobyte, 1)) then
             call write_varint(out_stream, bytes_written, w)
          else
             wire_idx = int(w_idx, kind=int16)
             call append_int16(out_stream, bytes_written, wire_idx)
          end if
       end if

       ! Write H Payload
       if (.not. box_is_square) then
          if (btest(infobyte, 2)) then
             if (btest(infobyte, 3)) then
                call write_varint(out_stream, bytes_written, h)
             else
                wire_idx = int(h_idx, kind=int16)
                call append_int16(out_stream, bytes_written, wire_idx)
             end if
          end if
       end if
    end do

    bytes_written = bytes_written - 1_int64 
  end subroutine CompressBoxesUsingCodec
  ! ==================================================================
  ! PARALLEL COMPRESSION PIPELINE
  ! ==================================================================
  subroutine CompressBoxesToStream(boxes, stream, method_to_use)
    use iso_c_binding, only: c_size_t
    ! Assumes 'c_max_compressed_length' is accessible via your interface block

    type(Box), intent(in), target, contiguous :: boxes(:)
    type(CompressedStream), intent(inout) :: stream
    integer, intent(in) :: method_to_use
    integer(int64) :: i, current_start, current_end

    ! Buffer Capacity Math
    integer(int64) :: max_raw_bytes, max_comp_bytes
    integer(c_size_t) :: c_max_raw

    ! Thread-local variables
    type(BoxCodec) :: local_codec
    integer(int8), allocatable, target :: thread_raw_buf(:)
    integer(int8), allocatable, target :: thread_comp_buf(:)
    integer(int64) :: actual_raw_len, actual_comp_len
    logical :: comp_failed

    comp_failed = .false.
    stream%total_boxes = size(boxes, kind=int64)
    stream%num_chunks = (stream%total_boxes + BOXES_PER_CHUNK - 1_int64) / BOXES_PER_CHUNK
    if (allocated(stream%chunks)) deallocate(stream%chunks)
    allocate(stream%chunks(stream%num_chunks))

    ! Calculate maximum possible buffer sizes for a single chunk across all backends
    ! 4 integers per box * max 10 bytes per LEB128 VarInt
    max_raw_bytes = BOXES_PER_CHUNK * 40_int64
    c_max_raw = int(max_raw_bytes, c_size_t)
    max_comp_bytes = max( &
         int(c_max_compressed_length(c_max_raw), int64), &
         int(zlib_compress_bound(int(max_raw_bytes, c_long)), int64), &
         int(zstd_compress_bound(c_max_raw), int64))
    stream%compression_method = method_to_use
    !write(*,*) 'COMPRESSION METHOD TO USE: ', method_to_use
    !$omp parallel default(none) &
    !$omp shared(stream, boxes, max_raw_bytes, max_comp_bytes,method_to_use,comp_failed) &
    !$omp private(i, current_start, current_end, local_codec,&
    !$omp         thread_raw_buf, thread_comp_buf, actual_raw_len, actual_comp_len)    

    ! 1. Allocate thread-local buffers ONCE per thread
    allocate(thread_raw_buf(max_raw_bytes))
    allocate(thread_comp_buf(max_comp_bytes))

    !$omp do
    do i = 1_int64, stream%num_chunks
       current_start = (i - 1_int64) * BOXES_PER_CHUNK + 1_int64
       current_end = min(current_start + BOXES_PER_CHUNK - 1_int64, stream%total_boxes)
       call codec_init_concrete(local_codec)
       stream%chunks(i)%num_boxes = current_end - current_start + 1_int64

       ! 2. Compress geometry directly into the pre-allocated raw buffer
       call CompressBoxesUsingCodec(boxes(current_start:current_end), local_codec, &
            thread_raw_buf, actual_raw_len)

       stream%chunks(i)%raw_byte_size = actual_raw_len

       ! 3. Compress raw bytes directly into the pre-allocated snappy buffer
       select case(method_to_use)
          case(COMPRESSION_METHOD_SNAPPY)
             call snappy_compress_buffer(thread_raw_buf, actual_raw_len, &
                  thread_comp_buf, max_comp_bytes, actual_comp_len)
          case(COMPRESSION_METHOD_ZLIB)
             call zlib_compress_buffer(thread_raw_buf, actual_raw_len, &
                  thread_comp_buf, max_comp_bytes, actual_comp_len)
          case(COMPRESSION_METHOD_ZSTD)
             call zstd_compress_buffer(thread_raw_buf, actual_raw_len, &
                  thread_comp_buf, max_comp_bytes, actual_comp_len)
          case default
             error stop "ERROR: Unknown compression method requested."             
          end select
       if (actual_comp_len <= 0_int64 .and. actual_raw_len > 0_int64) then
          !$omp atomic write
          comp_failed = .true.
          actual_comp_len = 0_int64
       end if
       stream%chunks(i)%compressed_size = actual_comp_len

       ! 4. The ONLY allocation in the loop:
       ! We must allocate exactly enough memory to store the final chunk data permanently
       ! inside the stream structure so it outlives this subroutine.
       allocate(stream%chunks(i)%data(actual_comp_len))

       ! Slice copy from the thread buffer into the permanent stream structure
       stream%chunks(i)%data(1:actual_comp_len) = thread_comp_buf(1:actual_comp_len)

    end do
    !$omp end do

    ! Cleanup thread-local buffers
    deallocate(thread_raw_buf)
    deallocate(thread_comp_buf)
    if (allocated(local_codec%unique_w)) deallocate(local_codec%unique_w)
    if (allocated(local_codec%unique_h)) deallocate(local_codec%unique_h)
    if (allocated(local_codec%w_hash)) deallocate(local_codec%w_hash)
    if (allocated(local_codec%h_hash)) deallocate(local_codec%h_hash)

    !$omp end parallel
    if (comp_failed) error stop 'CompressBoxesToStream: compression library reported an error'
  end subroutine CompressBoxesToStream

  !> Structural check of a stream read from disk (or built in memory) before decoding:
  !> method, chunk count and per-chunk box counts, raw and compressed sizes. why: reason.
  logical function ValidateCompressedStream(stream, why) result(ok)
    type(CompressedStream), intent(in) :: stream
    character(len=*), intent(inout) :: why
    integer(int64) :: i, expect
    ok = .false.
    if (stream%compression_method /= COMPRESSION_METHOD_SNAPPY .and. &
        stream%compression_method /= COMPRESSION_METHOD_ZLIB .and. &
        stream%compression_method /= COMPRESSION_METHOD_ZSTD) then
       write(why, '(A,I0)') 'unknown compression method ', stream%compression_method
       return
    end if
    if (stream%total_boxes < 0) then
       why = 'negative box count'; return
    end if
    if (stream%num_chunks /= (stream%total_boxes + BOXES_PER_CHUNK - 1_int64) / BOXES_PER_CHUNK) then
       why = 'chunk count does not match the box count'; return
    end if
    if (stream%num_chunks > 0) then
       if (.not. allocated(stream%chunks)) then
          why = 'chunk table missing'; return
       end if
       if (size(stream%chunks, kind=int64) < stream%num_chunks) then
          why = 'chunk table too short'; return
       end if
    end if
    do i = 1, stream%num_chunks
       expect = min(BOXES_PER_CHUNK, stream%total_boxes - (i - 1_int64) * BOXES_PER_CHUNK)
       associate (c => stream%chunks(i))
         if (c%num_boxes /= expect) then
            write(why, '(A,I0,A)') 'chunk ', i, ' box count mismatch'; return
         end if
         if (c%raw_byte_size < c%num_boxes .or. c%raw_byte_size > K_MAX_RAW_CHUNK_BYTES) then
            write(why, '(A,I0,A)') 'chunk ', i, ' raw size out of range'; return
         end if
         if (c%compressed_size < 1) then
            write(why, '(A,I0,A)') 'chunk ', i, ' compressed size out of range'; return
         end if
         if (.not. allocated(c%data)) then
            write(why, '(A,I0,A)') 'chunk ', i, ' has no data'; return
         end if
         if (size(c%data, kind=int64) < c%compressed_size) then
            write(why, '(A,I0,A)') 'chunk ', i, ' data shorter than its size'; return
         end if
       end associate
    end do
    ok = .true.
  end function ValidateCompressedStream

  ! ==================================================================
  ! PARALLEL DECOMPRESSION PIPELINE
  ! ==================================================================
  !> status (optional): 0 ok, 1 invalid stream structure, 2 decompression failed or the
  !> decompressed length differs from the recorded raw size, 3 corrupt box stream.
  !> Without status an error ends the run (error stop).
  subroutine DecompressStreamToBoxes(stream, boxes, status)
    type(CompressedStream), intent(in) :: stream
    type(Box), allocatable, intent(out) :: boxes(:)
    integer, intent(out), optional :: status

    integer(int64) :: i, current_start, current_end, max_raw_size

    ! Thread-local variables (zero-copy directly into boxes slice; no temp_boxes needed)
    integer(int8), allocatable :: uncompressed_bytes(:)
    integer :: st, err, err_seen, cerr
    integer :: compression_method
    type(BoxCodec) :: local_codec
    character(len=160) :: why
    integer(int64) :: bad_chunk

    err = 0; bad_chunk = 0; why = ''
    if (.not. ValidateCompressedStream(stream, why)) then
       write(*,'(A,A)') 'ERROR: compressed stream: ', trim(why)
       allocate(boxes(0))
       if (present(status)) then
          status = 1
          return
       end if
       error stop 'DecompressStreamToBoxes: invalid compressed stream'
    end if
    compression_method = stream%compression_method
    allocate(boxes(stream%total_boxes))

    max_raw_size = 1
    do i = 1_int64, stream%num_chunks
       if (stream%chunks(i)%raw_byte_size > max_raw_size) then
          max_raw_size = stream%chunks(i)%raw_byte_size
       end if
    end do

    !$omp parallel default(none) &
    !$omp shared(stream, boxes, max_raw_size, compression_method, err, bad_chunk) &
    !$omp private(i, current_start, current_end, uncompressed_bytes, st, cerr, err_seen, local_codec)

    allocate(uncompressed_bytes(max_raw_size))
    call codec_init_concrete(local_codec)

    !$omp do
    do i = 1_int64, stream%num_chunks
       !$omp atomic read
       err_seen = err
       if (err_seen /= 0) cycle
       current_start = ((i - 1_int64) * BOXES_PER_CHUNK) + 1_int64
       current_end = current_start + stream%chunks(i)%num_boxes - 1_int64

       ! 1. Step 1 Decompression to raw bytes; each wrapper checks that exactly
       !    raw_byte_size bytes come out (never more than the destination slice).
       select case( compression_method )
          case(COMPRESSION_METHOD_SNAPPY)
             call snappy_uncompress_buffer( &
                  stream%chunks(i)%data, &
                  stream%chunks(i)%compressed_size, &
                  uncompressed_bytes(1 : stream%chunks(i)%raw_byte_size), &
                  stream%chunks(i)%raw_byte_size, &
                  st &
                  )
          case(COMPRESSION_METHOD_ZLIB)
             call zlib_uncompress_buffer( &
                  stream%chunks(i)%data, &
                  stream%chunks(i)%compressed_size, &
                  uncompressed_bytes(1 : stream%chunks(i)%raw_byte_size), &
                  stream%chunks(i)%raw_byte_size, &
                  st &
                  )
          case(COMPRESSION_METHOD_ZSTD)
             call zstd_uncompress_buffer( &
                  stream%chunks(i)%data, &
                  stream%chunks(i)%compressed_size, &
                  uncompressed_bytes(1 : stream%chunks(i)%raw_byte_size), &
                  stream%chunks(i)%raw_byte_size, &
                  st &
                  )
          case default
             st = 2
          end select
       if (st /= 0) then
          !$omp critical (bc_decomp_err)
          if (err == 0) then
             bad_chunk = i
             !$omp atomic write
             err = 2
          end if
          !$omp end critical (bc_decomp_err)
          cycle
       end if

       ! 2. Step 2 Decompression: Bytes directly into final boxes slice (zero-copy)
       call DecompressBoxesUsingCodec( &
            uncompressed_bytes(1 : stream%chunks(i)%raw_byte_size), &
            stream%chunks(i)%raw_byte_size, &
            stream%chunks(i)%num_boxes, &
            boxes(current_start:current_end), &
            local_codec, cerr &
            )
       if (cerr /= 0) then
          !$omp critical (bc_decomp_err)
          if (err == 0) then
             bad_chunk = i
             !$omp atomic write
             err = 3
          end if
          !$omp end critical (bc_decomp_err)
       end if

    end do
    !$omp end do

    deallocate(uncompressed_bytes)
    if (allocated(local_codec%unique_w)) deallocate(local_codec%unique_w)
    if (allocated(local_codec%unique_h)) deallocate(local_codec%unique_h)
    if (allocated(local_codec%w_hash)) deallocate(local_codec%w_hash)
    if (allocated(local_codec%h_hash)) deallocate(local_codec%h_hash)

    !$omp end parallel

    if (err /= 0) then
       if (err == 2) then
          write(*,'(A,I0,A)') 'ERROR: compressed stream: chunk ', bad_chunk, &
               ' failed to decompress or has the wrong length'
       else
          write(*,'(A,I0)') 'ERROR: compressed stream: corrupt box data in chunk ', bad_chunk
       end if
    end if
    if (present(status)) then
       status = err
    else if (err /= 0) then
       error stop 'DecompressStreamToBoxes: corrupt compressed stream'
    end if
  end subroutine DecompressStreamToBoxes

end module BoxCodecModule

