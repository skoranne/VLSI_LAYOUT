! File   : serialization.f90
! Author : Sandeep Koranne (C) 2026.
! Purpose: We have a compressed stream, put it to disk to restore somewhat/somewhere
!
! Snap/spill file format, version 2 (all integers native little-endian):
!    char(8)  magic 'MPSNAP02'
!    int32    format version (K_SNAP_FORMAT_VERSION)
!    int32    coordinate kind in bytes (storage_size of K_COORDINATE_KIND / 8)
!    int32    Box size in bytes
!    int32    codec version (CODEC_VERSION)
!    int32    layer properties (LAYER_STATE_* bits; the PNUM bit only when a table follows)
!    int64    total_boxes, int64 num_chunks, int32 compression_method
!    int64    pnum_len (0 = no PNUM table), int64 pnum(pnum_len)
!    chunks   { int64 num_boxes, int64 raw_byte_size, int64 compressed_size, int8 data(compressed_size) }
!    int64    chunk_offsets(num_chunks), int64 position of the offset table (last 8 bytes)
! Every field is validated on read (magic, version, coordinate kind, method, chunk counts and
! sizes against the file size), every read checks iostat, and a mismatch is reported with a
! message naming the file and the field. Version 1 files (no magic) are rejected. Files are
! written to <name>.tmp.<pid> and renamed over <name> only after a complete write.
! A zero-byte file is still read as an empty layer (temporary-layer convention).

module SerializationModule
   use CommonModule
   use GeometryModule
   use DesignModule
   use BoxCodecModule
   use KLDataModule, only: TempPathFor, CommitTempFile, DiscardTempFile
   use iso_fortran_env
   use iso_c_binding, only: c_int
   implicit none
   private
   public:: SaveCompressedStreamToDisk, RestoreCompressedStreamFromDisk, AnalyzeSnapFile, AnalyzeUnit
   public:: K_SNAP_MAGIC, K_SNAP_FORMAT_VERSION

   character(len=8), parameter :: K_SNAP_MAGIC = 'MPSNAP02'
   integer(int32),   parameter :: K_SNAP_FORMAT_VERSION = 2
contains

   pure integer(int32) function coord_bytes()
      coord_bytes = int(storage_size(0_K_COORDINATE_KIND) / 8, int32)
   end function coord_bytes

   integer(int32) function box_bytes()
      type(Box) :: b
      box_bytes = int(storage_size(b) / 8, int32)
   end function box_bytes

   !> status (optional): 0 ok, 1 open failed, 2 write failed, 3 rename failed.
   !> Without status an error ends the run (error stop, nonzero exit).
   subroutine SaveCompressedStreamToDisk(fileName, in_stream, status)
      character(len=*), intent(in) :: fileName
      type(CompressedStream), intent(in) :: in_stream
      integer, intent(out), optional :: status
      integer :: iunit, ios, st
      integer(int64) :: i, pnum_len
      integer(int64), allocatable :: chunk_offsets(:)
      integer(int64) :: current_file_pos
      integer(c_int) :: props
      character(len=:), allocatable :: tmp
      character(len=256) :: msg
      logical :: ok

      st = 0
      allocate(chunk_offsets(in_stream%num_chunks))
      ! The PNUM bit is only meaningful together with its table.
      pnum_len = 0
      if (associated(in_stream%arr)) pnum_len = size(in_stream%arr, kind=int64)
      props = in_stream%layer_properties
      if (pnum_len == 0) props = iand(props, not(int(LAYER_STATE_PNUM, c_int)))

      tmp = TempPathFor(fileName)
      open(newunit=iunit, file=tmp, status='replace', access='stream', form='unformatted', &
           action='write', iostat=ios, iomsg=msg)
      if (ios /= 0) then
         write(*,*) 'ERROR: cannot write spill file ', tmp, ': ', trim(msg)
         st = 1
      else
         write(iunit, iostat=ios, iomsg=msg) K_SNAP_MAGIC, K_SNAP_FORMAT_VERSION, coord_bytes(), box_bytes(), &
              int(CODEC_VERSION, int32), props, in_stream%total_boxes, in_stream%num_chunks, &
              int(in_stream%compression_method, int32), pnum_len
         if (ios == 0 .and. pnum_len > 0) write(iunit, iostat=ios, iomsg=msg) in_stream%arr
         do i = 1, in_stream%num_chunks
            if (ios /= 0) exit
            inquire(unit=iunit, pos=current_file_pos)
            chunk_offsets(i) = current_file_pos
            write(iunit, iostat=ios, iomsg=msg) in_stream%chunks(i)%num_boxes, &
                 in_stream%chunks(i)%raw_byte_size, in_stream%chunks(i)%compressed_size
            if (ios == 0) write(iunit, iostat=ios, iomsg=msg) &
                 in_stream%chunks(i)%data(1:in_stream%chunks(i)%compressed_size)
         end do
         if (ios == 0) then
            ! offset table, then its position as the last 8 bytes of the file
            inquire(unit=iunit, pos=current_file_pos)
            write(iunit, iostat=ios, iomsg=msg) chunk_offsets
            if (ios == 0) write(iunit, iostat=ios, iomsg=msg) current_file_pos
         end if
         if (ios /= 0) then
            write(*,*) 'ERROR: write to spill file ', tmp, ' failed: ', trim(msg)
            st = 2
         end if
         close(iunit, iostat=ios)
         if (st == 0 .and. ios /= 0) st = 2
         if (st /= 0) then
            call DiscardTempFile(tmp)
         else
            call CommitTempFile(tmp, fileName, ok)
            if (.not. ok) then
               write(*,*) 'ERROR: cannot rename ', tmp, ' to ', trim(fileName)
               st = 3
            end if
         end if
      end if
      if (present(status)) then
         status = st
      else if (st /= 0) then
         error stop 'SaveCompressedStreamToDisk: cannot write spill file'
      end if
   end subroutine SaveCompressedStreamToDisk

   !> status (optional): 0 ok; 1 open failed; 2 bad magic/version/coordinate kind (foreign or
   !> old file); 3 inconsistent header or chunk table; 4 short read (truncated file).
   !> Without status an error ends the run (error stop, nonzero exit).
   !> When the file carries a PNUM table, out_stream%arr holds it (the caller owns it) and
   !> out_stream%pnum_len > 0. The PNUM bit of layer_properties is kept only when the caller
   !> says it installs that table (keep_pnum = .true.); by default it is cleared, so a caller
   !> that copies layer_properties into a Layer never claims a PNUM table it did not restore
   !> (PNUM is then recomputed on demand).
   subroutine RestoreCompressedStreamFromDisk(fileName, out_stream, status, keep_pnum)
      character(len=*), intent(in) :: fileName
      type(CompressedStream), intent(out) :: out_stream
      integer, intent(out), optional :: status
      logical, intent(in), optional :: keep_pnum
      integer :: iunit, ios, st, ghost_unit
      integer(int64) :: i, filesize, pos, pnum_len
      integer(int32) :: fver, ckind, bbytes, cver, method
      character(len=8) :: magic
      character(len=256) :: msg
      character(len=160) :: why
      logical :: is_open, keep

      st = 0
      why = ''
      inquire(file=trim(fileName), opened=is_open, number=ghost_unit)
      if (is_open) then
         write(why, '(A,I0)') 'file is already open on unit ', ghost_unit
         st = 1
      else
         open(newunit=iunit, file=trim(fileName), status='old', access='stream', &
              iomsg=msg, form='unformatted', action='read', iostat=ios)
         if (ios /= 0) then
            why = 'cannot open: ' // trim(msg)
            st = 1
         end if
      end if
      if (st /= 0) then
         call fail()
         return
      end if

      filesize = 0
      inquire(unit=iunit, size=filesize)
      if (filesize == 0) then          ! empty-layer convention
         out_stream%total_boxes = 0
         out_stream%num_chunks = 0
         allocate(out_stream%chunks(0))
         close(iunit)
         if (present(status)) status = 0
         return
      end if

      read(iunit, iostat=ios) magic, fver, ckind, bbytes, cver
      if (ios /= 0) then
         st = 4; why = 'header truncated'
      else if (magic /= K_SNAP_MAGIC) then
         st = 2; why = 'not a MAGPARSER spill file (bad magic; version-1 files are no longer read)'
      else if (fver /= K_SNAP_FORMAT_VERSION) then
         st = 2; write(why, '(A,I0,A,I0)') 'format version ', fver, ', expected ', K_SNAP_FORMAT_VERSION
      else if (ckind /= coord_bytes() .or. bbytes /= box_bytes()) then
         st = 2; write(why, '(A,I0,A,I0,A)') 'written with ', ckind, '-byte coordinates (', bbytes, '-byte boxes)'
      else if (cver /= CODEC_VERSION) then
         st = 2; write(why, '(A,I0)') 'unsupported codec version ', cver
      end if
      if (st == 0) then
         read(iunit, iostat=ios) out_stream%layer_properties, out_stream%total_boxes, &
              out_stream%num_chunks, method, pnum_len
         if (ios /= 0) then
            st = 4; why = 'header truncated'
         else
            out_stream%compression_method = method
            if (pnum_len < 0 .or. pnum_len > filesize / 8) then
               st = 3; why = 'bad PNUM table length'
            else if (out_stream%num_chunks < 0 .or. out_stream%num_chunks > filesize / 24) then
               st = 3; why = 'bad chunk count'
            end if
         end if
      end if
      if (st == 0) then
         if (pnum_len > 0) then
            allocate(out_stream%arr(pnum_len))
            read(iunit, iostat=ios) out_stream%arr
            if (ios /= 0) then
               st = 4; why = 'PNUM table truncated'
            end if
         else
            out_stream%layer_properties = iand(out_stream%layer_properties, not(int(LAYER_STATE_PNUM, c_int)))
         end if
         out_stream%pnum_len = pnum_len
         keep = .false.
         if (present(keep_pnum)) keep = keep_pnum
         if (.not. keep) out_stream%layer_properties = &
              iand(out_stream%layer_properties, not(int(LAYER_STATE_PNUM, c_int)))
      end if
      if (st == 0) then
         allocate(out_stream%chunks(out_stream%num_chunks))
         do i = 1, out_stream%num_chunks
            read(iunit, iostat=ios) out_stream%chunks(i)%num_boxes, &
                 out_stream%chunks(i)%raw_byte_size, out_stream%chunks(i)%compressed_size
            if (ios /= 0) then
               st = 4; write(why, '(A,I0,A)') 'chunk ', i, ' header truncated'
               exit
            end if
            inquire(unit=iunit, pos=pos)
            if (out_stream%chunks(i)%compressed_size < 0 .or. &
                out_stream%chunks(i)%compressed_size > filesize - pos + 1) then
               st = 3; write(why, '(A,I0,A)') 'chunk ', i, ' size exceeds the file'
               exit
            end if
            allocate(out_stream%chunks(i)%data(out_stream%chunks(i)%compressed_size))
            read(iunit, iostat=ios) out_stream%chunks(i)%data
            if (ios /= 0) then
               st = 4; write(why, '(A,I0,A)') 'chunk ', i, ' data truncated'
               exit
            end if
         end do
      end if
      if (st == 0) then
         if (.not. ValidateCompressedStream(out_stream, why)) st = 3
      end if
      close(iunit)
      if (st /= 0) then
         call fail()
         return
      end if
      if (debug_verbosity > 0) &
         write(*,'(A,I3,A,I8,A,I14,A,I18,A,I1)') '|V| = ', fver, &
              '|L| = ', out_stream%layer_properties,&
              '|N| = ', out_stream%total_boxes, ' |C| = ', out_stream%num_chunks, ' |M| =', out_stream%compression_method
      if (present(status)) status = 0
   contains
      subroutine fail()
         write(*,'(A,A,A,A)') 'ERROR: spill file ', trim(fileName), ': ', trim(why)
         if (present(status)) then
            status = st
         else
            error stop 'RestoreCompressedStreamFromDisk: invalid spill file'
         end if
      end subroutine fail
   end subroutine RestoreCompressedStreamFromDisk

   !> Function to analyze a on-disk file for CHUNK blocks
   subroutine read_offset_table(iunit, chunk_offsets, num_chunks, iostat)
      use iso_fortran_env, only: int64
      implicit none

      integer, intent(in) :: iunit
      integer(int64), allocatable, intent(out) :: chunk_offsets(:)
      integer(int64), intent(out) :: num_chunks
      integer, intent(out) :: iostat

      integer(int64) :: file_size_bytes
      integer(int64) :: table_pointer_pos
      integer(int64) :: table_start_pos
      integer(int64) :: table_byte_span

      num_chunks = 0
      ! 1. Query the OS for the exact file size in bytes
      inquire(unit=iunit, size=file_size_bytes)

      if (file_size_bytes < 8_int64) then
         print *, "CRITICAL: File is too small to be a valid layout stream."
         iostat = -1
         return
      end if

      ! 2. Calculate 1-based position for EOF - 8 bytes
      table_pointer_pos = file_size_bytes - 7_int64

      ! 3. Seek to EOF-8 and read the 64-bit integer that points to the table
      read(iunit, pos=table_pointer_pos, iostat=iostat) table_start_pos
      if (iostat /= 0) return

      ! Sanity check: The pointer must be mathematically valid
      if (table_start_pos < 1_int64 .or. table_start_pos > table_pointer_pos) then
         print *, "CRITICAL: Invalid offset table pointer detected: ", table_start_pos
         iostat = -2
         return
      end if

      ! 4. Calculate the exact number of chunks
      table_byte_span = table_pointer_pos - table_start_pos

      ! Strict alignment check: The span must be perfectly divisible by 8 bytes
      if (mod(table_byte_span, 8_int64) /= 0_int64) then
         print *, "CRITICAL: Offset table byte span is not aligned to 64-bit bounds. File corrupted."
         iostat = -3
         return
      end if

      num_chunks = table_byte_span / 8_int64

      ! 5. Allocate the offset array dynamically
      if (allocated(chunk_offsets)) deallocate(chunk_offsets)
      allocate(chunk_offsets(num_chunks))

      ! 6. Seek directly to the table and read the entire array in one pass
      if (num_chunks > 0) read(iunit, pos=table_start_pos, iostat=iostat) chunk_offsets
      if (iostat /= 0) then
         print *, "CRITICAL: Failed to read the chunk offset array."
      end if

   end subroutine read_offset_table

   subroutine read_single_chunk(iunit, target_chunk_index, chunk_offsets, out_stream, iostat)
      use iso_fortran_env, only: int64
      integer, intent(in) :: iunit
      integer(int64), intent(in) :: target_chunk_index
      integer(int64), intent(in) :: chunk_offsets(:)
      type(CompressedStream), intent(inout) :: out_stream
      integer, intent(out) :: iostat

      integer(int64) :: target_pos, file_size_bytes

      inquire(unit=iunit, size=file_size_bytes)
      ! 1. Get the exact byte offset for this chunk
      target_pos = chunk_offsets(target_chunk_index)
      if (target_pos < 1 .or. target_pos > file_size_bytes) then
         iostat = -1
         return
      end if

      ! 2. Jump to that position and read the metadata header
      read(iunit, pos=target_pos, iostat=iostat) out_stream%chunks(target_chunk_index)%num_boxes, &
         out_stream%chunks(target_chunk_index)%raw_byte_size, &
         out_stream%chunks(target_chunk_index)%compressed_size
      if (iostat /= 0) return
      if (out_stream%chunks(target_chunk_index)%compressed_size < 0 .or. &
          out_stream%chunks(target_chunk_index)%compressed_size > file_size_bytes - target_pos) then
         iostat = -2
         return
      end if

      ! 3. Allocate the buffer based on the exact size
      if (allocated(out_stream%chunks(target_chunk_index)%data)) then
         deallocate(out_stream%chunks(target_chunk_index)%data)
      end if
      allocate(out_stream%chunks(target_chunk_index)%data(out_stream%chunks(target_chunk_index)%compressed_size))

      ! 4. Read the compressed data.
      ! (No pos= needed here, the file pointer automatically advanced past the metadata)
      read(iunit, iostat=iostat) out_stream%chunks(target_chunk_index)%data

    end subroutine read_single_chunk

    subroutine AnalyzeUnit( iunit )
      integer, intent(in) :: iunit
      integer             :: ios
      integer(int64), allocatable :: chunk_offsets(:)
      integer(int64) :: num_chunks, i, file_size_bytes
      integer(int64) :: target_pos, N, raw_byte_size, compressed_size
      call read_offset_table( iunit, chunk_offsets, num_chunks, ios)
      if (ios /= 0) then
         write(*,*) 'ERROR: cannot read the chunk offset table'
         return
      end if
      inquire(unit=iunit, size=file_size_bytes)
      write(*,*) 'NUM CHUNKS = ', num_chunks
      do i=1,num_chunks
         target_pos = chunk_offsets(i)
         if (target_pos < 1 .or. target_pos > file_size_bytes) then
            write(*,*) 'ERROR: chunk ', i, ' offset out of range'
            return
         end if
         read(iunit, pos=target_pos, iostat=ios) N, raw_byte_size, compressed_size
         if (ios /= 0) then
            write(*,*) 'ERROR: chunk ', i, ' header unreadable'
            return
         end if
         write(*,'(I8,4(A,I8))') i,' ',chunk_offsets(i),' ',N,' ',raw_byte_size,' ',compressed_size
      end do
    end subroutine AnalyzeUnit

   subroutine AnalyzeSnapFile( fileName )
      character(len=*), intent(in) :: fileName
      integer :: iunit, ios
      open(newunit=iunit, file=fileName, status='old', access='stream', form='unformatted', &
           action='read', iostat=ios)
      if (ios /= 0) error stop "AnalyzeSnapFile: error opening file for reading."
      call AnalyzeUnit( iunit )
      close(iunit)
   end subroutine

end module SerializationModule
