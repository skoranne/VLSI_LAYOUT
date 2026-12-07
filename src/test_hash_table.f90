
!=====================================================================
! test driver – shows the public api in action
!=====================================================================
program demo_hash
  use hash_mod
  implicit none

  type(hash_type) :: ht
  integer         :: i, v
  logical         :: ok, ins, rem

  !-------------------------------------------------------------
  ! 1) create a table with roughly 10 buckets (the routine will
  !    round this up to a power of two → 16 buckets)
  !-------------------------------------------------------------
  call hash_destroy (ht)
  call hash_destroy (ht)  
  call hash_create (ht, 10)
  print *, 'created hash table with', ht%nbuckets, 'buckets.'

  !-------------------------------------------------------------
  ! 2) insert a few keys
  !-------------------------------------------------------------
  call hash_put (ht, 'apple',   1, ins); print *, 'insert apple  =>', ins
  if (.not. ins) error stop 'test_hash_table: insert apple'
  call hash_put (ht, 'banana',  2,  ins); print *, 'insert banana =>', ins
  if (.not. ins) error stop 'test_hash_table: insert banana'
  call hash_put (ht, 'citrus',  3,  ins); print *, 'insert citrus =>', ins
  if (.not. ins) error stop 'test_hash_table: insert citrus'
  call hash_put (ht, 'date',    4,  ins); print *, 'insert date   =>', ins
  if (.not. ins) error stop 'test_hash_table: insert date'

  ! updating an existing key:
  call hash_put (ht, 'banana', 77, ins); print *, 'update banana =>', ins
  if (ins) error stop 'test_hash_table: an update reported an insert'

  print *, 'number of items stored =', hash_nitems(ht)
  if (hash_nitems(ht) /= 4) error stop 'test_hash_table: expected 4 items'

  !-------------------------------------------------------------
  ! 3) look up a few keys
  !-------------------------------------------------------------
  do i = 1, 5
     select case (i)
     case (1); call query('apple', 1)
     case (2); call query('banana', 77)
     case (3); call query('citrus', 3)
     case (4); call query('date', 4)
     case (5); call query('eggplant', -1)
     end select
  end do
  print *, 'test_hash_table: PASS'

  contains
    subroutine query (k, want)
      character(*), intent(in) :: k
      integer, intent(in) :: want            ! -1: must be absent
      call hash_get (ht, k, v, ok)
      if (ok) then
         print *, '  key = "', trim(k), '"  →  value =', v
      else
         print *, '  key = "', trim(k), '"  not present.'
      end if
      if (want < 0 .and. ok) error stop 'test_hash_table: absent key found'
      if (want >= 0 .and. .not. ok) error stop 'test_hash_table: key not found'
      if (want >= 0 .and. v /= want) error stop 'test_hash_table: wrong value'
    end subroutine query
end program demo_hash
