! File    : rtree.f90
! Author  : Sandeep Koranne (C) All rights.reserved.
! Purpose : Implementation of MAGIC VLSI format parser and RTree
module RTReeBuilder
   use CommonModule
   use GeometryModule
   use, intrinsic :: iso_fortran_env, only: int32, int64, real64
   implicit none
   private
   public:: RTReeNode, CalculateTotalNodes, BuildRTree, SelfTestTheTree
   public:: K_RTREE_DFS_STACK, RTreeMbrMeets, RTreeQueryStart, RTreeQueryNextLeaf, RTreeDfsOverflow
   ! Compact spatial index node (32 bytes): mbr(16)+ChildStart(8)+NumChildren(4)+IsLeaf(4)
   ! Matches C++ struct FNode in box_not_gpu.cu (int32_t is_leaf); fixed 32-bit kind avoids -i8 ABI drift.
   type :: RTreeNode
      type(Box) :: mbr
      integer(kind=int64) :: ChildStart   ! Index of first child in the flat array
      integer(kind=int32) :: NumChildren  ! Number of contiguous children
      logical(kind=int32) :: IsLeaf       ! Leaf flag (4 bytes)
   end type RTreeNode
   !> Depth of the explicit DFS stack of every CPU R-tree query (see RTreeQueryNextLeaf).
   integer(kind=int64), parameter :: K_RTREE_DFS_STACK = 1024_int64
contains
   pure function CalculateTotalNodes(NumBoxes, Capacity) result(TotalNodes)
      integer(kind=int64), intent(in) :: NumBoxes, Capacity
      integer(kind=int64) :: TotalNodes, CurrentLevelNodes

      TotalNodes = 0
      if (NumBoxes <= 0_int64 .or. Capacity <= 1_int64) return

      ! 1. Account for the Leaf Level first
      CurrentLevelNodes = (NumBoxes + Capacity - 1) / Capacity
      TotalNodes = CurrentLevelNodes

      ! 2. Accumulate the higher internal levels
      do while (CurrentLevelNodes > 1)
         CurrentLevelNodes = (CurrentLevelNodes + Capacity - 1) / Capacity
         TotalNodes = TotalNodes + CurrentLevelNodes
      end do
   end function CalculateTotalNodes


   subroutine BuildRTree(sorted_boxes, capacity, tree_nodes, root_index)
      type(Box), intent(in), contiguous :: sorted_boxes(:)
      integer(kind=int64), intent(in) :: capacity
      type(RTreeNode), intent(inout), contiguous :: tree_nodes(:)
      integer(kind=int64), intent(out) :: root_index

      integer(kind=int64) :: n_boxes, current_level_nodes, prev_level_nodes
      integer(kind=int64) :: i, j, ChildStart, child_end, node_idx
      integer(kind=int64) :: current_level_start, prev_level_start
      type(Box) :: agg_mbr

      n_boxes = size(sorted_boxes, kind=int64)
      if (n_boxes == 0_int64) then
         root_index = 0_int64
         return
      end if
      if (capacity <= 1_int64) error stop "BuildRTree: capacity must be >= 2"
      ! 1. Build Level 1 (Leaves pointing sequentially to sorted_boxes)
      current_level_nodes = (n_boxes + capacity - 1) / capacity

      !$omp parallel do if(current_level_nodes >= 256) private(i, j, ChildStart, child_end, agg_mbr)
      do i = 1, current_level_nodes
         ChildStart = (i - 1) * capacity + 1
         child_end  = min(i * capacity, n_boxes)

         agg_mbr = sorted_boxes(ChildStart)
         tree_nodes(i)%ChildStart = ChildStart
         tree_nodes(i)%NumChildren = int(child_end - ChildStart + 1, kind=int32)
         tree_nodes(i)%IsLeaf = .true.

         do j = ChildStart + 1, child_end
            agg_mbr%x1 = min(agg_mbr%x1, sorted_boxes(j)%x1)
            agg_mbr%y1 = min(agg_mbr%y1, sorted_boxes(j)%y1)
            agg_mbr%x2 = max(agg_mbr%x2, sorted_boxes(j)%x2)
            agg_mbr%y2 = max(agg_mbr%y2, sorted_boxes(j)%y2)
         end do

         tree_nodes(i)%mbr = agg_mbr
      end do

      node_idx = current_level_nodes + 1

      ! 2. Build Higher Levels (Internal Nodes pointing sequentially to tree_nodes)
      prev_level_start = 1
      prev_level_nodes = current_level_nodes

      do while (prev_level_nodes > 1)
         current_level_start = node_idx
         current_level_nodes = (prev_level_nodes + capacity - 1) / capacity

         !$omp parallel do if(current_level_nodes >= 256) private(i, j, ChildStart, child_end, agg_mbr)
         do i = 1, current_level_nodes
            ChildStart = prev_level_start + (i - 1) * capacity
            child_end  = min(prev_level_start + i * capacity - 1, prev_level_start + prev_level_nodes - 1)

            agg_mbr = tree_nodes(ChildStart)%mbr
            tree_nodes(current_level_start + i - 1)%ChildStart = ChildStart
            tree_nodes(current_level_start + i - 1)%NumChildren = int(child_end - ChildStart + 1, kind=int32)
            tree_nodes(current_level_start + i - 1)%IsLeaf = .false.

            do j = ChildStart + 1, child_end
               agg_mbr%x1 = min(agg_mbr%x1, tree_nodes(j)%mbr%x1)
               agg_mbr%y1 = min(agg_mbr%y1, tree_nodes(j)%mbr%y1)
               agg_mbr%x2 = max(agg_mbr%x2, tree_nodes(j)%mbr%x2)
               agg_mbr%y2 = max(agg_mbr%y2, tree_nodes(j)%mbr%y2)
            end do

            tree_nodes(current_level_start + i - 1)%mbr = agg_mbr
         end do

         node_idx = current_level_start + current_level_nodes
         prev_level_start = current_level_start
         prev_level_nodes = current_level_nodes
      end do

      ! The last node created is the root
      root_index = node_idx - 1

   end subroutine BuildRTree
   !> ---------------------------------------------------------------------------------
   !> The CPU R-tree query (one DFS shared by every CPU traversal in the box engine).
   !>
   !>   call RTreeQueryStart( nodes, root, q, closed, stack, sp )
   !>   do
   !>      call RTreeQueryNextLeaf( nodes, q, closed, stack, sp, lo, hi, got, overflow )
   !>      if( .not. got ) exit
   !>      do k = lo, hi            ! boxes of one leaf whose MBR meets q
   !>   end do
   !>   if( overflow ) ...          ! report through RTreeDfsOverflow (fails loudly)
   !>
   !> closed = .true.  : a node is visited when its MBR meets q, touching included (<=).
   !> closed = .false. : only when the interiors overlap (<).
   !> The caller tests the boxes of each leaf itself (its own predicate).
   !>
   !> Stack bound: a LIFO DFS that pushes the matching children of each popped node holds at
   !> most 1 + (h-1)*(F-1) entries (h levels, fan-out F). BuildRTree with capacity 16 and
   !> n < 2**63 boxes has h <= 16, i.e. <= 226 entries; capacity 64 gives h <= 11, <= 631.
   !> K_RTREE_DFS_STACK = 1024 therefore never overflows on a tree built here; a push that
   !> would exceed it (a corrupt or foreign tree) ends the query with overflow = .true. and
   !> the caller fails loudly (RTreeDfsOverflow). No CPU path skips children silently.
   !> The GPU kernels keep their smaller per-thread stacks with a flag + CPU fallback.
   !> ---------------------------------------------------------------------------------
   pure logical function RTreeMbrMeets(m, q, closed) result(meets)
      type(Box), intent(in) :: m, q
      logical, intent(in)   :: closed
      if (closed) then
         meets = q%x1 <= m%x2 .and. q%x2 >= m%x1 .and. q%y1 <= m%y2 .and. q%y2 >= m%y1
      else
         meets = q%x1 < m%x2 .and. q%x2 > m%x1 .and. q%y1 < m%y2 .and. q%y2 > m%y1
      end if
   end function RTreeMbrMeets

   pure subroutine RTreeQueryStart(tree_nodes, root_index, q, closed, stack, sp)
      type(RTreeNode), intent(in)        :: tree_nodes(:)
      integer(kind=int64), intent(in)    :: root_index
      type(Box), intent(in)              :: q
      logical, intent(in)                :: closed
      integer(kind=int64), intent(inout) :: stack(K_RTREE_DFS_STACK)
      integer(kind=int64), intent(out)   :: sp
      sp = 0
      if (root_index <= 0 .or. root_index > size(tree_nodes, kind=int64)) return
      if (RTreeMbrMeets(tree_nodes(root_index)%mbr, q, closed)) then
         sp = 1
         stack(1) = root_index
      end if
   end subroutine RTreeQueryStart

   pure subroutine RTreeQueryNextLeaf(tree_nodes, q, closed, stack, sp, lo, hi, found, overflow)
      type(RTreeNode), intent(in)        :: tree_nodes(:)
      type(Box), intent(in)              :: q
      logical, intent(in)                :: closed
      integer(kind=int64), intent(inout) :: stack(K_RTREE_DFS_STACK)
      integer(kind=int64), intent(inout) :: sp
      integer(kind=int64), intent(out)   :: lo, hi
      logical, intent(out)               :: found
      logical, intent(inout)             :: overflow
      integer(kind=int64) :: curr, child, c_end
      integer(kind=K_COORDINATE_KIND) :: qx1, qy1, qx2, qy2
      logical :: meets
      !> Hot loop (every CPU box query): the MBR test is written out here, with `closed`
      !> hoisted, rather than calling RTreeMbrMeets per child -- nvfortran does not inline
      !> across modules, and the call per child made PNUM/NOT ~2x slower.
      found = .false.
      lo = 1; hi = 0
      qx1 = q%x1; qy1 = q%y1; qx2 = q%x2; qy2 = q%y2
      do while (sp > 0)
         curr = stack(sp)
         sp = sp - 1
         if (tree_nodes(curr)%IsLeaf) then
            lo = tree_nodes(curr)%ChildStart
            hi = lo + int(tree_nodes(curr)%NumChildren, kind=int64) - 1_int64
            found = .true.
            return
         end if
         c_end = tree_nodes(curr)%ChildStart + int(tree_nodes(curr)%NumChildren, kind=int64) - 1_int64
         if (closed) then
            do child = tree_nodes(curr)%ChildStart, c_end
               meets = qx1 <= tree_nodes(child)%mbr%x2 .and. qx2 >= tree_nodes(child)%mbr%x1 .and. &
                       qy1 <= tree_nodes(child)%mbr%y2 .and. qy2 >= tree_nodes(child)%mbr%y1
               if (meets) then
                  if (sp >= K_RTREE_DFS_STACK) then
                     overflow = .true.
                     sp = 0
                     return
                  end if
                  sp = sp + 1
                  stack(sp) = child
               end if
            end do
         else
            do child = tree_nodes(curr)%ChildStart, c_end
               meets = qx1 < tree_nodes(child)%mbr%x2 .and. qx2 > tree_nodes(child)%mbr%x1 .and. &
                       qy1 < tree_nodes(child)%mbr%y2 .and. qy2 > tree_nodes(child)%mbr%y1
               if (meets) then
                  if (sp >= K_RTREE_DFS_STACK) then
                     overflow = .true.
                     sp = 0
                     return
                  end if
                  sp = sp + 1
                  stack(sp) = child
               end if
            end do
         end if
      end do
   end subroutine RTreeQueryNextLeaf

   !> The single overflow policy of the CPU traversals: fail loudly (never return a result
   !> with silently skipped subtrees). Unreachable for trees built by BuildRTree.
   subroutine RTreeDfsOverflow(where)
      character(len=*), intent(in) :: where
      write(*,'(A,A,A,I0,A)') 'ERROR: ', where, ': R-tree DFS stack overflow (K_RTREE_DFS_STACK=', &
           K_RTREE_DFS_STACK, '); the tree is corrupt or was not built by BuildRTree'
      error stop "R-tree DFS stack overflow"
   end subroutine RTreeDfsOverflow

   !+----------------------------------------------------------------------------------+
   !Layer: 1 gL67_D20 has 457108784 rects. |RTREE| = CPU 8137.33 secs. 187.95 REAL secs
   !+----------------------------------------------------------------------------------+
   subroutine SelfTestTheTree(sorted_boxes, capacity, tree_nodes, root_index)
      type(Box), intent(in)           :: sorted_boxes(:)
      integer(kind=int64), intent(in) :: capacity
      type(RTreeNode), intent(in)     :: tree_nodes(:)
      integer(kind=int64), intent(in) :: root_index

      integer(kind=int64) :: num_boxes, i, k, lo, hi, sp
      integer(kind=int64) :: stack(K_RTREE_DFS_STACK)
      integer(kind=int64) :: n_missing, n_repeat
      integer             :: hits
      logical             :: got, overflow, any_overflow

      num_boxes = size( sorted_boxes, kind=int64 )
      if( size(tree_nodes, kind=int64) == 0_int64 .and. (num_boxes <= capacity) ) return

      n_missing = 0; n_repeat = 0; any_overflow = .false.
      !> every box must be reached exactly once by a (closed) query with itself
      !$omp parallel do private(k, lo, hi, sp, stack, got, overflow, hits) &
      !$omp reduction(+:n_missing, n_repeat) reduction(.or.:any_overflow)
      do i = 1, num_boxes
         hits = 0
         overflow = .false.
         call RTreeQueryStart( tree_nodes, root_index, sorted_boxes(i), .true., stack, sp )
         do
            call RTreeQueryNextLeaf( tree_nodes, sorted_boxes(i), .true., stack, sp, lo, hi, got, overflow )
            if( .not. got ) exit
            do k = lo, min( hi, num_boxes )
               if( k == i ) hits = hits + 1
            end do
         end do
         if( overflow ) any_overflow = .true.
         if( hits == 0 ) n_missing = n_missing + 1
         if( hits > 1 ) n_repeat = n_repeat + 1
      end do
      if( any_overflow ) call RTreeDfsOverflow( 'SelfTestTheTree' )
      if( n_missing > 0 .or. n_repeat > 0 ) then
         write(*,*) 'SelfTestTheTree: boxes not found: ', n_missing, ' found more than once: ', n_repeat
         error stop "ERROR: R-tree self test failed"
      end if
   end subroutine SelfTestTheTree

end module RTReeBuilder
