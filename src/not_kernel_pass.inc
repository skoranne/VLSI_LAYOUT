! not_kernel_pass.inc -- body of the GPU NOT kernel of interaction.f90, instantiated three times
! there (see the #define blocks before the #include lines):
!   pass 1   : every box of A, small per-thread budget (fragments, DFS stack)
!   pass 1b  : only the boxes pass 1 flagged, read through an index list, larger budget (opt-in)
! Mode 1: per work item, the fragment count, or flag = 1 and count = 0 on fragment/stack
! overflow.  Mode 2: write the fragments at OutBoxes(Base + offset + 1 ...).
! All arrays are already present on the device (enclosing target data in ComputeNOTGPU).
! Both instances walk B's R-tree and split fragments exactly like the CPU loop of
! CalculateNOT, so a box yields the same fragment list whichever pass (or the CPU) finishes it.
! (Keep the preprocessor macro names out of these comment lines.)
#ifdef NOTK_INDIRECT
  subroutine NOTK_NAME(Mode, TreeNodes, NumNodes, SortedBoxesB, NumBoxesB, RootIndex, &
       BoxesA, NumBoxesA, WorkIdx, NumWork, Counts, Offsets, Flags, OutBoxes, OutCap, Base)
    integer(kind=int64), intent(in) :: NumWork
    integer(kind=int64), intent(in) :: WorkIdx(NumWork)
#else
  subroutine NOTK_NAME(Mode, TreeNodes, NumNodes, SortedBoxesB, NumBoxesB, RootIndex, &
       BoxesA, NumBoxesA, Counts, Offsets, Flags, OutBoxes, OutCap, Base)
#endif
    integer, intent(in) :: Mode
    integer(kind=int64), intent(in) :: NumNodes, NumBoxesB, NumBoxesA, RootIndex, OutCap, Base
    type(RTreeNode), intent(in)     :: TreeNodes(NumNodes)
    type(Box), intent(in)           :: SortedBoxesB(NumBoxesB)
    type(Box), intent(in)           :: BoxesA(NumBoxesA)
#ifdef NOTK_INDIRECT
    integer(kind=int64), intent(inout) :: Counts(NumWork), Offsets(NumWork)
    integer(kind=int8), intent(inout)  :: Flags(NumWork)
#else
    integer(kind=int64), intent(inout) :: Counts(NumBoxesA), Offsets(NumBoxesA)
    integer(kind=int8), intent(inout)  :: Flags(NumBoxesA)
#endif
    type(Box), intent(inout)        :: OutBoxes(OutCap)

    integer(kind=int64) :: I, II, NW, J, ChildIdx, CurrNode, CEnd, W
    integer(kind=int32) :: Stack(NOTK_STACK), StackPtr
    integer(kind=K_COORDINATE_KIND) :: FX1(NOTK_FRAGS,2), FY1(NOTK_FRAGS,2), &
         FX2(NOTK_FRAGS,2), FY2(NOTK_FRAGS,2)
    integer(kind=K_COORDINATE_KIND) :: rx1, ry1, rx2, ry2, fx1s, fy1s, fx2s, fy2s, ix1, iy1, ix2, iy2
    integer(kind=int32) :: nf, nn, sb, db, idx
    logical :: ovf, done
    type(Box) :: QBox, NodeMbr, TargetBox

#ifdef NOTK_INDIRECT
    NW = NumWork
#else
    NW = NumBoxesA
#endif
    !$omp target teams distribute parallel do &
    !$omp private(I,II,J,ChildIdx,CurrNode,CEnd,W,Stack,StackPtr,FX1,FY1,FX2,FY2, &
    !$omp         rx1,ry1,rx2,ry2,fx1s,fy1s,fx2s,fy2s,ix1,iy1,ix2,iy2,nf,nn,sb,db,idx,ovf,done, &
    !$omp         QBox,NodeMbr,TargetBox)
    do II = 1, NW
#ifdef NOTK_INDIRECT
       I = WorkIdx(II)
#else
       I = II
#endif
       if (Mode == 2) then
          if (Flags(II) /= 0_int8 .or. Counts(II) == 0_int64) cycle
       end if
       QBox = BoxesA(I)
       ovf = .false.
       nf = 1_int32
       sb = 1_int32
       FX1(1,1) = QBox%X1; FY1(1,1) = QBox%Y1; FX2(1,1) = QBox%X2; FY2(1,1) = QBox%Y2
       NodeMbr = TreeNodes(RootIndex)%Mbr
       !> same quick-accept test as the CPU path (boxes merely touching B's root MBR are kept)
       if (.not. (QBox%X1 >= NodeMbr%X2 .or. QBox%X2 <= NodeMbr%X1 .or. &
                  QBox%Y1 >= NodeMbr%Y2 .or. QBox%Y2 <= NodeMbr%Y1)) then
          rx1 = QBox%X1; ry1 = QBox%Y1; rx2 = QBox%X2; ry2 = QBox%Y2
          StackPtr = 1_int32
          Stack(1) = int(RootIndex, kind=int32)
          done = .false.
          do while (StackPtr > 0_int32 .and. .not. done)
             CurrNode = int(Stack(StackPtr), kind=int64)
             StackPtr = StackPtr - 1_int32
             if (TreeNodes(CurrNode)%IsLeaf) then
                CEnd = min(TreeNodes(CurrNode)%ChildStart + int(TreeNodes(CurrNode)%NumChildren, kind=int64) - 1_int64, &
                     NumBoxesB)
                do J = TreeNodes(CurrNode)%ChildStart, CEnd
                   TargetBox = SortedBoxesB(J)
                   if (rx1 < TargetBox%X2 .and. rx2 > TargetBox%X1 .and. &
                       ry1 < TargetBox%Y2 .and. ry2 > TargetBox%Y1) then
                      db = 3_int32 - sb
                      nn = 0_int32
                      do idx = 1_int32, nf
                         fx1s = FX1(idx,sb); fy1s = FY1(idx,sb); fx2s = FX2(idx,sb); fy2s = FY2(idx,sb)
                         if (fx1s >= TargetBox%X2 .or. fx2s <= TargetBox%X1 .or. &
                             fy1s >= TargetBox%Y2 .or. fy2s <= TargetBox%Y1) then
                            if (nn >= NOTK_FRAGS) then
                               ovf = .true.; exit
                            end if
                            nn = nn + 1_int32
                            FX1(nn,db) = fx1s; FY1(nn,db) = fy1s; FX2(nn,db) = fx2s; FY2(nn,db) = fy2s
                         else
                            ix1 = max(fx1s, TargetBox%X1); iy1 = max(fy1s, TargetBox%Y1)
                            ix2 = min(fx2s, TargetBox%X2); iy2 = min(fy2s, TargetBox%Y2)
                            ! Exact count of split pieces avoids spurious overflows when nn >= NOTK_FRAGS - 3
                            if (nn + merge(1_int32, 0_int32, fx1s < ix1) + merge(1_int32, 0_int32, fx2s > ix2) + &
                                     merge(1_int32, 0_int32, fy1s < iy1) + merge(1_int32, 0_int32, fy2s > iy2) > NOTK_FRAGS) then
                               ovf = .true.; exit
                            end if
                            if (fx1s < ix1) then
                               nn = nn + 1_int32
                               FX1(nn,db) = fx1s; FY1(nn,db) = fy1s; FX2(nn,db) = ix1; FY2(nn,db) = fy2s
                            end if
                            if (fx2s > ix2) then
                               nn = nn + 1_int32
                               FX1(nn,db) = ix2; FY1(nn,db) = fy1s; FX2(nn,db) = fx2s; FY2(nn,db) = fy2s
                            end if
                            if (fy1s < iy1) then
                               nn = nn + 1_int32
                               FX1(nn,db) = ix1; FY1(nn,db) = fy1s; FX2(nn,db) = ix2; FY2(nn,db) = iy1
                            end if
                            if (fy2s > iy2) then
                               nn = nn + 1_int32
                               FX1(nn,db) = ix1; FY1(nn,db) = iy2; FX2(nn,db) = ix2; FY2(nn,db) = fy2s
                            end if
                         end if
                      end do
                      if (ovf) then
                         done = .true.; exit
                      end if
                      nf = nn
                      sb = db
                      if (nf == 0_int32) then
                         done = .true.; exit
                      end if
                      rx1 = FX1(1,sb); ry1 = FY1(1,sb); rx2 = FX2(1,sb); ry2 = FY2(1,sb)
                      do idx = 2_int32, nf
                         rx1 = min(rx1, FX1(idx,sb))
                         ry1 = min(ry1, FY1(idx,sb))
                         rx2 = max(rx2, FX2(idx,sb))
                         ry2 = max(ry2, FY2(idx,sb))
                      end do
                   end if
                end do
             else
                CEnd = TreeNodes(CurrNode)%ChildStart + int(TreeNodes(CurrNode)%NumChildren, kind=int64) - 1_int64
                do ChildIdx = TreeNodes(CurrNode)%ChildStart, CEnd
                   NodeMbr = TreeNodes(ChildIdx)%Mbr
                   if (rx1 < NodeMbr%X2 .and. rx2 > NodeMbr%X1 .and. &
                       ry1 < NodeMbr%Y2 .and. ry2 > NodeMbr%Y1) then
                      if (StackPtr >= NOTK_STACK) then
                         ovf = .true.; done = .true.; exit
                      end if
                      StackPtr = StackPtr + 1_int32
                      Stack(StackPtr) = int(ChildIdx, kind=int32)
                   end if
                end do
             end if
          end do
       end if
       if (Mode == 1) then
          if (ovf) then
             Flags(II) = 1_int8
             Counts(II) = 0_int64
          else
             Flags(II) = 0_int8
             Counts(II) = int(nf, kind=int64)
          end if
       else
          W = Base + Offsets(II)
          do idx = 1_int32, nf
             if (W + idx <= OutCap) then
                OutBoxes(W + idx)%X1 = FX1(idx,sb); OutBoxes(W + idx)%Y1 = FY1(idx,sb)
                OutBoxes(W + idx)%X2 = FX2(idx,sb); OutBoxes(W + idx)%Y2 = FY2(idx,sb)
             end if
          end do
       end if
    end do
  end subroutine NOTK_NAME
