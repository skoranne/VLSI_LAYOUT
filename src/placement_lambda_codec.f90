! placement_lambda_codec.f90
! Quantized rectilinear box + placement-lambda lossless codec (Fortran 2018)
! - lossless delta/varint byte encoding (entropy-friendly lambda stream); encoders return out_n = -1
!   when out is too small, decoders n = -1 on truncated or corrupt input
! - quantized rectilinear boxes (int32)
! - cell/layer/placement offsets and constant placement enumeration ids
! - spatial hash key (Morton-like) for fast context lookup
module placement_lambda_codec
  use iso_fortran_env, only: int32, int64, int8
  implicit none
  private
  public :: qbox_t, placement_t, lambda_node_t
  public :: encode_boxes, decode_boxes
  public :: morton2d, placement_signature
  public :: encode_placements, decode_placements

  type :: qbox_t
     integer(int32) :: x1, y1, x2, y2
  end type qbox_t

  type :: placement_t
     integer(int32) :: cell_id
     integer(int32) :: layer_id
     integer(int32) :: place_id
     integer(int64) :: ox
     integer(int64) :: oy
  end type placement_t

  type :: lambda_node_t
     integer(int32) :: cell_id
     integer(int32) :: layer_id
     integer(int64) :: sig
  end type lambda_node_t

contains

  pure integer(int64) function morton2d(x, y) result(code)
    integer(int32), intent(in) :: x, y
    integer(int64) :: ux, uy, c
    integer :: i
    ux = iand(int(x, int64), 65535_int64)
    uy = iand(int(y, int64), 65535_int64)
    c = 0_int64
    do i = 0, 15
       c = ior(c, ior(ishft(iand(ux, ishft(1_int64, i)), i), &
                      ishft(iand(uy, ishft(1_int64, i)), i + 1)))
    end do
    code = c
  end function morton2d

  pure integer(int64) function placement_signature(cell_id, layer_id, ox, oy, parent_sig) result(sig)
    integer(int32), intent(in) :: cell_id, layer_id
    integer(int64), intent(in) :: ox, oy, parent_sig
    integer(int64) :: x
    x = parent_sig
    x = ieor(x, int(cell_id, int64) * 1469598103934665603_int64)
    x = ieor(x, int(layer_id, int64) * 1099511628211_int64)
    x = ieor(x, ox * 6364136223846793005_int64)
    x = ieor(x, oy * 2862933555777941757_int64)
    sig = x
  end function placement_signature

  !> Append v (as unsigned) at buf(n+1:).  n < 0 on return: buf is full (sticky).
  pure subroutine push_uvar(v, buf, n)
    integer(int64), intent(in) :: v
    integer(int8), intent(inout) :: buf(:)
    integer(int32), intent(inout) :: n
    integer(int64) :: x
    if (n < 0) return
    x = v
    do
       if (n >= size(buf)) then
          n = -1
          return
       end if
       n = n + 1
       if (iand(x, not(127_int64)) == 0_int64) then
          buf(n) = to_byte(x)
          exit
       else
          buf(n) = to_byte(ior(iand(x, 127_int64), 128_int64))
          x = ishft(x, -7)
       end if
    end do
  end subroutine push_uvar

  !> low 8 bits of x; int(x, int8) is undefined for 128..255
  pure integer(int8) function to_byte(x) result(b)
    integer(int64), intent(in) :: x
    integer(int64) :: u
    u = iand(x, 255_int64)
    b = int(merge(u - 256_int64, u, u > 127_int64), int8)
  end function to_byte

  !> Read one varint of buf(1:last) at n+1.  n < 0 on return: truncated or longer than 64 bits (sticky).
  pure subroutine pop_uvar(buf, last, n, v)
    integer(int8), intent(in) :: buf(:)
    integer(int32), intent(in) :: last
    integer(int32), intent(inout) :: n
    integer(int64), intent(out) :: v
    integer(int64) :: shift, b
    shift = 0_int64
    v = 0_int64
    if (n < 0) return
    do
       if (n >= min(last, size(buf)) .or. shift > 63_int64) then
          n = -1
          return
       end if
       n = n + 1
       b = iand(int(buf(n), int64), 255_int64)
       v = ior(v, ishft(iand(b, 127_int64), int(shift, int32)))
       if (iand(b, 128_int64) == 0_int64) exit
       shift = shift + 7_int64
    end do
  end subroutine pop_uvar

  pure integer(int64) function zigzag_encode(x) result(z)
    integer(int64), intent(in) :: x
    z = ieor(shiftl(x, 1), shifta(x, 63))   ! arithmetic shift: 0 or all ones
  end function zigzag_encode

  pure integer(int64) function zigzag_decode(z) result(x)
    integer(int64), intent(in) :: z
    x = ieor(ishft(z, -1), -iand(z, 1_int64))
  end function zigzag_decode

  pure subroutine encode_boxes(boxes, n, out, out_n)
    type(qbox_t), intent(in) :: boxes(:)
    integer(int32), intent(in) :: n
    integer(int8), intent(out) :: out(:)
    integer(int32), intent(out) :: out_n
    integer(int32) :: i
    integer(int64) :: px1, py1, px2, py2, dx1, dy1, dx2, dy2
    out_n = 0
    px1 = 0; py1 = 0; px2 = 0; py2 = 0
    call push_uvar(int(n, int64), out, out_n)
    do i = 1, n
       dx1 = int(boxes(i)%x1, int64) - px1
       dy1 = int(boxes(i)%y1, int64) - py1
       dx2 = int(boxes(i)%x2, int64) - px2
       dy2 = int(boxes(i)%y2, int64) - py2
       call push_uvar(zigzag_encode(dx1), out, out_n)
       call push_uvar(zigzag_encode(dy1), out, out_n)
       call push_uvar(zigzag_encode(dx2), out, out_n)
       call push_uvar(zigzag_encode(dy2), out, out_n)
       px1 = int(boxes(i)%x1, int64)
       py1 = int(boxes(i)%y1, int64)
       px2 = int(boxes(i)%x2, int64)
       py2 = int(boxes(i)%y2, int64)
    end do
  end subroutine encode_boxes

  pure subroutine decode_boxes(inp, inp_n, boxes, n)
    integer(int8), intent(in) :: inp(:)
    integer(int32), intent(in) :: inp_n
    type(qbox_t), intent(out) :: boxes(:)
    integer(int32), intent(out) :: n
    integer(int32) :: i, p
    integer(int64) :: nn, px1, py1, px2, py2, v
    p = 0
    call pop_uvar(inp, inp_n, p, nn)
    if (p < 0 .or. nn < 0_int64 .or. nn > size(boxes, kind=int64)) then
       n = -1                      ! corrupt count, or more records than the caller has room for
       return
    end if
    n = int(nn, int32)
    px1 = 0; py1 = 0; px2 = 0; py2 = 0
    do i = 1, n
       call pop_uvar(inp, inp_n, p, v); px1 = px1 + zigzag_decode(v)
       call pop_uvar(inp, inp_n, p, v); py1 = py1 + zigzag_decode(v)
       call pop_uvar(inp, inp_n, p, v); px2 = px2 + zigzag_decode(v)
       call pop_uvar(inp, inp_n, p, v); py2 = py2 + zigzag_decode(v)
       if (p < 0) exit
       boxes(i)%x1 = int(px1, int32)
       boxes(i)%y1 = int(py1, int32)
       boxes(i)%x2 = int(px2, int32)
       boxes(i)%y2 = int(py2, int32)
    end do
    if (p < 0) n = -1
  end subroutine decode_boxes

  pure subroutine encode_placements(pl, n, out, out_n)
    type(placement_t), intent(in) :: pl(:)
    integer(int32), intent(in) :: n
    integer(int8), intent(out) :: out(:)
    integer(int32), intent(out) :: out_n
    integer(int32) :: i
    integer(int64) :: pox, poy
    out_n = 0
    pox = 0; poy = 0
    call push_uvar(int(n, int64), out, out_n)
    do i = 1, n
       call push_uvar(int(pl(i)%cell_id, int64), out, out_n)
       call push_uvar(int(pl(i)%layer_id, int64), out, out_n)
       call push_uvar(int(pl(i)%place_id, int64), out, out_n)
       call push_uvar(zigzag_encode(pl(i)%ox - pox), out, out_n)
       call push_uvar(zigzag_encode(pl(i)%oy - poy), out, out_n)
       pox = pl(i)%ox; poy = pl(i)%oy
    end do
  end subroutine encode_placements

  pure subroutine decode_placements(inp, inp_n, pl, n)
    integer(int8), intent(in) :: inp(:)
    integer(int32), intent(in) :: inp_n
    type(placement_t), intent(out) :: pl(:)
    integer(int32), intent(out) :: n
    integer(int32) :: p, i
    integer(int64) :: nn, v, pox, poy
    p = 0; pox = 0; poy = 0
    call pop_uvar(inp, inp_n, p, nn)
    if (p < 0 .or. nn < 0_int64 .or. nn > size(pl, kind=int64)) then
       n = -1                      ! corrupt count, or more records than the caller has room for
       return
    end if
    n = int(nn, int32)
    do i = 1, n
       call pop_uvar(inp, inp_n, p, v); pl(i)%cell_id = int(v, int32)
       call pop_uvar(inp, inp_n, p, v); pl(i)%layer_id = int(v, int32)
       call pop_uvar(inp, inp_n, p, v); pl(i)%place_id = int(v, int32)
       call pop_uvar(inp, inp_n, p, v); pox = pox + zigzag_decode(v); pl(i)%ox = pox
       call pop_uvar(inp, inp_n, p, v); poy = poy + zigzag_decode(v); pl(i)%oy = poy
    end do
    if (p < 0) n = -1
  end subroutine decode_placements

end module placement_lambda_codec
