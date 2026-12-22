! C-callable interface for placement lambda codec
module placement_lambda_capi
  use iso_c_binding, only: c_int32_t, c_int64_t, c_int8_t
  use iso_fortran_env, only: int32, int64, int8
  use placement_lambda_codec
  implicit none
  private
  public :: plc_morton2d, plc_signature, plc_decode_boxes_ccompat
contains
  subroutine plc_morton2d(x,y,code) bind(C,name="plc_morton2d")
    integer(c_int32_t), value :: x,y
    integer(c_int64_t), intent(out) :: code
    code = morton2d(x,y)
  end subroutine
  subroutine plc_signature(cell_id,layer_id,ox,oy,parent_sig,sig) bind(C,name="plc_signature")
    integer(c_int32_t), value :: cell_id,layer_id
    integer(c_int64_t), value :: ox,oy,parent_sig
    integer(c_int64_t), intent(out) :: sig
    sig = placement_signature(cell_id,layer_id,ox,oy,parent_sig)
  end subroutine

  subroutine pop_uvar_i(inp, inp_n, p, v)
    integer(c_int8_t), intent(in) :: inp(inp_n)
    integer(int32), intent(in) :: inp_n
    integer(int32), intent(inout) :: p
    integer(int64), intent(out) :: v
    integer(int64) :: sh, b
    sh=0_int64; v=0_int64
    do while (p < inp_n)
      p = p + 1
      b = iand(int(inp(p),int64), 255_int64)
      v = ior(v, ishft(iand(b,127_int64), int(sh,int32)))
      if (iand(b,128_int64)==0_int64) return
      sh = sh + 7_int64
    end do
  end subroutine
  subroutine pop_svar_i(inp, inp_n, p, v)
    integer(c_int8_t), intent(in) :: inp(inp_n)
    integer(int32), intent(in) :: inp_n
    integer(int32), intent(inout) :: p
    integer(int64), intent(out) :: v
    integer(int64) :: z
    call pop_uvar_i(inp, inp_n, p, z)
    v = ieor(ishft(z,-1), -iand(z,1_int64))
  end subroutine

  subroutine plc_decode_boxes_ccompat(inp, inp_n, layer,datatype,kind,x1,y1,x2,y2, out_n, cap) &
       bind(C,name="plc_decode_boxes_ccompat")
    integer(c_int8_t), intent(in) :: inp(inp_n)
    integer(c_int32_t), value :: inp_n, cap
    integer(c_int32_t), intent(out) :: layer(cap),datatype(cap),kind(cap)
    integer(c_int32_t), intent(out) :: x1(cap),y1(cap),x2(cap),y2(cap)
    integer(c_int32_t), intent(out) :: out_n
    integer(int32) :: p, i, n
    integer(int64) :: nn, v, px1,py1,px2,py2, plv,pdv,pkv
    p = 0; out_n = 0
    do while (p < inp_n .and. out_n < cap)
      call pop_uvar_i(inp, inp_n, p, nn)
      n = int(nn,int32)
      px1=0_int64; py1=0_int64; px2=0_int64; py2=0_int64; plv=0_int64; pdv=0_int64; pkv=0_int64
      do i=1,n
        if (p >= inp_n .or. out_n >= cap) exit
        call pop_svar_i(inp, inp_n, p, v); plv = plv + v
        call pop_svar_i(inp, inp_n, p, v); pdv = pdv + v
        call pop_svar_i(inp, inp_n, p, v); pkv = pkv + v
        call pop_svar_i(inp, inp_n, p, v); px1 = px1 + v
        call pop_svar_i(inp, inp_n, p, v); py1 = py1 + v
        call pop_svar_i(inp, inp_n, p, v); px2 = px2 + v
        call pop_svar_i(inp, inp_n, p, v); py2 = py2 + v
        out_n = out_n + 1
        layer(out_n)=int(plv,c_int32_t); datatype(out_n)=int(pdv,c_int32_t)
        kind(out_n)=int(pkv,c_int32_t)
        x1(out_n)=int(px1,c_int32_t); y1(out_n)=int(py1,c_int32_t)
        x2(out_n)=int(px2,c_int32_t); y2(out_n)=int(py2,c_int32_t)
      end do
    end do
  end subroutine
end module
