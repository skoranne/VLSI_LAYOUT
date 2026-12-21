! C-callable interface for placement lambda codec
module placement_lambda_capi
  use iso_c_binding, only: c_int32_t, c_int64_t, c_int8_t
  use placement_lambda_codec
  implicit none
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
end module
