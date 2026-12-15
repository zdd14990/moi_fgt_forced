subroutine moi_get_trace(meta, work)
  use iso_fortran_env, only: int64
  implicit none
  integer, intent(out) :: meta(6)
  integer(int64), intent(out) :: work(6)
  integer :: moimeta(6)
  integer(int64) :: moiwork(6)
  common /moi_work/ moiwork
  common /moi_meta/ moimeta
  meta = moimeta
  work = moiwork
end subroutine

subroutine moi_reset_entries()
  use iso_fortran_env, only: int64
  implicit none
  integer(int64) :: calls
  logical :: wall_missed
  common /moi_entries/ calls
  common /moi_wall_audit/ wall_missed
  calls = 0_int64
  wall_missed = .false.
end subroutine

subroutine moi_get_entries(c)
  use iso_fortran_env, only: int64
  implicit none
  integer(int64), intent(out) :: c
  integer(int64) :: calls
  common /moi_entries/ calls
  c = calls
end subroutine

subroutine moi_get_wall_missed(missed)
  implicit none
  logical, intent(out) :: missed
  logical :: wall_missed
  common /moi_wall_audit/ wall_missed
  missed = wall_missed
end subroutine

subroutine moi_get_receivers(r)
  use iso_fortran_env, only: int64
  implicit none
  integer(int64), intent(out) :: r
  integer(int64) :: recv
  common /moi_receivers/ recv
  r = recv
end subroutine

subroutine moi_get_full_trace(c, w, m, a)
  use iso_fortran_env, only: int64, real64
  implicit none
  integer(int64), intent(out) :: c, w(6)
  integer, intent(out) :: m(6)
  real(real64), intent(out) :: a(6)
  integer(int64) :: calls, moiwork(6)
  integer :: moimeta(6)
  real(real64) :: audit(6)
  common /moi_entries/ calls
  common /moi_work/ moiwork
  common /moi_meta/ moimeta
  common /moi_native_audit/ audit
  c = calls
  w = moiwork
  m = moimeta
  a = audit
end subroutine

block data moi_trace_initial
  use iso_fortran_env, only: int64, real64
  implicit none
  integer(int64) :: calls, moiwork(6), recv
  integer :: moimeta(6)
  real(real64) :: audit(6)
  logical :: wall_missed
  common /moi_wall_audit/ wall_missed
  common /moi_entries/ calls
  common /moi_work/ moiwork
  common /moi_meta/ moimeta
  common /moi_receivers/ recv
  common /moi_native_audit/ audit
  data wall_missed /.false./
  data calls /0_int64/, moiwork /6*0_int64/, moimeta /6*0/
  data recv /0_int64/, audit /6*0.0_real64/
end block data
