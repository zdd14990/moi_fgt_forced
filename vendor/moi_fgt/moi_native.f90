! Backward-compatibility alias module for downstream callers; new code should use moi_adaptive.
module moi_native
    use moi_heat, only: rk, qtree
    use moi_adaptive, only: adaptive_heat, adaptive_stats, &
        MOI_FULL, MOI_CLIP, UNIT_PERIODIC, &
        ADAPTIVE_OK, ADAPTIVE_BAD_ARG, ADAPTIVE_CAPACITY, ADAPTIVE_BAD_TREE
    use iso_fortran_env, only: int64
    implicit none
    private

    public :: native_heat, native_stats
    public :: NATIVE_FULL, NATIVE_CLIP, NATIVE_PERIODIC
    public :: NATIVE_OK, NATIVE_BAD_ARG, NATIVE_CAPACITY, NATIVE_BAD_TREE

    ! Route selectors (distinct from status codes: route=2 is intentionally unused/rejected).
    integer, parameter :: NATIVE_FULL = MOI_FULL
    integer, parameter :: NATIVE_CLIP = MOI_CLIP
    integer, parameter :: NATIVE_PERIODIC = UNIT_PERIODIC

    ! Return status codes.
    integer, parameter :: NATIVE_OK = ADAPTIVE_OK
    integer, parameter :: NATIVE_BAD_ARG = ADAPTIVE_BAD_ARG
    integer, parameter :: NATIVE_CAPACITY = ADAPTIVE_CAPACITY
    integer, parameter :: NATIVE_BAD_TREE = ADAPTIVE_BAD_TREE

    type native_stats
        integer :: nb = 0, actual = 0, cap = 0, sources = 0
        integer(int64) :: calls = 0_int64, work(6) = 0_int64
        integer :: meta(6) = 0
        real(rk) :: audit(6) = 0.0_rk, kernel_ms = 0.0_rk, total_ms = 0.0_rk
        logical :: wall_underresolved=.false.
    end type native_stats

contains

    subroutine native_heat(src, v, d, s, eps, route, out, u, status, q, max_boxes, &
        extra_levels, clamp_level)
        type(qtree), intent(in) :: src
        real(rk), intent(in) :: v(:,:), d, s, eps
        integer, intent(in) :: route
        type(qtree), intent(out) :: out
        real(rk), allocatable, intent(out) :: u(:,:)
        integer, intent(out) :: status
        type(native_stats), intent(out), optional :: q
        integer, intent(in), optional :: max_boxes, extra_levels
        logical, intent(in), optional :: clamp_level

        type(adaptive_stats) :: qa

        if (present(q)) then
            call adaptive_heat(src, v, d, s, eps, route, out, u, status, q=qa, &
                max_boxes=max_boxes, extra_levels=extra_levels, clamp_level=clamp_level)
            q = native_stats(qa%nb, qa%actual, qa%cap, qa%sources, qa%calls, qa%work, &
                qa%meta, qa%audit, qa%kernel_ms, qa%total_ms, qa%wall_underresolved)
        else
            call adaptive_heat(src, v, d, s, eps, route, out, u, status, &
                max_boxes=max_boxes, extra_levels=extra_levels, clamp_level=clamp_level)
        end if
    end subroutine native_heat

end module moi_native
