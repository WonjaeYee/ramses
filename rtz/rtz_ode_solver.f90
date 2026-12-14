! rtz_ode_solver.f90
! Linear algebra & PI timestep-control primitives for the coupled stiff ROS2 core
! (T2, Np[1:nGroups] with implicit CALIMA IR, HI, HII, 2H2, HeI, HeII, HeIII).
module rtz_ode_solver_module
  use amr_parameters, only: dp
  implicit none

  private
  public :: rtz_lu_factor, rtz_lu_solve, rtz_wrms_norm, rtz_pi_step_accept, rtz_pi_step_reject, rtz_tridiag_ros2

contains

  subroutine rtz_lu_factor(n, A, ipiv, ok)
    ! In-place LU factorization with partial pivoting for small dense matrices (n <= 32).
    ! Zero heap allocations; L has unit diagonal stored below the diagonal, U on/above.
    implicit none
    integer, intent(in) :: n
    real(dp), intent(inout) :: A(n, n)
    integer, intent(out) :: ipiv(n)
    logical, intent(out) :: ok
    integer :: k, i, j, piv
    real(dp) :: maxv, tmp, inv_piv

    ok = .true.
    do k = 1, n
       piv = k
       maxv = abs(A(k, k))
       do i = k + 1, n
          if (abs(A(i, k)) > maxv) then
             maxv = abs(A(i, k))
             piv = i
          end if
       end do
       ipiv(k) = piv
       if (maxv <= 1.d-300 .or. .not. (maxv == maxv)) then
          ok = .false.
          return
       end if
       if (piv /= k) then
          do j = 1, n
             tmp = A(k, j)
             A(k, j) = A(piv, j)
             A(piv, j) = tmp
          end do
       end if
       inv_piv = 1.d0 / A(k, k)
       do i = k + 1, n
          A(i, k) = A(i, k) * inv_piv
          tmp = A(i, k)
          if (tmp /= 0.d0) then
             do j = k + 1, n
                A(i, j) = A(i, j) - tmp * A(k, j)
             end do
          end if
       end do
    end do
  end subroutine rtz_lu_factor

  subroutine rtz_lu_solve(n, LU, ipiv, b, x)
    ! Solve (L U) x = P b using the factorization from rtz_lu_factor.
    implicit none
    integer, intent(in) :: n
    real(dp), intent(in) :: LU(n, n)
    integer, intent(in) :: ipiv(n)
    real(dp), intent(in) :: b(n)
    real(dp), intent(out) :: x(n)
    integer :: i, j, piv
    real(dp) :: tmp, s

    x(1:n) = b(1:n)
    do i = 1, n
       piv = ipiv(i)
       if (piv /= i) then
          tmp = x(i)
          x(i) = x(piv)
          x(piv) = tmp
       end if
    end do
    ! Forward substitution (L has unit diagonal)
    do i = 2, n
       s = x(i)
       do j = 1, i - 1
          s = s - LU(i, j) * x(j)
       end do
       x(i) = s
    end do
    ! Back substitution (U)
    do i = n, 1, -1
       s = x(i)
       do j = i + 1, n
          s = s - LU(i, j) * x(j)
       end do
       x(i) = s / LU(i, i)
    end do
  end subroutine rtz_lu_solve

  function rtz_wrms_norm(n, err_vec, y_old, y_new, rtol, atol) result(enorm)
    ! Weighted RMS error norm with per-species absolute trace floors.
    implicit none
    integer, intent(in) :: n
    real(dp), intent(in) :: err_vec(n), y_old(n), y_new(n), rtol, atol(n)
    real(dp) :: enorm
    integer :: i
    real(dp) :: w, s

    s = 0.d0
    do i = 1, n
       w = atol(i) + rtol * max(abs(y_old(i)), abs(y_new(i)))
       s = s + (err_vec(i) / w)**2
    end do
    enorm = sqrt(s / dble(max(n, 1)))
  end function rtz_wrms_norm

  function rtz_pi_step_accept(h, E_cur, E_prev) result(h_new)
    ! Hairer-Wanner PI controller for ROS2 embedded 2nd/1st-order pair (k = 2):
    ! alpha = 0.7 / k = 0.35, beta = 0.4 / k = 0.20.
    implicit none
    real(dp), intent(in) :: h, E_cur, E_prev
    real(dp) :: h_new, fac, ec, ep

    ec = max(E_cur, 1.d-6)
    ep = max(E_prev, 1.d-6)
    fac = 0.9d0 * (ec**(-0.35d0)) * (ep**(0.20d0))
    fac = min(4.0d0, max(0.2d0, fac))
    h_new = h * fac
  end function rtz_pi_step_accept

  function rtz_pi_step_reject(h, E_cur) result(h_new)
    ! Rejection step-size shrink for k = 2 embedded error (exponent = -1/k = -0.5).
    implicit none
    real(dp), intent(in) :: h, E_cur
    real(dp) :: h_new, fac

    if (E_cur > 1.d0 .and. E_cur == E_cur) then
       fac = max(0.1d0, min(0.5d0, 0.85d0 * (E_cur**(-0.5d0))))
    else
       fac = 0.25d0
    end if
    h_new = h * fac
  end function rtz_pi_step_reject

  subroutine rtz_tridiag_ros2(n, h, gam, I_r, R_r, x0, xnew, err, min_raw)
    ! 2-stage L-stable ROS2 on a linear tridiagonal ionization chain (n <= 27):
    !   dx_k/dt = I_{k-1} x_{k-1} + R_{k+1} x_{k+1} - (I_k + R_k) x_k
    ! Conservative (sum xnew = sum x0), 2nd-order accurate, exact in the stiff limit,
    ! with an embedded 2nd/1st-order error estimate err = 0.5 * (k1 + k2) from one O(n)
    ! Thomas factorization and two solves. Returns min_raw = minval(xnew) BEFORE clipping
    ! so the caller can reject if any undershoot exceeds the absolute trace floor.
    implicit none
    integer, intent(in) :: n
    real(dp), intent(in) :: h, gam
    real(dp), intent(in) :: I_r(n), R_r(n), x0(n)
    real(dp), intent(out) :: xnew(n), err(n), min_raw
    real(dp) :: sub(n), diag(n), sup(n), c_fac(n), inv_d(n)
    real(dp) :: f0(n), k1(n), y1(n), f1(n), rhs2(n), k2(n)
    real(dp) :: gh, denom, s0, sn
    integer :: k

    if (n <= 1) then
       xnew(1:n) = x0(1:n)
       err(1:n) = 0.d0
       min_raw = 0.d0
       if (n == 1) min_raw = x0(1)
       return
    end if

    gh = gam * h
    ! Assemble M = I - gamma*h*A (strictly diagonally dominant M-matrix)
    do k = 1, n
       sub(k)  = 0.d0
       sup(k)  = 0.d0
       diag(k) = 1.d0
       if (k > 1) then
          sub(k)  = -gh * I_r(k - 1)
          diag(k) = diag(k) + gh * R_r(k)
       end if
       if (k < n) then
          sup(k)  = -gh * R_r(k + 1)
          diag(k) = diag(k) + gh * I_r(k)
       end if
    end do

    ! Thomas factorization of M (once, reused for both stages)
    inv_d(1) = 1.d0 / diag(1)
    c_fac(1) = sup(1) * inv_d(1)
    do k = 2, n
       denom = diag(k) - sub(k) * c_fac(k - 1)
       inv_d(k) = 1.d0 / denom
       if (k < n) c_fac(k) = sup(k) * inv_d(k)
    end do

    ! Stage 1: f0 = h * A * x0; solve M * k1 = f0
    do k = 1, n
       f0(k) = 0.d0
       if (k > 1) f0(k) = f0(k) + h * (I_r(k - 1) * x0(k - 1) - R_r(k) * x0(k))
       if (k < n) f0(k) = f0(k) + h * (R_r(k + 1) * x0(k + 1) - I_r(k) * x0(k))
    end do
    k1(1) = f0(1) * inv_d(1)
    do k = 2, n
       k1(k) = (f0(k) - sub(k) * k1(k - 1)) * inv_d(k)
    end do
    do k = n - 1, 1, -1
       k1(k) = k1(k) - c_fac(k) * k1(k + 1)
    end do

    ! Stage 2: y1 = x0 + k1; f1 = h * A * y1; solve M * k2 = f1 - 2*k1
    y1 = x0 + k1
    do k = 1, n
       f1(k) = 0.d0
       if (k > 1) f1(k) = f1(k) + h * (I_r(k - 1) * y1(k - 1) - R_r(k) * y1(k))
       if (k < n) f1(k) = f1(k) + h * (R_r(k + 1) * y1(k + 1) - I_r(k) * y1(k))
       rhs2(k) = f1(k) - 2.d0 * k1(k)
    end do
    k2(1) = rhs2(1) * inv_d(1)
    do k = 2, n
       k2(k) = (rhs2(k) - sub(k) * k2(k - 1)) * inv_d(k)
    end do
    do k = n - 1, 1, -1
       k2(k) = k2(k) - c_fac(k) * k2(k + 1)
    end do

    xnew = x0 + 1.5d0 * k1 + 0.5d0 * k2
    err  = 0.5d0 * (k1 + k2)
    min_raw = minval(xnew)

    ! Guard trace roundoff and preserve exact element sum
    s0 = sum(x0)
    xnew = max(xnew, 0.d0)
    sn = sum(xnew)
    if (sn > 0.d0 .and. s0 > 0.d0) xnew = xnew * (s0 / sn)
  end subroutine rtz_tridiag_ros2

end module rtz_ode_solver_module
