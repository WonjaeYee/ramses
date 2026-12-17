module dust_utils
    use amr_parameters, only:dp
    use constants
    use safe_math, only: safe_exp

    ! bytes of an allocatable array, 0 if it is not allocated (the memory report of the CALIMA tables)
    interface alloc_bytes
        module procedure alloc_bytes_i1, alloc_bytes_r1, alloc_bytes_r2, alloc_bytes_r3, alloc_bytes_r4, &
                         alloc_bytes_s7
    end interface alloc_bytes

    contains

    integer(kind=8) function alloc_bytes_i1(x)
        integer, allocatable, intent(in) :: x(:)
        alloc_bytes_i1 = 0
        if (allocated(x)) alloc_bytes_i1 = size(x, kind=8) * storage_size(x) / 8
    end function alloc_bytes_i1
    integer(kind=8) function alloc_bytes_r1(x)
        real(dp), allocatable, intent(in) :: x(:)
        alloc_bytes_r1 = 0
        if (allocated(x)) alloc_bytes_r1 = size(x, kind=8) * storage_size(x) / 8
    end function alloc_bytes_r1
    integer(kind=8) function alloc_bytes_r2(x)
        real(dp), allocatable, intent(in) :: x(:,:)
        alloc_bytes_r2 = 0
        if (allocated(x)) alloc_bytes_r2 = size(x, kind=8) * storage_size(x) / 8
    end function alloc_bytes_r2
    integer(kind=8) function alloc_bytes_r3(x)
        real(dp), allocatable, intent(in) :: x(:,:,:)
        alloc_bytes_r3 = 0
        if (allocated(x)) alloc_bytes_r3 = size(x, kind=8) * storage_size(x) / 8
    end function alloc_bytes_r3
    integer(kind=8) function alloc_bytes_r4(x)
        real(dp), allocatable, intent(in) :: x(:,:,:,:)
        alloc_bytes_r4 = 0
        if (allocated(x)) alloc_bytes_r4 = size(x, kind=8) * storage_size(x) / 8
    end function alloc_bytes_r4
    integer(kind=8) function alloc_bytes_s7(x)
        real(kind=4), allocatable, intent(in) :: x(:,:,:,:,:,:,:)
        alloc_bytes_s7 = 0
        if (allocated(x)) alloc_bytes_s7 = size(x, kind=8) * storage_size(x) / 8
    end function alloc_bytes_s7

    subroutine cmp_sigma_turb(icell,sigma2,ilevel,sigma2_strain)
        use amr_commons
        use hydro_commons
        implicit none
        integer::ilevel,icell,ncell
        real(dp)::d,ul,ur,dv1,dv2
        real(dp)::sigma2,sigma2_comp,sigma2_sole,sigma2_sym
        real(dp),intent(out),optional::sigma2_strain
        integer ,dimension(1:nvector)::ind_cell2
        integer ,dimension(1:nvector,0:twondim)::ind_nbor
        real(dp),dimension(1:twondim)::dn
        integer::idim,jdim,k,ipair
        ! the curl terms (direction of the difference, velocity component), in the 3D order
        ! paired as (3,2)/(2,3), (3,1)/(1,3), (2,1)/(1,2) so symmetric strain S_ij = 0.5*(dv_j/dx_i + dv_i/dx_j)
        ! is computed alongside the full Frobenius norm ||grad v||_F.
        integer,parameter,dimension(6)::cdir=(/3,2,3,1,2,1/), ccmp=(/2,3,1,3,1,2/)

        ! We need to estimate the norm of the gradient of the velocity field in the cell (tensor of 2nd rank)
        ! i.e. || A ||^2 = trace( A A^T) where A = grad vec(v) is the tensor.
        ! So construct values of velocity field on the 2*ndim faces of the cell using simple linear
        ! interpolation from neighbouring cell values and differentiate.
        ! Get neighbor cells if they exist, otherwise use straight injection from local cell.
        ! Only the ndim resolved directions and velocity components (uold(:,2:ndim+1)) enter: in 1D
        ! and 2D, ind_nbor has 2*ndim neighbours and uold(:,ndim+2) is the energy.
        ncell = 1 ! we just want the neighbors of that cell
        ind_cell2(1)=icell
        d=uold(icell,1)

#ifdef RTZ_ONE_CELL_TEST
        ind_nbor = 1
#else
        call getnbor(ind_cell2,ind_nbor,ncell,ilevel)
#endif

        do k = 1, twondim
            dn(k) = uold(ind_nbor(1,k),1)
        end do
        sigma2       = 0d0 ; sigma2_comp = 0d0 ; sigma2_sole = 0d0 ; sigma2_sym = 0d0
        !!!!!!!!!!!!!!!!!!
        ! Divergence terms
        !!!!!!!!!!!!!!!!!!
        do idim = 1, ndim
            ul        = (uold(ind_nbor(1,2*idim),1+idim) + uold(icell,1+idim))/(dn(2*idim)+d)
            ur        = (uold(ind_nbor(1,2*idim-1),1+idim) + uold(icell,1+idim))/(dn(2*idim-1)+d)
            sigma2_comp = sigma2_comp + (ur-ul)**2
        end do
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        ! Off-diagonal (shear/curl) terms
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        do ipair = 1, 3
            k = 2*ipair - 1
            idim = cdir(k); jdim = ccmp(k)
            if (idim > ndim .or. jdim > ndim) cycle
            ul  = (uold(ind_nbor(1,2*idim),1+jdim) + uold(icell,1+jdim))/(dn(2*idim)+d)
            ur  = (uold(ind_nbor(1,2*idim-1),1+jdim) + uold(icell,1+jdim))/(dn(2*idim-1)+d)
            dv1 = ur - ul
            k = 2*ipair
            idim = cdir(k); jdim = ccmp(k)
            ul  = (uold(ind_nbor(1,2*idim),1+jdim) + uold(icell,1+jdim))/(dn(2*idim)+d)
            ur  = (uold(ind_nbor(1,2*idim-1),1+jdim) + uold(icell,1+jdim))/(dn(2*idim-1)+d)
            dv2 = ur - ul
            sigma2_sole = sigma2_sole + dv1**2 + dv2**2
            ! Symmetric strain contribution: 2 * S_ij^2 = 0.5 * (dv_j/dx_i + dv_i/dx_j)^2
            sigma2_sym  = sigma2_sym  + 0.5d0 * (dv1 + dv2)**2
        end do
        sigma2    = sigma2_comp+sigma2_sole
        if (present(sigma2_strain)) sigma2_strain = sigma2_comp + sigma2_sym
        
    end subroutine cmp_sigma_turb

    subroutine size2char(a,char)
        implicit none
        real(dp), intent(in) :: a
        character(7),intent(inout) :: char

        write(char,'(F6.4)') a
    end subroutine size2char
    
    function locate(xx,n,x)
        ! Locates position j of a value x in an ordered array xx of n elements
        ! After: xx(j) <= x <= xx(j+1) (assuming increasing order)
        ! j is lower bound, so it can be zero but not larger than n
        !-------------------------------------------------------------------------
        use amr_commons,only:dp
        integer ::  n,j,jl,ju,jm
        integer :: locate
        real(dp)::  xx(n),x
        !-------------------------------------------------------------------------
        jl = 0
        ju = n+1
        do while (ju-jl > 1) 
            jm = (ju+jl)/2
            if ((xx(n) > xx(1)) .eqv. (x > xx(jm))) then
                jl = jm
            else
                ju = jm
            endif
        enddo
        j = jl
        if (j.eq.0)   j = 1
        if (j.ge.n)   j = n - 1
        locate = j
    end function locate

    function locate_eqw(xx,n,x,inv_dx)
        ! Fast locator for equally spaced ordered arrays.
        ! Returns lower index j such that x is bracketed by xx(j), xx(j+1)
        ! and clamps to edges: j in [1, n-1].
        implicit none
        integer, intent(in) :: n
        real(dp), intent(in) :: xx(n), x
        real(dp), intent(in) :: inv_dx
        integer :: locate_eqw
        integer :: j

        j = int((x - xx(1)) * inv_dx) + 1

        if (j < 1) j = 1
        if (j >= n) j = n - 1
        locate_eqw = j
    end function locate_eqw

    subroutine interpolate1D_noeqw(x, results, ni, xi, interp_val,idx_x)
        implicit none
        integer, intent(in) :: ni
        real(dp), intent(in) :: x(ni)
        real(dp), intent(in) :: results(ni)
        real(dp), intent(in) :: xi
        real(dp), intent(out) :: interp_val
        integer, intent(inout), optional :: idx_x
        integer :: i
        real(dp) :: x1, x2, t

        ! If xi is outside bounds, return continuation at the limits (no extrapolation)
        if (xi <= x(1)) then
            interp_val = results(1)
            return
        else if (xi >= x(ni)) then
            interp_val = results(ni)
            return
        end if

        ! Find index for interpolation (xi now within bounds)

        if (present(idx_x)) then
            if (idx_x > 0 .and. idx_x < ni .and. xi >= x(idx_x) .and. xi <= x(idx_x+1)) then
                i = idx_x
            else
                i = locate(x, ni, xi)
                idx_x = i
            end if
        else
            i = locate(x, ni, xi)
        end if

        ! Get bounding values
        x1 = x(i)
        x2 = x(i+1)

        ! Perform linear interpolation
        t = (xi - x1) / (x2 - x1)
        interp_val = (1.0d0 - t) * results(i) + t * results(i+1)
    end subroutine interpolate1D_noeqw

    subroutine interpolate1D_eqw(x, results, ni, inv_dx, xi, interp_val, idx_x)
        implicit none
        integer, intent(in) :: ni
        real(dp), intent(in) :: x(ni)
        real(dp), intent(in) :: results(ni)
        real(dp), intent(in):: inv_dx
        real(dp), intent(in) :: xi
        real(dp), intent(out) :: interp_val
        integer, intent(inout), optional :: idx_x
        
        integer :: i
        real(dp) :: x1, x2, t

        ! If xi is outside bounds, return continuation at the limits (no extrapolation)
        if (xi <= x(1)) then
            interp_val = results(1)
            return
        else if (xi >= x(ni)) then
            interp_val = results(ni)
            return
        end if

        ! Find index for interpolation (xi now within bounds)

        if (present(idx_x)) then
            if (idx_x > 0 .and. idx_x < ni) then
                if (xi >= x(idx_x) .and. xi <= x(idx_x+1)) then
                    i = idx_x
                else
                    i = locate_eqw(x, ni, xi, inv_dx)
                    idx_x = i
                end if
            else
                i = locate_eqw(x, ni, xi, inv_dx)
                idx_x = i
            end if
        else
            i = locate_eqw(x, ni, xi, inv_dx)
        end if

        ! Get bounding values
        x1 = x(i)
        x2 = x(i+1)

        ! Perform linear interpolation
        t = (xi - x1) * inv_dx
        interp_val = (1.0d0 - t) * results(i) + t * results(i+1)
    end subroutine interpolate1D_eqw


    subroutine interpolate2D_noeqw(x, y, results, ni, nj, xi, yi, interp_val, idx_x, idx_y)
        implicit none
        integer, intent(in) :: ni, nj
        real(dp), intent(in) :: x(ni), y(nj)
        real(dp), intent(in) :: results(ni, nj)
        real(dp), intent(in) :: xi, yi
        real(dp), intent(out) :: interp_val
        integer, intent(inout), optional :: idx_x, idx_y
        integer :: i, j
        real(dp) :: x1, x2, y1, y2
        real(dp) :: c0, c1
        real(dp) :: xi_copy, yi_copy
        real(dp) :: inv_dx, inv_dy, t, u

        ! Copy and clamp coordinates to domain limits so we continue at edges (no extrapolation)
        xi_copy = xi
        yi_copy = yi
        if (xi_copy < x(1)) xi_copy = x(1)
        if (xi_copy > x(ni)) xi_copy = x(ni)
        if (yi_copy < y(1)) yi_copy = y(1)
        if (yi_copy > y(nj)) yi_copy = y(nj)

        ! Find indices for interpolation using clamped coordinates
        if (present(idx_x)) then
            if (idx_x > 0 .and. idx_x < ni .and. xi_copy >= x(idx_x) .and. xi_copy <= x(idx_x+1)) then
                i = idx_x
            else
                i = locate(x, ni, xi_copy)
                idx_x = i
            end if
        else
            i = locate(x, ni, xi_copy)
        end if

        if (present(idx_y)) then
            if (idx_y > 0 .and. idx_y < nj .and. yi_copy >= y(idx_y) .and. yi_copy <= y(idx_y+1)) then
                j = idx_y
            else
                j = locate(y, nj, yi_copy)
                idx_y = j
            end if
        else
            j = locate(y, nj, yi_copy)
        end if

        ! Ensure indices are within bounds
        if (i < 1) i = 1
        if (i >= ni) i = ni - 1
        if (j < 1) j = 1
        if (j >= nj) j = nj - 1

        ! Get bounding values
        x1 = x(i)
        x2 = x(i+1)
        y1 = y(j)
        y2 = y(j+1)

        ! Perform bilinear interpolation (with clamped coordinates)
        inv_dx = 1.0d0 / (x2 - x1)
        inv_dy = 1.0d0 / (y2 - y1)
        t = (xi_copy - x1) * inv_dx
        u = (yi_copy - y1) * inv_dy

        c0 = (1.0d0 - t) * results(i, j) + t * results(i+1, j)
        c1 = (1.0d0 - t) * results(i, j+1) + t * results(i+1, j+1)

        interp_val = (1.0d0 - u) * c0 + u * c1
    end subroutine interpolate2D_noeqw

    subroutine interpolate2D_eqw(x, y, results, ni, nj, inv_dx, inv_dy, xi, yi, interp_val, idx_x, idx_y)
        implicit none
        integer, intent(in) :: ni, nj
        real(dp), intent(in) :: x(ni), y(nj)
        real(dp), intent(in) :: results(ni, nj)
        real(dp), intent(in) :: inv_dx, inv_dy
        real(dp), intent(in) :: xi, yi
        real(dp), intent(out) :: interp_val
        integer, intent(inout), optional :: idx_x, idx_y
        integer :: i, j
        real(dp) :: x1, x2, y1, y2
        real(dp) :: c0, c1
        real(dp) :: xi_copy, yi_copy
        real(dp) :: t, u

        ! Copy and clamp coordinates to domain limits so we continue at edges (no extrapolation)
        xi_copy = xi
        yi_copy = yi
        if (xi_copy < x(1)) xi_copy = x(1)
        if (xi_copy > x(ni)) xi_copy = x(ni)
        if (yi_copy < y(1)) yi_copy = y(1)
        if (yi_copy > y(nj)) yi_copy = y(nj)

        ! Find indices for interpolation using clamped coordinates
        if (present(idx_x)) then
            if (idx_x > 0 .and. idx_x < ni) then
                if (xi_copy >= x(idx_x) .and. xi_copy <= x(idx_x+1)) then
                    i = idx_x
                else
                    i = locate_eqw(x, ni, xi_copy, inv_dx)
                    idx_x = i
                end if
            else
                i = locate_eqw(x, ni, xi_copy, inv_dx)
                idx_x = i
            end if
        else
            i = locate_eqw(x, ni, xi_copy, inv_dx)
        end if

        if (present(idx_y)) then
            if (idx_y > 0 .and. idx_y < nj) then
                if (yi_copy >= y(idx_y) .and. yi_copy <= y(idx_y+1)) then
                    j = idx_y
                else
                    j = locate_eqw(y, nj, yi_copy, inv_dy)
                end if
                idx_y = j
            else
                j = locate_eqw(y, nj, yi_copy, inv_dy)
                idx_y = j
            end if
        else
            j = locate_eqw(y, nj, yi_copy, inv_dy)
        end if

        ! Ensure indices are within bounds
        if (i < 1) i = 1
        if (i >= ni) i = ni - 1
        if (j < 1) j = 1
        if (j >= nj) j = nj - 1

        ! Get bounding values
        x1 = x(i)
        x2 = x(i+1)
        y1 = y(j)
        y2 = y(j+1)

        ! Perform bilinear interpolation (with clamped coordinates)
        t = (xi_copy - x1) * inv_dx
        u = (yi_copy - y1) * inv_dy

        c0 = (1.0d0 - t) * results(i, j) + t * results(i+1, j)
        c1 = (1.0d0 - t) * results(i, j+1) + t * results(i+1, j+1)

        interp_val = (1.0d0 - u) * c0 + u * c1
    end subroutine interpolate2D_eqw

    subroutine interpolate3D_noeqw(x, y, z, results, ni, nj, nk, xi, yi, zi, interp_val, idx_x, idx_y, idx_z)
        implicit none
        integer, intent(in) :: ni, nj, nk
        real(dp), intent(in) :: x(ni), y(nj), z(nk)
        real(dp), intent(in) :: results(ni, nj, nk)
        real(dp), intent(in) :: xi, yi, zi
        real(dp), intent(out) :: interp_val
        integer, intent(inout), optional :: idx_x, idx_y, idx_z
        integer :: i, j, k
        real(dp) :: x1, x2, y1, y2, z1, z2
        real(dp) :: c00, c01, c10, c11, c0, c1
        real(dp) :: xi_copy, yi_copy, zi_copy
        real(dp) :: inv_dx, inv_dy, inv_dz, t, u, v

        ! Copy and clamp values so we continue at the domain limits (no extrapolation)
        xi_copy = xi
        yi_copy = yi
        zi_copy = zi
        if (xi_copy < x(1)) xi_copy = x(1)
        if (xi_copy > x(ni)) xi_copy = x(ni)
        if (yi_copy < y(1)) yi_copy = y(1)
        if (yi_copy > y(nj)) yi_copy = y(nj)
        if (zi_copy < z(1)) zi_copy = z(1)
        if (zi_copy > z(nk)) zi_copy = z(nk)

        ! Find indices for interpolation using clamped coordinates
        if (present(idx_x)) then
            if (idx_x > 0 .and. idx_x < ni .and. xi_copy >= x(idx_x) .and. xi_copy <= x(idx_x+1)) then
                i = idx_x
            else
                i = locate(x, ni, xi_copy)
                idx_x = i
            end if
        else
            i = locate(x, ni, xi_copy)
        end if

        if (present(idx_y)) then
            if (idx_y > 0 .and. idx_y < nj .and. yi_copy >= y(idx_y) .and. yi_copy <= y(idx_y+1)) then
                j = idx_y
            else
                j = locate(y, nj, yi_copy)
                idx_y = j
            end if
        else
            j = locate(y, nj, yi_copy)
        end if

        if (present(idx_z)) then
            if (idx_z > 0 .and. idx_z < nk .and. zi_copy >= z(idx_z) .and. zi_copy <= z(idx_z+1)) then
                k = idx_z
            else
                k = locate(z, nk, zi_copy)
                idx_z = k
            end if
        else
            k = locate(z, nk, zi_copy)
        end if

        ! Ensure indices are within bounds
        if (i < 1) i = 1
        if (i >= ni) i = ni - 1
        if (j < 1) j = 1
        if (j >= nj) j = nj - 1
        if (k < 1) k = 1
        if (k >= nk) k = nk - 1

        ! Get bounding values
        x1 = x(i)
        x2 = x(i+1)
        y1 = y(j)
        y2 = y(j+1)
        z1 = z(k)
        z2 = z(k+1)

        ! Perform trilinear interpolation
        inv_dx = 1.0d0 / (x2 - x1)
        inv_dy = 1.0d0 / (y2 - y1)
        inv_dz = 1.0d0 / (z2 - z1)
        t = (xi_copy - x1) * inv_dx
        u = (yi_copy - y1) * inv_dy
        v = (zi_copy - z1) * inv_dz

        c00 = (1.0d0 - t) * results(i, j, k) + t * results(i+1, j, k)
        c01 = (1.0d0 - t) * results(i, j, k+1) + t * results(i+1, j, k+1)
        c10 = (1.0d0 - t) * results(i, j+1, k) + t * results(i+1, j+1, k)
        c11 = (1.0d0 - t) * results(i, j+1, k+1) + t * results(i+1, j+1, k+1)

        c0 = (1.0d0 - u) * c00 + u * c10
        c1 = (1.0d0 - u) * c01 + u * c11

        interp_val = (1.0d0 - v) * c0 + v * c1
    end subroutine interpolate3D_noeqw

    subroutine interpolate3D_eqw(x, y, z, results, ni, nj, nk, inv_dx, inv_dy, inv_dz, xi, yi, zi, interp_val, idx_x, idx_y, idx_z)
        implicit none
        integer, intent(in) :: ni, nj, nk
        real(dp), intent(in) :: x(ni), y(nj), z(nk)
        real(dp), intent(in) :: results(ni, nj, nk)
        real(dp), intent(in) :: inv_dx, inv_dy, inv_dz
        real(dp), intent(in) :: xi, yi, zi
        real(dp), intent(out) :: interp_val
        integer, intent(inout), optional :: idx_x, idx_y, idx_z
        integer :: i, j, k
        real(dp) :: x1, x2, y1, y2, z1, z2
        real(dp) :: c00, c01, c10, c11, c0, c1
        real(dp) :: xi_copy, yi_copy, zi_copy
        real(dp) :: t, u, v

        ! Copy and clamp values so we continue at the domain limits (no extrapolation)
        xi_copy = xi
        yi_copy = yi
        zi_copy = zi
        if (xi_copy < x(1)) xi_copy = x(1)
        if (xi_copy > x(ni)) xi_copy = x(ni)
        if (yi_copy < y(1)) yi_copy = y(1)
        if (yi_copy > y(nj)) yi_copy = y(nj)
        if (zi_copy < z(1)) zi_copy = z(1)
        if (zi_copy > z(nk)) zi_copy = z(nk)

        ! Find indices for interpolation using clamped coordinates
        if (present(idx_x)) then
            if (idx_x > 0 .and. idx_x < ni) then
                if (xi_copy >= x(idx_x) .and. xi_copy <= x(idx_x+1)) then
                    i = idx_x
                else
                    i = locate_eqw(x, ni, xi_copy, inv_dx)
                    idx_x = i
                end if
            else
                i = locate_eqw(x, ni, xi_copy, inv_dx)
                idx_x = i
            end if
        else
            i = locate_eqw(x, ni, xi_copy, inv_dx)
        end if

        if (present(idx_y)) then
            if (idx_y > 0 .and. idx_y < nj .and. yi_copy >= y(idx_y) .and. yi_copy <= y(idx_y+1)) then
                j = idx_y
            else
                j = locate_eqw(y, nj, yi_copy, inv_dy)
                idx_y = j
            end if
        else
            j = locate_eqw(y, nj, yi_copy, inv_dy)
        end if

        if (present(idx_z)) then
            if (idx_z > 0 .and. idx_z < nk .and. zi_copy >= z(idx_z) .and. zi_copy <= z(idx_z+1)) then
                k = idx_z
            else
                k = locate_eqw(z, nk, zi_copy, inv_dz)
                idx_z = k
            end if
        else
            k = locate_eqw(z, nk, zi_copy, inv_dz)
        end if

        ! Ensure indices are within bounds
        if (i < 1) i = 1
        if (i >= ni) i = ni - 1
        if (j < 1) j = 1
        if (j >= nj) j = nj - 1
        if (k < 1) k = 1
        if (k >= nk) k = nk - 1

        ! Get bounding values
        x1 = x(i)
        x2 = x(i+1)
        y1 = y(j)
        y2 = y(j+1)
        z1 = z(k)
        z2 = z(k+1)

        ! Perform trilinear interpolation
        t = (xi_copy - x1) * inv_dx
        u = (yi_copy - y1) * inv_dy
        v = (zi_copy - z1) * inv_dz

        c00 = (1.0d0 - t) * results(i, j, k) + t * results(i+1, j, k)
        c01 = (1.0d0 - t) * results(i, j, k+1) + t * results(i+1, j, k+1)
        c10 = (1.0d0 - t) * results(i, j+1, k) + t * results(i+1, j+1, k)
        c11 = (1.0d0 - t) * results(i, j+1, k+1) + t * results(i+1, j+1, k+1)

        c0 = (1.0d0 - u) * c00 + u * c10
        c1 = (1.0d0 - u) * c01 + u * c11

        interp_val = (1.0d0 - v) * c0 + v * c1
    end subroutine interpolate3D_eqw

    subroutine read_next_data_line(iunit, out_line, io_status)
        implicit none
        integer, intent(in) :: iunit
        character(len=*), intent(out) :: out_line
        integer, intent(out) :: io_status

        do
            read(iunit,'(A)',iostat=io_status) out_line
            if (io_status /= 0) return
            out_line = adjustl(out_line)
            if (len_trim(out_line) == 0) cycle
            if (out_line(1:1) == '#') cycle
            return
        end do
    end subroutine read_next_data_line

    subroutine replace_pipe_with_space(str)
        implicit none
        character(len=*), intent(inout) :: str
        integer :: ipos

        ipos = index(str, '|')
        do while (ipos > 0)
            str(ipos:ipos) = ' '
            ipos = index(str, '|')
        end do
    end subroutine replace_pipe_with_space

    function sigmoid_function(k,x0,x)
        ! Sigmoid function, useful to smooth dust functions
        ! k     => steepness of transition
        ! x0    => transition central value
        ! x     => x value for function
        implicit none
        real(dp), intent(in) :: k,x0,x

        real(dp)             :: sigmoid_function
        real(dp)             :: normx

        normx = x / x0
        sigmoid_function = 1d0 / (1d0 + exp(-k*(normx-1d0)))
    end function sigmoid_function

    function planck_function(wavelength, T) result(emittance)
        use constants, only: hplanck, c_cgs, kB
        use safe_math, only: safe_exp
        ! This function computes the Planck function for a given wavelength and temperature
        ! The Planck function is given by:
        ! B_lambda = (2 * h * c^2 / lambda^5) / (exp(h * c / (lambda * k * T)) - 1)
        ! where h is the Planck constant, c is the speed of light, lambda is the wavelength,
        ! k is the Boltzmann constant, and T is the temperature.
        ! wavelength => Wavelength in cm
        ! T          => Temperature in K
        ! emittance  => Emittance in erg/s/cm^2/cm/steradian
        implicit none
        ! Input arguments
        real(dp), intent(in) :: wavelength   ! Wavelength in cm
        real(dp), intent(in) :: T            ! Temperature in K
        ! Output
        real(dp) :: emittance                ! Emittance in erg/s/cm^2/cm/steradian
        ! Local variables
        real(dp) :: exponent, prefactor

        ! Guard 1: Safety check for zero or negative inputs
        if (wavelength <= 0.0d0 .or. T <= 0.0d0) then
            emittance = 0.0d0
            return
        end if

        ! Compute the exponent
        exponent = hplanck * c_cgs / (wavelength * kB * T)

        ! Guard 2: Handle the Wien tail safely using negative exponents
        if (exponent > 500.0d0) then
            ! e^(-500) is incredibly tiny (~10^-217). Anything higher is effectively 0.
            emittance = 0.0d0
            return
        else if (exponent > 10.0d0) then
            ! Use the mathematically identical alternative: 1 / (e^x - 1) ≈ e^(-x)
            prefactor = 2.0d0 * hplanck * c_cgs**2 / wavelength**5
            emittance = prefactor * safe_exp(-exponent)
        else
            ! Guard 3: Prevent division by zero in the Rayleigh-Jeans limit (very small exponent)
            if (exponent < 1.0d-12) then
                ! Rayleigh-Jeans approximation: B_lambda ≈ 2*c*kB*T / lambda^4
                emittance = 2.0d0 * c_cgs * kB * T / wavelength**4
            else
                ! Standard calculation for normal ranges
                prefactor = 2.0d0 * hplanck * c_cgs**2 / wavelength**5
                emittance = prefactor / (safe_exp(exponent) - 1.0d0)
            end if
        end if

        if (isnan(emittance)) emittance = 0.0d0
    end function planck_function

    function planck_function_derivative(wavelength, T) result(derivative)
        use constants, only: hplanck, c_cgs, kB
        use safe_math, only: safe_exp
        ! This function computes the derivative of the Planck function for a given wavelength and temperature
        ! The derivative of the Planck function is given by:
        ! dB_lambda/dT = B_lambda^2 * (h * c / lambda) / (k * T^2)
        ! where h is the Planck constant, c is the speed of light, lambda is the wavelength,
        ! k is the Boltzmann constant, and T is the temperature.
        ! wavelength => Wavelength in cm
        ! T          => Temperature in K
        ! derivative => Derivative in erg/s/cm^2/cm/steradian/K
        implicit none
        ! Input arguments
        real(dp), intent(in) :: wavelength   ! Wavelength in cm
        real(dp), intent(in) :: T            ! Temperature in K
        ! Output
        real(dp) :: derivative               ! Derivative in erg/s/cm^2/cm/steradian/K
        ! Local variables
        real(dp) :: exponent, expo, prefactor

        ! Compute the Planck function derivative
        exponent = hplanck * c_cgs / (wavelength * kB * T)

        ! 2. Check for the Wien tail (large exponent)
        if (exponent > 500.0d0) then
            ! If exponent is huge, e^(-exponent) is essentially 0.
            ! This avoids calculating e^680 and prevents the crash entirely.
            derivative = 0.0d0
            return
        else if (exponent > 10.0d0) then
            ! For moderately large exponents, use the simplified version:
            ! expo / (expo - 1)^2 simplifies perfectly to safe_exp(-exponent)
            prefactor = 2.0d0 * hplanck * (c_cgs**2) / (wavelength**5)
            derivative = (prefactor * exponent / T) * safe_exp(-exponent)
        else
            ! For normal/small exponents, use the standard equation
            expo = safe_exp(exponent)
            if (abs(expo - 1.0d0) < 1.0d-12) then
                derivative = 0.0d0
            else
                prefactor = 2.0d0 * hplanck * (c_cgs**2) / (wavelength**5)
                derivative = prefactor * expo * exponent / (T * (expo - 1.0d0)**2)
            end if
        end if

        if (isnan(derivative)) derivative = 0.0d0
    end function planck_function_derivative

    function a_to_Nc(a) result(Nc)
        ! Converts PAH size in cm to number of carbon atoms using the relation:
        ! Nc = 468 * (a / 1e-7 cm)^3
        implicit none
        real(dp), intent(in) :: a   ! PAH size in cm
        integer :: Nc             ! Number of carbon atoms

        Nc = int(468d0 * (a / 1d-7)**3)
    end function a_to_Nc

    function Nc_to_a(Nc) result(a)
        ! Converts number of carbon atoms in a PAH to its size in cm using the relation:
        ! a = 1e-7 cm * (Nc / 468)^(1/3)
        implicit none
        integer, intent(in) :: Nc  ! Number of carbon atoms
        real(dp) :: a               ! PAH size in cm

        a = 1d-7 * (real(Nc, dp) / 468d0)**(1d0/3d0)
    end function Nc_to_a

    function Nc_to_Nh(Nc) result(Nh)
        ! Converts number of carbon atoms in a PAH
        ! to the hydrogenated number of hydrogen atoms
        implicit none
        integer, intent(in) :: Nc  ! Number of carbon atoms
        integer :: Nh              ! Number of hydrogen atoms

        if (Nc <= 25) then
            Nh = int(0.5d0 * Nc + 0.5d0)
        else if (Nc <= 100) then
            Nh = int(2.5d0 * sqrt(real(Nc, dp)) + 0.5d0)
        else
            Nh = int(0.25d0 * real(Nc, dp) + 0.5d0)
        end if
    end function Nc_to_Nh

    function Nc_to_mass(Nc) result(mass)
        ! Converts number of carbon atoms in a PAH to its mass in grams
        implicit none
        integer, intent(in) :: Nc  ! Number of carbon atoms

        integer :: Nh              ! Number of hydrogen atoms
        real(dp) :: mass           ! Mass in grams

        Nh = Nc_to_Nh(Nc)
        mass = (real(Nc, dp) * mC_amu + real(Nh, dp) * mH_amu) * amu2g
    end function Nc_to_mass
end module dust_utils