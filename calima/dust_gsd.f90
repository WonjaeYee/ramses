!################################################################
! dust_gsd: the state of the two-moment grain-size distribution (NGSD=1).
!
! Every PAH and dust bin also carries its number density. Bin k (k = 1..npah: the PAH bins, then
! the dust bins, in uold's order) stores Ntilde = N * m_ref in uold(:,ingsd+k-1), with m_ref the
! bin's single-moment grain mass (pahbins_props%mpah, dustbins_props%mgrain). Ntilde has the bin's
! mass-density units, and a bin whose grains all have the reference mass has Ntilde = M.
!
! The bin's mean grain mass is m_ref*M/Ntilde. The state is realisable when that mean lies in the
! bin: r_lo <= M/Ntilde <= r_hi, with r_lo = m_min/m_ref and r_hi = m_max/m_ref (the bin's limits,
! mpah_min/max, mgrain_min/max).
!
! The routines loop over the gsd_nbin bins through the slot maps (gsd_iM: the bin's mass slot,
! gsd_iN: its number slot) and the bounds, with nothing specific to PAH or dust bins, so any set of
! bins (down to two sizes) uses them unchanged.
!
! Transport with the gas: a face's number is its mass times the in-bin state Ntilde/M of the cell the
! face belongs to (gsd_cell_ratios, then gsd_face_from_mass). Every Riemann solver's passive flux is a
! part from the left state and a part from the right, so each cell sheds packets of its own in-bin
! state: what it keeps is its own state scaled, and the cell stays realisable whenever its mass stays
! positive. The mass is reconstructed at second order, the in-bin state at first (upwind). A cell can
! still shed more than its own mass at a sharp contact (the hydro's MUSCL-Hancock at its Courant number);
! gsd_clip, in the consistency check before the chemistry, then brings the bin back to its bounds.
!
! Mirror: pyCALIMA gsd.drift (prolong, restrict) and gsd.grid (the bins' bounds).
!################################################################
module dust_gsd
    use amr_parameters, only: dp
    use hydro_parameters, only: npah, ndust, ngsd, nvar
    implicit none
    private

    integer, parameter, public :: gsd_nbin = (npah + ndust) * ngsd   ! bins that carry a number
    integer, dimension(1:max(gsd_nbin,1)), public :: gsd_iM = 0      ! the bins' mass slots in uold
    integer, dimension(1:max(gsd_nbin,1)), public :: gsd_iN = 0      ! the bins' number slots in uold
    real(dp), dimension(1:max(gsd_nbin,1)), public :: gsd_rlo = 1d0  ! m_min / m_ref
    real(dp), dimension(1:max(gsd_nbin,1)), public :: gsd_rhi = 1d0  ! m_max / m_ref
    ! Ntilde/M of the cells of the current hydro sweep (gsd_cell_ratios): (vector, bin, i, j, k)
    real(dp), allocatable, dimension(:,:,:,:,:), public :: gsd_rcell

    public :: gsd_init, gsd_fill_number, gsd_cell_ratios, gsd_face_from_mass, gsd_prolong, gsd_rescale, &
        & gsd_clip

    ! a vector of face states (the hydro solver) or one face (the MHD solver)
    interface gsd_face_from_mass
        module procedure gsd_face_from_mass_vec, gsd_face_from_mass_one
    end interface gsd_face_from_mass

contains

    !------------------------------------------------------------
    ! The slot maps and the bounds, from the bins' properties (init_CALIMA_dust, after the bins
    ! are built). Stops if a bin's reference mass is not inside its limits.
    !------------------------------------------------------------
    subroutine gsd_init(myid)
        use amr_parameters, only: nvector
        use hydro_parameters, only: ipah, idust, ingsd, iu1, iu2, ju1, ju2, ku1, ku2
        use dust_commons, only: pahbins_props, dustbins_props
        integer, intent(in) :: myid
        integer :: k
        real(dp) :: m_ref, m_min, m_max

        do k = 1, gsd_nbin
            if (k <= npah) then
                gsd_iM(k) = ipah + k - 1
                m_ref = pahbins_props(k)%mpah
                m_min = pahbins_props(k)%mpah_min
                m_max = pahbins_props(k)%mpah_max
            else
                gsd_iM(k) = idust + k - npah - 1
                m_ref = dustbins_props(k-npah)%mgrain
                m_min = dustbins_props(k-npah)%mgrain_min
                m_max = dustbins_props(k-npah)%mgrain_max
            end if
            gsd_iN(k) = ingsd + k - 1
            if (.not. (m_min < m_ref .and. m_ref < m_max)) then
                if (myid == 1) write(*,'(A,I3,A,3ES12.4)') ' ERROR: GSD bin ', k, &
                    & ': the reference mass must lie inside the bin (m_min, m_ref, m_max [g]) ', m_min, m_ref, m_max
                call clean_stop()
            end if
            gsd_rlo(k) = m_min / m_ref
            gsd_rhi(k) = m_max / m_ref
        end do
        if (gsd_nbin > 0) allocate(gsd_rcell(1:nvector,1:gsd_nbin,iu1:iu2,ju1:ju2,ku1:ku2))
        if (myid == 1 .and. gsd_nbin > 0) then
            write(*,'(A,I3,A,I4)') ' CALIMA GSD: ', gsd_nbin, ' bins carry their number; first number slot ', ingsd
            do k = 1, gsd_nbin
                write(*,'(A,I3,A,2I4,A,2ES22.14)') ' CALIMA GSD bin', k, ': slots M, N', gsd_iM(k), gsd_iN(k), &
                    & '; M/Ntilde bounds', gsd_rlo(k), gsd_rhi(k)
            end do
        end if
    end subroutine gsd_init

    !------------------------------------------------------------
    ! u(1:n, 1:nvar), conserved: a bin with mass and no number (an initial condition that set only
    ! the masses) gets Ntilde = M, all its grains at the reference mass.
    !------------------------------------------------------------
    subroutine gsd_fill_number(u, ld, n)
        integer, intent(in) :: ld, n
        real(dp), dimension(1:ld,1:nvar), intent(inout) :: u
        integer :: i, k
        do k = 1, gsd_nbin
            do i = 1, n
                if (u(i,gsd_iN(k)) <= 0d0 .and. u(i,gsd_iM(k)) > 0d0) u(i,gsd_iN(k)) = u(i,gsd_iM(k))
            end do
        end do
    end subroutine gsd_fill_number

    !------------------------------------------------------------
    ! The in-bin state Ntilde/M of every cell of a hydro sweep, from q(1:nvector, iu1:iu2, ju1:ju2,
    ! ku1:ku2, 1:nvar), the cell-centred primitive variables (passive scalars as fractions of rho), into
    ! gsd_rcell. A cell without mass or number gets the reference mass (1).
    !------------------------------------------------------------
    subroutine gsd_cell_ratios(q, ngrid)
        use amr_parameters, only: nvector
        use hydro_parameters, only: iu1, iu2, ju1, ju2, ku1, ku2
        integer, intent(in) :: ngrid
        real(dp), dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar), intent(in) :: q
        integer :: i, j, k, l, kb
        do k = ku1, ku2
            do j = ju1, ju2
                do i = iu1, iu2
                    do kb = 1, gsd_nbin
                        do l = 1, ngrid
                            if (q(l,i,j,k,gsd_iM(kb)) > 0d0 .and. q(l,i,j,k,gsd_iN(kb)) > 0d0) then
                                gsd_rcell(l,kb,i,j,k) = q(l,i,j,k,gsd_iN(kb)) / q(l,i,j,k,gsd_iM(kb))
                            else
                                gsd_rcell(l,kb,i,j,k) = 1d0
                            end if
                        end do
                    end do
                end do
            end do
        end do
    end subroutine gsd_cell_ratios

    !------------------------------------------------------------
    ! Face states q(1:n, 1:nvar) of the hydro solver (passive scalars as fractions of rho): each bin's
    ! number is its mass times the in-bin state r(1:n, 1:gsd_nbin) of the face's cell (module doc).
    !------------------------------------------------------------
    subroutine gsd_face_from_mass_vec(q, ld, n, r)
        integer, intent(in) :: ld, n
        real(dp), dimension(1:ld,1:nvar), intent(inout) :: q
        real(dp), dimension(1:ld,1:gsd_nbin), intent(in) :: r
        integer :: i, k
        do k = 1, gsd_nbin
            do i = 1, n
                q(i,gsd_iN(k)) = max(q(i,gsd_iM(k)), 0d0) * r(i,k)
            end do
        end do
    end subroutine gsd_face_from_mass_vec

    ! one face of the MHD solver: q(1:nvar), r(1:gsd_nbin)
    subroutine gsd_face_from_mass_one(q, r)
        real(dp), dimension(1:nvar), intent(inout) :: q
        real(dp), dimension(1:gsd_nbin), intent(in) :: r
        integer :: k
        do k = 1, gsd_nbin
            q(gsd_iN(k)) = max(q(gsd_iM(k)), 0d0) * r(k)
        end do
    end subroutine gsd_face_from_mass_one

    !------------------------------------------------------------
    ! AMR prolongation, "parent s": u1(:,0,:) the parent, u2(:,1:nchild,:) its children (conserved),
    ! their masses already interpolated. Each child takes its parent's M/Ntilde, so the children are
    ! realisable and their numbers average to the parent's whenever their masses do.
    !------------------------------------------------------------
    subroutine gsd_prolong(u1, u2, ld, nchild, nface, n)
        integer, intent(in) :: ld, nchild, nface, n
        real(dp), dimension(1:ld,0:nface,1:nvar), intent(in) :: u1
        real(dp), dimension(1:ld,1:nchild,1:nvar), intent(inout) :: u2
        integer :: i, k, ind
        real(dp) :: ratio
        do k = 1, gsd_nbin
            do i = 1, n
                if (u1(i,0,gsd_iM(k)) > 0d0 .and. u1(i,0,gsd_iN(k)) > 0d0) then
                    ratio = u1(i,0,gsd_iN(k)) / u1(i,0,gsd_iM(k))
                else
                    ratio = 1d0                                   ! no parent state: the reference mass
                end if
                do ind = 1, nchild
                    u2(i,ind,gsd_iN(k)) = max(u2(i,ind,gsd_iM(k)), 0d0) * ratio
                end do
            end do
        end do
    end subroutine gsd_prolong

    !------------------------------------------------------------
    ! u(1:nvar), one cell before an update that changes the bins' masses only (the dust update until
    ! it moves the numbers itself): each bin's number scaled with its mass, its in-bin state kept. A
    ! bin that was empty starts at the reference mass. m_pah(1:npah), m_dust(1:ndust): the new
    ! masses in uold's units; u's mass slots are left to the caller.
    !------------------------------------------------------------
    subroutine gsd_rescale(u, m_pah, m_dust)
        real(dp), dimension(1:nvar), intent(inout) :: u
        real(dp), dimension(1:npah), intent(in) :: m_pah
        real(dp), dimension(1:ndust), intent(in) :: m_dust
        integer :: k
        real(dp) :: m_new
        do k = 1, gsd_nbin
            if (k <= npah) then
                m_new = m_pah(k)
            else
                m_new = m_dust(k-npah)
            end if
            if (u(gsd_iM(k)) > 0d0 .and. u(gsd_iN(k)) > 0d0) then
                u(gsd_iN(k)) = u(gsd_iN(k)) * (max(m_new, 0d0) / u(gsd_iM(k)))
            else
                u(gsd_iN(k)) = max(m_new, 0d0)
            end if
        end do
    end subroutine gsd_rescale

    !------------------------------------------------------------
    ! One cell u(1:nvar): every bin whose mean grain mass lies outside the bin has its number moved to the
    ! nearest bound (a bin with mass and no number to the reference mass). Returns the number of bins
    ! that were beyond the relative tolerance tol; dev keeps the largest relative excursion. The hydro
    ! step can leave a bin outside: at a sharp contact a cell can shed more than its own mass, the
    ! inflow making up for it (module doc), which moves its in-bin state beyond the packets' states.
    !------------------------------------------------------------
    integer function gsd_clip(u, tol, dev)
        real(dp), dimension(1:nvar), intent(inout) :: u
        real(dp), intent(in) :: tol
        real(dp), intent(inout) :: dev
        integer :: k
        real(dp) :: m, nt, e
        gsd_clip = 0
        do k = 1, gsd_nbin
            m = u(gsd_iM(k)); nt = u(gsd_iN(k))
            if (m <= 0d0) cycle
            if (nt <= 0d0) then
                e = 1d0
                u(gsd_iN(k)) = m
            else
                e = max(gsd_rlo(k) * nt / m - 1d0, m / (gsd_rhi(k) * nt) - 1d0, 0d0)
                if (m / nt > gsd_rhi(k)) u(gsd_iN(k)) = m / gsd_rhi(k)
                if (m / nt < gsd_rlo(k)) u(gsd_iN(k)) = m / gsd_rlo(k)
            end if
            dev = max(dev, e)
            if (e > tol) gsd_clip = gsd_clip + 1
        end do
    end function gsd_clip

end module dust_gsd
