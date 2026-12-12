module linsolve_test_matrices
    ! Test matrices for fesm_linsolve on a 2D grid like an ice-sheet model's:
    !   spd    : variable-coefficient diffusion + drag (SSA energy-like, SPD)
    !   negdef : the spd matrix negated, with identity rows on the border
    !            (mixed-sign diagonal, like the SSA residual formulation)
    !   nonsym : implicit upwind advection + diffusion (non-symmetric)

    implicit none

    integer, parameter :: dp = kind(1.0d0)
    ! Default grid: n = 33127, not a multiple of the chunk and block sizes.
    ! The small grid (n = 3233) fits in one preconditioner block, so SSOR and
    ! ILU match LIS on one thread.
    integer, parameter :: nx = 211, ny = 157
    integer, parameter :: nx_small = 61, ny_small = 53

    private
    public :: nx, ny, nx_small, ny_small, build_matrix

contains

    subroutine build_matrix(kind,ptr,idx,val,b,xtrue,small)
        ! 5-point stencil on nx x ny (or the small grid), row n = (j-1)*nx + i;
        ! b = A xtrue

        character(len=*),      intent(IN)  :: kind
        integer,  allocatable, intent(OUT) :: ptr(:), idx(:)
        real(dp), allocatable, intent(OUT) :: val(:), b(:), xtrue(:)
        logical,  optional,    intent(IN)  :: small

        if (present(small)) then
            if (small) then
                call build_grid(kind,ptr,idx,val,b,xtrue,nx_small,ny_small)
                return
            end if
        end if
        call build_grid(kind,ptr,idx,val,b,xtrue,nx,ny)

    end subroutine build_matrix

    subroutine build_grid(kind,ptr,idx,val,b,xtrue,nx,ny)

        character(len=*),      intent(IN)  :: kind
        integer,  allocatable, intent(OUT) :: ptr(:), idx(:)
        real(dp), allocatable, intent(OUT) :: val(:), b(:), xtrue(:)
        integer,               intent(IN)  :: nx, ny

        integer  :: i, j, n, r, k, c, nn
        real(dp) :: kx(0:nx,ny), ky(nx,0:ny), beta(nx,ny), ux(nx,ny), uy(nx,ny)
        real(dp) :: d, x, y
        logical  :: border

        n = nx*ny
        allocate(ptr(n+1), idx(5*n), val(5*n), b(n), xtrue(n))

        ! Smooth, strongly varying coefficients (viscosity-like over 3 orders)
        do j = 1, ny
            do i = 0, nx
                x = real(i,dp)/nx; y = real(j,dp)/ny
                kx(i,j) = 10.0_dp**(1.5_dp*sin(6.0_dp*x)*cos(4.0_dp*y))
            end do
        end do
        do j = 0, ny
            do i = 1, nx
                x = real(i,dp)/nx; y = real(j,dp)/ny
                ky(i,j) = 10.0_dp**(1.5_dp*cos(5.0_dp*x)*sin(3.0_dp*y))
            end do
        end do
        do j = 1, ny
            do i = 1, nx
                x = real(i,dp)/nx; y = real(j,dp)/ny
                beta(i,j) = 1e-3_dp + 0.5_dp*(1.0_dp + tanh(10.0_dp*(x - 0.5_dp)))
                ux(i,j)   = 20.0_dp*cos(3.0_dp*y)
                uy(i,j)   = 15.0_dp*sin(2.0_dp*x)
                xtrue((j-1)*nx+i) = sin(7.0_dp*x)*cos(5.0_dp*y) + 0.3_dp*x
            end do
        end do

        k = 0
        ptr(1) = 1
        do j = 1, ny
            do i = 1, nx
                r = (j-1)*nx + i
                border = (i == 1 .or. i == nx .or. j == 1 .or. j == ny)

                if (kind == "negdef" .and. border) then
                    k = k+1; idx(k) = r; val(k) = 1.0_dp
                    ptr(r+1) = k+1
                    cycle
                end if

                ! Diffusion (Dirichlet zero outside), + drag
                d = beta(i,j)
                if (j > 1)  then; k = k+1; idx(k) = r-nx; val(k) = -ky(i,j-1); end if
                if (i > 1)  then; k = k+1; idx(k) = r-1;  val(k) = -kx(i-1,j); end if
                k = k+1; idx(k) = r; c = k
                if (i < nx) then; k = k+1; idx(k) = r+1;  val(k) = -kx(i,j);   end if
                if (j < ny) then; k = k+1; idx(k) = r+nx; val(k) = -ky(i,j);   end if
                d = d + kx(i-1,j) + kx(i,j) + ky(i,j-1) + ky(i,j)
                val(c) = d

                if (kind == "nonsym") then
                    ! + upwind advection u.grad
                    do nn = ptr(r), k
                        if (idx(nn) == r-1  .and. ux(i,j) > 0.0_dp) val(nn) = val(nn) - ux(i,j)
                        if (idx(nn) == r+1  .and. ux(i,j) < 0.0_dp) val(nn) = val(nn) + ux(i,j)
                        if (idx(nn) == r-nx .and. uy(i,j) > 0.0_dp) val(nn) = val(nn) - uy(i,j)
                        if (idx(nn) == r+nx .and. uy(i,j) < 0.0_dp) val(nn) = val(nn) + uy(i,j)
                    end do
                    val(c) = val(c) + abs(ux(i,j)) + abs(uy(i,j))
                end if

                if (kind == "negdef") then
                    ! Interior rows negated; they keep their couplings to the
                    ! identity border rows (not symmetric there, as in the SSA
                    ! residual matrix)
                    do nn = ptr(r), k
                        val(nn) = -val(nn)
                    end do
                end if

                ptr(r+1) = k+1
            end do
        end do

        ! b = A xtrue
        do r = 1, n
            b(r) = 0.0_dp
            do k = ptr(r), ptr(r+1)-1
                b(r) = b(r) + val(k)*xtrue(idx(k))
            end do
        end do

    end subroutine build_grid

end module linsolve_test_matrices
