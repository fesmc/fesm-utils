module fesm_linsolve
    ! Krylov solvers for sparse linear systems Ax=b in CSR storage, with
    ! results that do not depend on the number of OpenMP threads.
    !
    ! Use:
    !   type(linsolve_opts) :: opts
    !   type(linsolve_info) :: info
    !   call linsolve_opts_parse(opts, "-i bicgstab -p ilu -maxiter 500 -tol 1e-10")
    !   call linsolve_csr(info, x, ptr, idx, val, b, opts)
    !   if (info%status /= LS_SUCCESS) ...      ! LS_BREAKDOWN, LS_MAXITER
    ! opts can also be set field by field. Bad options, bad input and a
    ! preconditioner that cannot be built (zero diagonal, zero ILU pivot) stop
    ! the run through fesm_error, or, with the optional stat argument, return
    ! stat = 1 (and info%status = LS_ERROR).
    !
    ! The algorithms follow LIS 2.1 (lis_cg, lis_minres, lis_bicg, lis_bicgstab,
    ! lis_bicgsafe and the Jacobi, SSOR and ILU(0) preconditioners), including its convergence test
    ! ||r_k||_2 <= tol*||r_0||_2 and return codes, so that a LIS option string
    ! ("-i cg -p jacobi -maxiter 100 -tol 1e-3 -initx_zeros false") gives the
    ! same method. What differs is the order of the floating-point sums:
    !
    !   - Inner products and norms sum fixed chunks of LS_CHUNK rows, each in
    !     row order, then the chunk sums in chunk order. The partition does not
    !     depend on the threads, only on n.
    !   - SSOR and ILU(0) work on fixed blocks of LS_PREC_BLOCK rows,
    !     dropping the couplings between blocks (LIS uses one block per thread,
    !     so its preconditioner changes with the threads).
    !   - The matrix-vector product sums each row in storage order. The
    !     transposed product (BiCG) uses the transpose built in CSR, each of its
    !     rows in the order of the original rows (LIS sums per thread).
    !
    ! All other operations are element-wise and exact in any order.


    use fesm_log, only : fesm_error

    implicit none

    integer, parameter :: dp = kind(1.0d0)

    ! Fixed partition sizes [rows]: changing them changes results (not their
    ! independence of the thread count).
    integer, parameter :: LS_CHUNK      = 1024
    integer, parameter :: LS_PREC_BLOCK = 4096

    ! Return status (same codes as LIS and solver_linear's LGS_*)
    integer, parameter :: LS_SUCCESS   = 0
    integer, parameter :: LS_ERROR     = 1      ! bad input or preconditioner (with stat)
    integer, parameter :: LS_BREAKDOWN = 2
    integer, parameter :: LS_MAXITER   = 4

    integer, parameter :: LS_CG       = 1
    integer, parameter :: LS_MINRES   = 2
    integer, parameter :: LS_BICGSTAB = 3
    integer, parameter :: LS_BICG     = 4
    integer, parameter :: LS_BICGSAFE = 5

    integer, parameter :: LS_PREC_NONE   = 0
    integer, parameter :: LS_PREC_JACOBI = 1
    integer, parameter :: LS_PREC_SSOR   = 2
    integer, parameter :: LS_PREC_ILU    = 3

    type linsolve_opts
        integer  :: method      = LS_CG        ! LIS default (-i cg)
        integer  :: precon      = LS_PREC_NONE ! LIS default (-p none)
        integer  :: maxiter     = 1000          ! LIS default
        real(dp) :: tol         = 1.0e-12_dp    ! LIS default
        logical  :: initx_zeros = .TRUE.        ! LIS default
        real(dp) :: ssor_omega  = 1.0_dp        ! LIS default
    end type

    type linsolve_info
        integer  :: iter   = 0
        integer  :: status = LS_SUCCESS
        real(dp) :: resid  = 0.0_dp             ! Relative residual at exit (LIS convention)
        real(dp) :: time   = 0.0_dp             ! [s] Wall time of the solve
    end type

    ! CSR matrix (1-based) and the preconditioner built from it
    type ls_matrix
        integer :: n
        integer,  pointer, contiguous :: ptr(:) => null()
        integer,  pointer, contiguous :: idx(:) => null()
        real(dp), pointer, contiguous :: val(:) => null()
        integer  :: precon
        real(dp), allocatable :: wd(:)          ! Jacobi: 1/d; SSOR: 1/(omega*d); ILU: 1/u_ii
        ! ILU(0) factors within each block, strictly lower (by column) and upper
        integer,  allocatable :: l_ptr(:), l_idx(:), u_ptr(:), u_idx(:)
        real(dp), allocatable :: l_val(:), u_val(:)
        ! Transpose in CSR (BiCG only)
        integer,  allocatable :: ptr_t(:), idx_t(:)
        real(dp), allocatable :: val_t(:)
    end type

    private
    public :: LS_CHUNK, LS_PREC_BLOCK
    public :: LS_SUCCESS, LS_ERROR, LS_BREAKDOWN, LS_MAXITER
    public :: LS_CG, LS_MINRES, LS_BICGSTAB, LS_BICG, LS_BICGSAFE
    public :: LS_PREC_NONE, LS_PREC_JACOBI, LS_PREC_SSOR, LS_PREC_ILU
    public :: linsolve_opts, linsolve_info
    public :: linsolve_opts_parse
    public :: linsolve_csr

contains

    subroutine linsolve_opts_parse(opts,settings,stat)
        ! Read a LIS option string. Only the options implemented here are
        ! accepted; any other is an error (fesm_error, or stat = 1).

        implicit none

        type(linsolve_opts), intent(OUT) :: opts
        character(len=*),    intent(IN)  :: settings
        integer, optional,   intent(OUT) :: stat

        integer :: i, ntok, ios
        character(len=64)  :: tok(64)
        character(len=256) :: err

        if (present(stat)) stat = 0
        err = ""

        call split_tokens(settings,tok,ntok,err)

        i = 1
        do while (i <= ntok .and. len_trim(err) == 0)

            if (i == ntok) then
                call opt_error(err,"option without a value: "//trim(tok(i)),settings); exit
            end if

            select case(trim(tok(i)))

                case("-i")
                    select case(trim(tok(i+1)))
                        case("cg");       opts%method = LS_CG
                        case("minres");   opts%method = LS_MINRES
                        case("bicgstab"); opts%method = LS_BICGSTAB
                        case("bicg");     opts%method = LS_BICG
                        case("bicgsafe"); opts%method = LS_BICGSAFE
                        case DEFAULT
                            call opt_error(err,"solver '"//trim(tok(i+1))//"' is not implemented "// &
                                           "(native: cg, minres, bicg, bicgstab, bicgsafe)",settings)
                    end select

                case("-p")
                    select case(trim(tok(i+1)))
                        case("none");   opts%precon = LS_PREC_NONE
                        case("jacobi"); opts%precon = LS_PREC_JACOBI
                        case("ssor");   opts%precon = LS_PREC_SSOR
                        case("ilu");    opts%precon = LS_PREC_ILU
                        case DEFAULT
                            call opt_error(err,"preconditioner '"//trim(tok(i+1))//"' is not implemented "// &
                                           "(native: none, jacobi, ssor, ilu)",settings)
                    end select

                case("-ilu_fill")
                    if (trim(tok(i+1)) /= "0") &
                        call opt_error(err,"-ilu_fill: only ILU(0) is implemented",settings)

                case("-maxiter")
                    read(tok(i+1),*,iostat=ios) opts%maxiter
                    if (ios /= 0 .or. opts%maxiter < 1) call opt_error(err,"bad -maxiter value",settings)

                case("-tol")
                    read(tok(i+1),*,iostat=ios) opts%tol
                    if (ios /= 0 .or. opts%tol <= 0.0_dp) call opt_error(err,"bad -tol value",settings)

                case("-ssor_omega")
                    read(tok(i+1),*,iostat=ios) opts%ssor_omega
                    if (ios /= 0 .or. opts%ssor_omega <= 0.0_dp .or. opts%ssor_omega >= 2.0_dp) &
                        call opt_error(err,"bad -ssor_omega value (0 < omega < 2)",settings)

                case("-initx_zeros")
                    select case(trim(tok(i+1)))
                        case("true","1");  opts%initx_zeros = .TRUE.
                        case("false","0"); opts%initx_zeros = .FALSE.
                        case DEFAULT; call opt_error(err,"bad -initx_zeros value",settings)
                    end select

                case DEFAULT
                    call opt_error(err,"option '"//trim(tok(i))//"' is not implemented",settings)

            end select

            i = i + 2
        end do

        if (len_trim(err) > 0) &
            call fesm_error("linsolve_opts_parse", trim(err), detail="options: "//trim(settings), stat=stat)

    end subroutine linsolve_opts_parse

    subroutine linsolve_csr(info,x,ptr,idx,val,b,opts,stat)
        ! Solve Ax=b, A in CSR storage (1-based, n = size(b) rows,
        ! ptr(n+1)-1 entries). x holds the initial guess (unless
        ! opts%initx_zeros) and the solution. Bad input or a preconditioner
        ! that cannot be built: fesm_error, or stat = 1 and info%status =
        ! LS_ERROR with x unchanged.

        implicit none

        type(linsolve_info), intent(OUT)   :: info
        real(dp),          intent(INOUT) :: x(:)
        integer,  target,  intent(IN)    :: ptr(:)
        integer,  target,  intent(IN)    :: idx(:)
        real(dp), target,  intent(IN)    :: val(:)
        real(dp),          intent(IN)    :: b(:)
        type(linsolve_opts), intent(IN)    :: opts
        integer, optional,   intent(OUT)   :: stat

        type(ls_matrix) :: A
        integer  :: n, nnz
        integer(kind=8) :: c0, c1, crate
        character(len=256) :: err

        call system_clock(c0,crate)
        if (present(stat)) stat = 0
        err = ""

        n = size(b)
        if (size(x) < n .or. size(ptr) < n+1) then
            err = "size(x) or size(ptr) too small for n = size(b) = "//itoa(n)
        else
            nnz = ptr(n+1)-1
            if (ptr(1) /= 1 .or. nnz < 0 .or. size(idx) < nnz .or. size(val) < nnz) then
                err = "bad CSR arrays: need ptr(1) = 1 and size(idx), size(val) >= ptr(n+1)-1"
            else if (nnz > 0) then
                if (minval(idx(1:nnz)) < 1 .or. maxval(idx(1:nnz)) > n) &
                    err = "column index outside 1..n, n = "//itoa(n)
            end if
        end if

        if (len_trim(err) == 0) then
            A%n   =  n
            A%ptr => ptr(1:n+1)
            A%idx => idx(1:nnz)
            A%val => val(1:nnz)
            call precon_setup(A,opts,err)
        end if

        if (len_trim(err) > 0) then
            info%status = LS_ERROR
            call fesm_error("linsolve_csr", trim(err), stat=stat)
            return
        end if

        if (opts%method == LS_BICG) call build_transpose(A)

        if (opts%initx_zeros) x(1:n) = 0.0_dp

        select case(opts%method)
            case(LS_CG);       call solve_cg(info,A,x,b,opts)
            case(LS_MINRES);   call solve_minres(info,A,x,b,opts)
            case(LS_BICGSTAB); call solve_bicgstab(info,A,x,b,opts)
            case(LS_BICG);     call solve_bicg(info,A,x,b,opts)
            case(LS_BICGSAFE); call solve_bicgsafe(info,A,x,b,opts)
        end select

        call system_clock(c1)
        info%time = real(c1-c0,dp) / real(crate,dp)

    end subroutine linsolve_csr

    ! ==== Solvers (LIS 2.1 algorithms) ====

    subroutine solve_cg(info,A,x,b,opts)
        ! Preconditioned conjugate gradient (lis_cg)

        implicit none

        type(linsolve_info), intent(OUT)   :: info
        type(ls_matrix),  intent(IN)    :: A
        real(dp),          intent(INOUT) :: x(:)
        real(dp),          intent(IN)    :: b(:)
        type(linsolve_opts), intent(IN)    :: opts

        real(dp), allocatable :: r(:), z(:), p(:), q(:)
        real(dp) :: bnrm, nrm2, rho, rho_old, beta, alpha, dot_pq
        integer  :: n, iter

        n = A%n
        allocate(r(n),z(n),p(n),q(n))

        if (initial_residual(info,A,x,b,r,bnrm,opts%tol)) return

        rho_old = 1.0_dp
        call vset(p,0.0_dp)
        nrm2 = 1.0_dp

        do iter = 1, opts%maxiter

            call psolve(A,r,z)
            rho  = ls_dot(r,z)
            beta = rho / rho_old
            call xpay(z,beta,p)                 ! p = z + beta*p
            call matvec(A,p,q)
            dot_pq = ls_dot(p,q)

            if (dot_pq == 0.0_dp) then
                call set_info(info,LS_BREAKDOWN,iter,nrm2); return
            end if

            alpha = rho / dot_pq
            call axpy(alpha,p,x)
            call axpy(-alpha,q,r)

            nrm2 = sqrt(ls_dot(r,r)) * bnrm
            if (opts%tol >= nrm2) then
                call set_info(info,LS_SUCCESS,iter,nrm2); return
            end if

            rho_old = rho
        end do

        call set_info(info,LS_MAXITER,opts%maxiter+1,nrm2)

    end subroutine solve_cg

    subroutine solve_minres(info,A,x,b,opts)
        ! MINRES on the left-preconditioned system M^-1 A x = M^-1 b with the
        ! Euclidean inner product, convergence on the recurrence estimate of the
        ! preconditioned residual relative to its initial value (lis_minres).

        implicit none

        type(linsolve_info), intent(OUT)   :: info
        type(ls_matrix),  intent(IN)    :: A
        real(dp),          intent(INOUT) :: x(:)
        real(dp),          intent(IN)    :: b(:)
        type(linsolve_opts), intent(IN)    :: opts

        real(dp), allocatable :: v1(:), v2(:), v3(:), v4(:), w0(:), w1(:), w2(:)
        real(dp) :: nrm2, alpha, beta2, beta3, gamma1, gamma2, gamma3
        real(dp) :: delta, eta, sigma1, sigma2, sigma3, rho1, rho2, rho3
        real(dp) :: r0_euc, r_euc
        integer  :: n, iter

        n = A%n
        allocate(v1(n),v2(n),v3(n),v4(n),w0(n),w1(n),w2(n))

        ! v2 = M^-1 (b - A x)
        call matvec(A,x,v2)
        call xpay(b,-1.0_dp,v2)
        call psolve(A,v2,v3)
        call vcopy(v3,v2)

        r_euc = sqrt(ls_dot(v2,v2))

        if (r_euc == 0.0_dp) then
            ! x is the solution (LIS divides by zero here)
            call set_info(info,LS_SUCCESS,0,0.0_dp); return
        end if

        eta    = r_euc
        beta2  = r_euc
        r0_euc = r_euc
        gamma1 = 1.0_dp; gamma2 = 1.0_dp
        sigma1 = 0.0_dp; sigma2 = 0.0_dp
        call vset(v1,0.0_dp)
        call vset(w0,0.0_dp)
        call vset(w1,0.0_dp)
        nrm2 = 1.0_dp

        do iter = 1, opts%maxiter

            ! Lanczos step
            call vscale(1.0_dp/beta2,v2)
            call matvec(A,v2,v3)
            call psolve(A,v3,v4)
            alpha = ls_dot(v2,v4)
            call axpy(-alpha,v2,v4)
            call axpy(-beta2,v1,v4)
            beta3 = sqrt(ls_dot(v4,v4))

            ! Givens rotation of the tridiagonal matrix
            delta  = gamma2*alpha - gamma1*sigma2*beta2
            rho1   = sqrt(delta*delta + beta3*beta3)
            rho2   = sigma2*alpha + gamma1*gamma2*beta2
            rho3   = sigma1*beta2
            gamma3 = delta / rho1
            sigma3 = beta3 / rho1

            call axpyz(-rho3,w0,v2,w2)          ! w2 = v2 - rho3*w0
            call axpy(-rho2,w1,w2)
            call vscale(1.0_dp/rho1,w2)
            call axpy(gamma3*eta,w2,x)

            r_euc = r_euc*abs(sigma3)
            nrm2  = r_euc / r0_euc
            if (nrm2 <= opts%tol) then
                call set_info(info,LS_SUCCESS,iter,nrm2); return
            end if

            eta = -eta*sigma3
            call vcopy(v2,v1)
            call vcopy(v4,v2)
            call vcopy(w1,w0)
            call vcopy(w2,w1)
            beta2  = beta3
            gamma1 = gamma2; gamma2 = gamma3
            sigma1 = sigma2; sigma2 = sigma3
        end do

        call set_info(info,LS_MAXITER,opts%maxiter+1,nrm2)

    end subroutine solve_minres

    subroutine solve_bicgstab(info,A,x,b,opts)
        ! Preconditioned BiCGSTAB, shadow residual = r0 (lis_bicgstab)

        implicit none

        type(linsolve_info), intent(OUT)   :: info
        type(ls_matrix),  intent(IN)    :: A
        real(dp),          intent(INOUT) :: x(:)
        real(dp),          intent(IN)    :: b(:)
        type(linsolve_opts), intent(IN)    :: opts

        real(dp), allocatable :: r(:), rtld(:), t(:), p(:), v(:), phat(:), shat(:)
        real(dp) :: bnrm, nrm2, alpha, beta, omega, rho, rho_old, tmpdot1, tmpdot2
        integer  :: n, iter

        n = A%n
        allocate(r(n),rtld(n),t(n),p(n),v(n),phat(n),shat(n))

        alpha   = 1.0_dp
        omega   = 1.0_dp
        rho_old = 1.0_dp
        call vset(p,0.0_dp)
        call vset(v,0.0_dp)
        call vset(phat,0.0_dp)
        call vset(shat,0.0_dp)

        if (initial_residual(info,A,x,b,r,bnrm,opts%tol)) return

        call vcopy(r,rtld)
        nrm2 = 1.0_dp

        do iter = 1, opts%maxiter

            rho = ls_dot(rtld,r)
            if (rho == 0.0_dp) then
                call set_info(info,LS_BREAKDOWN,iter,nrm2); return
            end if

            if (iter == 1) then
                call vcopy(r,p)
            else
                beta = (rho/rho_old) * (alpha/omega)
                call axpy(-omega,v,p)
                call xpay(r,beta,p)             ! p = r + beta*(p - omega*v)
            end if

            call psolve(A,p,phat)
            call matvec(A,phat,v)
            tmpdot1 = ls_dot(rtld,v)
            alpha   = rho / tmpdot1

            call axpy(-alpha,v,r)               ! s = r - alpha*v (in r)

            nrm2 = sqrt(ls_dot(r,r)) * bnrm
            if (nrm2 <= opts%tol) then
                call axpy(alpha,phat,x)
                call set_info(info,LS_SUCCESS,iter,nrm2); return
            end if

            call psolve(A,r,shat)
            call matvec(A,shat,t)
            tmpdot1 = ls_dot(t,r)
            tmpdot2 = ls_dot(t,t)
            omega   = tmpdot1 / tmpdot2

            call axpy(alpha,phat,x)
            call axpy(omega,shat,x)
            call axpy(-omega,t,r)               ! r = s - omega*t

            nrm2 = sqrt(ls_dot(r,r)) * bnrm
            if (opts%tol >= nrm2) then
                call set_info(info,LS_SUCCESS,iter,nrm2); return
            end if

            if (omega == 0.0_dp) then
                call set_info(info,LS_BREAKDOWN,iter,nrm2); return
            end if

            rho_old = rho
        end do

        call set_info(info,LS_MAXITER,opts%maxiter+1,nrm2)

    end subroutine solve_bicgstab

    subroutine solve_bicg(info,A,x,b,opts)
        ! Preconditioned BiCG, shadow residual = r0 (lis_bicg)

        implicit none

        type(linsolve_info), intent(OUT)   :: info
        type(ls_matrix),  intent(IN)    :: A
        real(dp),          intent(INOUT) :: x(:)
        real(dp),          intent(IN)    :: b(:)
        type(linsolve_opts), intent(IN)    :: opts

        real(dp), allocatable :: r(:), rtld(:), z(:), ztld(:), p(:), ptld(:), q(:), qtld(:)
        real(dp) :: bnrm, nrm2, alpha, beta, rho, rho_old, tmpdot1
        integer  :: n, iter

        n = A%n
        allocate(r(n),rtld(n),z(n),ztld(n),p(n),ptld(n),q(n),qtld(n))

        if (initial_residual(info,A,x,b,r,bnrm,opts%tol)) return

        call vcopy(r,rtld)
        call vset(p,0.0_dp)
        call vset(ptld,0.0_dp)
        rho_old = 1.0_dp
        nrm2    = 1.0_dp

        do iter = 1, opts%maxiter

            call psolve(A,r,z)                  ! z    = M^-1 r
            call psolve_t(A,rtld,ztld)          ! ztld = M^-T rtld

            rho = ls_dot(rtld,z)
            if (rho == 0.0_dp) then
                call set_info(info,LS_BREAKDOWN,iter,nrm2); return
            end if

            beta = rho / rho_old
            call xpay(z,beta,p)                 ! p    = z + beta*p
            call matvec(A,p,q)                  ! q    = A p
            call xpay(ztld,beta,ptld)           ! ptld = ztld + beta*ptld
            call matvec_t(A,ptld,qtld)          ! qtld = A^T ptld

            tmpdot1 = ls_dot(ptld,q)
            if (tmpdot1 == 0.0_dp) then
                call set_info(info,LS_BREAKDOWN,iter,nrm2); return
            end if

            alpha = rho / tmpdot1
            call axpy(alpha,p,x)
            call axpy(-alpha,q,r)

            nrm2 = sqrt(ls_dot(r,r)) * bnrm
            if (opts%tol >= nrm2) then
                call set_info(info,LS_SUCCESS,iter,nrm2); return
            end if

            call axpy(-alpha,qtld,rtld)
            rho_old = rho
        end do

        call set_info(info,LS_MAXITER,opts%maxiter+1,nrm2)

    end subroutine solve_bicg

    subroutine solve_bicgsafe(info,A,x,b,opts)
        ! Preconditioned BiCGSafe (Fujino), shadow residual = r0 (lis_bicgsafe)

        implicit none

        type(linsolve_info), intent(OUT)   :: info
        type(ls_matrix),  intent(IN)    :: A
        real(dp),          intent(INOUT) :: x(:)
        real(dp),          intent(IN)    :: b(:)
        type(linsolve_opts), intent(IN)    :: opts

        real(dp), allocatable :: r(:), rtld(:), mr(:), amr(:), t(:), mt(:), p(:), ap(:)
        real(dp), allocatable :: y(:), u(:), au(:), z(:)
        real(dp) :: bnrm, nrm2, alpha, beta, rho, rho_old, qsi, eta, tmp
        real(dp) :: d_yy, d_amr_r, d_y_r, d_amr_y, d_amr_amr
        integer  :: n, iter

        n = A%n
        allocate(r(n),rtld(n),mr(n),amr(n),t(n),mt(n),p(n),ap(n),y(n),u(n),au(n),z(n))
        call vset(y,0.0_dp)
        call vset(u,0.0_dp)
        call vset(z,0.0_dp)

        if (initial_residual(info,A,x,b,r,bnrm,opts%tol)) return

        call vcopy(r,rtld)
        call psolve(A,r,mr)
        call matvec(A,mr,amr)
        rho_old = ls_dot(rtld,r)
        call vcopy(amr,ap)
        call vcopy(mr,p)
        beta = 0.0_dp
        nrm2 = 1.0_dp

        do iter = 1, opts%maxiter

            alpha = rho_old / ls_dot(rtld,ap)

            d_yy      = ls_dot(y,y)
            d_amr_r   = ls_dot(amr,r)
            d_y_r     = ls_dot(y,r)
            d_amr_y   = ls_dot(amr,y)
            d_amr_amr = ls_dot(amr,amr)
            if (iter == 1) then
                qsi = d_amr_r / d_amr_amr
                eta = 0.0_dp
            else
                tmp = d_amr_amr*d_yy - d_amr_y*d_amr_y
                qsi = (d_yy*d_amr_r - d_y_r*d_amr_y) / tmp
                eta = (d_amr_amr*d_y_r - d_amr_y*d_amr_r) / tmp
            end if

            call vcopy(y,t)                     ! t = qsi*ap + eta*y
            call vscale(eta,t)
            call axpy(qsi,ap,t)

            call psolve(A,t,mt)                 ! mt = M^-1 t
            call xpay(mt,eta*beta,u)            ! u  = mt + eta*beta*u
            call matvec(A,u,au)

            call vscale(eta,z)                  ! z = qsi*mr + eta*z - alpha*u
            call axpy(qsi,mr,z)
            call axpy(-alpha,u,z)

            call vscale(eta,y)                  ! y = qsi*amr + eta*y - alpha*au
            call axpy(qsi,amr,y)
            call axpy(-alpha,au,y)

            call axpy(alpha,p,x)                ! x = x + alpha*p + z
            call axpy(1.0_dp,z,x)

            call axpy(-alpha,ap,r)              ! r = r - alpha*ap - y
            call axpy(-1.0_dp,y,r)

            nrm2 = sqrt(ls_dot(r,r)) * bnrm
            if (opts%tol >= nrm2) then
                call set_info(info,LS_SUCCESS,iter,nrm2); return
            end if

            rho = ls_dot(rtld,r)
            if (rho == 0.0_dp) then
                call set_info(info,LS_BREAKDOWN,iter,nrm2); return
            end if

            beta = (rho/rho_old) * (alpha/qsi)

            call psolve(A,r,mr)
            call matvec(A,mr,amr)

            call axpy(-1.0_dp,u,p)              ! p  = mr + beta*(p - u)
            call xpay(mr,beta,p)
            call axpy(-1.0_dp,au,ap)            ! ap = amr + beta*(ap - au)
            call xpay(amr,beta,ap)

            rho_old = rho
        end do

        call set_info(info,LS_MAXITER,opts%maxiter+1,nrm2)

    end subroutine solve_bicgsafe

    logical function initial_residual(info,A,x,b,r,bnrm,tol) result(done)
        ! r = b - A x and bnrm = 1/||r||_2 (lis_solver_get_initial_residual,
        ! conv_cond nrm2_r). done = .TRUE. if x already meets the tolerance.

        implicit none

        type(linsolve_info), intent(OUT)   :: info
        type(ls_matrix),  intent(IN)    :: A
        real(dp),          intent(IN)    :: x(:)
        real(dp),          intent(IN)    :: b(:)
        real(dp),          intent(OUT)   :: r(:)
        real(dp),          intent(OUT)   :: bnrm
        real(dp),          intent(IN)    :: tol

        real(dp) :: nrm2

        call matvec(A,x,r)
        call xpay(b,-1.0_dp,r)                  ! r = b - A x

        nrm2 = sqrt(ls_dot(r,r))
        if (nrm2 == 0.0_dp) then
            bnrm = 1.0_dp
        else
            bnrm = 1.0_dp / nrm2
        end if
        nrm2 = nrm2*bnrm

        done = (nrm2 <= abs(tol))
        if (done) call set_info(info,LS_SUCCESS,1,nrm2)

    end function initial_residual

    subroutine set_info(info,status,iter,resid)
        type(linsolve_info), intent(INOUT) :: info
        integer,  intent(IN) :: status, iter
        real(dp), intent(IN) :: resid
        info%status = status
        info%iter   = iter
        info%resid  = resid
    end subroutine set_info

    ! ==== Preconditioners ====

    subroutine precon_setup(A,opts,err)

        implicit none

        type(ls_matrix),     intent(INOUT) :: A
        type(linsolve_opts), intent(IN)    :: opts
        character(len=*),    intent(INOUT) :: err

        integer  :: i, k
        real(dp) :: d

        A%precon = opts%precon
        if (A%precon == LS_PREC_NONE) return
        if (A%precon == LS_PREC_ILU) then
            call ilu_setup(A,err); return
        end if

        allocate(A%wd(A%n))

        !$omp parallel do private(i,k,d) schedule(static)
        do i = 1, A%n
            d = 0.0_dp
            do k = A%ptr(i), A%ptr(i+1)-1
                if (A%idx(k) == i) d = d + A%val(k)
            end do
            A%wd(i) = d
        end do
        !$omp end parallel do

        if (any(A%wd == 0.0_dp)) then
            err = "zero diagonal entry in "//itoa(count(A%wd == 0.0_dp))// &
                  " rows: the Jacobi/SSOR preconditioner is undefined"
            return
        end if

        select case(A%precon)
            case(LS_PREC_JACOBI)
                A%wd = 1.0_dp / A%wd
            case(LS_PREC_SSOR)
                A%wd = 1.0_dp / (opts%ssor_omega*A%wd)
        end select

    end subroutine precon_setup

    subroutine psolve(A,r,z)
        ! z = M^-1 r

        implicit none

        type(ls_matrix), intent(IN)  :: A
        real(dp),         intent(IN)  :: r(:)
        real(dp),         intent(OUT) :: z(:)

        integer :: i

        select case(A%precon)

            case(LS_PREC_NONE)
                call vcopy(r,z)

            case(LS_PREC_JACOBI)
                !$omp parallel do private(i) schedule(static)
                do i = 1, A%n
                    z(i) = r(i)*A%wd(i)
                end do
                !$omp end parallel do

            case(LS_PREC_SSOR)
                call ssor_block_solve(A,r,z)

            case(LS_PREC_ILU)
                call ilu_block_solve(A,r,z)

        end select

    end subroutine psolve

    subroutine psolve_t(A,r,z)
        ! z = M^-T r

        implicit none

        type(ls_matrix), intent(IN)  :: A
        real(dp),         intent(IN)  :: r(:)
        real(dp),         intent(OUT) :: z(:)

        select case(A%precon)
            case(LS_PREC_NONE, LS_PREC_JACOBI)
                call psolve(A,r,z)              ! M = M^T
            case(LS_PREC_SSOR)
                call ssor_block_solve_t(A,r,z)
            case(LS_PREC_ILU)
                call ilu_block_solve_t(A,r,z)
        end select

    end subroutine psolve_t

    subroutine ssor_block_solve(A,r,z)
        ! Block SSOR, M = (D/w + L)(I + w D^-1 U) on each fixed block of
        ! LS_PREC_BLOCK rows, couplings to other blocks dropped (as LIS does
        ! per thread block in lis_matrix_solve_csr, LIS_MATRIX_SSOR).

        implicit none

        type(ls_matrix), intent(IN)  :: A
        real(dp),         intent(IN)  :: r(:)
        real(dp),         intent(OUT) :: z(:)

        integer  :: nblk, ib, is, ie, i, k, j
        real(dp) :: t

        nblk = (A%n + LS_PREC_BLOCK - 1) / LS_PREC_BLOCK

        !$omp parallel do private(ib,is,ie,i,k,j,t) schedule(static)
        do ib = 1, nblk
            is = (ib-1)*LS_PREC_BLOCK + 1
            ie = min(ib*LS_PREC_BLOCK,A%n)

            ! Forward sweep: (D/w + L) y = r
            do i = is, ie
                t = r(i)
                do k = A%ptr(i), A%ptr(i+1)-1
                    j = A%idx(k)
                    if (j >= is .and. j < i) t = t - A%val(k)*z(j)
                end do
                z(i) = t*A%wd(i)
            end do

            ! Backward sweep: (I + w D^-1 U) z = y
            do i = ie, is, -1
                t = 0.0_dp
                do k = A%ptr(i), A%ptr(i+1)-1
                    j = A%idx(k)
                    if (j > i .and. j <= ie) t = t + A%val(k)*z(j)
                end do
                z(i) = z(i) - t*A%wd(i)
            end do
        end do
        !$omp end parallel do

    end subroutine ssor_block_solve

    subroutine ssor_block_solve_t(A,r,z)
        ! Transposed block SSOR, M^T = (I + U^T w D^-1)(D/w + L^T) on the same
        ! blocks, in the column-oriented form of LIS (lis_matrix_solveh_csr,
        ! LIS_MATRIX_SSOR): each block is swept by one thread in row order.

        implicit none

        type(ls_matrix), intent(IN)  :: A
        real(dp),         intent(IN)  :: r(:)
        real(dp),         intent(OUT) :: z(:)

        integer  :: nblk, ib, is, ie, i, k, j
        real(dp) :: t

        call vcopy(r,z)

        nblk = (A%n + LS_PREC_BLOCK - 1) / LS_PREC_BLOCK

        !$omp parallel do private(ib,is,ie,i,k,j,t) schedule(static)
        do ib = 1, nblk
            is = (ib-1)*LS_PREC_BLOCK + 1
            ie = min(ib*LS_PREC_BLOCK,A%n)

            ! (I + U^T w D^-1) y = r
            do i = is, ie
                t = z(i)*A%wd(i)
                do k = A%ptr(i), A%ptr(i+1)-1
                    j = A%idx(k)
                    if (j > i .and. j <= ie) z(j) = z(j) - A%val(k)*t
                end do
            end do

            ! (D/w + L^T) z = y
            do i = ie, is, -1
                t    = z(i)*A%wd(i)
                z(i) = t
                do k = A%ptr(i), A%ptr(i+1)-1
                    j = A%idx(k)
                    if (j >= is .and. j < i) z(j) = z(j) - A%val(k)*t
                end do
            end do
        end do
        !$omp end parallel do

    end subroutine ssor_block_solve_t

    subroutine ilu_setup(A,err)
        ! ILU(0) on each fixed block of LS_PREC_BLOCK rows: the sparsity of A
        ! restricted to the block, factorised row by row (IKJ, as LIS
        ! lis_numerical_fact_csr with fill level 0 on one thread block).
        ! Blocks are independent; each is factorised by one thread.

        implicit none

        type(ls_matrix),  intent(INOUT) :: A
        character(len=*), intent(INOUT) :: err

        integer  :: n, nblk, ib, is, ie, i, k, j, kl, ku, nl, nu, jrow, kk, col, jpos, m
        integer,  allocatable :: jw(:)
        integer  :: itmp
        real(dp), allocatable :: d(:)
        real(dp) :: vtmp

        n    = A%n
        nblk = (n + LS_PREC_BLOCK - 1) / LS_PREC_BLOCK

        ! Pattern: strictly lower / upper entries of each row inside its block
        allocate(A%l_ptr(n+1), A%u_ptr(n+1))
        A%l_ptr(1) = 1; A%u_ptr(1) = 1
        do i = 1, n
            is = ((i-1)/LS_PREC_BLOCK)*LS_PREC_BLOCK + 1
            ie = min(is+LS_PREC_BLOCK-1,n)
            nl = 0; nu = 0
            do k = A%ptr(i), A%ptr(i+1)-1
                j = A%idx(k)
                if (j >= is .and. j < i)  nl = nl + 1
                if (j > i  .and. j <= ie) nu = nu + 1
            end do
            A%l_ptr(i+1) = A%l_ptr(i) + nl
            A%u_ptr(i+1) = A%u_ptr(i) + nu
        end do
        allocate(A%l_idx(A%l_ptr(n+1)-1), A%l_val(A%l_ptr(n+1)-1))
        allocate(A%u_idx(A%u_ptr(n+1)-1), A%u_val(A%u_ptr(n+1)-1))
        allocate(A%wd(n), d(n), jw(n))
        jw = 0

        !$omp parallel do private(ib,is,ie,i,k,j,kl,ku,jrow,kk,col,jpos,m,itmp,vtmp) schedule(static)
        do ib = 1, nblk
            is = (ib-1)*LS_PREC_BLOCK + 1
            ie = min(ib*LS_PREC_BLOCK,n)

            do i = is, ie

                ! Row i of A inside the block; L columns sorted ascending
                kl = A%l_ptr(i); ku = A%u_ptr(i)
                d(i) = 0.0_dp
                do k = A%ptr(i), A%ptr(i+1)-1
                    j = A%idx(k)
                    if (j < is .or. j > ie) cycle
                    if (j < i) then
                        A%l_idx(kl) = j; A%l_val(kl) = A%val(k); kl = kl + 1
                    else if (j == i) then
                        d(i) = A%val(k)
                    else
                        A%u_idx(ku) = j; A%u_val(ku) = A%val(k); ku = ku + 1
                    end if
                end do
                do k = A%l_ptr(i)+1, A%l_ptr(i+1)-1           ! insertion sort
                    itmp = A%l_idx(k); vtmp = A%l_val(k); m = k-1
                    do while (m >= A%l_ptr(i))
                        if (A%l_idx(m) <= itmp) exit
                        A%l_idx(m+1) = A%l_idx(m); A%l_val(m+1) = A%l_val(m); m = m-1
                    end do
                    A%l_idx(m+1) = itmp; A%l_val(m+1) = vtmp
                end do

                ! Positions of row i's entries: jw(col) > 0 for L, < 0 for U,
                ! jw(i) = n+1 for the diagonal
                do k = A%l_ptr(i), A%l_ptr(i+1)-1
                    jw(A%l_idx(k)) = k
                end do
                jw(i) = n+1
                do k = A%u_ptr(i), A%u_ptr(i+1)-1
                    jw(A%u_idx(k)) = -k
                end do

                do k = A%l_ptr(i), A%l_ptr(i+1)-1
                    jrow = A%l_idx(k)
                    A%l_val(k) = A%l_val(k)*A%wd(jrow)
                    do kk = A%u_ptr(jrow), A%u_ptr(jrow+1)-1
                        col  = A%u_idx(kk)
                        jpos = jw(col)
                        if (jpos == 0) cycle
                        if (jpos == n+1) then
                            d(i) = d(i) - A%l_val(k)*A%u_val(kk)
                        else if (jpos > 0) then
                            A%l_val(jpos) = A%l_val(jpos) - A%l_val(k)*A%u_val(kk)
                        else
                            A%u_val(-jpos) = A%u_val(-jpos) - A%l_val(k)*A%u_val(kk)
                        end if
                    end do
                end do

                do k = A%l_ptr(i), A%l_ptr(i+1)-1
                    jw(A%l_idx(k)) = 0
                end do
                jw(i) = 0
                do k = A%u_ptr(i), A%u_ptr(i+1)-1
                    jw(A%u_idx(k)) = 0
                end do

                if (d(i) /= 0.0_dp) then
                    A%wd(i) = 1.0_dp / d(i)
                else
                    A%wd(i) = 0.0_dp
                end if
            end do
        end do
        !$omp end parallel do

        if (any(d == 0.0_dp)) &
            err = "zero pivot in the ILU(0) factorisation in "//itoa(count(d == 0.0_dp))//" rows"

    end subroutine ilu_setup

    subroutine ilu_block_solve(A,r,z)
        ! z = (LU)^-1 r on each block (lis_psolve_iluk_csr)

        implicit none

        type(ls_matrix), intent(IN)  :: A
        real(dp),         intent(IN)  :: r(:)
        real(dp),         intent(OUT) :: z(:)

        integer  :: nblk, ib, is, ie, i, k
        real(dp) :: t

        nblk = (A%n + LS_PREC_BLOCK - 1) / LS_PREC_BLOCK

        !$omp parallel do private(ib,is,ie,i,k,t) schedule(static)
        do ib = 1, nblk
            is = (ib-1)*LS_PREC_BLOCK + 1
            ie = min(ib*LS_PREC_BLOCK,A%n)
            do i = is, ie
                t = r(i)
                do k = A%l_ptr(i), A%l_ptr(i+1)-1
                    t = t - A%l_val(k)*z(A%l_idx(k))
                end do
                z(i) = t
            end do
            do i = ie, is, -1
                t = z(i)
                do k = A%u_ptr(i), A%u_ptr(i+1)-1
                    t = t - A%u_val(k)*z(A%u_idx(k))
                end do
                z(i) = A%wd(i)*t
            end do
        end do
        !$omp end parallel do

    end subroutine ilu_block_solve

    subroutine ilu_block_solve_t(A,r,z)
        ! z = (LU)^-T r on each block, column-oriented (lis_psolveh_iluk_csr)

        implicit none

        type(ls_matrix), intent(IN)  :: A
        real(dp),         intent(IN)  :: r(:)
        real(dp),         intent(OUT) :: z(:)

        integer  :: nblk, ib, is, ie, i, k

        call vcopy(r,z)

        nblk = (A%n + LS_PREC_BLOCK - 1) / LS_PREC_BLOCK

        !$omp parallel do private(ib,is,ie,i,k) schedule(static)
        do ib = 1, nblk
            is = (ib-1)*LS_PREC_BLOCK + 1
            ie = min(ib*LS_PREC_BLOCK,A%n)
            do i = is, ie
                z(i) = A%wd(i)*z(i)
                do k = A%u_ptr(i), A%u_ptr(i+1)-1
                    z(A%u_idx(k)) = z(A%u_idx(k)) - A%u_val(k)*z(i)
                end do
            end do
            do i = ie, is, -1
                do k = A%l_ptr(i), A%l_ptr(i+1)-1
                    z(A%l_idx(k)) = z(A%l_idx(k)) - A%l_val(k)*z(i)
                end do
            end do
        end do
        !$omp end parallel do

    end subroutine ilu_block_solve_t

    ! ==== Vector and matrix kernels ====

    function ls_dot(x,y) result(s)
        ! Inner product with a fixed summation order: chunks of LS_CHUNK
        ! elements summed in index order, then the chunk sums in chunk order.

        implicit none

        real(dp), intent(IN) :: x(:)
        real(dp), intent(IN) :: y(:)
        real(dp) :: s

        integer  :: n, nchunk, c, i
        real(dp) :: acc
        real(dp), allocatable :: part(:)

        n      = size(x)
        nchunk = (n + LS_CHUNK - 1) / LS_CHUNK
        allocate(part(nchunk))

        !$omp parallel do private(c,i,acc) schedule(static)
        do c = 1, nchunk
            acc = 0.0_dp
            do i = (c-1)*LS_CHUNK+1, min(c*LS_CHUNK,n)
                acc = acc + x(i)*y(i)
            end do
            part(c) = acc
        end do
        !$omp end parallel do

        s = 0.0_dp
        do c = 1, nchunk
            s = s + part(c)
        end do

    end function ls_dot

    subroutine matvec(A,x,y)
        ! y = A x, each row summed in storage order

        implicit none

        type(ls_matrix), intent(IN)  :: A
        real(dp),         intent(IN)  :: x(:)
        real(dp),         intent(OUT) :: y(:)

        integer  :: i, k
        real(dp) :: t

        !$omp parallel do private(i,k,t) schedule(static)
        do i = 1, A%n
            t = 0.0_dp
            do k = A%ptr(i), A%ptr(i+1)-1
                t = t + A%val(k)*x(A%idx(k))
            end do
            y(i) = t
        end do
        !$omp end parallel do

    end subroutine matvec

    subroutine build_transpose(A)
        ! A^T in CSR: row j of A^T holds column j of A, in the order of the
        ! rows of A (serial, O(nnz))

        implicit none

        type(ls_matrix), intent(INOUT) :: A

        integer :: n, nnz, i, k, j
        integer, allocatable :: next(:)

        n   = A%n
        nnz = A%ptr(n+1)-1
        allocate(A%ptr_t(n+1), A%idx_t(nnz), A%val_t(nnz), next(n))

        A%ptr_t = 0
        do k = 1, nnz
            A%ptr_t(A%idx(k)+1) = A%ptr_t(A%idx(k)+1) + 1
        end do
        A%ptr_t(1) = 1
        do j = 1, n
            A%ptr_t(j+1) = A%ptr_t(j+1) + A%ptr_t(j)
        end do

        next = A%ptr_t(1:n)
        do i = 1, n
            do k = A%ptr(i), A%ptr(i+1)-1
                j = A%idx(k)
                A%idx_t(next(j)) = i
                A%val_t(next(j)) = A%val(k)
                next(j) = next(j) + 1
            end do
        end do

    end subroutine build_transpose

    subroutine matvec_t(A,x,y)
        ! y = A^T x, row-wise over the stored transpose

        implicit none

        type(ls_matrix), intent(IN)  :: A
        real(dp),         intent(IN)  :: x(:)
        real(dp),         intent(OUT) :: y(:)

        integer  :: i, k
        real(dp) :: t

        !$omp parallel do private(i,k,t) schedule(static)
        do i = 1, A%n
            t = 0.0_dp
            do k = A%ptr_t(i), A%ptr_t(i+1)-1
                t = t + A%val_t(k)*x(A%idx_t(k))
            end do
            y(i) = t
        end do
        !$omp end parallel do

    end subroutine matvec_t

    subroutine axpy(a,x,y)
        ! y = y + a*x
        real(dp), intent(IN)    :: a, x(:)
        real(dp), intent(INOUT) :: y(:)
        integer :: i
        !$omp parallel do private(i) schedule(static)
        do i = 1, size(y)
            y(i) = y(i) + a*x(i)
        end do
        !$omp end parallel do
    end subroutine axpy

    subroutine xpay(x,a,y)
        ! y = x + a*y
        real(dp), intent(IN)    :: x(:), a
        real(dp), intent(INOUT) :: y(:)
        integer :: i
        !$omp parallel do private(i) schedule(static)
        do i = 1, size(y)
            y(i) = x(i) + a*y(i)
        end do
        !$omp end parallel do
    end subroutine xpay

    subroutine axpyz(a,x,y,z)
        ! z = a*x + y
        real(dp), intent(IN)  :: a, x(:), y(:)
        real(dp), intent(OUT) :: z(:)
        integer :: i
        !$omp parallel do private(i) schedule(static)
        do i = 1, size(z)
            z(i) = a*x(i) + y(i)
        end do
        !$omp end parallel do
    end subroutine axpyz

    subroutine vscale(a,x)
        real(dp), intent(IN)    :: a
        real(dp), intent(INOUT) :: x(:)
        integer :: i
        !$omp parallel do private(i) schedule(static)
        do i = 1, size(x)
            x(i) = a*x(i)
        end do
        !$omp end parallel do
    end subroutine vscale

    subroutine vcopy(x,y)
        real(dp), intent(IN)  :: x(:)
        real(dp), intent(OUT) :: y(:)
        integer :: i
        !$omp parallel do private(i) schedule(static)
        do i = 1, size(y)
            y(i) = x(i)
        end do
        !$omp end parallel do
    end subroutine vcopy

    subroutine vset(x,a)
        real(dp), intent(OUT) :: x(:)
        real(dp), intent(IN)  :: a
        integer :: i
        !$omp parallel do private(i) schedule(static)
        do i = 1, size(x)
            x(i) = a
        end do
        !$omp end parallel do
    end subroutine vset

    ! ==== Option string helpers ====

    function itoa(i) result(str)
        integer, intent(IN) :: i
        character(len=:), allocatable :: str
        character(len=16) :: buf
        write(buf,"(i0)") i
        str = trim(buf)
    end function itoa

    subroutine split_tokens(str,tok,ntok,err)
        character(len=*),  intent(IN)    :: str
        character(len=64), intent(OUT)   :: tok(:)
        integer,           intent(OUT)   :: ntok
        character(len=*),  intent(INOUT) :: err
        integer :: i, i0, n
        n = len_trim(str); ntok = 0; i = 1
        do while (i <= n)
            if (str(i:i) == " ") then
                i = i + 1; cycle
            end if
            i0 = i
            do while (i <= n)
                if (str(i:i) == " ") exit
                i = i + 1
            end do
            ntok = ntok + 1
            if (ntok > size(tok)) then
                call opt_error(err,"too many tokens",str); ntok = size(tok); return
            end if
            tok(ntok) = str(i0:i-1)
        end do
    end subroutine split_tokens

    subroutine opt_error(err,msg,settings)
        ! Keep the first error
        character(len=*), intent(INOUT) :: err
        character(len=*), intent(IN)    :: msg, settings
        if (len_trim(err) == 0) err = msg
    end subroutine opt_error

end module fesm_linsolve
