program test_linsolve
    ! fesm_linsolve: (1) results bit-identical for 1, 2, 4 and 7 OpenMP threads
    ! (OpenMP build), (2) convergence and solution error against a known x.
    ! test_linsolve_lis compares with LIS.

    !$ use omp_lib
    use fesm_linsolve
    use linsolve_test_matrices

    implicit none

    integer, parameter :: dp = kind(1.0d0)

    integer,  allocatable :: ptr(:), idx(:)
    real(dp), allocatable :: val(:), b(:), xtrue(:)
    integer,  allocatable :: nthreads(:)
    integer :: nfail

    nfail = 0
    nthreads = [1]
    !$ nthreads = [1, 2, 4, 7]

    call build_matrix("spd",ptr,idx,val,b,xtrue)
    call run_case("spd",    "-i cg -p jacobi -maxiter 2000 -tol 1.0e-10 -initx_zeros true")
    call run_case("spd",    "-i cg -p ssor -maxiter 2000 -tol 1.0e-10 -initx_zeros true")
    call run_case("spd",    "-i cg -p ilu -maxiter 2000 -tol 1.0e-10 -initx_zeros true")
    call run_case("spd",    "-i minres -p jacobi -maxiter 2000 -tol 1.0e-10 -initx_zeros true")

    call build_matrix("negdef",ptr,idx,val,b,xtrue)
    call run_case("negdef", "-i minres -p jacobi -maxiter 2000 -tol 1.0e-10 -initx_zeros true")

    call build_matrix("nonsym",ptr,idx,val,b,xtrue)
    call run_case("nonsym", "-i bicgstab -p jacobi -maxiter 2000 -tol 1.0e-12 -initx_zeros true")
    call run_case("nonsym", "-i bicgstab -p ssor -maxiter 2000 -tol 1.0e-12 -initx_zeros true")
    call run_case("nonsym", "-i bicg -p ssor -maxiter 2000 -tol 1.0e-12 -initx_zeros true")
    call run_case("nonsym", "-i bicgsafe -p jacobi -maxiter 2000 -tol 1.0e-12 -initx_zeros true")
    call run_case("nonsym", "-i bicgsafe -p ssor -maxiter 2000 -tol 1.0e-12 -initx_zeros true")
    call run_case("nonsym", "-i bicgstab -p ilu -maxiter 2000 -tol 1.0e-12 -initx_zeros true")
    call run_case("nonsym", "-i bicg -p ilu -maxiter 2000 -tol 1.0e-12 -initx_zeros true")
    call run_case("nonsym", "-i bicgsafe -p ilu -maxiter 2000 -tol 1.0e-12 -initx_zeros true")

    ! BiCG-Jacobi diverges on the large nonsym matrix (as in LIS)
    call build_matrix("nonsym",ptr,idx,val,b,xtrue,small=.TRUE.)
    call run_case("nonsym small", "-i bicg -p jacobi -maxiter 2000 -tol 1.0e-12 -initx_zeros true")

    call check_errors()

    write(*,*)
    if (nfail == 0) then
        write(*,*) "test_linsolve: all checks passed"
    else
        write(*,*) "test_linsolve: FAILED checks: ", nfail
        error stop 1
    end if

contains

    subroutine run_case(name,settings)

        character(len=*), intent(IN) :: name, settings

        type(linsolve_opts) :: opts
        type(linsolve_info) :: info, info1
        real(dp), allocatable :: x(:), x1(:)
        real(dp) :: err
        integer  :: n, k
        logical  :: same

        n = size(b)
        call linsolve_opts_parse(opts,settings)

        write(*,"(/,a,a,a,a)") "== ", name, ": ", trim(settings)

        allocate(x(n),x1(n))
        do k = 1, size(nthreads)
            !$ call omp_set_num_threads(nthreads(k))
            x = 0.0_dp
            call linsolve_csr(info,x,ptr,idx,val,b,opts)
            if (k == 1) then
                x1 = x; info1 = info
                err = sqrt(sum((x-xtrue)**2) / sum(xtrue**2))
                write(*,"(a,i5,a,i2,a,es10.3,a,es10.3)") "  iter ", info%iter, "  status ", info%status, &
                                        "  resid ", info%resid, "  rel. error ", err
                ! MINRES follows lis_minres, which does not converge on these
                ! matrices (Lanczos on M^-1 A with Euclidean inner products):
                ! test_linsolve_lis checks it against LIS instead
                if (opts%method /= LS_MINRES) then
                    call check(info%status == LS_SUCCESS, "converged")
                    call check(err < 1e-6_dp, "solution error < 1e-6")
                end if
            else
                same = all(x == x1) .and. info%iter == info1%iter .and. info%resid == info1%resid
                write(*,"(a,i2,a,l1)") "  threads ", nthreads(k), ": bit-identical to 1 thread = ", same
                call check(same, "bit-identical across threads")
            end if
        end do

    end subroutine run_case

    subroutine check_errors()
        ! Errors with stat: returned, not stopped

        type(linsolve_opts) :: opts
        type(linsolve_info) :: info
        integer,  allocatable :: p(:), ix(:)
        real(dp), allocatable :: v(:), x(:), bb(:)
        integer :: stat

        write(*,"(/,a)") "== errors (stat)"

        call linsolve_opts_parse(opts, "-i gmres -p jacobi", stat=stat)
        call check(stat == 1, "unknown solver: stat = 1")
        call linsolve_opts_parse(opts, "-i cg -tol", stat=stat)
        call check(stat == 1, "option without value: stat = 1")
        call linsolve_opts_parse(opts, "-i bicg -p ilu -ilu_fill 0 -maxiter 10 -tol 1e-8 -initx_zeros false", stat=stat)
        call check(stat == 0 .and. opts%method == LS_BICG .and. opts%precon == LS_PREC_ILU .and. &
                   opts%maxiter == 10 .and. .not. opts%initx_zeros, "valid options parsed")

        ! 2x2 with a zero diagonal entry
        p = [1, 3, 4]; ix = [1, 2, 1]; v = [2.0_dp, 1.0_dp, 1.0_dp]
        bb = [1.0_dp, 1.0_dp]; x = [5.0_dp, 5.0_dp]
        call linsolve_opts_parse(opts, "-i bicgstab -p jacobi")
        call linsolve_csr(info, x, p, ix, v, bb, opts, stat=stat)
        call check(stat == 1 .and. info%status == LS_ERROR .and. all(x == 5.0_dp), &
                   "zero diagonal: stat = 1, x unchanged")
        ! [[1,1],[1,1]]: nonzero diagonal, zero ILU pivot in row 2
        p = [1, 3, 5]; ix = [1, 2, 1, 2]; v = [1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp]
        call linsolve_opts_parse(opts, "-i bicgstab -p ilu")
        call linsolve_csr(info, x, p, ix, v, bb, opts, stat=stat)
        call check(stat == 1 .and. info%status == LS_ERROR, "zero ILU pivot: stat = 1")
        p = [1, 3, 4]; v = [2.0_dp, 1.0_dp, 1.0_dp]

        ! column index out of range
        ix = [1, 3, 1]
        call linsolve_opts_parse(opts, "-i bicgstab -p none")
        call linsolve_csr(info, x, p, ix, v, bb, opts, stat=stat)
        call check(stat == 1, "column index out of range: stat = 1")

        write(*,"(a,i0)") "  failed checks so far: ", nfail

    end subroutine check_errors

    subroutine check(ok,msg)
        logical,          intent(IN) :: ok
        character(len=*), intent(IN) :: msg
        if (.not. ok) then
            nfail = nfail + 1
            write(*,*) "  FAIL: ", msg
        end if
    end subroutine check

end program test_linsolve
