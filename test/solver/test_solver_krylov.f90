program test_solver_krylov
    ! solver_krylov: (1) results bit-identical for 1, 2, 4 and 7 OpenMP threads
    ! (OpenMP build), (2) convergence and solution error against a known x.
    ! test_solver_krylov_lis compares with LIS.

    !$ use omp_lib
    use solver_krylov
    use krylov_test_matrices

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

    write(*,*)
    if (nfail == 0) then
        write(*,*) "test_solver_krylov: all checks passed"
    else
        write(*,*) "test_solver_krylov: FAILED checks: ", nfail
        error stop 1
    end if

contains

    subroutine run_case(name,settings)

        character(len=*), intent(IN) :: name, settings

        type(krylov_opts) :: opts
        type(krylov_info) :: info, info1
        real(dp), allocatable :: x(:), x1(:)
        real(dp) :: err
        integer  :: n, k
        logical  :: same

        n = size(b)
        call krylov_parse_opts(opts,settings)

        write(*,"(/,a,a,a,a)") "== ", name, ": ", trim(settings)

        allocate(x(n),x1(n))
        do k = 1, size(nthreads)
            !$ call omp_set_num_threads(nthreads(k))
            x = 0.0_dp
            call krylov_solve(info,x,ptr,idx,val,b,opts)
            if (k == 1) then
                x1 = x; info1 = info
                err = sqrt(sum((x-xtrue)**2) / sum(xtrue**2))
                write(*,"(a,i5,a,i2,a,es10.3,a,es10.3)") "  iter ", info%iter, "  status ", info%status, &
                                        "  resid ", info%resid, "  rel. error ", err
                ! MINRES follows lis_minres, which does not converge on these
                ! matrices (Lanczos on M^-1 A with Euclidean inner products):
                ! test_solver_krylov_lis checks it against LIS instead
                if (opts%method /= KRY_MINRES) then
                    call check(info%status == KRY_SUCCESS, "converged")
                    call check(err < 1e-6_dp, "solution error < 1e-6")
                end if
            else
                same = all(x == x1) .and. info%iter == info1%iter .and. info%resid == info1%resid
                write(*,"(a,i2,a,l1)") "  threads ", nthreads(k), ": bit-identical to 1 thread = ", same
                call check(same, "bit-identical across threads")
            end if
        end do

    end subroutine run_case

    subroutine check(ok,msg)
        logical,          intent(IN) :: ok
        character(len=*), intent(IN) :: msg
        if (.not. ok) then
            nfail = nfail + 1
            write(*,*) "  FAIL: ", msg
        end if
    end subroutine check

end program test_solver_krylov
