program test_solver_krylov_lis
    ! solver_krylov against LIS with the same option string (1 thread, where
    ! LIS SSOR and ILU use one block over all rows): status, iterations and
    ! solution. Needs LIS (make lis), see make test-solver-krylov-lis.

    !$ use omp_lib
    use solver_krylov
    use krylov_test_matrices

    implicit none

#include "lisf.h"

    integer, parameter :: dp = kind(1.0d0)

    integer,  allocatable :: ptr(:), idx(:)
    real(dp), allocatable :: val(:), b(:), xtrue(:)
    integer :: nfail
    LIS_INTEGER :: ierr

    nfail = 0
    !$ call omp_set_num_threads(1)
    call lis_initialize(ierr)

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

    ! Small grid, one preconditioner block: SSOR as LIS on one thread
    call build_matrix("spd",ptr,idx,val,b,xtrue,small=.TRUE.)
    call run_case("spd small",    "-i cg -p ssor -maxiter 2000 -tol 1.0e-10 -initx_zeros true", oneblock=.TRUE.)
    call build_matrix("nonsym",ptr,idx,val,b,xtrue,small=.TRUE.)
    call run_case("nonsym small", "-i bicgstab -p ssor -maxiter 2000 -tol 1.0e-12 -initx_zeros true", oneblock=.TRUE.)
    call run_case("nonsym small", "-i bicg -p jacobi -maxiter 2000 -tol 1.0e-12 -initx_zeros true")
    call run_case("nonsym small", "-i bicg -p ssor -maxiter 2000 -tol 1.0e-12 -initx_zeros true", oneblock=.TRUE.)
    call run_case("nonsym small", "-i bicgsafe -p ssor -maxiter 2000 -tol 1.0e-12 -initx_zeros true", oneblock=.TRUE.)
    call run_case("nonsym small", "-i bicg -p ilu -maxiter 2000 -tol 1.0e-12 -initx_zeros true", oneblock=.TRUE.)
    call run_case("nonsym small", "-i bicgstab -p ilu -maxiter 2000 -tol 1.0e-12 -initx_zeros true", oneblock=.TRUE.)
    call build_matrix("spd",ptr,idx,val,b,xtrue,small=.TRUE.)
    call run_case("spd small",    "-i cg -p ilu -maxiter 2000 -tol 1.0e-10 -initx_zeros true", oneblock=.TRUE.)

    call lis_finalize(ierr)

    write(*,*)
    if (nfail == 0) then
        write(*,*) "test_solver_krylov_lis: all checks passed"
    else
        write(*,*) "test_solver_krylov_lis: FAILED checks: ", nfail
        error stop 1
    end if

contains

    subroutine run_case(name,settings,oneblock)

        character(len=*), intent(IN) :: name, settings
        logical, optional, intent(IN) :: oneblock

        type(krylov_opts) :: opts
        type(krylov_info) :: info
        real(dp), allocatable :: x(:), xl(:)
        real(dp) :: dlis, rlis
        integer  :: n, iter_lis, status_lis
        logical  :: blocked

        n = size(b)
        call krylov_parse_opts(opts,settings)
        write(*,"(/,a,a,a,a)") "== ", name, ": ", trim(settings)

        allocate(x(n),xl(n))
        x = 0.0_dp
        call krylov_solve(info,x,ptr,idx,val,b,opts)

        xl = 0.0_dp
        call solve_lis(xl,iter_lis,status_lis,rlis,settings)

        dlis = sqrt(sum((xl-x)**2) / sum(x**2))
        write(*,"(a,i5,a,i2,a,es10.3)") "  native: iter ", info%iter, "  status ", info%status, &
                                        "  resid ", info%resid
        write(*,"(a,i5,a,i2,a,es10.3,a,es10.3)") "  LIS:    iter ", iter_lis, "  status ", status_lis, &
                                        "  resid ", rlis, "  |x_lis - x|/|x| ", dlis

        call check(status_lis == info%status, "same status as LIS")
        if (opts%method == KRY_MINRES) then
            call check(dlis < 1e-8_dp, "solution within 1e-8 of LIS")
        else
            call check(dlis < 1e-6_dp, "solution within 1e-6 of LIS")
        end if
        ! Block preconditioners: LIS on 1 thread uses one block, native fixed
        ! blocks; the same only if the matrix fits in one block
        blocked = (opts%precon == KRY_PREC_SSOR .or. opts%precon == KRY_PREC_ILU)
        if (present(oneblock)) blocked = blocked .and. .not. oneblock
        if (.not. blocked) &
            call check(abs(iter_lis - info%iter) <= max(2, info%iter/20), "iterations within 5% of LIS")

    end subroutine run_case

    subroutine solve_lis(x,iter,status,resid,settings)
        real(dp),         intent(INOUT) :: x(:)
        integer,          intent(OUT)   :: iter, status
        real(dp),         intent(OUT)   :: resid
        character(len=*), intent(IN)    :: settings

        LIS_MATRIX  :: A
        LIS_VECTOR  :: lb, lx
        LIS_SOLVER  :: solver
        LIS_INTEGER :: n, nnz, it, st
        LIS_REAL    :: res
        LIS_INTEGER, allocatable :: aptr(:), aidx(:)
        LIS_SCALAR,  allocatable :: aval(:)

        n = size(b); nnz = ptr(n+1)-1
        ! LIS takes ownership of the CSR arrays (freed by lis_matrix_destroy)
        allocate(aptr(n+1), aidx(nnz), aval(nnz))
        aptr = ptr - 1; aidx = idx(1:nnz) - 1; aval = val(1:nnz)

        call lis_matrix_create(LIS_COMM_WORLD, A, ierr)
        call lis_matrix_set_size(A, 0, n, ierr)
        call lis_matrix_set_csr(nnz, aptr, aidx, aval, A, ierr)
        call lis_matrix_assemble(A, ierr)
        call lis_vector_create(LIS_COMM_WORLD, lb, ierr)
        call lis_vector_create(LIS_COMM_WORLD, lx, ierr)
        call lis_vector_set_size(lb, 0, n, ierr)
        call lis_vector_set_size(lx, 0, n, ierr)
        call lis_vector_scatter(b, lb, ierr)
        call lis_vector_scatter(x, lx, ierr)

        call lis_solver_create(solver, ierr)
        call lis_solver_set_option(trim(settings), solver, ierr)
        call lis_solve(A, lb, lx, solver, ierr)
        call lis_solver_get_iter(solver, it, ierr)
        call lis_solver_get_status(solver, st, ierr)
        call lis_solver_get_residualnorm(solver, res, ierr)
        call lis_vector_gather(lx, x, ierr)
        iter = it; status = st; resid = res

        call lis_solver_destroy(solver, ierr)
        call lis_vector_destroy(lb, ierr)
        call lis_vector_destroy(lx, ierr)
        call lis_matrix_destroy(A, ierr)
    end subroutine solve_lis

    subroutine check(ok,msg)
        logical,          intent(IN) :: ok
        character(len=*), intent(IN) :: msg
        if (.not. ok) then
            nfail = nfail + 1
            write(*,*) "  FAIL: ", msg
        end if
    end subroutine check

end program test_solver_krylov_lis
