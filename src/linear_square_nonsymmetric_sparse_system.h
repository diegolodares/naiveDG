#ifndef _NAIVEDG_LINEAR_SQUARE_NONSYMMETRIC_SPARSE_SYSTEM
#define _NAIVEDG_LINEAR_SQUARE_NONSYMMETRIC_SPARSE_SYSTEM
#pragma once


#include "env.h"
#include "petsc_session.h"


//
// Defines the Linear_square_nonsymmetric_sparse_system class,
// that solves a distributed/sequential linear system using the
// PETSc library.
//


namespace naiveDG
{
    template<std::size_t BlockSize = 1>
    class Linear_square_nonsymmetric_sparse_system
    {
        //
        // Represents a linear block-square nonsymmetric sparse
        // problem to solve (A * x = b) using Krylov-subspace
        // iterative techniques. Blocks have the same number of
        // rows and columns.
        //
        // If _MPI is #defined, the system is stored and solved
        // in a distributed manner, using PETSc (which uses MPI).
        // The matrix is row-major and its rows are divided
        // contiguously between the processes.
        //
        // NOTE: at first, I made b and x occupy the same space
        //       in memory (one got replaced by the other after
        //       calling solve()), but PETSc cannot manage non-
        //       zero initial guesses in the iterative process
        //       when we do this, so now the system always
        //       stores both the solution and the right-hand-side
        //       vectors.
        //

    public:

        static constexpr std::size_t block_size = BlockSize;
        static constexpr auto default_value = PETSC_DEFAULT;

        using scalar_type = PETSc::PetscScalar;
        using const_chunk_type = const scalar_type *;
        using chunk_type = scalar_type *;
        using size_type = PETSc::PetscInt;
        using matrix_assembly_type = PETSc::MatAssemblyType;
        using matrix_type = PETSc::Mat;
        using vector_type = PETSc::Vec;
        using solver_handle_type = PETSc::KSP;
        using pc_handle_type = PETSc::PC;


        static_assert(block_size != 0u,
            "Linear_square_nonsymmetric_sparse_system: template parameter BlockSize MUST be greater than zero.");


        Linear_square_nonsymmetric_sparse_system() = default;

        Linear_square_nonsymmetric_sparse_system(std::size_t local_size,
                                                 size_type d_nz = default_value,
                                                 const std::vector<size_type> &d_nnz = {}
#ifdef _MPI
                                                 , size_type o_nz = default_value,
                                                 const std::vector<size_type> &o_nnz = {}
#endif
                                                  )
        {
#ifdef _MPI
            build(local_size, d_nz, d_nnz, o_nz, o_nnz);
#else
            build(local_size, d_nz, d_nnz);
#endif
        }


        Linear_square_nonsymmetric_sparse_system(const Linear_square_nonsymmetric_sparse_system&) = delete;

        Linear_square_nonsymmetric_sparse_system(Linear_square_nonsymmetric_sparse_system &&other)
            : _A{ other._A }, _b{ other._b }, _x{ other._x }, _ksp{ other._ksp }
        {
            other._A = nullptr;
            other._b = nullptr;
            other._x = nullptr;
            other._ksp = nullptr;
        }

        void operator=(Linear_square_nonsymmetric_sparse_system other)
        {
            std::swap(_A, other._A);
            std::swap(_b, other._b);
            std::swap(_x, other._x);
            std::swap(_ksp, other._ksp);
        }


        const matrix_type& matrix() const { return _A; }
        matrix_type& matrix() { return _A; }

        const vector_type& rhs() const { return _b; }
        vector_type& rhs() { return _b; }

        const vector_type& solution() const { return _x; }
        vector_type& solution() { return _x; }


        void build(std::size_t local_size,
                   size_type d_nz = default_value,
                   const std::vector<size_type> &d_nnz = {}
#ifdef _MPI
                   , size_type o_nz = default_value,
                   const std::vector<size_type> &o_nnz = {}
#endif
                   )
        {
            //
            // Builds the system we're going to solve, with default solver and preconditioner types. Inputs:
            //
            //  * local_size: number of block rows in the process.
            //
            //  * d_nz: number of nonzero blocks per block row in the (process-wise-)diagonal portion of local
            //          submatrix (same for all local rows), or PETSC_DEFAULT.
            //
            //  * d_nnz: array containing the number of nonzero blocks in the various block rows of the in
            //           (process-wise-)diagonal portion of the local (possibly different for each block row), or NULL.
            //           If you plan to factor the matrix you must leave room for the diagonal entry and set it even
            //           if it is zero.
            //
            //  * o_nz (MPI only): number of nonzero blocks per block row in the off-(process-wise-)diagonal portion of local
            //                     submatrix (same for all local rows). 
            //
            //  * o_nnz (MPI only): array containing the number of nonzero blocks in the various block rows of the
            //                      off-(process-wise-)diagonal portion of the local submatrix (possibly different for each block row), 
            //                      or NULL. (MPI only)
            //
            // NOTE: with (d_nz, o_nz) = PETSC_DEFAULT and (d_nnz, o_nnz) = empty vectors (the call to PETSc will be with NULL),
            //       PETSc controls dynamic memory allocation (TERRIBLE performance if we do not preallocate). From PETSc MatCreateAIJ
            //       documentation: "for good matrix assembly performance the user should preallocate the matrix storage by setting the
            //       parameters d_nz (or d_nnz) and o_nz (or o_nnz). By setting these parameters accurately, performance can be increased
            //       by more than a factor of 50."
            //
            // NOTE: if _MPI is not defined, the (process-wise-)diagonal portion of the matrix is the actual matrix, so o_nz and o_nnz are
            //       not necessary.
            //

            // destroy all previous values, if any
            destroy();

            // create system matrix (row major, block-sparse CSR)
            const auto *d_nnz_ptr = d_nnz.empty() ? nullptr : &d_nnz[0];

#ifdef _MPI
            const auto *o_nnz_ptr = o_nnz.empty() ? nullptr : &o_nnz[0];

            if_constexpr (block_size > 1) {
                PETSc_session::check_nonzero_error(PETSc::MatCreateBAIJ(PETSc_session::get().comm(),
                                                                        static_cast<size_type>(block_size),
                                                                        static_cast<size_type>(local_size * block_size), // local rows (the input to PETSc must be the number of scalar rows, not block rows)
                                                                        static_cast<size_type>(local_size * block_size), // columns in the local (process-wise)diagonal portion of the matrix (the input to PETSc must be the number of scalar columns, not block columns)
                                                                        PETSC_DETERMINE,                                 // total rows
                                                                        PETSC_DETERMINE,                                 // total columns
                                                                        d_nz,
                                                                        d_nnz_ptr,
                                                                        o_nz,
                                                                        o_nnz_ptr,
                                                                        &_A),
                    "naiveDG::Linear_square_nonsymmetric_sparse_system::build: unable to create the system's block-sparse matrix (BAIJ format, a.k.a. block-CSR format).");

            }
            else {
                PETSc_session::check_nonzero_error(PETSc::MatCreateAIJ(PETSc_session::get().comm(),
                                                                       static_cast<size_type>(local_size), // local rows
                                                                       static_cast<size_type>(local_size), // columns in the local (process-wise)diagonal portion of the matrix
                                                                       PETSC_DETERMINE,                    // total rows
                                                                       PETSC_DETERMINE,                    // total columns
                                                                       d_nz,
                                                                       d_nnz_ptr,
                                                                       o_nz,
                                                                       o_nnz_ptr,
                                                                       &_A),
                    "naiveDG::Linear_square_nonsymmetric_sparse_system::build: unable to create the system's sparse matrix (AIJ format, a.k.a. CSR format).");

            }

#else
            if_constexpr (block_size > 1) {
                PETSc_session::check_nonzero_error(PETSc::MatCreateSeqBAIJ(PETSc_session::get().comm(),
                                                                           static_cast<size_type>(block_size),
                                                                           static_cast<size_type>(local_size * block_size), // total rows (the input to PETSc must be the number of scalar rows, not block rows)
                                                                           static_cast<size_type>(local_size * block_size), // total columns (the input to PETSc must be the number of scalar columns, not block columns)
                                                                           d_nz,
                                                                           d_nnz_ptr,
                                                                           &_A),
                    "naiveDG::Linear_square_nonsymmetric_sparse_system::build: unable to create the system's block-sparse matrix (BAIJ format, a.k.a. block-CSR format).");

            }
            else {
                PETSc_session::check_nonzero_error(PETSc::MatCreateSeqAIJ(PETSc_session::get().comm(),
                                                                          static_cast<size_type>(local_size), // total rows
                                                                          static_cast<size_type>(local_size), // total columns
                                                                          d_nz,
                                                                          d_nnz_ptr,
                                                                          &_A),
                    "naiveDG::Linear_square_nonsymmetric_sparse_system::build: unable to create the system's sparse matrix (AIJ format, a.k.a. CSR format).");

            }
#endif

            // create system's vectors
            PETSc_session::check_nonzero_error(PETSc::MatCreateVecs(_A, &_x, &_b),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::build: unable to create the system's solution and right-hand-side vectors.");

            // create linear solver (Krylov-subspace method): by default, PETSc uses KSPGMRES (GMRES method) with a restart
            // of 30, using modified Gram-Schmidt orthogonalization. If you want to change it, for example to the conjugate
            // gradient method, call PETSc::KSPSetType(obj.solver(), KSPCG); after build.
            // Other interesting solvers are (see documentation of KSPSetType):
            //     * KSPFGMRES: flexible GMRES
            //     * KSPBCGS: BiCGStab (Stabilized version of BiConjugate Gradient) method
            //     * KSPIBCGS: IBiCGStab (Improved Stabilized version of BiConjugate Gradient) method
            PETSc_session::check_nonzero_error(PETSc::KSPCreate(PETSc_session::get().comm(), &_ksp),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::build: unable to create the system's solver context.");

            // set solver's operators (the preconditioner is associated to the system's matrix)
            PETSc_session::check_nonzero_error(PETSc::KSPSetOperators(_ksp, _A, _A),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::build: unable to set the system's solver's operators.");

            // set system's preconditioner type. By default we use point_Jacobi (PCJACOBI) when block_size = 1, and
            // fixed_point_block_Jacobi (PCPBJACOBI) when block_size > 1. To use others (for example the large_block_Jacobi
            // (PCBJACOBI); or the ILU (PCILU, PETSc uses ILU(0) by default); or the ASM (additive Schwarz method)), call 
            // PETSc::PCSetType(obj.preconditioner(), PCBJACOBI); or PETSc::PCSetType(obj.preconditioner(), PCILU); or 
            // PETSc::PCSetType(obj.preconditioner(), PCASM); after build.
            if_constexpr (block_size > 1) {
                preconditioner_type(std::string{ PCPBJACOBI });
            }
            else {
                preconditioner_type(std::string{ PCJACOBI });
            }

        }


        solver_handle_type solver()
        {
            //
            // Returns a non-const handle to the solver context.
            //

            return _ksp;

        }

        void solver_type(const std::string &ksptype)
        {
            PETSc_session::check_nonzero_error(PETSc::KSPSetType(_ksp, ksptype.c_str()),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::solver_type: unable to set the system's solver type.");
        }


        pc_handle_type preconditioner()
        {
            //
            // Returns a non-const handle to the preconditioner context.
            //

            pc_handle_type pc;
            PETSc_session::check_nonzero_error(PETSc::KSPGetPC(_ksp, &pc),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::preconditioner: unable to get the system's preconditioning context.");
            return pc;
        }

        void preconditioner_type(const std::string &pctype)
        {
            PETSc_session::check_nonzero_error(PETSc::PCSetType(preconditioner(), pctype.c_str()),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::preconditioner_type: unable to set the system's preconditioner type.");
        }

        void reuse_preconditioner(bool reuse = true)
        {
            //
            // Reuse the current preconditioner (calculated in the last call to solve())
            // in following calls to solve()
            //

            const auto flag = reuse ? PETSc::PetscBool::PETSC_TRUE : PETSc::PetscBool::PETSC_FALSE;

            PETSc_session::check_nonzero_error(PETSc::KSPSetReusePreconditioner(_ksp, flag),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::reuse_preconditioner: cannot set the linear system to reuse the current preconditioner.");

        }


        void num_Krylov_directions(size_type num_directions)
        {
            //
            // Changes the restart parameter of the Krylov solver ("number of Krylov directions
            // to orthogonalize against"). Only applicable to solver types KSPGMRES (== "gmres"),
            // KSPFGMRES (== "fgmres") and KSPLGMRES (== "lgmres"). By default, PETSc sets it
            // to 30. Typical higher values are 60, 120, 180.
            //

            if (num_Krylov_directions_is_tunable()) {
                PETSc_session::check_nonzero_error(PETSc::KSPGMRESSetRestart(_ksp, num_directions),
                    "naiveDG::Linear_square_nonsymmetric_sparse_system::num_Krylov_directions: error while setting KSP options"); 
            }
            else {
                std::cerr << "naiveDG::Linear_square_nonsymmetric_sparse_system: WARNING, setting the number of Krylov directions will have no effect, "
                             "since the current solver is not \"gmres\", \"fgmres\" nor \"lgmres\"." << std::endl;
            }

        }

        bool num_Krylov_directions_is_tunable() const
        {
            //
            // Returns true if the user can set the Krylov solver's restart parameter
            // ("number of Krylov directions to orthogonalize against"), false otherwise.
            // This parameter is only applicable to solver types KSPGMRES (== "gmres"),
            // KSPFGMRES (== "fgmres") and KSPLGMRES (== "lgmres").
            //

            PETSc::KSPType ksptype;
            PETSc_session::check_nonzero_error(PETSc::KSPGetType(_ksp, &ksptype),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::num_Krylov_directions_is_tunable: unable to get the system's solver type.");

            return (std::strcmp(ksptype, KSPGMRES) == 0) || (std::strcmp(ksptype, KSPFGMRES) == 0) || (std::strcmp(ksptype, KSPLGMRES) == 0);

        }

        void apply_Knoll_trick(bool apply = true)
        {
            //
            // Apply an nonzero initial guess using Knoll's trick (x = (preconditioner)^-1 * b). I've detected that if we do not
            // call KSPSetInitialGuessNonzero before KSPSetInitialGuessKnoll, PETSc's behaviour is not coherent.
            //

            const auto flag = apply ? PETSc::PetscBool::PETSC_TRUE : PETSc::PetscBool::PETSC_FALSE;

            PETSc_session::check_nonzero_error(PETSc::KSPSetInitialGuessNonzero(_ksp, flag),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::apply_Knoll_trick: cannot set the nonzero initial guess option for the system's solver.");
            PETSc_session::check_nonzero_error(PETSc::KSPSetInitialGuessKnoll(_ksp, flag),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::apply_Knoll_trick: cannot set Knoll's initial guess option for the system's solver.");

        }

        void cfdcode_efficiency_options()
        {
            //
            // Sets options for a cfd code (mesh jacobian inversion, etc). Preallocation should be done in the
            // ctor (or calling build()), and then the matrix structure is conserved. See PETSc documentation
            // for MatSetOption and VecSetOption.
            //

            // Mat efficiency options
            static const std::string matopt_errmsg = "naiveDG::Linear_square_nonsymmetric_sparse_system::cfdcode_efficiency_options: error while setting Mat options";
            PETSc_session::check_nonzero_error(PETSc::MatSetOption(_A, PETSc::MatOption::MAT_NEW_NONZERO_LOCATIONS, PETSc::PetscBool::PETSC_FALSE), matopt_errmsg); // set after the first MatAssemblyEnd()
            PETSc_session::check_nonzero_error(PETSc::MatSetOption(_A, PETSc::MatOption::MAT_NEW_NONZERO_LOCATION_ERR, PETSc::PetscBool::PETSC_TRUE), matopt_errmsg);
            PETSc_session::check_nonzero_error(PETSc::MatSetOption(_A, PETSc::MatOption::MAT_NEW_NONZERO_ALLOCATION_ERR, PETSc::PetscBool::PETSC_TRUE), matopt_errmsg);

            PETSc_session::check_nonzero_error(PETSc::MatSetOption(_A, PETSc::MatOption::MAT_SUBSET_OFF_PROC_ENTRIES, PETSc::PetscBool::PETSC_TRUE), matopt_errmsg);
            PETSc_session::check_nonzero_error(PETSc::MatSetOption(_A, PETSc::MatOption::MAT_IGNORE_OFF_PROC_ENTRIES, PETSc::PetscBool::PETSC_TRUE), matopt_errmsg);
            PETSc_session::check_nonzero_error(PETSc::MatSetOption(_A, PETSc::MatOption::MAT_NO_OFF_PROC_ENTRIES, PETSc::PetscBool::PETSC_TRUE), matopt_errmsg);

            PETSc_session::check_nonzero_error(PETSc::MatSetOption(_A, PETSc::MatOption::MAT_KEEP_NONZERO_PATTERN, PETSc::PetscBool::PETSC_TRUE), matopt_errmsg);
            PETSc_session::check_nonzero_error(PETSc::MatSetOption(_A, PETSc::MatOption::MAT_NO_OFF_PROC_ZERO_ROWS, PETSc::PetscBool::PETSC_TRUE), matopt_errmsg);

            // NOTE: MAT_USE_HASH_TABLE has to have bugs... it causes segmentation faults with big matrices!!!
//#ifdef _MPI
//            if_constexpr (block_size > 1) {
//                PETSc_session::check_nonzero_error(PETSc::MatSetOption(_A, PETSc::MatOption::MAT_USE_HASH_TABLE, PETSc::PetscBool::PETSC_TRUE), matopt_errmsg); // this option is currently supported by MATMPIBAIJ format only.
//                                                                                                                                                             // MAT_NEW_NONZERO_LOCATIONS flag should be used with MAT_USE_HASH_TABLE flag.
//            }
//#endif

            // NOTE: we wouldn't want this, since we prellocate space to hold numbers that could start as zeros, but become nonzero at some point
            //if_constexpr (block_size == 1) {
            //    PETSc_session::check_nonzero_error(PETSc::MatSetOption(_A, PETSc::MatOption::MAT_IGNORE_ZERO_ENTRIES, PETSc::PetscBool::PETSC_TRUE), matopt_errmsg); // for AIJ/IS matrices this will stop zero values from creating a zero location in the matrix 
            //}
            if_constexpr (block_size == 1) {
                PETSc_session::check_nonzero_error(PETSc::MatSetOption(_A, PETSc::MatOption::MAT_USE_INODES, PETSc::PetscBool::PETSC_TRUE), matopt_errmsg); // indicates using inode version of the code - works with AIJ matrix types
            }


            // Vec efficiency options
            static const std::string vecopt_errmsg = "naiveDG::Linear_square_nonsymmetric_sparse_system::cfdcode_efficiency_options: error while setting Vec options";
            PETSc_session::check_nonzero_error(PETSc::VecSetOption(_b, PETSc::VecOption::VEC_SUBSET_OFF_PROC_ENTRIES, PETSc::PetscBool::PETSC_TRUE), vecopt_errmsg);
            PETSc_session::check_nonzero_error(PETSc::VecSetOption(_b, PETSc::VecOption::VEC_IGNORE_OFF_PROC_ENTRIES, PETSc::PetscBool::PETSC_TRUE), vecopt_errmsg);

            PETSc_session::check_nonzero_error(PETSc::VecSetOption(_x, PETSc::VecOption::VEC_SUBSET_OFF_PROC_ENTRIES, PETSc::PetscBool::PETSC_TRUE), vecopt_errmsg);
            PETSc_session::check_nonzero_error(PETSc::VecSetOption(_x, PETSc::VecOption::VEC_IGNORE_OFF_PROC_ENTRIES, PETSc::PetscBool::PETSC_TRUE), vecopt_errmsg);


            // KSP efficiency options
            static const std::string kspopt_errmsg = "naiveDG::Linear_square_nonsymmetric_sparse_system::cfdcode_efficiency_options: error while setting KSP options";
            PETSc::KSPType ksptype;
            PETSc_session::check_nonzero_error(PETSc::KSPGetType(_ksp, &ksptype), kspopt_errmsg);
            if ((std::strcmp(ksptype, KSPGMRES) == 0) || (std::strcmp(ksptype, KSPFGMRES) == 0)) {
                PETSc_session::check_nonzero_error(PETSc::KSPGMRESSetPreAllocateVectors(_ksp), kspopt_errmsg);  // preallocate the space needed by gmres (valid for GMRES and FGMRES solvers), instead of
                                                                                                                // allocating on-the-fly (which is the default behaviour)
            }

        }

        void replace_rhs_with_array(chunk_type array, std::size_t array_size) noexcept(false)
        {
            //
            // Another efficiency tweak: replace the rhs vector with an array owned by the user, which comes in preallocated,
            // (with the adequate size, of course). Deallocates the current memory of the rhs vector (which got allocated in the
            // build() function). The user is 100% responsible of allocating/deallocating the array, because once one calls this
            // function, VecDestroy(_b) will no longer deallocate the memory associated to the rhs vector. The user should NEVER
            // deallocate the array until the rhs vector (or the whole linear system object) is destroyed.
            //

            // ensure that the system has been built
            if (!built()) {
                std::runtime_error excp("naiveDG::Linear_square_nonsymmetric_sparse_system::replace_rhs_with_array: this "
                                        "function cannot be called before building the system.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


#ifdef _MPI
            // get local & global size of rhs vector
            size_type local_size;
            size_type global_size;
            PETSc_session::check_nonzero_error(PETSc::VecGetLocalSize(_b, &local_size),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::replace_rhs_with_array: cannot get the local size of the system's rhs vector.");
            PETSc_session::check_nonzero_error(PETSc::VecGetSize(_b, &global_size),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::replace_rhs_with_array: cannot get the global size of the system's rhs vector.");

#else
            // get size of the rhs vector
            size_type local_size;
            PETSc_session::check_nonzero_error(PETSc::VecGetSize(_b, &local_size),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::replace_rhs_with_array: cannot get the global size of the system's rhs vector.");

#endif

            // ensure sizes are ok (the only purpose of input parameter array_size is this check, and also to make the user aware of what they're doing...)
            if (local_size != static_cast<size_type>(array_size)) {
                std::runtime_error excp("naiveDG::Linear_square_nonsymmetric_sparse_system::replace_rhs_with_array: inconsistency "
                                        "between the rhs vector's local size and the replacement array.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


            // delete current rhs vector
            PETSc_session::check_nonzero_error(PETSc::VecDestroy(&_b),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::replace_rhs_with_array: cannot destroy the system's rhs vector.");
            _b = nullptr;


            // re-create it again without storage
#ifdef _MPI
            PETSc_session::check_nonzero_error(PETSc::VecCreateMPIWithArray(PETSc_session::get().comm(),
                                                                            static_cast<size_type>(block_size),
                                                                            local_size,
                                                                            global_size,
                                                                            nullptr,
                                                                            &_b),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::replace_rhs_with_array: cannot re-create the rhs vector (with no storage).");

#else
            PETSc_session::check_nonzero_error(PETSc::VecCreateSeqWithArray(PETSc_session::get().comm(),
                                                                            static_cast<size_type>(block_size),
                                                                            local_size,
                                                                            nullptr,
                                                                            &_b),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::replace_rhs_with_array: cannot re-create the rhs vector (with no storage).");

#endif

            // place the new storage
            PETSc_session::check_nonzero_error(PETSc::VecPlaceArray(_b, array),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::replace_rhs_with_array: cannot place the user-managed array that the rhs vector should use.");

        }


        const size_type& size() const
        {
            //
            // Returns the size of the problem (equal to the number of
            // rows of the system's matrix, since it is square).
            //
            // NOTE: when _MPI is not #defined, returns the same result
            // as local_size().
            //

            return  _A->rmap->N;
        }

        const size_type& local_size() const
        {
            //
            // Returns the local size of the problem (equal to the number
            // of rows of the system's matrix that live in the process).
            //
            // NOTE: when _MPI is not #defined, returns the same result
            // as size().
            //

            return  _A->rmap->n;
        }

        void zero_out_matrix()
        {
            //
            // Sets all matrix entries to zero.
            //

            PETSc_session::check_nonzero_error(PETSc::MatZeroEntries(_A),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::zero_out_matrix: cannot fill the system's matrix with zeros.");
        }

        void scale_matrix(scalar_type value)
        {
            //
            // Multiplies all matrix entries by value.
            //
            // NOTE: only works on assembled matrices, so this routine must be called after assemble,
            // before solve.
            //

            PETSc_session::check_nonzero_error(PETSc::MatScale(_A, value),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::scale_matrix: cannot multiply the system's matrix by a single scalar value.");

        }

        void shift_matrix(scalar_type value)
        {
            //
            // Applies the diagonal shift A = A + value * I (where I is the identity matrix).
            //
            // NOTE: only works on assembled matrices, so this routine must be called after assemble,
            // before solve.
            //

            PETSc_session::check_nonzero_error(PETSc::MatShift(_A, value),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::shift_matrix: cannot add a single scalar value to the system's matrix diagonal.");

        }

        void shift_matrix(vector_type diagonal_values)
        {
            //
            // Applies the diagonal shift A = A + D (where D is a diagonal matrix represented by the input vector diagonal_values).
            //
            // NOTE: only works on assembled matrices, so this routine must be called after assemble,
            // before solve.
            //

            PETSc_session::check_nonzero_error(PETSc::MatDiagonalSet(_A, diagonal_values, PETSc::InsertMode::ADD_VALUES),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::shift_matrix: cannot add a vector of values to the system's matrix diagonal.");

        }


        void set_matrix_value(scalar_type value,
                              size_type global_row,
                              size_type global_column,
                              PETSc::InsertMode insert_mode = PETSc::InsertMode::INSERT_VALUES)
        {
            //
            // Sets a single entry of the system's matrix. insert_mode can be INSERT_VALUES or ADD_VALUES.
            //

            PETSc_session::check_nonzero_error(PETSc::MatSetValue(_A, global_row, global_column, value, insert_mode),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::set_matrix_value: cannot set a value in the system's matrix.");
        }

        void set_matrix_values(const_chunk_type row_major_values_chunk,
                               size_type num_global_rows,
                               const size_type *global_rows_begin,
                               size_type num_global_columns,
                               const size_type *global_columns_begin,
                               PETSc::InsertMode insert_mode = PETSc::InsertMode::INSERT_VALUES)
        {
            //
            // Sets values for the matrix. insert_mode can be INSERT_VALUES or ADD_VALUES.
            //

            PETSc_session::check_nonzero_error(PETSc::MatSetValues(_A, num_global_rows, const_cast<size_type *>(global_rows_begin),
                                                                   num_global_columns, const_cast<size_type *>(&global_columns_begin),
                                                                   const_cast<chunk_type>(row_major_values_chunk), insert_mode),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::set_matrix_values: cannot set the system's matrix's values.");
        }

        template<std::size_t BlockSize_ = block_size,
                 typename std::enable_if_t<(BlockSize_ > 1)>* = nullptr>
        void set_matrix_values_blocked(const_chunk_type row_major_values_chunk,
                                       size_type num_global_block_rows,
                                       const size_type *global_block_rows_begin,
                                       size_type num_global_block_columns,
                                       const size_type *global_block_colums_begin,
                                       PETSc::InsertMode insert_mode = PETSc::InsertMode::INSERT_VALUES)
        {
            //
            // Sets block values for the matrix. insert_mode can be INSERT_VALUES or ADD_VALUES.
            //

            PETSc_session::check_nonzero_error(PETSc::MatSetValuesBlocked(_A, num_global_block_rows, const_cast<size_type *>(global_block_rows_begin),
                                                                          num_global_block_columns, const_cast<size_type *>(global_block_colums_begin),
                                                                          const_cast<chunk_type>(row_major_values_chunk), insert_mode),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::set_matrix_values_blocked: cannot set the system's matrix's block values.");

        }


        std::tuple<size_type, size_type> vectors_ownership_scalar_range() const noexcept(false)
        {
            //
            // Returns the range of scalar indices [begin, end) owned by this processor, assuming that the vectors are
            // laid out with the first n1 elements on the first processor, next n2 elements on the second, etc.
            // For certain parallel layouts this range may not be well defined. 
            //

            size_type beginb, endb;
            PETSc_session::check_nonzero_error(PETSc::VecGetOwnershipRange(_b, &beginb, &endb),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::vectors_ownership_range: cannot get the solver's vector (scalar) ownership range.");

            size_type beginx, endx;
            PETSc_session::check_nonzero_error(PETSc::VecGetOwnershipRange(_x, &beginx, &endx),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::vectors_ownership_range: cannot get the solver's vector (scalar) ownership range.");

            if ((beginx != beginb) || (endx != endb)) {
                std::runtime_error excp("naiveDG::Linear_square_nonsymmetric_sparse_system::vectors_ownership_range: the ranges for the right-hand side "
                    "and solution vectors differ. Something must be wrong, since the system is square.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            return std::make_tuple(beginx, endx);

        }

        template<std::size_t BlockSize_ = block_size,
                 typename std::enable_if_t<(BlockSize_ > 1)>* = nullptr>
        std::tuple<size_type, size_type> vectors_ownership_block_range() const
        {
            //
            // Returns the range of block-indices [begin, end) owned by this processor, assuming that the vectors are
            // laid out with the first n1 elements on the first processor, next n2 elements on the second, etc.
            // For certain parallel layouts this range may not be well defined. 
            //

#ifdef _MSC_VER
            size_type begin, end;
            std::tie(begin, end)
#else
            const auto [begin, end]
#endif
                = vectors_ownership_scalar_range();

            return std::make_tuple(static_cast<size_type>(begin / block_size), static_cast<size_type>(end / block_size));

        }


        const_chunk_type read_local_rhs_as_chunk()
        {
            //
            // Returns a contiguous C-style array holding the system's right-hand-side vector's local values,
            // only for reading. The user MUST call restore_local_rhs_chunk with the output of this function
            // after using it.
            //

            return read_local_vector_as_chunk(_b);

        }

        void restore_read_local_rhs_as_chunk(const_chunk_type chunk)
        {
            //
            // The matching call one NEEDS to make after using the pointer provided by read_local_rhs_chunk.
            //

            restore_read_local_vector_as_chunk(_b, chunk);

        }

        chunk_type write_local_rhs_as_chunk()
        {
            //
            // Returns a contiguous C-style array holding the system's right-hand-side vector's local values,
            // only for writing. The user MUST call restore_write_local_rhs_as_chunk with the output of this function
            // after using it.
            //

            return write_local_vector_as_chunk(_b);

        }

        void restore_write_local_rhs_as_chunk(chunk_type chunk)
        {
            //
            // The matching call one NEEDS to make after using the pointer provided by write_local_rhs_as_chunk.
            //
            // NOTE: this call must be COLLECTIVE!
            //

            restore_write_local_vector_as_chunk(_b, chunk);

        }

        scalar_type rhs_norm(PETSc::NormType norm_type = PETSc::NormType::NORM_2) const
        {
            //
            // Returns the norm of the system's rhs vector (NORM_1 = sumabs, NORM_2 = sqrt(sumsqr), NORM_INFINITY = maxabs).
            //
            // NOTE: this call must be COLLECTIVE, and only works if we've ASSEMBLED the vector!
            //


            return vector_norm(_b, norm_type);

        }

        std::array<scalar_type, 2> rhs_norm1_and_norm2() const
        {
            //
            // Returns the norm1 and norm2 of the system's rhs vector in an array { norm1, norm2 }.
            //

            return vector_norm1_and_norm2(_b);

        }

        void fill_rhs(scalar_type value)
        {
            //
            // Sets all rhs vector's entries to value.
            //

            PETSc_session::check_nonzero_error(PETSc::VecSet(_b, value),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::fill_rhs: cannot fill the system's right-hand-side vector with a single scalar value.");
        }

        void scale_rhs(scalar_type value)
        {
            //
            // Multiplies all rhs vector's entries by value.
            //

            PETSc_session::check_nonzero_error(PETSc::VecScale(_b, value),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::scale_rhs: cannot multiply the system's right-hand-side vector by a single scalar value.");
        }

        void shift_rhs(scalar_type value)
        {
            //
            // Adds value to all rhs vector's entries.
            //

            PETSc_session::check_nonzero_error(PETSc::VecShift(_b, value),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::shift_rhs: cannot add a single scalar value to the system's right-hand-side vector.");
        }

        void set_rhs_value(scalar_type value,
                           size_type global_row,
                           PETSc::InsertMode insert_mode = PETSc::InsertMode::INSERT_VALUES)
        {
            //
            // Sets a single entry of the rhs vector. insert_mode can be INSERT_VALUES or ADD_VALUES.
            //

            PETSc_session::check_nonzero_error(PETSc::VecSetValue(_b, global_row, value, insert_mode),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::set_rhs_value: cannot set an entry of the system's right-hand-side vector.");

        }

        void set_rhs_values(const_chunk_type values_chunk,
                            size_type num_global_rows,
                            const size_type *global_rows_begin,
                            PETSc::InsertMode insert_mode = PETSc::InsertMode::INSERT_VALUES)
        {
            //
            // Sets values for the rhs vector. insert_mode can be INSERT_VALUES or ADD_VALUES.
            //

            PETSc_session::check_nonzero_error(PETSc::VecSetValues(_b, num_global_rows, const_cast<size_type *>(global_rows_begin),
                                                    const_cast<chunk_type>(values_chunk), insert_mode),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::set_rhs_values: cannot set the system's right-hand-side vector's values.");

        }

        template<std::size_t BlockSize_ = block_size,
                 typename std::enable_if_t<(BlockSize_ > 1)>* = nullptr>
        void set_rhs_values_blocked(const_chunk_type values_chunk,
                                    size_type num_global_block_rows,
                                    const size_type *global_block_rows_begin,
                                    PETSc::InsertMode insert_mode = PETSc::InsertMode::INSERT_VALUES)
        {
            //
            // Sets block values for the rhs vector. insert_mode can be INSERT_VALUES or ADD_VALUES.
            //

            PETSc_session::check_nonzero_error(PETSc::VecSetValuesBlocked(_b, num_global_block_rows, const_cast<size_type *>(global_block_rows_begin),
                                                           const_cast<chunk_type>(values_chunk), insert_mode),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::set_rhs_values_blocked: cannot set the system's vector's block values.");
        }


        const_chunk_type read_local_solution_as_chunk()
        {
            //
            // Returns a contiguous C-style array holding the system's solution vector's local values, only for reading.
            // The user MUST call restore_local_solution_chunk with the output of this function after using it.
            //

            return read_local_vector_as_chunk(_x);

        }

        void restore_read_local_solution_as_chunk(const_chunk_type chunk)
        {
            //
            // The matching call one NEEDS to make after using the pointer provided by read_local_solution_chunk.
            //

            restore_read_local_vector_as_chunk(_x, chunk);

        }

        chunk_type write_local_solution_as_chunk()
        {
            //
            // Returns a contiguous C-style array holding the system's solution vector's local values,
            // only for writing. The user MUST call restore_write_local_solution_as_chunk with the output
            // of this function after using it.
            //

            return write_local_vector_as_chunk(_x);

        }

        void restore_write_local_solution_as_chunk(chunk_type chunk)
        {
            //
            // The matching call one NEEDS to make after using the pointer provided by write_local_solution_as_chunk.
            //
            // NOTE: this call must be COLLECTIVE!
            //

            restore_write_local_vector_as_chunk(_x, chunk);

        }

        scalar_type solution_norm(PETSc::NormType norm_type = PETSc::NormType::NORM_2) const
        {
            //
            // Returns the norm of the system's solution vector (NORM_1 = sumabs, NORM_2 = sqrt(sumsqr), NORM_INFINITY = maxabs).
            //
            // NOTE: this call must be COLLECTIVE!
            //


            return vector_norm(_x, norm_type);

        }

        std::array<scalar_type, 2> solution_norm1_and_norm2() const
        {
            //
            // Returns the norm1 and norm2 of the system's solution vector in an array { norm1, norm2 }.
            //
            // NOTE: this call must be COLLECTIVE!
            //

            return vector_norm1_and_norm2(_x);

        }


        void assemble_matrix(matrix_assembly_type masst = matrix_assembly_type::MAT_FINAL_ASSEMBLY)
        {
            //
            // Performs the matrix's assembly needed after setting the values, before calling solve.
            //

            PETSc_session::check_nonzero_error(PETSc::MatAssemblyBegin(_A, masst),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::assemble_matrix: cannot begin the system's matrix assembly.");
            PETSc_session::check_nonzero_error(PETSc::MatAssemblyEnd(_A, masst),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::assemble_matrix: cannot end the system's matrix assembly.");
        }

        void assemble_rhs()
        {
            //
            // Performs the right-hand-side vector's assembly needed after setting the values, before calling solve.
            //

            PETSc_session::check_nonzero_error(PETSc::VecAssemblyBegin(_b),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::assemble_rhs: cannot begin the system's vector assembly.");
            PETSc_session::check_nonzero_error(PETSc::VecAssemblyEnd(_b),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::assemble_rhs: cannot end the system's vector assembly.");
        }

        void assemble(matrix_assembly_type masst = matrix_assembly_type::MAT_FINAL_ASSEMBLY)
        {
            //
            // Performs the assemblies that are needed after setting the values, before one calls solve.
            // Like calling "assemble_matrix(); assemble_rhs();"
            //

            PETSc_session::check_nonzero_error(PETSc::MatAssemblyBegin(_A, masst),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::assemble: cannot begin the system's matrix assembly.");
            PETSc_session::check_nonzero_error(PETSc::VecAssemblyBegin(_b),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::assemble: cannot begin the system's vector assembly.");
            PETSc_session::check_nonzero_error(PETSc::MatAssemblyEnd(_A, masst),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::assemble: cannot end the system's matrix assembly.");
            PETSc_session::check_nonzero_error(PETSc::VecAssemblyEnd(_b),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::assemble: cannot end the system's vector assembly.");

        }


        std::tuple<bool, std::size_t> solve(scalar_type absolute_tolerance = default_value,
                                            scalar_type relative_tolerance = default_value,
                                            size_type maximum_iterations = default_value,
                                            scalar_type divergence_tolerance = default_value)
        {
            //
            // Attempts to solve the system. Returns [converged, num_iterations].
            // The assemble member function MUST be called before calling solve, after setting the
            // system's matrix's and vector's values. Inputs:
            //
            // * absolute_tolerance: absolute convergence tolerance absolute size of the (possibly preconditioned) residual norm.
            // * relative_tolerance: relative convergence tolerance, relative decrease in the (possibly preconditioned) residual norm.
            // * maximum_iterations: maximum number of iterations to use.
            // * divergence_tolerance: divergence tolerance, amount (possibly preconditioned) residual norm can increase before KSPConvergedDefault() concludes that the method is diverging
            //
            // NOTE: from the PETSc manual:
            //
            //          -> convergence is detected at iteration k if: norm2(r_k) < max(relative_tolerance * norm2(b), absolute_tolerance), with r_k = b - A * x_k.
            //          -> divergence is detected at iteration k if: norm2(r_k) > divergence_tolerance * norm2(b).
            //          -> the defaults are relative_tolerance = 1e-5, absolute_tolerance = 1e-50, divergence_tolerance = 1e5, and maximum_iterations = 1e4.
            //

            // set tolerances
            PETSc_session::check_nonzero_error(PETSc::KSPSetTolerances(_ksp, relative_tolerance, absolute_tolerance, divergence_tolerance, maximum_iterations),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::solve: unable to set the system's solver's tolerances.");

            // attempt to solve the system x = A * b.
            PETSc_session::check_nonzero_error(PETSc::KSPSolve(_ksp, _b, _x),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::solve: cannot solve system.");

            // get the stop reason
            // reason > 0: converged
            // reason < 0: diverged
            // reason = 0: we called KSPGetConvergedReason while KSPSolve is still ongoing
            PETSc::KSPConvergedReason reason;
            PETSc_session::check_nonzero_error(PETSc::KSPGetConvergedReason(_ksp, &reason),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::solve: cannot get the convergence reason.");

            // get the number of iterations
            PETSc::PetscInt niters;
            PETSc_session::check_nonzero_error(PETSc::KSPGetIterationNumber(_ksp, &niters),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::solve: cannot get the number of iterations.");

            return std::make_tuple(static_cast<size_type>(reason) > 0, static_cast<std::size_t>(niters));

        }

        scalar_type residual_norm2() const
        {
            //
            // Returns the norm of the residual associated to the iterative solution (PETSc uses NORM_2 for the residual).
            //
            // NOTE: non-collective.
            //

            PETSc::PetscReal rnorm;
            PETSc_session::check_nonzero_error(PETSc::KSPGetResidualNorm(_ksp, &rnorm),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::residual_norm2: cannot get the solver's residual norm.");
            return rnorm;

        }


        void copy_matrix_diagonal_to_rhs_vector()
        {
            //
            // Copies the diagonal of the matrix onto the system's right-hand-side
            // vector.
            //
            // NOTE: only works on assembled matrices, so this routine must
            // be called after assemble_matrix (or assemble).
            //

            copy_matrix_diagonal_to_vector(_b);

        }

        void copy_matrix_diagonal_to_solution_vector()
        {
            //
            // Copies the diagonal of the matrix onto the system's solution
            // vector.
            //
            // NOTE: only works on assembled matrices, so this routine must
            // be called after assemble_matrix (or assemble).
            //

            copy_matrix_diagonal_to_vector(_x);

        }

        void copy_matrix_diagonal_to_vector(vector_type v) const
        {
            //
            // Copies the diagonal of the matrix onto the input vector.
            //
            // NOTE: only works on assembled matrices, so this routine must
            // be called after assemble.
            //

            PETSc_session::check_nonzero_error(PETSc::MatGetDiagonal(_A, v),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::copy_matrix_diagonal_to_vector: cannot copy the system's matrix diagonal onto the input vector.");
        }


        void to_ascii(const std::string &matrix_filename,
                      const std::string &rhs_filename,
                      const std::string &solution_filename,
                      PETSc::PetscViewerFormat matrix_format = PETSc::PetscViewerFormat::PETSC_VIEWER_ASCII_MATLAB, // PETSc::PetscViewerFormat::PETSC_VIEWER_ASCII_DENSE
                      PETSc::PetscViewerFormat rhs_format = PETSc::PetscViewerFormat::PETSC_VIEWER_ASCII_MATLAB, // PETSc::PetscViewerFormat::PETSC_VIEWER_ASCII_INDEX
                      PETSc::PetscViewerFormat solution_format = PETSc::PetscViewerFormat::PETSC_VIEWER_ASCII_MATLAB, // PETSc::PetscViewerFormat::PETSC_VIEWER_ASCII_INDEX
                      bool already_assembled = false)
        {
            //
            // Prints the system's matrix and vector (when filenames are not empty) to an ascii file, with the specified PETSc format.
            //

            // necessary
            if (!already_assembled) {
                assemble();
            }

            // matrix
            if (!matrix_filename.empty()) {
                PETSc::PetscViewer lab;
                PETSc::PetscViewerASCIIOpen(PETSc_session::get().comm(), matrix_filename.c_str(), &lab);
                PETSc::PetscViewerPushFormat(lab, matrix_format);

                PETSc::MatView(matrix(), lab);

            }

            // rhs vector
            if (!rhs_filename.empty()) {
                PETSc::PetscViewer lab;
                PETSc::PetscViewerASCIIOpen(PETSc_session::get().comm(), rhs_filename.c_str(), &lab);
                PETSc::PetscViewerPushFormat(lab, rhs_format);

                PETSc::VecView(rhs(), lab);

            }

            // solution vector
            if (!solution_filename.empty()) {
                PETSc::PetscViewer lab;
                PETSc::PetscViewerASCIIOpen(PETSc_session::get().comm(), solution_filename.c_str(), &lab);
                PETSc::PetscViewerPushFormat(lab, solution_format);

                PETSc::VecView(solution(), lab);

            }

        }


        bool built() const
        {
            //
            // Returns true if the system is built, false otherwise.
            //

            // we just need to check that the matrix exists, everything else
            // comes automatically after it...
            return _A != nullptr;

        }


        void destroy() noexcept(false)
        {
            //
            // Destroys storage, if any.
            //

            if (built()) {
                PETSc_session::check_nonzero_error(PETSc::KSPDestroy(&_ksp),
                    "naiveDG::Linear_square_nonsymmetric_sparse_system::destroy: cannot destroy the system's solver context.");
                _ksp = nullptr;

                PETSc_session::check_nonzero_error(PETSc::VecDestroy(&_x),
                    "naiveDG::Linear_square_nonsymmetric_sparse_system::destroy: cannot destroy the system's solution vector.");
                _x = nullptr;

                PETSc_session::check_nonzero_error(PETSc::VecDestroy(&_b),
                    "naiveDG::Linear_square_nonsymmetric_sparse_system::destroy: cannot destroy the system's right-hand-side vector.");
                _b = nullptr;

                PETSc_session::check_nonzero_error(PETSc::MatDestroy(&_A),
                    "naiveDG::Linear_square_nonsymmetric_sparse_system::destroy: cannot destroy the system's matrix.");
                _A = nullptr;

            }

        }

        ~Linear_square_nonsymmetric_sparse_system()
        {
            destroy();
        }


        //
        // Some static utilities so that the user can avoid calling PETSc directly
        //

        static scalar_type vector_norm(vector_type v, PETSc::NormType norm_type)
        {
            //
            // Returns the norm of the system's vector (NORM_1 = sumabs, NORM_2 = sqrt(sumsqr), NORM_INFINITY = maxabs).
            //
            // NOTE: this call must be COLLECTIVE, and only works if we've ASSEMBLED the vector!
            //

            PETSc::PetscReal vnorm;
            PETSc_session::check_nonzero_error(PETSc::VecNorm(v, norm_type, &vnorm),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::vector_norm: cannot get the system's vector norm.");
            return vnorm;

        }

        static std::array<scalar_type, 2> vector_norm1_and_norm2(vector_type v)
        {
            //
            // Returns the norm1 and norm2 of the system's vector in an array { norm1, norm2 }.
            //
            // NOTE: this call must be COLLECTIVE, and only works if we've ASSEMBLED the vector!
            //

            PETSc::PetscReal vnorm[2];
            PETSc_session::check_nonzero_error(PETSc::VecNorm(v, PETSc::NormType::NORM_1_AND_2, vnorm),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::vector_norm1_and_norm2: cannot get the system's vector norm.");
            return std::array<scalar_type, 2>{ vnorm[0], vnorm[1] };

        }


        static const_chunk_type read_local_vector_as_chunk(vector_type v)
        {
            //
            // Returns a contiguous C-style array holding the system's vector's local values, only for reading.
            // The user MUST call restore_local_vector_chunk with the output of this function after using it.
            //

            const_chunk_type chunk;
            PETSc_session::check_nonzero_error(PETSc::VecGetArrayRead(v, &chunk),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::read_local_vector_as_chunk: cannot get a handle to the system's local vector, for reading.");
            return chunk;
        }

        static void restore_read_local_vector_as_chunk(vector_type v, const_chunk_type chunk)
        {
            //
            // The matching call one NEEDS to make after using the pointer provided by read_local_vector_as_chunk.
            //

            PETSc_session::check_nonzero_error(PETSc::VecRestoreArrayRead(v, &chunk),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::restore_read_local_vector_as_chunk: cannot restore (read) the handle to the system's local vector.");
        }


        static chunk_type write_local_vector_as_chunk(vector_type v)
        {
            //
            // Returns a contiguous C-style array holding the system's vector's local values, only for writing.
            // The user MUST call restore_local_vector_chunk with the output of this function after using it.
            //

            chunk_type chunk;
            PETSc_session::check_nonzero_error(PETSc::VecGetArrayWrite(v, &chunk),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::write_local_vector_as_chunk: cannot get a handle to the system's local vector, for writing.");
            return chunk;
        }

        static void restore_write_local_vector_as_chunk(vector_type v, chunk_type chunk)
        {
            //
            // The matching call one NEEDS to make after using the pointer provided by write_local_vector_as_chunk.
            //

            PETSc_session::check_nonzero_error(PETSc::VecRestoreArrayWrite(v, &chunk),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::restore_write_local_vector_as_chunk: cannot restore (write) the handle to the system's local vector.");
        }


        static vector_type duplicate_vector(vector_type v)
        {
            //
            // Duplicates the input vector.
            //
            // NOTE: logically collective on v.
            //

            vector_type ret;
            PETSc_session::check_nonzero_error(PETSc::VecDuplicate(v, &ret),
                "naiveDG::Linear_square_nonsymmetric_sparse_system::duplicate_vector: cannot duplicate the input vector.");

            return ret;

        }

        static void destroy_vector(vector_type v)
        {
            //
            // Destroys the input vector, if necessary.
            //

            if (v != nullptr) {
                PETSc_session::check_nonzero_error(PETSc::VecDestroy(&v),
                    "naiveDG::Linear_square_nonsymmetric_sparse_system::destroy_vector: cannot destroy the input vector.");
            }

        }


    private:

        // linear system: A * x = b
        matrix_type _A{ nullptr };    // system's matrix
        vector_type _b{ nullptr };    // system's right-hand-side vector
        vector_type _x{ nullptr };    // system's solution vector
        solver_handle_type _ksp{ nullptr };  // system's solver (Krylov-subspace)


    };


}


#endif
