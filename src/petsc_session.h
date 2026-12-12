#ifndef _NAIVEDG_PETSC_SESSION_H_
#define _NAIVEDG_PETSC_SESSION_H_


#ifdef _MPI
#include "tr7/mpi/mpi_process.h"
#endif


//
// Defines the PETSc_session singleton class, in charge of calling PetscInitialize and PetscFinalize
// at the start and end of our program. It also provides error checking and the communicators PETSc
// can use. It also defines the PETSc namespace to include PETSc's routines in a clean way.
//


namespace PETSc
{
    // disable some warnings that don't depend on me
#if defined(__GNUC__) || defined (__GUNG__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-parameter"
#endif

    
    // our PETSc installation is configured --with-cxx=0, we need these #defines
    // for everything to work
#define PETSC_CXX_INLINE inline
#define PETSC_FUNCTION_NAME_CXX __func__
#define PETSC_CXX_RESTRICT __restrict

    // the PETSc retards redefine all of the MPI functions as macros (see petsclog.h)... wtf
#define PETSC_HAVE_BROKEN_RECURSIVE_MACRO 1


#include "petscksp.h"

#ifdef _MSC_VER
    // disable some Visual Studio warnings that don't depend on me...
#pragma warning(push)
#pragma warning(disable : 4100)
#endif

#include "petsc/private/matimpl.h"

#ifdef _MSC_VER
#pragma warning(pop)
#endif


    // macro cleanup
#undef PETSC_CXX_INLINE
#undef PETSC_FUNCTION_NAME_CXX
#undef PETSC_CXX_RESTRICT
#undef PETSC_HAVE_BROKEN_RECURSIVE_MACRO


#if defined(__GNUC__) || defined(__GNUG__)
#pragma GCC diagnostic pop
#endif

}


namespace naiveDG
{
    class PETSc_session
    {
    public:

        // the first call to get() initializes the session, subsequent calls are only accessors and should
        // be done without arguments
        static const PETSc_session& get(int argc = 0, char *argv[] = nullptr)
        {
            static PETSc_session session(argc, argv);
            return session;
        }


#ifdef _MPI
        static auto comm() { return PETSc::PETSC_COMM_WORLD; }
#else
        static constexpr auto comm() { return PETSC_COMM_SELF; }
#endif


        static void check_nonzero_error(PETSc::PetscErrorCode ierr, const std::string &msg) noexcept (false)
        {
            constexpr PETSc::PetscInt PETSc_success = 0;

            if (ierr != PETSc_success) {
                std::runtime_error excp(msg + " PETSc error code: " + std::to_string(ierr) + '.');
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

        }


        PETSc_session(const PETSc_session&) = delete;
        void operator=(const PETSc_session&) = delete;

        ~PETSc_session()
        {
            check_nonzero_error(PETSc::PetscFinalize(),
                "naiveDG::PETSc_session::~PETSc_session: cannot finalize PETSc.");
        }


    private:

        PETSc_session(int argc, char *argv[]) noexcept(false)
        {
#ifdef _MPI
            int mpi_initialized;
            MPI_Initialized_(&mpi_initialized);
            if (!mpi_initialized) {
                std::runtime_error excp("naiveDG::PETSc_session::PETSc_session: MPI_process must be constructed before this object.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            PETSc::PETSC_COMM_WORLD = MPI_process::get().comm();
#endif
            check_nonzero_error(PETSc::PetscInitialize(&argc, &argv, nullptr, nullptr),
                "naiveDG::PETSc_session::PETSc_session: cannot initialize PETSc.");

        }


    };


}


#endif
