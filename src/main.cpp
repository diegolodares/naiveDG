//#include "rans_sa/sa_paper.h"
//#include "rans_sst/sst_tests.h"
//#include "threed/case_launcher.h"

#include <array>
double TIME_SCALING{ 1. };
std::array<double, 6u> STATES_SCALING{ 1., 1., 1., 1., 1., 1. };

#include "immersed_boundaries/ibvp.h"
#include "immersed_boundaries/ib_test.h"
//#include "immersed_boundaries/vib.h"
//#include "immersed_boundaries/cib.h"


void main_startup(int argc, char *argv[]);
void main_end();


int main(int argc, char *argv[])
{
    //
    // naiveDG program.
    //

    using namespace naiveDG;


    // start the program
    main_startup(argc, argv);


// to debug the MPI version in Visual Studio via "Attach to process"
//#if defined(_MPI) && defined(_MSC_VER)
//    Console_logger::get() << "click to debug...";
//    if (MPI_process::get().master()) {
//        std::cin.get();
//    }
//#endif


//    //
//    // Manusol test (SA)
//    //
//
//    const auto tbegin = Timer::start();
//    const auto cbrmeshsize_min = 4u;
//    const auto cbrmeshsize_max = 10u;
//    const auto polydeg_min = 2u;
//    const auto polydeg_max = 9u;
//    Simulator::time_options topts;
//    topts.start_time = 0.;
//    topts.stop_time = 0.1;
//    topts.sample_time = 1e-7;
//    const std::size_t cout_ticks = 10000;
//    compressible_RANS::sweep_SA_manusoltest(cbrmeshsize_min, cbrmeshsize_max,
//                                            polydeg_min, polydeg_max,
//                                            topts,
//                                            { "std" }, "L2_error_summary_Standard.dat", cout_ticks);
//    auto telapsed = Timer::stop(tbegin);
//    Console_logger::get() << "total elapsed time = " << telapsed << std::endl;


//#ifdef ENTROPY_STABILITY_ANALYSIS
//    //
//    // Thermodynamic entropy stability analysis (SA with Chandra -> EC),
//    // kinetic energy stability analysis (SA with Piro -> KEP)
//    //
//
//    const auto pf = Paramfile(std::string{ argv[1] });
//
//    Simulator::time_options topts;
//    pf.try_get("stop_tick", topts.stop_tick);
//    pf.try_get("stop_time", topts.stop_time);
//    pf.try_get("sample_time", topts.sample_time);
//    if (pf.contains("cfl")) topts.cfl_diffusion = topts.cfl_advection = pf.get<scalar>("cfl");
//    if (pf.contains("cfl_advection")) topts.cfl_advection = pf.get<scalar>("cfl_advection");
//    if (pf.contains("cfl_diffusion")) topts.cfl_diffusion = pf.get<scalar>("cfl_diffusion");
//
//    auto analysis = std::string{ "EC" }; // "EC", "KEP"
//    pf.try_get("analysis", analysis);
//
//    compressible_RANS::perform_SA_mathematical_entropy_stability_analysis(analysis,
//                                                                          pf.get<bool>("random_IC_test"),
//                                                                          pf.get<bool>("use_std_DG"),
//                                                                          topts,
//                                                                          pf.get<std::size_t>("cout_ticks"),
//                                                                          pf.get<std::size_t>("monitor_write_ticks"),
//                                                                          pf.get<std::size_t>("cbrmeshsize"),
//                                                                          pf.get<std::size_t>("polydeg"),
//                                                                          pf.get<long int>("random_IC_seed"),
//                                                                          pf.get<std::array<scalar, 2>>("density_IC_limits"),
//                                                                          pf.get<std::array<scalar, 2>>("velocity_IC_limits"),
//                                                                          pf.get<std::array<scalar, 2>>("temperature_IC_limits"),
//                                                                          pf.get<std::array<scalar, 2>>("nu_tilde_IC_limits"),
//                                                                          pf.get<double>("Reynolds"),
//                                                                          pf.get<double>("Prandtl"));
//
//#endif


//    //
//    // Manusol test (SST).
//    //
//
//    const auto pf = Paramfile(std::string{ argv[1] });
//
//    const auto tbegin = Timer::start();
//    const auto cbrmeshsize_min = pf.get<std::size_t>("cbrmeshsize_min");
//    const auto cbrmeshsize_max = pf.get<std::size_t>("cbrmeshsize_max");
//    const auto polydeg_min = pf.get<std::size_t>("polydeg_min");
//    const auto polydeg_max = pf.get<std::size_t>("polydeg_max");
//
//    Simulator::time_options topts;
//    topts.start_time = pf.get<scalar>("start_time");
//    topts.stop_time = pf.get<scalar>("stop_time");
//    topts.sample_time = pf.get<scalar>("sample_time");
//    const auto cout_ticks = pf.get<std::size_t>("cout_ticks");
//    const auto forms = pf.get<std::vector<std::string>>("forms");
//    const auto outfilename = pf.get<std::string>("outfilename");
//    compressible_RANS::sweep_SST_manusoltest(cbrmeshsize_min, cbrmeshsize_max,
//                                             polydeg_min, polydeg_max,
//                                             topts,
//                                             forms, outfilename, cout_ticks);
//    auto telapsed = Timer::stop(tbegin);
//    Console_logger::get() << "total elapsed time = " << telapsed << std::endl;


//#ifdef VIB
    //
    // VIB test...
    //

    if (argc < 2) {
        throw std::runtime_error("BAD NUMBER OF ARGUMENTS!");
    }

    Paramfile pf(std::string{ argv[1] });

    std::vector<scalar> STATES_SCALING_;
    pf.try_get("STATES_SCALING", STATES_SCALING_);
    pf.try_get("TIME_SCALING", TIME_SCALING);

#ifdef _MPI
    if (MPI_process::get().master()) {
#endif
        if (STATES_SCALING_.size() == 6u) {
            std::cout << "STATES_SCALING = "
                      << ", " << STATES_SCALING_[0]
                      << ", " << STATES_SCALING_[1]
                      << ", " << STATES_SCALING_[2]
                      << ", " << STATES_SCALING_[3]
                      << ", " << STATES_SCALING_[4]
                      << ", " << STATES_SCALING_[5]
                      << std::endl;
            for (auto i = 0u; i < 6u; ++i) {
                STATES_SCALING[i] = STATES_SCALING_[i];
            }
        }
        std::cout << "TIME_SCALING = " << TIME_SCALING << std::endl;
#ifdef _MPI
    }
#endif

    bool ib = false;
    pf.try_get("ib", ib);
    if (ib) {
        testIB(std::string{ argv[1] });
    }
    else {
        testIBVP(std::string{ argv[1] });
    }

//#endif


//    //
//    // Regular case.
//    //
//
//    Case_launcher::launch(Paramfile(std::string{ argv[1] }));


    // end the program
    main_end();

}


//
// "main" helper functions.
//

void main_startup(int argc, char *argv[])
{
    //
    // Starts the program, setting up our singletons.
    //

    using namespace naiveDG;


    // initialize MPI
#if defined(_MPI) && !defined(_MPI_STUBS)
    MPI_process::get(MPI_COMM_WORLD, argc, argv);
#elif defined(_MPI)
    MPI_process::get(0);
#endif


    // initialize the console logger
    Console_logger::get(&std::cout);


    // initialize PETSc
    PETSc_session::get(argc, argv);


    // the program takes ONE argument
    const auto nargin = argc - 1;
    if (nargin < 1) {
        std::runtime_error excp("naiveDG::main_startup: the program takes ONE argument at least.");
        std::cerr << excp.what() << std::endl;
        throw excp;
    }

}


void main_end()
{
    //
    // Ends the program (only important in Windows).
    //

    using namespace naiveDG;


#ifdef _MSC_VER
    Console_logger::get() << std::endl;
    Console_logger::get() << "end..." << std::endl;

#ifdef _MPI
    if (MPI_process::get().master()) {
#endif
        std::cin.get();
#ifdef _MPI
    }
#endif

#endif

}
