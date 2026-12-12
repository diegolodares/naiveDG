#ifndef _NAIVEDG_SOLVERS_H_
#define _NAIVEDG_SOLVERS_H_
#pragma once


#include "console_logger.h"
#include "ode.h"


//
// Defines ODE solvers:
//
//  * Solver: abstract base class. Serves as a solver factory.
//  * Explicit_Euler: applies the explicit Euler method to an ODE object. Inherits from Solver.
//  * Explicit_Runge_Kutta: applies an explicit Runge-Kutta method to an ODE object. Inherits from Solver.
//  * Adams_Bashford: applies an explicit Adams-Bashford method to an ODE object. Inherits from Solver.
//  * LSERK: applies a low-storage explicit Runge-Kutta method to an ODE object. Inherits from Solver.
//  * Steady_state_implicit_Euler: applies a steady-state solver based on the linearized implicit Euler scheme. Inherits from Solver.
//
// We also define an enum "solveropts" to label the selected solver.
//


namespace naiveDG
{
    enum_class solveropts
    {
        // forward Euler
        Euler = 0u,

        // explicit Runge-Kutta
        Heun,
        BogSha,
        RK4,
        Tsit4,
        DOPRI4,
        Tsit5,
        DOPRI5,
        DOPRI7,
        DOPRI8,

        // Adams-Bashford
        AB2,
        AB3,
        AB4,
        AB5,

        // low-storage explicit Runge-Kutta
        LSERK3,
        LSERK4,

        // steady-state implicit Euler solver
        steady_state_implicit_Euler

    };


    template<typename StateType>
    class Solver
    {
    protected:

        Solver() = default;

        int _num_states;


    public:

        using state_type = StateType;


        static std::unique_ptr<Solver> make(solveropts solver_id);

        std::size_t num_states() const { return static_cast<std::size_t>(_num_states); }


        virtual ~Solver() = default;

        virtual void prepare(std::size_t num_states, const ODE<state_type> &f) = 0;

        virtual void step(ODE<state_type> &f, scalar t, scalar sample_time) = 0;

        virtual solveropts id() const = 0;
        virtual int order() const = 0;
        virtual std::string name() const = 0;
        virtual std::string family() const = 0;
        virtual int num_evaluations() const = 0;

    };


    template<typename StateType>
    class Explicit_Euler final : public Solver<StateType>
    {
    public:

        using base_type = Solver<StateType>;
        using typename base_type::state_type;


        void prepare(std::size_t num_states, const ODE<state_type> &) override
        {
            this->_num_states = static_cast<int>(num_states);
        }


        void step(ODE<state_type> &f, scalar t, scalar sample_time) override
        {
            const auto &fdot = f(t);
            auto s = f.pull_states();

#pragma omp parallel for schedule(static)
            for (int i = 0; i < this->_num_states; ++i) {
                s[i] += sample_time * fdot[i];
            }

            f.push_states(std::move(s), t + sample_time);

        }


        solveropts id() const override { return solveropts::Euler; }

        int order() const override { return 1; }

        std::string name() const override { return "Forward Euler"; }

        std::string family() const override { return "Forward Euler"; }

        int num_evaluations() const override { return 1; }


    };


#ifdef _MSC_VER
    // disable Visual Studio 2015 useless
    // warning ("'const' static/global data initialized with compiler generated default constructor fills the object with zeros")
#pragma warning(push)
#pragma warning(disable : 4268)
#endif


    template<typename StateType,
             solveropts solver_id>
    class Explicit_Runge_Kutta final : public Solver<StateType>
    {
    public:

        using base_type = Solver<StateType>;
        using typename base_type::state_type;


        void prepare(std::size_t num_states, const ODE<state_type>&) override
        {
            this->_num_states = static_cast<int>(num_states);

            _k.resize(parameters.nEvals * num_states);

        }

        void step(ODE<state_type> &f, scalar t, scalar sample_time) override
        {

            // k(0, :) = f(t)'
            const auto &fdot = f(t);
#pragma omp parallel for schedule(static)
            for (auto i = 0; i < this->_num_states; ++i) {
                _k[i * parameters.nEvals] = fdot[i];
            }

            // copy x0
            auto x_major = f.states();

            for (auto e = 1; e < static_cast<int>(parameters.nEvals); ++e) {

                const auto t_minor{ t + parameters.cButcher[e - 1] * sample_time };
                const auto rmaj{ (e + 1) * (e - 2) / 2 + 1 };

                // x = x0 + dt * k(0:e - 1, :)' * a_rowMaj(rmaj:rmaj + e - 1)
                auto s = f.pull_states();
#pragma omp parallel for schedule(static)
                for (auto i = 0; i < this->_num_states; ++i) {
                    const auto col = i * parameters.nEvals;
                    for (auto j = 0; j < e; ++j) {
                        s[i] = x_major[i] + parameters.aButcher_rowMaj[j + rmaj] * _k[j + col] * sample_time;
                    }
                }
                f.push_states(std::move(s), t_minor);

                // k(e, :) = f(t)'
                f(t_minor);
#pragma omp parallel for schedule(static)
                for (int i = 0; i < this->_num_states; ++i) {
                    _k[e + i * parameters.nEvals] = fdot[i];
                }

            }

            // x = x0 + dt * k' * b
#pragma omp parallel for schedule(static)
            for (auto i = 0; i < this->_num_states; ++i) {
                const auto col = i * parameters.nEvals;
                for (auto j = 0u; j < std::tuple_size<decltype(parameters.bButcher)>::value; ++j) {
                    x_major[i] += parameters.bButcher[j] * _k[j + col] * sample_time;
                }
            }
            f.push_states(std::move(x_major), t + sample_time);

        }

        constexpr const std::vector<state_type>& k() const
        {
            // needed by multistep solvers (like Adams_Bashford) whose
            // startup method is set to "ERK_support"
            return _k;
        }


    private:

        std::vector<state_type> _k;

        template<solveropts S, typename = void>
        struct Parameters {};

        template<solveropts s_id>
        struct Parameters<s_id,
                          std::void_t<std::enable_if_t<s_id == solveropts::Heun>>>
        {
            static constexpr const char name[] = "Heun\'s method";
            static constexpr const char family[] = "Runge-Kutta";

            static constexpr std::array<scalar, 1> aButcher_rowMaj{ 1. }; // size 1
            static constexpr std::array<scalar, 2> bButcher{ 1. / 2., 1. / 2. }; // size 2
            static constexpr std::array<scalar, 1> cButcher{ 1. }; // size 1

            static constexpr int order{ 2 };
            static constexpr int nEvals{ 2 };
            static constexpr int nStages{ 2 };
            static constexpr bool FSAL{ false };
        };

        template<solveropts s_id>
        struct Parameters<s_id,
                          std::void_t<std::enable_if_t<s_id == solveropts::BogSha>>>
        {
            static constexpr const char name[] = "Bogacki-Shampine RK3";
            static constexpr const char family[] = "Explicit Runge-Kutta";

            static constexpr std::array<scalar, 3> aButcher_rowMaj{ 1. / 2., 0., 3. / 4. }; // size 3
            static constexpr std::array<scalar, 3> bButcher{ 2. / 9., 1. / 3., 4. / 9. }; // size 3
            static constexpr std::array<scalar, 3> cButcher{ 1. / 2., 3. / 4., 1. }; // size 3

            static constexpr int order{ 3 };
            static constexpr int nEvals{ 3 };
            static constexpr int nStages{ 3 };
            static constexpr bool FSAL{ true };
        };

        template<solveropts s_id>
        struct Parameters<s_id,
                          std::void_t<std::enable_if_t<s_id == solveropts::RK4>>>
        {
            static constexpr const char name[] = "Classic Runge-Kutta";
            static constexpr const char family[] = "Explicit Runge-Kutta";

            static constexpr std::array<scalar, 6> aButcher_rowMaj{ 1. / 2., 0., 1. / 2., 0., 0., 1. }; // size 6
            static constexpr std::array<scalar, 4> bButcher{ 1. / 6., 1. / 3., 1. / 3., 1. / 6. }; // size 4
            static constexpr std::array<scalar, 3> cButcher{ 1. / 2., 1. / 2., 1. }; // size 3

            static constexpr int order{ 4 };
            static constexpr int nEvals{ 4 };
            static constexpr int nStages{ 4 };
            static constexpr bool FSAL{ false };
        };


        template<solveropts s_id>
        struct Parameters<s_id,
                          std::void_t<std::enable_if_t<s_id == solveropts::DOPRI4>>>
        {
            static constexpr const char name[] = "Dormand-Prince RK4";
            static constexpr const char family[] = "Explicit Runge-Kutta";

            static constexpr std::array<scalar, 21> aButcher_rowMaj{ 1. / 5.,
                3. / 40.,        9. / 40.,
                44. / 45.,      -56. / 15.,       32. / 9.,
                19372. / 6561., -25360. / 2187., 64448. / 6561., -212. / 729.,
                9017. / 3168.,     -355. / 33., 46732. / 5247.,    49. / 176., -5103. / 18656.,
                35. / 384.,                0.,   500. / 1113.,   125. / 192.,  -2187. / 6784., 11. / 84. }; // size 21
            static constexpr std::array<scalar, 7> bButcher{ 5179. / 57600., 0., 7571. / 16695., 393. / 640., -92097. / 339200., 187. / 2100., 1. / 40. }; // size 7
            static constexpr std::array<scalar, 6> cButcher{ 1. / 5., 3. / 10., 4. / 5., 8. / 9., 1., 1. }; // size 6

            static constexpr int order{ 4 };
            static constexpr int nEvals{ 7 };
            static constexpr int nStages{ 7 };
            static constexpr bool FSAL{ false };
        };

        template<solveropts s_id>
        struct Parameters<s_id,
                          std::void_t<std::enable_if_t<s_id == solveropts::Tsit4>>>
        {
            static constexpr const char name[] = "Ch. Tsitouras RK4";
            static constexpr const char family[] = "Explicit Runge-Kutta";

            static constexpr std::array<scalar, 21> aButcher_rowMaj{ 161. / 1000.,
                -.8480655492356988544426874250230774675121177393430391537369234245294192976164141156943e-2,
                .3354806554923569885444268742502307746751211773934303915373692342452941929761641411569,
                2.897153057105493432130432594192938764924887287701866490314866693455023795137503079289,
                -6.359448489975074843148159912383825625952700647415626703305928850207288721235210244366,
                4.362295432869581411017727318190886861027813359713760212991062156752264926097707165077,
                5.325864828439256604428877920840511317836476253097040101202360397727981648835607691791,
                -11.74888356406282787774717033978577296188744178259862899288666928009020615663593781589,
                7.495539342889836208304604784564358155658679161518186721010132816213648793440552049753,
                -.9249506636175524925650207933207191611349983406029535244034750452930469056411389539635e-1,
                5.861455442946420028659251486982647890394337666164814434818157239052507339770711679748,
                -12.92096931784710929170611868178335939541780751955743459166312250439928519268343184452,
                8.159367898576158643180400794539253485181918321135053305748355423955009222648673734986,
                -.7158497328140099722453054252582973869127213147363544882721139659546372402303777878835e-1,
                -.2826905039406838290900305721271224146717633626879770007617876201276764571291579142206e-1,
                .9646076681806522951816731316512876333711995238157997181903319145764851595234062815396e-1,
                1. / 100.,
                .4798896504144995747752495322905965199130404621990332488332634944254542060153074523509,
                1.379008574103741893192274821856872770756462643091360525934940067397245698027561293331,
                -3.290069515436080679901047585711363850115683290894936158531296799594813811049925401677,
                2.324710524099773982415355918398765796109060233222962411944060046314465391054716027841 }; // size 21
                                                                                                          //const vector bButcher{ -1.780011052225771443378550607539534775944678804333659557637450799792588061629796e-03,
                                                                                                          //    - 8.164344596567469032236360633546862401862537590159047610940604670770447527463931e-04,
                                                                                                          //    7.880878010261996010314727672526304238628733777103128603258129604952959142646516e-03,
                                                                                                          //    - 1.44711007173262907537165147972635116720922712343167677619514233896760819649515e-01,
                                                                                                          //    5.823571654525552250199376106520421794260781239567387797673045438803694038950012e-01,
                                                                                                          //    - 4.580821059291869466616365188325542974428047279788398179474684434732070620889539e-01,
                                                                                                          //    1. / 66. };  // size 7
            static constexpr std::array<scalar, 7> bButcher{ .9468075576583945807478876255758922856117527357724631226139574065785592789071067303271e-1,
                .9183565540343253096776363936645313759813746240984095238905939532922955247253608687270e-2,
                .4877705284247615707855642599631228241516691959761363774365216240304071651579571959813,
                1.234297566930478985655109673884237654035539930748192848315425833500484878378061439761,
                -2.707712349983525454881109975059321670689605166938197378763992255714444407154902012702,
                1.866628418170587035753719399566211498666255505244122593996591602841258328965767580089,
                1. / 66. };  // size 7

            static constexpr std::array<scalar, 6> cButcher{ 161. / 1000.,
                327. / 1000.,
                9. / 10.,
                .9800255409045096857298102862870245954942137979563024768854764293221195950761080302604,
                1.,
                1. }; // size 6

            static constexpr int order{ 4 };
            static constexpr int nEvals{ 7 };
            static constexpr int nStages{ 7 };
            static constexpr bool FSAL{ false };
        };

        template<solveropts s_id>
        struct Parameters<s_id,
                          std::void_t<std::enable_if_t<s_id == solveropts::DOPRI5>>>
        {
            static constexpr const char name[] = "Dormand-Prince RK5";
            static constexpr const char family[] = "Explicit Runge-Kutta";

            static constexpr std::array<scalar, 15> aButcher_rowMaj{ 1. / 5.,
                3. / 40.,        9. / 40.,
                44. / 45.,      -56. / 15.,       32. / 9.,
                19372. / 6561., -25360. / 2187., 64448. / 6561., -212. / 729.,
                9017. / 3168.,     -355. / 33., 46732. / 5247.,   49. / 176., -5103. / 18656. }; // size 15
            static constexpr std::array<scalar, 6> bButcher{ 35. / 384., 0.,   500. / 1113.,   125. / 192.,  -2187. / 6784., 11. / 84. }; // size 6
            static constexpr std::array<scalar, 5> cButcher{ 1. / 5., 3. / 10., 4. / 5., 8. / 9., 1. }; // size 5

            static constexpr int order{ 5 };
            static constexpr int nEvals{ 6 };
            static constexpr int nStages{ 7 };
            static constexpr bool FSAL{ true };
        };

        template<solveropts s_id>
        struct Parameters<s_id,
                          std::void_t<std::enable_if_t<s_id == solveropts::Tsit5>>>
        {
            static constexpr const char name[] = "Ch. Tsitouras RK5";
            static constexpr const char family[] = "Explicit Runge-Kutta";

            static constexpr std::array<scalar, 15> aButcher_rowMaj{ 161. / 1000.,
                -.8480655492356988544426874250230774675121177393430391537369234245294192976164141156943e-2,
                .3354806554923569885444268742502307746751211773934303915373692342452941929761641411569,
                2.897153057105493432130432594192938764924887287701866490314866693455023795137503079289,
                -6.359448489975074843148159912383825625952700647415626703305928850207288721235210244366,
                4.362295432869581411017727318190886861027813359713760212991062156752264926097707165077,
                5.325864828439256604428877920840511317836476253097040101202360397727981648835607691791,
                -11.74888356406282787774717033978577296188744178259862899288666928009020615663593781589,
                7.495539342889836208304604784564358155658679161518186721010132816213648793440552049753,
                -.9249506636175524925650207933207191611349983406029535244034750452930469056411389539635e-1,
                5.861455442946420028659251486982647890394337666164814434818157239052507339770711679748,
                -12.92096931784710929170611868178335939541780751955743459166312250439928519268343184452,
                8.159367898576158643180400794539253485181918321135053305748355423955009222648673734986,
                -.7158497328140099722453054252582973869127213147363544882721139659546372402303777878835e-1,
                -.2826905039406838290900305721271224146717633626879770007617876201276764571291579142206e-1 }; // size 15
            static constexpr std::array<scalar, 6> bButcher{ .9646076681806522951816731316512876333711995238157997181903319145764851595234062815396e-1,
                1. / 100.,
                .4798896504144995747752495322905965199130404621990332488332634944254542060153074523509,
                1.379008574103741893192274821856872770756462643091360525934940067397245698027561293331,
                -3.290069515436080679901047585711363850115683290894936158531296799594813811049925401677,
                2.324710524099773982415355918398765796109060233222962411944060046314465391054716027841 }; // size 6
            static constexpr std::array<scalar, 5> cButcher{ 161. / 1000.,
                327. / 1000.,
                9. / 10.,
                .9800255409045096857298102862870245954942137979563024768854764293221195950761080302604,
                1. }; // size 5

            static constexpr int order{ 5 };
            static constexpr int nEvals{ 6 };
            static constexpr int nStages{ 7 };
            static constexpr bool FSAL{ true };
        };

        template<solveropts s_id>
        struct Parameters<s_id,
                          std::void_t<std::enable_if_t<s_id == solveropts::DOPRI7>>>
        {
            static constexpr const char name[] = "Dormand-Prince RK7";
            static constexpr const char family[] = "Explicit Runge-Kutta";

            static constexpr std::array<scalar, 67> aButcher_rowMaj{ 5.5555555555555552471602709374565165489912033081054687500e-02,
                2.0833333333333332176851016015461937058717012405395507813e-02,
                6.2500000000000000000000000000000000000000000000000000000e-02,
                3.1250000000000000000000000000000000000000000000000000000e-02,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                9.3750000000000000000000000000000000000000000000000000000e-02,
                3.1250000000000000000000000000000000000000000000000000000e-01,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                -1.1718750000000000000000000000000000000000000000000000000e+00,
                1.1718750000000000000000000000000000000000000000000000000e+00,
                3.7499999999999998612221219218554324470460414886474609375e-02,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                1.8750000000000000000000000000000000000000000000000000000e-01,
                1.4999999999999999444888487687421729788184165954589843750e-01,
                4.7910137111111111840600074174290057271718978881835937500e-02,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                1.1224871277777777323070296233709086664021015167236328125e-01,
                -2.5505673777777779220876652743754675611853599548339843750e-02,
                1.2846823888888888112735919833085063146427273750305175781e-02,
                1.6917989787292281311792407905159052461385726928710937500e-02,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                3.8784827848604319644465476812911219894886016845703125000e-01,
                3.5977369851500330677485095520751201547682285308837890625e-02,
                1.9697021421566607290998263124492950737476348876953125000e-01,
                -1.7271385234050184998011445713927969336509704589843750000e-01,
                6.9095753359192296771951191658445168286561965942382812500e-02,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                -6.3424797672885413479804128655814565718173980712890625000e-01,
                -1.6119757522460409493447741624549962580204010009765625000e-01,
                1.3865030945882525492685033441375708207488059997558593750e-01,
                9.4092861403575622780692810920299962162971496582031250000e-01,
                2.1163632648194397045671166779357008635997772216796875000e-01,
                1.8355699683904536101408666581846773624420166015625000000e-01,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                -2.4687680843155925813903195376042276620864868164062500000e+00,
                -2.9128688781630046600312766713614109903573989868164062500e-01,
                -2.6473020233117379451659445521727320738136768341064453125e-02,
                2.8478387641928004647695615858538076281547546386718750000e+00,
                2.8138733146984978850113634507579263299703598022460937500e-01,
                1.2374489986331464741464714052199269644916057586669921875e-01,
                -1.2154248173958881462652925620204769074916839599609375000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                1.6672608665945769956806543632410466670989990234375000000e+01,
                9.1574182841681805999911603066720999777317047119140625000e-01,
                -6.0566058043574715341605951834935694932937622070312500000e+00,
                -1.6003573594156176085334664094261825084686279296875000000e+01,
                1.4849303086297663156756243552081286907196044921875000000e+01,
                -1.3371575735289850328513239219319075345993041992187500000e+01,
                5.1341826481796379866295865213032811880111694335937500000e+00,
                2.5886091643826431019093092800176236778497695922851562500e-01,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                -4.7744857854892055470941159001085907220840454101562500000e+00,
                -4.3509301377703252233786201941256877034902572631835937500e-01,
                -3.0494833320722416480919036985142156481742858886718750000e+00,
                5.5779200399360995277220354182645678520202636718750000000e+00,
                6.1558315898610400651591589848976582288742065429687500000e+00,
                -5.0621045867369378612465879996307194232940673828125000000e+00,
                2.1939261731806793953580836387118324637413024902343750000e+00,
                1.3462799865933494647407542288419790565967559814453125000e-01,
                8.2242759962650746619061692399554885923862457275390625000e-01 }; // size 67
            static constexpr std::array<scalar, 12> bButcher{ 2.9553213676353495831250484116026200354099273681640625000e-02,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                -8.2860627648779705545223350782180204987525939941406250000e-01,
                3.1124090005111831880313388865033630281686782836914062500e-01,
                2.4673451905998868838310045248363167047500610351562500000e+00,
                -2.5469416518419087935853895032778382301330566406250000000e+00,
                1.4435485836767751877118826087098568677902221679687500000e+00,
                7.9415595881127301614021973819035338237881660461425781250e-02,
                4.4444444444444446140618509843989158980548381805419921875e-02 }; // size 12
            static constexpr std::array<scalar, 11> cButcher{ 5.5555555555555552471602709374565165489912033081054687500e-02,
                8.3333333333333328707404064061847748234868049621582031250e-02,
                1.2500000000000000000000000000000000000000000000000000000e-01,
                3.1250000000000000000000000000000000000000000000000000000e-01,
                3.7500000000000000000000000000000000000000000000000000000e-01,
                1.4749999999999999222843882762390421703457832336425781250e-01,
                4.6500000000000002442490654175344388931989669799804687500e-01,
                5.6486545138225952022992260026512667536735534667968750000e-01,
                6.5000000000000002220446049250313080847263336181640625000e-01,
                9.2465627764050450920763069007080048322677612304687500000e-01,
                1.0000000000000000000000000000000000000000000000000000000e+00 }; // size 11

            static constexpr int order{ 7 };
            static constexpr int nEvals{ 12 };
            static constexpr int nStages{ 13 };
            static constexpr bool FSAL{ false };
        };

        template<solveropts s_id>
        struct Parameters<s_id,
                          std::void_t<std::enable_if_t<s_id == solveropts::DOPRI8>>>
        {
            static constexpr const char name[] = "Dormand-Prince RK8";
            static constexpr const char family[] = "Explicit Runge-Kutta";

            static constexpr std::array<scalar, 78> aButcher_rowMaj{ 5.5555555555555552471602709374565165489912033081054687500e-02,
                2.0833333333333332176851016015461937058717012405395507813e-02,
                6.2500000000000000000000000000000000000000000000000000000e-02,
                3.1250000000000000000000000000000000000000000000000000000e-02,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                9.3750000000000000000000000000000000000000000000000000000e-02,
                3.1250000000000000000000000000000000000000000000000000000e-01,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                -1.1718750000000000000000000000000000000000000000000000000e+00,
                1.1718750000000000000000000000000000000000000000000000000e+00,
                3.7499999999999998612221219218554324470460414886474609375e-02,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                1.8750000000000000000000000000000000000000000000000000000e-01,
                1.4999999999999999444888487687421729788184165954589843750e-01,
                4.7910137111111111840600074174290057271718978881835937500e-02,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                1.1224871277777777323070296233709086664021015167236328125e-01,
                -2.5505673777777779220876652743754675611853599548339843750e-02,
                1.2846823888888888112735919833085063146427273750305175781e-02,
                1.6917989787292281311792407905159052461385726928710937500e-02,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                3.8784827848604319644465476812911219894886016845703125000e-01,
                3.5977369851500330677485095520751201547682285308837890625e-02,
                1.9697021421566607290998263124492950737476348876953125000e-01,
                -1.7271385234050184998011445713927969336509704589843750000e-01,
                6.9095753359192296771951191658445168286561965942382812500e-02,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                -6.3424797672885413479804128655814565718173980712890625000e-01,
                -1.6119757522460409493447741624549962580204010009765625000e-01,
                1.3865030945882525492685033441375708207488059997558593750e-01,
                9.4092861403575622780692810920299962162971496582031250000e-01,
                2.1163632648194397045671166779357008635997772216796875000e-01,
                1.8355699683904536101408666581846773624420166015625000000e-01,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                -2.4687680843155925813903195376042276620864868164062500000e+00,
                -2.9128688781630046600312766713614109903573989868164062500e-01,
                -2.6473020233117379451659445521727320738136768341064453125e-02,
                2.8478387641928004647695615858538076281547546386718750000e+00,
                2.8138733146984978850113634507579263299703598022460937500e-01,
                1.2374489986331464741464714052199269644916057586669921875e-01,
                -1.2154248173958881462652925620204769074916839599609375000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                1.6672608665945769956806543632410466670989990234375000000e+01,
                9.1574182841681805999911603066720999777317047119140625000e-01,
                -6.0566058043574715341605951834935694932937622070312500000e+00,
                -1.6003573594156176085334664094261825084686279296875000000e+01,
                1.4849303086297663156756243552081286907196044921875000000e+01,
                -1.3371575735289850328513239219319075345993041992187500000e+01,
                5.1341826481796379866295865213032811880111694335937500000e+00,
                2.5886091643826431019093092800176236778497695922851562500e-01,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                -4.7744857854892055470941159001085907220840454101562500000e+00,
                -4.3509301377703252233786201941256877034902572631835937500e-01,
                -3.0494833320722416480919036985142156481742858886718750000e+00,
                5.5779200399360995277220354182645678520202636718750000000e+00,
                6.1558315898610400651591589848976582288742065429687500000e+00,
                -5.0621045867369378612465879996307194232940673828125000000e+00,
                2.1939261731806793953580836387118324637413024902343750000e+00,
                1.3462799865933494647407542288419790565967559814453125000e-01,
                8.2242759962650746619061692399554885923862457275390625000e-01,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                -1.1658673257277662571596010820940136909484863281250000000e+01,
                -7.5762211669093615373782313326955772936344146728515625000e-01,
                7.1397358815958156252889921233872883021831512451171875000e-01,
                1.2075774986890056794663905748166143894195556640625000000e+01,
                -2.1276591139204028557685433042934164404869079589843750000e+00,
                1.9901662070489554157148859303561039268970489501953125000e+00,
                -2.3428647154404030894525590156263206154108047485351562500e-01,
                1.7589857770794226077271105168620124459266662597656250000e-01,
                0.0000000000000000000000000000000000000000000000000000000e+00 }; // size 78
            static constexpr std::array<scalar, 13> bButcher{ 4.1747491141530250480240482602312113158404827117919921875e-02,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                0.0000000000000000000000000000000000000000000000000000000e+00,
                -5.5452328611239311284553110681372345425188541412353515625e-02,
                2.3931280720118011662300716579920845106244087219238281250e-01,
                7.0351066940344297861997802101541310548782348632812500000e-01,
                -7.5975961381446088793722992704715579748153686523437500000e-01,
                6.6056303092228629836313302803318947553634643554687500000e-01,
                1.5818748251012335059861868558073183521628379821777343750e-01,
                -2.3810953875286280934098215311678359284996986389160156250e-01,
                2.5000000000000000000000000000000000000000000000000000000e-01 }; // size 13
            static constexpr std::array<scalar, 12> cButcher{ 5.5555555555555552471602709374565165489912033081054687500e-02,
                8.3333333333333328707404064061847748234868049621582031250e-02,
                1.2500000000000000000000000000000000000000000000000000000e-01,
                3.1250000000000000000000000000000000000000000000000000000e-01,
                3.7500000000000000000000000000000000000000000000000000000e-01,
                1.4749999999999999222843882762390421703457832336425781250e-01,
                4.6500000000000002442490654175344388931989669799804687500e-01,
                5.6486545138225952022992260026512667536735534667968750000e-01,
                6.5000000000000002220446049250313080847263336181640625000e-01,
                9.2465627764050450920763069007080048322677612304687500000e-01,
                1.0000000000000000000000000000000000000000000000000000000e+00,
                1.0000000000000000000000000000000000000000000000000000000e+00 }; // size 12

            static constexpr int order{ 8 };
            static constexpr int nEvals{ 13 };
            static constexpr int nStages{ 13 };
            static constexpr bool FSAL{ false };
        };

        static constexpr Parameters<solver_id> parameters{};


    public:

        solveropts id() const override { return solver_id; }

        int order() const override { return parameters.order; }

        std::string name() const override { return parameters.name; }

        std::string family() const override { return parameters.family; }

        int num_evaluations() const override { return parameters.nEvals; }


    };


    template<typename StateType,
             solveropts solver_id>
    class Adams_Bashford final : public Solver<StateType>
    {
    public:

        using base_type = Solver<StateType>;
        using typename base_type::state_type;


        void prepare(std::size_t num_states, const ODE<state_type>&) override
        {
            this->_num_states = static_cast<int>(num_states);

            startup_count = 1;
            k.resize(parameters.order * num_states);

        }


        void step(ODE<state_type> &f, scalar t, scalar sample_time) override
        {
            if (startup_count == parameters.order) {

                // for i = 0:order - 1, k(i - 1, :) = k(i)
                // k(order - 1, :) = fdot
                const auto &fdot = f(t);
#pragma omp parallel for schedule(static)
                for (auto j = 0; j < this->_num_states; ++j) {
                    const auto col = parameters.order * j;
                    for (auto i = 0u; i < parameters.order - 1; ++i) {
                        const auto ij = i + col;
                        k[ij] = k[ij + 1];
                    }
                    const auto lastrow = parameters.order - 1 + col;
                    k[lastrow] = fdot[j];
                }

                // x = x0 + dt * k' * b
                auto s = f.pull_states();
#pragma omp parallel for schedule(static)
                for (auto i = 0; i < this->_num_states; ++i) {
                    const auto col = i * parameters.order;
                    for (auto j = 0u; j < parameters.order; ++j) {
                        s[i] += parameters.bCoeffs[j] * k[j + col] * sample_time;
                    }
                }
                f.push_states(std::move(s), t + sample_time);

            }
            else {
                startup(f, t, sample_time);
                ++startup_count;

            }

        }


    private:

        template<typename, solveropts>
        friend class Adams_Bashford; // for the startup


        std::vector<state_type> k;
        std::size_t startup_count;


        enum_class startup_methods
        {
            ERK_support = 0u,          // startup through an explicit Runge-Kutta solver of the same order
            ForwardEuler_support,      // startup through an explicit Euler solver
            ABspawning_support         // startup through Adams-Bashford solvers of increasing order
        };


        // decide a startup method here
        static constexpr startup_methods startup_method{ startup_methods::ERK_support };


        void startup(ODE<state_type> &f, scalar t, scalar sample_time)
        {
            switch (startup_method) {
            case startup_methods::ERK_support:
                rk_integrate(f, t, sample_time);
                break;
            case startup_methods::ForwardEuler_support:
                Euler_integrate(f, t, sample_time);
                break;
            case startup_methods::ABspawning_support:
                abspawning_integrate(f, t, sample_time);
                break;
            }

        }

        void Euler_integrate(ODE<state_type> &f, scalar t, scalar sample_time)
        {
            const auto &fdot = f(t);
            auto s = f.pull_states();
#pragma omp parallel for schedule(static)
            for (int i = 0; i < this->_num_states; ++i) {
                s[i] += sample_time * fdot[i];
                k[i * parameters.order + startup_count] = fdot[i];
            }
            f.push_states(std::move(s), t + sample_time);
        }

        void rk_integrate(ODE<state_type> &f, scalar t, scalar sample_time)
        {

#define _RKTEMP_INVOKE(_SOLVER) auto rktemp{ Explicit_Runge_Kutta<state_type, _SOLVER>() }; \
                                rktemp.prepare(this->_num_states, f); \
                                rktemp.step(f, t, sample_time); \
                                const auto &rk_k = rktemp.k(); \
                                const auto rk_n = rktemp.num_evaluations();

#define _COPYK for (auto j = 0; j < this->_num_states; ++j) { \
                    k[j * parameters.order + startup_count] = rk_k[j * rk_n]; \
               }

            switch (parameters.order) {
            case 2: {
                _RKTEMP_INVOKE(solveropts::Heun)
#pragma omp parallel for schedule(static)
                _COPYK
                break;
            }
            case 3: {
                _RKTEMP_INVOKE(solveropts::BogSha)
#pragma omp parallel for schedule(static)
                _COPYK
                break;
            }
            case 4: {
                _RKTEMP_INVOKE(solveropts::RK4)
#pragma omp parallel for schedule(static)
                _COPYK
                break;
            }
            case 5: {
                _RKTEMP_INVOKE(solveropts::DOPRI5)
#pragma omp parallel for schedule(static)
                _COPYK
                break;
            }
            default:
                std::logic_error excp("naiveDG::Adams_Bashford: should never get here!");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

#undef _RKTEMP_INVOKE
#undef _COPYK

        }

        void abspawning_integrate(ODE<state_type> &f, scalar t, scalar sample_time)
        {

#define _ABTEMP_INVOKE(_SOLVER) auto abtemp{ Adams_Bashford<state_type, _SOLVER>() }; \
                                abtemp.prepare(this->_num_states, f); \
                                abtemp.startup_count = startup_count; \
                                const auto sm1 = startup_count - 1;

#define _GETMYK for (auto j = 0; j < this->_num_states; ++j) { \
                    for (auto i = 1u; i <= startup_count - 1; ++i) { \
                        abtemp.k[j * startup_count + i] = k[j * parameters.order + i]; \
                    } \
                }

#define _COPYK for (auto j = 0; j < this->_num_states; ++j) { \
                   k[startup_count + parameters.order * j] = abtemp.k[j * startup_count + sm1]; \
               }

                switch (startup_count) {
                case 1:
                    Euler_integrate(f, t, sample_time);
                    break;
                case 2: {
                    _ABTEMP_INVOKE(solveropts::AB2)
#pragma omp parallel for schedule(static)
                    _GETMYK
                    abtemp.step(f, t, sample_time);
#pragma omp parallel for schedule(static)
                    _COPYK
                    break;
                }
                case 3: {
                    _ABTEMP_INVOKE(solveropts::AB3)
#pragma omp parallel for schedule(static)
                    _GETMYK
                    abtemp.step(f, t, sample_time);
#pragma omp parallel for schedule(static)
                    _COPYK
                    break;
                }
                case 4: {
                    _ABTEMP_INVOKE(solveropts::AB4)
#pragma omp parallel for schedule(static)
                    _GETMYK
                    abtemp.step(f, t, sample_time);
#pragma omp parallel for schedule(static)
                    _COPYK
                    break;
                }
                default:
                    std::logic_error excp("naiveDG::Adams_Bashford: should never get here!");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

#undef _ABTEMP_INVOKE
#undef _GETMYK
#undef _COPYK

        }


        template<solveropts S, typename = void>
        struct Parameters {};

        template<solveropts s_id>
        struct Parameters<s_id,
                          std::void_t<std::enable_if_t<s_id == solveropts::AB2>>>
        {

            static constexpr const char name[] = "Second order Adams Bashford";
            static constexpr const char family[] = "Adams Bashford (Explicit Adams)";

            static constexpr std::array<scalar, 2> bCoeffs{ -1. / 2., 3. / 2. }; // size 2

            static constexpr int order{ 2 };

        };

        template<solveropts s_id>
        struct Parameters<s_id,
                          std::void_t<std::enable_if_t<s_id == solveropts::AB3>>>
        {

            static constexpr const char name[] = "Third order Adams Bashford";
            static constexpr const char family[] = "Adams Bashford (Explicit Adams)";

            static constexpr std::array<scalar, 3> bCoeffs{ 5. / 12., -4. / 3., 23. / 12. }; // size 3

            static constexpr int order{ 3 };

        };

        template<solveropts s_id>
        struct Parameters<s_id,
                          std::void_t<std::enable_if_t<s_id == solveropts::AB4>>>
        {

            static constexpr const char name[] = "Fourth order Adams Bashford";
            static constexpr const char family[] = "Adams Bashford (Explicit Adams)";

            static constexpr std::array<scalar, 4> bCoeffs{ -3. / 8., 37. / 24., -59. / 24., 55. / 24. }; // size 4

            static constexpr int order{ 4 };

        };

        template<solveropts s_id>
        struct Parameters<s_id,
                          std::void_t<std::enable_if_t<s_id == solveropts::AB5>>>
        {

            static constexpr const char name[] = "Fifth order Adams Bashford";
            static constexpr const char family[] = "Adams Bashford (Explicit Adams)";

            static constexpr std::array<scalar, 5> bCoeffs{ 251. / 720., -637. / 360., 109. / 30., -1387. / 360., 1901. / 720. }; // size 5

            static constexpr int order{ 5 };

        };

        static constexpr Parameters<solver_id> parameters{};


    public:

        solveropts id() const override { return solver_id; }

        int order() const override { return parameters.order; }

        std::string name() const override { return parameters.name; }

        std::string family() const override { return parameters.family; }

        int num_evaluations() const override { return parameters.order; }


    };


    template<typename StateType,
             solveropts solver_id>
    class LSERK final : public Solver<StateType>
    {
        //
        // Low-storage explicit Runge Kutta
        //

    public:

        using base_type = Solver<StateType>;
        using typename base_type::state_type;


        void prepare(std::size_t num_states, const ODE<state_type> &) override
        {
            this->_num_states = static_cast<int>(num_states);
            k.resize(num_states);
        }

        void step(ODE<state_type> &f, scalar t, scalar sample_time) override
        {
            const auto &fdot = f(t);
#pragma omp parallel for schedule(static)
            for (auto i = 0; i < this->_num_states; ++i) {
                k[i] = fdot[i];
            }

            for (auto e = 0u; e < std::tuple_size<decltype(parameters.cButcher)>::value; ++e) {

                const auto t_minor{ t + sample_time * parameters.cButcher[e] };

                // x = x + dt * b_e * k;
                auto s = f.pull_states();
#pragma omp parallel for schedule(static)
                for (int i = 0; i < this->_num_states; ++i) {
                    s[i] += sample_time * parameters.bButcher[e] * k[i];
                }
                f.push_states(std::move(s), t_minor);

                // k = a_e * k + f(t_minor)
                f(t_minor);
#pragma omp parallel for schedule(static)
                for (int i = 0; i < this->_num_states; ++i) {
                    k[i] = parameters.aButcher[e] * k[i] + fdot[i];
                }

            }

            // x = x + dt * b_last * k;
            auto s = f.pull_states();
#pragma omp parallel for schedule(static)
            for (int i = 0; i < this->_num_states; ++i) {
                s[i] += sample_time * std::get<std::tuple_size<decltype(parameters.bButcher)>::value - 1>(parameters.bButcher) * k[i];
            }
            f.push_states(std::move(s), t + sample_time);


        };


    private:

        std::vector<state_type> k;

        template<solveropts S, typename = void>
        struct Parameters {};

        template<solveropts s_id>
        struct Parameters<s_id,
                          std::void_t<std::enable_if_t<s_id == solveropts::LSERK3>>>
        {
            static constexpr const char name[] = "Williamson's 3rd order Low-Storage Runge-Kutta";
            static constexpr const char family[] = "Low-Storage Runge-Kutta";

            static constexpr std::array<scalar, 2> aButcher{ -5. / 9., -153. / 128. };
            static constexpr std::array<scalar, 3> bButcher{ 1. / 3., 15. / 16., 8. / 15. };
            static constexpr std::array<scalar, 2> cButcher{ 1. / 3., 3. / 4. };

            static constexpr int order{ 3 };
            static constexpr int nEvals{ 3 };
            static constexpr int nStages{ 3 };

        };

        template<solveropts s_id>
        struct Parameters<s_id,
                          std::void_t<std::enable_if_t<s_id == solveropts::LSERK4>>>
        {
            static constexpr const char name[] = "Williamson's 4th order Low-Storage Runge-Kutta";
            static constexpr const char family[] = "Low-Storage Runge-Kutta";

            static constexpr std::array<scalar, 4> aButcher{ -567301805773. / 1357537059087., -2404267990393. / 2016746695238., -3550918686646. / 2091501179385., -1275806237668. / 842570457699. };
            static constexpr std::array<scalar, 5> bButcher{ 1432997174477. / 9575080441755., 5161836677717. / 13612068292357., 1720146321549. / 2090206949498., 3134564353537. / 4481467310338., 2277821191437. / 14882151754819. };
            static constexpr std::array<scalar, 4> cButcher{ 1432997174477. / 9575080441755., 2526269341429. / 6820363962896., 2006345519317. / 3224310063776., 2802321613138. / 2924317926251. };

            static constexpr int order{ 4 };
            static constexpr int nEvals{ 5 };
            static constexpr int nStages{ 5 };

        };

        static constexpr Parameters<solver_id> parameters{};


    public:

        solveropts id() const override { return solver_id; }

        int order() const override { return parameters.order; }

        std::string name() const override { return parameters.name; }

        std::string family() const override { return parameters.family; }

        int num_evaluations() const override { return parameters.nEvals; }


    };



#ifdef _MSC_VER
#pragma warning(pop)
#endif


    template<typename StateType>
    class Steady_state_implicit_Euler final : public Solver<StateType>
    {
        //
        // Linearized implicit Euler for steady state solutions. Also known as
        // "linearly implicit (Rosenbrock-type) Runge-Kutta scheme of order 1".
        // Employs the "pseudo-transient continuation" technique, this means that
        // the steady equations are solved including a time-derivative term that
        // represents a pseudo-temporal evolution. The timestep will be increased
        // until approximating the limit (dt -> inf) in which the method becomes
        // equivalent to Newton's method for the steady system (the equations with
        // d(states)/dt == 0). This strategy alleviates the stiffness that the steady
        // problem shows when trying to solve it "as is" just applying Newton's method.
        //
        // In "pseudo-transient continuation", to solve the steady state problem:
        //
        //      R(q) = 0,
        //
        // we take the unsteady version,
        //
        //      dq/dt - R(q) = 0,
        //
        // apply the implicit (nonlinear) Euler formula,
        //
        //      q_{n + 1} = q_{n} + dt * R_{n + 1},
        //      R_{n + 1} = R(q_{n + 1})
        //
        // linearize and take only one iteration with seed q_n,
        //
        //      (I / dt - J_n) * Dq = R_n,
        //      J_n                 = (dR/dq)_n,
        //
        // solve this linear problem for Dq inexactly (up to a certain relative tolerance,
        // such that norm(linsolve_residual) < rtol * norm(R_n)), update the state with
        // q_{n + 1} = q_n + (Dq * damping_factor), and keep repeating with an updated
        // dt parameter. Normally, the dt is recalculated via a CFL evolution law, for
        // example, the law
        //
        //      CFL = min(CFL_initial / f^{beta}, CFL_max),
        //      f   = max(maxabs(R_n) / maxabs(R_0), norm2(R_n) / norm2(R_0)),
        //
        // with CFL_initial, CFL_max and beta being user parameters, is known as the SER
        // (switched evolution relaxation) law.
        //

    public:

        using base_type = Solver<StateType>;
        using typename base_type::state_type;

        using linear_system_type = typename ODE<state_type>::linear_system_type;
        using linear_system_size_type = typename linear_system_type::size_type;
        using linear_system_vector_type = typename linear_system_type::vector_type;
        using array_type = typename state_type::base_type;


        // determines if the ODE object we'll solve owns the rhs array of the linear
        // system (so that we do not need to set its values here).
        // See Hexamesh::define_numjac_linear_system, at "meshes.h".
        static constexpr bool ode_owns_rhs_array = std::is_same<scalar, typename linear_system_type::scalar_type>::value;


        void parameters(scalar min_linsolve_relative_tolerance,
                        scalar max_linsolve_relative_tolerance,
                        bool update_linsolve_relative_tolerance,
                        scalar linsolve_absolute_tolerance,
                        std::size_t max_linsolve_iters,
                        const std::vector<scalar> &linsolve_damping_factor,
                        bool local_timestepping,
                        bool recycle_jacobian,
                        bool recycle_preconditioner,
                        bool reject_failed_recycled_steps,
                        scalar min_convergence_factor_to_recycle_jacobian,
                        bool residual_smoothing) noexcept(false)
        {
            //
            // Sets the parameters of the linear solver.
            //

            // tolerances
            if (min_linsolve_relative_tolerance > max_linsolve_relative_tolerance) {
                std::runtime_error excp("naiveDG::Steady_state_implicit_Euler::parameters: the linear solver's minimum relative tolerance cannot be greater "
                    "than the maximum one.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
            if (linsolve_absolute_tolerance < 0.) {
                std::runtime_error excp("naiveDG::Steady_state_implicit_Euler::parameters: the linear solver's absolute tolerance cannot be negative.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            _min_linsolve_rtol = min_linsolve_relative_tolerance;
            _actual_rtol = _min_linsolve_rtol;
            _max_linsolve_rtol = max_linsolve_relative_tolerance;
            _update_linsolve_rtol = update_linsolve_relative_tolerance;

            _linsolve_atol = linsolve_absolute_tolerance;
            _max_linsolve_iters = static_cast<linear_system_size_type>(max_linsolve_iters);

            // we can have a different damping factor per state variable
            if (linsolve_damping_factor.size() == 1u) {
                _linsolve_damping_factor = linsolve_damping_factor[0];
            }
            else {
                std::copy_n(linsolve_damping_factor.cbegin(),
                            std::min(linsolve_damping_factor.size(), array_type::size),
                            _linsolve_damping_factor.begin());
            }


            // timestepping mode
            _global_timestepping = !local_timestepping;


            // jacobian recycling
            _recycle_jacobian = recycle_jacobian;
            if (_recycle_jacobian) {
                _recycle_preconditioner = recycle_preconditioner;
                _reject_failed_recycled_steps = reject_failed_recycled_steps;
                _min_convergence_factor_to_recycle_jacobian = min_convergence_factor_to_recycle_jacobian;
            }


            // residual smoothing method
            _residual_smoothing = residual_smoothing;

        }


        void prepare(std::size_t num_states, const ODE<state_type> &f) override
        {
            // store the number of states AS SCALARS
            this->_num_states = static_cast<int>(num_states * state_type::size);

            // get the linear system associated to the ODE
            _linsys = f.define_associated_linear_system();

            if (_recycle_jacobian) {
                _cost_prev = std::numeric_limits<scalar>::min();
                _jacobian_prev_was_recycled = false;

                if (!_global_timestepping) {
                    // we need an extra vector to store the previous timesteps, which will
                    // allow us to retrieve the jacobian after its been shifted. Its size is
                    // equal to the number of entries in the matrix diagonal, thus, equal to
                    // the solution vector's size.
                    _inv_sample_times_prev = linear_system_type::duplicate_vector(_linsys.solution());
                }

            }

            if (_update_linsolve_rtol) {
                _linsolve_iters_prev = std::numeric_limits<std::size_t>::max();
            }

        }


        void step(ODE<state_type> &f, scalar t, scalar sample_time) override
        {
            //
            // Pseudo-transient continuation step. Input sample_time should
            // come updated from a CFL law. Input sample_time has no effect
            // when using local timestepping.
            //

            unused constexpr bool log_step = true;


            // establish rhs vector of the linear system
            evaluate_rhs(f, t);


            // exit if we're already in steady state
            auto cost_maxabs = _linsys.rhs_norm(PETSc::NormType::NORM_INFINITY);
            auto cost_norm = _linsys.rhs_norm(PETSc::NormType::NORM_2);
            if (cost_maxabs < _linsolve_atol) {
                if_constexpr (log_step) {
                    Console_logger::get() << "naiveDG::Steady_state_implicit_Euler: bypassing time step, the current solution is "
                                             "already in steady state." << std::endl;
                }
                return;
            }


            // decide if we'll calculate the jacobian
            bool calculate_jacobian;
            if (_recycle_jacobian) {
                const auto &cost_for_convergence = cost_norm; //cost_maxabs;
                const auto convergence_factor = std::log10(_cost_prev / cost_for_convergence);

                calculate_jacobian = convergence_factor <= _min_convergence_factor_to_recycle_jacobian; // we need to ENSURE that we hit here in the first step

                if (calculate_jacobian) {
                    if_constexpr (log_step) {
                        Console_logger::get() << "naiveDG::Steady_state_implicit_Euler: jacobian update required, since the convergence factor is = "
                                              << convergence_factor << std::endl;
                    }

                    // if the jacobian used for the previous step was a recycled one, reject the previous step
                    // and re-evaluate the ODE. If the jacobian of the previous step was the true one, maintain
                    // the previous step, we can't do anything better...
                    if (_jacobian_prev_was_recycled && _reject_failed_recycled_steps) {
                        // take out the previous state-increment (which remains stored in the linear system's
                        // solution vector) from the state
                        update_state(f, t, -_linsolve_damping_factor);

                        // re-evaluate the right-hand side of the linear system
                        evaluate_rhs(f, t);

                        // re-evaluate the costs
                        cost_maxabs = _linsys.rhs_norm(PETSc::NormType::NORM_INFINITY);
                        cost_norm = _linsys.rhs_norm(PETSc::NormType::NORM_2);

                        if (_recycle_preconditioner) {
                            _linsys.reuse_preconditioner(false);
                        }


                        if_constexpr (log_step) {
                            Console_logger::get() << "naiveDG::Steady_state_implicit_Euler: previous step was rejected, since it came from a "
                                                     "recycled jacobian and the convergence factor is poor" << std::endl;
                        }

                    }

                }
                else if (_recycle_preconditioner && !_jacobian_prev_was_recycled) {
                    _linsys.reuse_preconditioner(true);

                }

                _cost_prev = cost_for_convergence;
                _jacobian_prev_was_recycled = !calculate_jacobian;

            }
            else {
                calculate_jacobian = true;
            }


            // establish matrix
            if (calculate_jacobian) {
                constexpr bool statedots_are_up_to_date = true; // the ODE's statedots are perfectly up to date, since we've evaluated them
                                                                // when we called evaluate_rhs()
                f.put_jacobian(_linsys, t, statedots_are_up_to_date);
                _linsys.assemble_matrix();

            }
            else {
                // retrieve the jacobian by taking out the previous
                // sample time contribution
                if (_global_timestepping) {
                    _linsys.shift_matrix(_inv_sample_time_prev); // take out the scalar sample time
                }
                else {
                    _linsys.shift_matrix(_inv_sample_times_prev); // take out the vector of local sample times
                }

            }


            // shift the jacobian with either a uniform sample time
            // or the local ones pertaining to each dof
            if (_global_timestepping) {
                const auto minus_inv_sample_time = -TIME_SCALING / sample_time;
                _linsys.shift_matrix(minus_inv_sample_time);

                if (_recycle_jacobian) {
                    // save previous inv_sample_time
                    _inv_sample_time_prev = -minus_inv_sample_time;
                }

            }
            else {
                // put the local timesteps in the linear system's matrix
                if (_recycle_jacobian) {
                    // store the local (-1. / dt) in the _inv_sample_times_prev vector and shift the matrix
                    f.put_local_minus_inv_sample_times(_inv_sample_times_prev);
                    _linsys.shift_matrix(_inv_sample_times_prev);

                    // change the sign to get the true +inv_timesteps_prev
                    auto* const inv_dt_chunk = linear_system_type::write_local_vector_as_chunk(_inv_sample_times_prev);
#pragma omp parallel for schedule (static)
                    for (auto count = 0; count < this->_num_states; ++count) {
                        inv_dt_chunk[count] = -inv_dt_chunk[count] * TIME_SCALING;
                    }
                    linear_system_type::restore_write_local_vector_as_chunk(_inv_sample_times_prev, inv_dt_chunk);

                }
                else {
                    // use the solution vector as temporary storage to save memory
                    f.put_local_minus_inv_sample_times(_linsys.solution());
                    _linsys.shift_matrix(_linsys.solution());
                }

            }


            if (_residual_smoothing) {
                // ask the ODE to smooth the rhs of our linear system
                f.residual_smoothing(_linsys.rhs());
            }


            // set linsolve tolerances ("inexact Newton method", we
            // do not need an exact solution of the linear system),
            // and solve
#ifdef _MSC_VER
            bool linsolve_converged;
            std::size_t linsolve_iters;
            std::tie(linsolve_converged, linsolve_iters)
#else
            const auto [linsolve_converged, linsolve_iters]
#endif
                = _linsys.solve(_linsolve_atol, _actual_rtol, _max_linsolve_iters);

            const auto res_norm = _linsys.residual_norm2();

            if (!linsolve_converged) {
                if (res_norm <= _max_linsolve_rtol * cost_norm) {
                    if_constexpr (log_step) {
                        Console_logger::get() << "naiveDG::Steady_state_implicit_Euler: the linear solver did not converge to the requested tolerance, "
                                                 "but the step was considered admissible." << std::endl;
                    }
                }
                else {
#ifdef _MPI
                    if (MPI_process::get().master())
#endif
                        std::cerr << "naiveDG::Steady_state_implicit_Euler: WARNING, the linear solver did not converge to the maximum "
                                     "admissible tolerance." << std::endl;
                }

            }


            // increment the state vector
            update_state(f, t, _linsolve_damping_factor);


            if_constexpr (log_step) {
                Console_logger::get() << "naiveDG::Steady_state_implicit_Euler: ";
                if (!_global_timestepping) {
                    Console_logger::get() << "lts, "; // local timestepping
                }
                if (!calculate_jacobian) {
                    Console_logger::get() << "rj, "; // recycled jacobian
                }
                if (_residual_smoothing) {
                    Console_logger::get() << "rsm, "; // residual smoothing
                }
                Console_logger::get() << "linsolve_residual = " << res_norm
                                      << ", linsolve_iters = " << linsolve_iters
                                      << ", required_tol = " << std::max(_actual_rtol * cost_norm, _linsolve_atol)
                                      << std::endl;
            }


            // update the linsolve relative tolerance for the next step, if necessary
            if (_update_linsolve_rtol) {
#ifndef _MSC_VER
                constexpr
#else
                static const
#endif
                    auto golden_ratio = (1. + std::sqrt(5)) * 0.5;
                if (linsolve_iters <= _linsolve_iters_prev) {
                    _actual_rtol = std::pow(_actual_rtol, golden_ratio); // decrease the relative tolerance
                }
                else {
                    _actual_rtol = std::pow(_actual_rtol, 1. / golden_ratio); // increase the relative tolerance
                }
                _actual_rtol = std::min(_max_linsolve_rtol, std::max(_min_linsolve_rtol, _actual_rtol));
                _linsolve_iters_prev = linsolve_iters;

            }


        }


        void evaluate_rhs(ODE<state_type> &f, scalar t)
        {
            //
            // Evaluates and assembles the right-hand-side
            // of the linear system, at the input ODE's
            // current state and the input instant.
            //

//            if_constexpr (ode_owns_rhs_array) {
//                // calculate statedots, they're supposed to magically appear
//                // in the rhs vector of the linear system (the ODE is in charge
//                // of doing this)
//                f(t);
//
//            }
//            else {
                // calculate statedots and copy them into the rhs vector of the
                // linear system (as if it were a chunk of scalars)
                const auto &fdot = f(t);
                const auto *const fdot_chunk = &fdot[0][0];
                auto *const rhs_chunk = _linsys.write_local_rhs_as_chunk();
#pragma omp parallel for schedule(static)
                for (int i = 0; i < this->_num_states; i += state_type::size) {
                    for (auto j = 0u; j < state_type::size; ++j) {
                        rhs_chunk[i + j] = fdot_chunk[i + j] / STATES_SCALING[j] * TIME_SCALING;
                    }
                }
                _linsys.restore_write_local_rhs_as_chunk(rhs_chunk);

//            }

            // NOTE: _linsys.assemble_rhs() is necessary at this point because although
            // we never use _linsys.set_rhs_values()/_linsys.set_rhs_values_blocked()
            // (which would call PETSc's VecSetValues/VecSetValuesBlocked, and after that
            // is when PETSc's documentation says that an assembly is necessary) we want
            // to calculate its norm (to test convergence, etc). It seems that PETSc's
            // VecGetNorm only works on assembled vectors...
            _linsys.assemble_rhs();

        }

        void update_state(ODE<state_type> &f, scalar t, const array_type &damping_factor)
        {
            //
            // Increments the input ODE's state with the state-step
            // that results from solving the linear system, multiplied
            // by the input damping factor.
            //

            const auto *const sol_chunk = _linsys.read_local_solution_as_chunk();

            auto s = f.pull_states();
            auto *const s_chunk = &s[0][0];
#pragma omp parallel for schedule(static)
            for (int i = 0; i < this->_num_states; i += state_type::size) {
                for (auto j = 0u; j < state_type::size; ++j) {
                    s_chunk[i + j] -= damping_factor[j] * sol_chunk[i + j] * STATES_SCALING[j]; // we can apply a different damping factor per state variable
                }
            }
            f.push_states(std::move(s), t);

            _linsys.restore_read_local_solution_as_chunk(sol_chunk);

        }


        solveropts id() const override { return solveropts::steady_state_implicit_Euler; }

        int order() const override { return 1; }

        std::string name() const override { return "Steady-state backward Euler"; }

        std::string family() const override { return "Pseudo-transient continuation"; }

        int num_evaluations() const override { return std::numeric_limits<int>::max(); }


        ~Steady_state_implicit_Euler()
        {
            linear_system_type::destroy_vector(_inv_sample_times_prev);
        }


    private:

        // linear solver parameters
        scalar _min_linsolve_rtol{ 1e-6 };
        scalar _actual_rtol{ _min_linsolve_rtol };
        scalar _max_linsolve_rtol{ 1e-2 };
        bool _update_linsolve_rtol{ false };
        scalar _linsolve_atol{ 1e-10 };
        linear_system_size_type _max_linsolve_iters{ 250 };
        array_type _linsolve_damping_factor{ 1. };
        std::size_t _linsolve_iters_prev;

        // timestepping mode
        bool _global_timestepping{ true };

        // jacobian recycling
        bool _recycle_jacobian{ false };
        bool _recycle_preconditioner{ false };
        bool _reject_failed_recycled_steps{ true };
        scalar _min_convergence_factor_to_recycle_jacobian{ inf };
        bool _jacobian_prev_was_recycled;
        scalar _cost_prev;
        scalar _inv_sample_time_prev;
        linear_system_vector_type _inv_sample_times_prev;

        // residual smoothing
        bool _residual_smoothing;

        linear_system_type _linsys;


    };


    //
    // Solver impl
    //

    template<typename StateType>
    auto Solver<StateType>::make(solveropts solver_id) -> std::unique_ptr<Solver<state_type>>
    {
        // Provides a unique_ptr containing a Solver child,
        // This function must know all the possible Solver child classes.

#define _CASE_RK_SOLVER(_SOLVERNAME) case _SOLVERNAME: return std::make_unique<Explicit_Runge_Kutta<state_type, _SOLVERNAME>>(); break;
#define _CASE_AB_SOLVER(_SOLVERNAME) case _SOLVERNAME: return std::make_unique<Adams_Bashford<state_type, _SOLVERNAME>>(); break;
#define _CASE_LSERK_SOLVER(_SOLVERNAME) case _SOLVERNAME: return std::make_unique<LSERK<state_type, _SOLVERNAME>>(); break;

        switch (solver_id) {

        case solveropts::Euler: return std::make_unique<Explicit_Euler<state_type>>(); break;

        _CASE_AB_SOLVER(solveropts::AB2)

#if !defined(_MSC_VER) || (defined(_MSC_VER) && !defined(_DEBUG))
        // Too many solvers for the poor Visual Studio 2015 when compiling in Debug...
        _CASE_AB_SOLVER(solveropts::AB3)
        _CASE_AB_SOLVER(solveropts::AB4)
        _CASE_AB_SOLVER(solveropts::AB5)

        _CASE_RK_SOLVER(solveropts::Heun)
        _CASE_RK_SOLVER(solveropts::BogSha)
        _CASE_RK_SOLVER(solveropts::RK4)
        _CASE_RK_SOLVER(solveropts::Tsit4)
        _CASE_RK_SOLVER(solveropts::DOPRI4)
        _CASE_RK_SOLVER(solveropts::Tsit5)
        _CASE_RK_SOLVER(solveropts::DOPRI5)
        _CASE_RK_SOLVER(solveropts::DOPRI7)
        _CASE_RK_SOLVER(solveropts::DOPRI8)

#endif

        _CASE_LSERK_SOLVER(solveropts::LSERK3)
        _CASE_LSERK_SOLVER(solveropts::LSERK4)

        case solveropts::steady_state_implicit_Euler: return std::make_unique<Steady_state_implicit_Euler<state_type>>(); break;

        default:
            // I don't know why g++ warns here...
            std::runtime_error excp("naiveDG::Solver::make: unknown solver.");
            std::cerr << excp.what() << std::endl;
            throw excp;

        }


        // macro cleanup
#undef _CASE_RK_SOLVER
#undef _CASE_AB_SOLVER
#undef _CASE_LSERK_SOLVER


    }


    //
    // Utility to distinguish between implicit and explicit solveropts
    //

    inline bool is_implicit(solveropts sopt)
    {
        //
        // Returns true if thequeried solveropts represents an implicit
        // method.
        //
        // NOTE: for now we only have one implicit method!!
        //

        switch (sopt) {
        case solveropts::steady_state_implicit_Euler:
            return true;
        default:
            return false;
        }

    }


    //
    // String utilitiy
    //

#define _STR2ENUM(_ENUM, _S) if (str == #_S) return _ENUM::_S;

    inline solveropts str2solveropts(const std::string &str) noexcept(false)
    {
        _STR2ENUM(solveropts, Euler)
        _STR2ENUM(solveropts, Heun)
        _STR2ENUM(solveropts, BogSha)
        _STR2ENUM(solveropts, RK4)
        _STR2ENUM(solveropts, Tsit4)
        _STR2ENUM(solveropts, DOPRI4)
        _STR2ENUM(solveropts, Tsit5)
        _STR2ENUM(solveropts, DOPRI5)
        _STR2ENUM(solveropts, DOPRI7)
        _STR2ENUM(solveropts, DOPRI8)
        _STR2ENUM(solveropts, AB2)
        _STR2ENUM(solveropts, AB3)
        _STR2ENUM(solveropts, AB4)
        _STR2ENUM(solveropts, AB5)
        _STR2ENUM(solveropts, LSERK3)
        _STR2ENUM(solveropts, LSERK4)
        _STR2ENUM(solveropts, steady_state_implicit_Euler)

        std::runtime_error excp("naiveDG::str2solveropts: undefined solveropt.");
        std::cerr << excp.what() << std::endl;
        throw excp;

    }

// macro cleanup
#undef _STR2ENUM


}


// macro cleanup
#undef static


#endif
