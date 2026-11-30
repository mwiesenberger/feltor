#include <iostream>
#include <iomanip>
#include <functional>

#include "multistep.h"
#include "adaptive.h"

#include "catch2/catch_all.hpp"

//method of manufactured solution
inline std::array<double,2> solution( double t, double nu) {
    return {exp( -nu*t) + cos(t), exp( -nu*t) + sin(t)};
}

//![function]
template<class real_type>
struct Explicit
{
    Explicit( real_type nu): m_nu( nu) {}
    void operator()( real_type t, const std::array<real_type,2>&,
            std::array<real_type,2>& Tp)
    {
        Tp[0] = m_nu*cos(t) - sin(t);
        Tp[1] = m_nu*sin(t) + cos(t);
    }
    private:
    real_type m_nu;
};

//the implicit part contains  Tp = -nu T
template<class real_type>
struct Implicit
{
    Implicit( real_type nu): m_nu(nu) { }

    void operator()( real_type, const std::array<real_type,2>& T,
            std::array<real_type,2>& Tp)
    {
        Tp[0] = -m_nu*T[0];
        Tp[1] = -m_nu*T[1];
    }
    void operator()( real_type alpha, real_type /*t*/, std::array<real_type,2>& y, const
            std::array<real_type,2>& rhs)
    {
        // solve y - alpha I(t,y)  = rhs
        y[0] = rhs[0]/(1+alpha*m_nu);
        y[1] = rhs[1]/(1+alpha*m_nu);
    }
  private:
    real_type m_nu;
};
//![function]

template<class real_type>
struct FullImplicit
{
    FullImplicit( real_type nu): m_nu(nu){}
    void operator()( real_type t, const std::array<real_type,2>& T,
            std::array<real_type,2>& Tp)
    {
        Tp[0] = m_nu*cos(t) - sin(t) - m_nu*T[0];
        Tp[1] = m_nu*sin(t) + cos(t) - m_nu*T[1];
    }
    void operator()( real_type alpha, real_type t, std::array<real_type,2>& y, const
            std::array<real_type,2>& rhs)
    {
        y[0] = (rhs[0]+alpha*(m_nu*cos(t) - sin(t)))/(1+alpha*m_nu);
        y[1] = (rhs[1]+alpha*(m_nu*sin(t) + cos(t)))/(1+alpha*m_nu);
    }
  private:
    real_type m_nu;
};


//const unsigned NT = (unsigned)(nu*T*n*n*N*N/0.01/lx/lx);

TEST_CASE( "Multistep")
{
    INFO("Semi-implicit multistep method on a manufactured PDE");
    const double T = 1;
    const double nu = 0.01;
    //evaluate the initial condition
    const std::array<double,2> init( solution(0.,nu));
    std::array<double,2> y0(init);
    Explicit<double> ex( nu);
    Implicit<double> im( nu);
    //![karniadakis]
    //construct time stepper
    dg::ImExMultistep< std::array<double,2> > imex( "ImEx-BDF-3-3", y0);
    double time = 0.;
    y0 = init; //y0 and init are of type std::array<double,2> and contain the initial condition
    //initialize the timestepper (ex and im are objects of type Explicit and Implicit defined above)
    unsigned NT = 20;
    double dt = T/ (double)NT;
    imex.init( std::tie(ex, im, im), time, y0, dt);
    //main time loop (NT = 20)
    for( unsigned k=0; k<NT; k++)
        imex.step( std::tie(ex, im, im), time, y0); //inplace step
    //![karniadakis]
    const std::array<double,2> sol = solution(T,nu);
    dg::blas1::axpby( -1., sol, 1., y0);
    double err = sqrt(dg::blas1::dot( y0, y0)/dg::blas1::dot( sol, sol));
    INFO( "Relative error "<<err);
    CHECK( err < 1e-4);
}

// Integrate the manufactured PDE from t=0 to t=1 with NT steps in precision
// real_type and return the result in double
enum class MultistepMethod { explicit_ms, implicit_ms, imex_ms, ark};
template<class real_type>
static std::array<double,2> integrate( MultistepMethod method,
    std::string name, unsigned NT)
{
    using Vec = std::array<real_type,2>;
    const real_type T = 1, nu = 0.01;
    const std::array<double,2> start = solution( 0., nu);
    const Vec init = { (real_type)start[0], (real_type)start[1]};
    Vec y0(init);
    Explicit<real_type> ex( nu);
    Implicit<real_type> im( nu);
    FullImplicit<real_type> full( nu);
    real_type time = 0;
    const real_type dt = T/(real_type)NT;
    if( method == MultistepMethod::explicit_ms)
    {
        dg::ExplicitMultistep<Vec> ab( name, y0);
        dg::MultistepTimeloop<Vec>( ab, full, time, init, dt).integrate( 0, init,
            T, y0);
    }
    else if( method == MultistepMethod::implicit_ms)
    {
        dg::ImplicitMultistep<Vec> bdf( name, y0);
        dg::MultistepTimeloop<Vec> odeint( bdf, std::tie( full, full), time, y0,
            dt);
        // Test integrate at least
        unsigned maxout = 3;
        real_type deltaT = T/(real_type)maxout;
        for( unsigned i=1; i<=maxout; i++)
            odeint.integrate( time, y0, i*deltaT, y0,
                i<maxout ? dg::to::at_least :  dg::to::exact);
    }
    else if( method == MultistepMethod::imex_ms)
    {
        dg::ImExMultistep<Vec> imex( name, y0);
        imex.init( std::tie(ex, im, im), time, y0, dt);
        for( unsigned k=0; k<NT; k++)
            imex.step( std::tie(ex, im, im), time, y0);
    }
    else
    {
        dg::ARKStep<Vec> imex( name, y0);
        Vec delta{0,0};
        for( unsigned k=0; k<NT; k++)
            imex.step( std::tie(ex, im, im), time, y0, time, y0, dt, delta);
    }
    return { y0[0], y0[1]};
}

// In double check the convergence order of the method, in float check that
// the result differs from the double result only by round-off
template<class real_type>
static void check_method( MultistepMethod method, std::string name,
    std::vector<unsigned> NTs, unsigned expected, bool larger_ok, double eps)
{
    const std::array<double,2> sol = solution( 1., 0.01);
    const double norm_sol = dg::blas1::dot( sol, sol);
    if constexpr( std::is_same_v<real_type,double>)
    {
        std::vector<double> err(NTs.size());
        for( unsigned k = 0; k<NTs.size(); k++)
        {
            std::array<double,2> y0 = integrate<double>( method, name, NTs[k]);
            dg::blas1::axpby( -1., sol, 1., y0);
            err[k] = sqrt(dg::blas1::dot( y0, y0)/norm_sol);
        }
        double order = log( err[0]/err[1])/log( (double)NTs[1]/(double)NTs[0]);
        INFO( "Number of steps "<<NTs[0]<<" "<<NTs[1]);
        INFO("Norm of error in "<<std::setw(20) <<name<<"\t"<<err[1]<<" order "
            <<order<<" expected "<<expected);
        if( larger_ok)
            CHECK( (expected - order)/double(expected) < eps);
        else
            CHECK( fabs( (order - expected)/double(expected)) < eps);
    }
    else
    {
        std::array<double,2> ud = integrate<double>( method, name, NTs[1]);
        std::array<double,2> uf = integrate<real_type>( method, name, NTs[1]);
        dg::blas1::axpby( -1., ud, 1., uf);
        double diff = sqrt(dg::blas1::dot( uf, uf)/norm_sol);
        INFO("Relative difference to double in "<<std::setw(20) <<name<<"\t"
            <<diff);
        // TVB-6-6 amplifies the round-off of its coefficients: their sum
        // misses 1 by 4e-7 in float and the principal root moves by that
        // over rho'(1) = 6 - sum_i (5-i) a_i = 0.02
        CHECK( diff < (name == "TVB-6-6" ? 1e-3 : 5e-5));
    }
}

TEMPLATE_TEST_CASE( "Multistep methods", "", double, float)
{
    INFO("Multistep and Semi-Implicit methods on a manufactured PDE");
    using real_type = TestType;
    SECTION( "Explicit Multistep methods")
    {
        auto name = GENERATE( as<std::string>{},
        "AB-1-1", "AB-2-2", "AB-3-3", "AB-4-4", "AB-5-5",
        "eBDF-1-1", "eBDF-2-2", "eBDF-3-3", "eBDF-4-4", "eBDF-5-5", "eBDF-6-6",
        "TVB-1-1", "TVB-2-2", "TVB-3-3", "TVB-4-4", "TVB-5-5", "TVB-6-6",
        "SSP-1-1", "SSP-2-2", "SSP-3-2", "SSP-4-2", "SSP-5-3", "SSP-6-3"
        );
        auto b = dg::create::lmstableau<real_type>(name);
        std::vector<unsigned> NTs = {30,40};
        if( b.order() > 5)
            NTs = {39,40};
        check_method<real_type>( MultistepMethod::explicit_ms, name, NTs,
            b.order(), false, 0.05);
    }
    SECTION( "Implicit multistep methods")
    {
        auto name = GENERATE( as<std::string>{},
            "Euler", "ImEx-Koto-2-2", "ImEx-Adams-2-2",
            "ImEx-BDF-2-2", "ImEx-BDF-3-3", "ImEx-BDF-4-4", "ImEx-BDF-5-5",
            "ImEx-BDF-6-6", "ImEx-TVB-3-3", "ImEx-TVB-4-4", "ImEx-TVB-5-5"
        );
        auto b = dg::create::lmstableau<real_type>(name);
        std::vector<unsigned> NTs = {30,40};
        if( b.order() > 5)
            NTs = {39,40};
        SECTION( "Implicit")
        {
            check_method<real_type>( MultistepMethod::implicit_ms, name, NTs,
                b.order(), false, 0.05);
        }
        SECTION( "ImEx multistep methods")
        {
            check_method<real_type>( MultistepMethod::imex_ms, name, NTs,
                b.order(), false, 0.05);
        }
    }
}

TEST_CASE( "Multistep tableaus in float precision")
{
    // Every tableau exists in float and agrees with the double one
    for( const auto& pair : dg::create::str2lmsid)
    {
        INFO( "Tableau "<<pair.first);
        dg::MultistepTableau<double> td = dg::create::lmstableau<double>(
            pair.second);
        dg::MultistepTableau<float> tf = dg::create::lmstableau<float>(
            pair.second);
        unsigned s = td.steps();
        REQUIRE( tf.steps() == s);
        CHECK( tf.order() == td.order());
        for( unsigned i=0; i<s; i++)
        {
            CHECK( fabs( tf.a(i) - td.a(i)) < 1e-6*(1+fabs(td.a(i))));
            CHECK( fabs( tf.ex(i) - td.ex(i)) < 1e-6*(1+fabs(td.ex(i))));
        }
        for( unsigned i=0; i<s+1; i++)
            CHECK( fabs( tf.im(i) - td.im(i)) < 1e-6*(1+fabs(td.im(i))));
    }
}

TEST_CASE( "Adaptive ARK")
{
    const double T = 1;
    const double nu = 0.01;
    //evaluate the initial condition
    const std::array<double,2> init( solution(0.,nu));
    std::array<double,2> y0(init);
    Explicit<double> ex( nu);
    Implicit<double> im( nu);
    const double rtol = 1e-7, atol = 1e-10;
    //![adaptive]
    double time = 0.;
    y0 = init;
    dg::Adaptive<dg::ARKStep<std::array<double,2>>> adapt( "ARK-4-2-3", y0);
    double dt = 1e-6;
    int counter=0;
    while( time < T )
    {
        if( time + dt > T)
            dt = T-time;
        adapt.step( std::tie(ex, im, im), time, y0, time, y0, dt,
                dg::imex_control, dg::l2norm, rtol, atol);
        counter ++;
    }
    //![adaptive]
    const std::array<double,2> sol = solution(T,nu);
    dg::blas1::axpby( -1., sol, 1., y0);
    double err = sqrt(dg::blas1::dot( y0, y0)/dg::blas1::dot( sol, sol));
    INFO("# steps "<< counter);
    INFO( "Relative error is "<< err);
    CHECK( err < 1e-6);
}

// Precision dependent tolerances: return d for double and f for float
template<class real_type>
static real_type tol( double d, double f)
{
    return std::is_same_v<real_type,double> ? d : f;
}

TEMPLATE_TEST_CASE( "ARK methods", "", double, float)
{
    using real_type = TestType;
    using Vec = std::array<real_type,2>;
    SECTION( "Semi-implicit ARK methods")
    {
        auto name = GENERATE( as<std::string>{},
            "Cavaglieri-3-1-2", "Cavaglieri-4-2-3", "ARK-4-2-3", "ARK-6-3-4",
            "ARK-8-4-5");
        auto b = dg::create::tableau<real_type>(name + " (explicit)");
        std::vector<unsigned> NTs = {4,8};
        if( b.order() == 1)
            NTs = {20, 40};
        if( b.order() > 5)
            NTs = {2,4};
        // Allow order to be larger
        check_method<real_type>( MultistepMethod::ark, name, NTs, b.order(),
            true, 0.012);
        dg::ARKStep< Vec > imex( name, Vec{});
        CHECK( imex.order() == b.order());
        CHECK( imex.embedded_order() == b.embedded_order());
    }

    SECTION( "Adaptive semi-implicit ARK methods")
    {
        const real_type T = 1, nu = 0.01;
        const std::array<double,2> start = solution( 0., nu);
        Vec y0 = { (real_type)start[0], (real_type)start[1]};
        Explicit<real_type> ex( nu);
        Implicit<real_type> im( nu);
        const real_type rtol = tol<real_type>( 1e-7, 1e-5);
        const real_type atol = tol<real_type>( 1e-10, 1e-7);
        auto name = GENERATE( as<std::string>{},
            "Cavaglieri-3-1-2", "Cavaglieri-4-2-3", "ARK-4-2-3", "ARK-6-3-4",
            "ARK-8-4-5");
        real_type time = 0;
        dg::Adaptive<dg::ARKStep<Vec>> adapt( name, y0);
        real_type dt = 1e-6;
        int counter=0;
        while( time < T )
        {
            if( time + dt > T)
                dt = T-time;
            adapt.step( std::tie(ex, im, im), time, y0, time, y0, dt,
                    dg::imex_control, dg::l2norm, rtol, atol);
            counter ++;
        }
        const std::array<double,2> sol = solution( T, nu);
        std::array<double,2> diff = { y0[0], y0[1]};
        dg::blas1::axpby( -1., sol, 1., diff);
        double err = sqrt(dg::blas1::dot( diff, diff)/dg::blas1::dot( sol, sol));
        INFO("# steps "<< counter);
        INFO( "Relative error "<<name<<" is "<< err);
        CHECK( err < tol<real_type>( 1e-6, 1e-4));
    }
}

TEST_CASE( "Operator splitting")
{
    const double T = 1;
    const double nu = 0.01;
    //evaluate the initial condition
    const std::array<double,2> init( solution(0.,nu));
    std::array<double,2> y0(init);

    const std::array<double,2> sol = solution(T,nu);
    const double norm_sol = dg::blas1::dot( sol, sol);
    double time = 0.;
    Explicit<double> ex( nu);
    Implicit<double> im( nu);
    SECTION( "Strang operator splitting")
    {
        const double rtol = 1e-7, atol = 1e-10;
        auto name = GENERATE( as<std::string>{},
            "Heun-Euler-2-1-2",
            "Bogacki-Shampine-4-2-3",
            "ARK-4-2-3 (explicit)",
            "Zonneveld-5-3-4",
            "ARK-6-3-4 (explicit)",
            "Sayfy-Aburub-6-3-4",
            "Cash-Karp-6-4-5",
            "Fehlberg-6-4-5",
            "Dormand-Prince-7-4-5",
            "ARK-8-4-5 (explicit)"
        );
        time = 0., y0 = init;
        dg::Adaptive<dg::ERKStep<std::array<double,2>>> adapt( name, y0);
        dg::ImplicitRungeKutta<std::array<double,2>> dirk( "Trapezoidal-2-2", y0 );
        double dt = 1e-6;
        int counter=0;
        adapt.stepper().ignore_fsal();
        while( time < T )
        {
            if( time + dt > T)
                dt = T-time;
            double dt_old = dt;
            dirk.step( std::tie(im, im), time, y0, time, y0, dt_old/2.);
            adapt.step( ex, time-dt_old/2., y0, time, y0, dt, dg::pid_control,
                dg::l2norm, rtol, atol);
            dirk.step( std::tie(im, im), time-dt_old/2., y0, time, y0, dt_old/2.);
            counter ++;
        }
        dg::blas1::axpby( -1., sol, 1., y0);
        double err = sqrt(dg::blas1::dot( y0, y0)/norm_sol);
        INFO( "# steps "<<counter);
        INFO( "Relative error: "<<std::setw(24) <<name<<" "<<err);
        // The adaptive control bounds only the error of the explicit part.
        // The splitting error depends on the step sizes the controller
        // chooses, so only a lax bound is possible (the order is tested below)
        CHECK( err < 1e-3);
    }
    SECTION( "Strang operator splitting is second order")
    {
        // With fixed steps the order of the splitting can be measured
        std::vector<unsigned> NTs = {20, 40};
        std::vector<double> err(NTs.size());
        for( unsigned u = 0; u<NTs.size(); u++)
        {
            dg::RungeKutta<std::array<double,2>> erk( "SSPRK-2-2", y0);
            dg::ImplicitRungeKutta<std::array<double,2>> dirk( "Trapezoidal-2-2", y0 );
            double dt = T/(double)NTs[u];
            time = 0., y0 = init;
            for( unsigned k=0; k<NTs[u]; k++)
            {
                dirk.step( std::tie(im, im), time, y0, time, y0, dt/2.);
                erk.step( ex, time-dt/2., y0, time, y0, dt);
                dirk.step( std::tie(im, im), time-dt/2., y0, time, y0, dt/2.);
            }
            dg::blas1::axpby( -1., sol, 1., y0);
            err[u] = sqrt(dg::blas1::dot( y0, y0)/norm_sol);
        }
        double order = log( err[0]/err[1])/log( (double)NTs[1]/(double)NTs[0]);
        INFO( "Relative error "<<err[1]<<" order "<<order<<" expected 2");
        CHECK( fabs( time - T) < 1e-14);
        CHECK( fabs( (order - 2.)/2.) < 0.05);
    }
}

TEST_CASE( "MultistepTimeloop")
{
    // integrate ends exactly at t1 (no accumulated round-off)
    double u0 = 1., u1 = 0., t = 0.;
    std::function<void(double&, double&)> step = []( double& t, double&){
        t += 0.1;};
    dg::MultistepTimeloop<double> loop( std::move( step), 0.1);
    loop.integrate( t, u0, 1., u1, dg::to::exact);
    CHECK( t == 1.);
}


TEST_CASE( "MultistepTimeloop reset starts a new initial value problem")
{
    // Without reset the multistep method continues from the history of
    // problem A and ignores the initial value of problem B
    const double nu = 0.01, dt = 0.05;
    const std::array<double,2> uA = solution( 0., nu), uB{ 0.3, 0.7};
    double tB = GENERATE( 0., 1.);
    INFO( "Problem B starts at "<<tB);
    FullImplicit<double> full( nu);
    std::array<double,2> end, endB, fresh;
    SECTION( "Multistep stepper")
    {
        dg::MultistepTimeloop<std::array<double,2>> loop(
            dg::ExplicitMultistep<std::array<double,2>>( "AB-3-3", uA), full,
            0., uA, dt);
        loop.integrate( 0., uA, 1., end);
        loop.reset();
        loop.integrate( tB, uB, tB+1., endB);
        dg::MultistepTimeloop<std::array<double,2>>(
            dg::ExplicitMultistep<std::array<double,2>>( "AB-3-3", uA), full,
            tB, uB, dt).integrate( tB, uB, tB+1., fresh);
        CHECK( endB == fresh);
    }
    SECTION( "Step function with init function")
    {
        double t_init = -1., y_init = -1.;
        dg::MultistepTimeloop<double> loop( []( double& t, double&){ t += 0.1;},
            0.1, [&]( double t0, const double& y0){ t_init = t0; y_init = y0;});
        double t = 0., y = 0.;
        loop.integrate( t, 1., 1., y, dg::to::exact);
        CHECK( t_init == -1.); // no init without reset
        loop.reset();
        t = tB;
        loop.integrate( t, 2., tB+1., y, dg::to::exact);
        CHECK( t_init == tB);
        CHECK( y_init == 2.);
    }
}
