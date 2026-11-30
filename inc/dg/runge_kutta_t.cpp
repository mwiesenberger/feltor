#include <iostream>
#include <iomanip>
#include <functional>
#include <map>

#include <thrust/device_vector.h>
#include <thrust/host_vector.h>

#include "backend/typedefs.h"
#include "topology/evaluation.h"
#include "runge_kutta.h"

#include "catch2/catch_all.hpp"



inline std::array<double, 2> solution( double t, double damping, double omega_0, double omega_drive)
{
    double tmp1 = (2.*omega_0*damping);
    double tmp2 = (omega_0*omega_0 - omega_drive*omega_drive)/omega_drive;
    double amp = 1./sqrt( tmp1*tmp1 + tmp2*tmp2);
    double phi = atan( 2.*omega_drive*omega_0*damping/(omega_drive*omega_drive-omega_0*omega_0));

    double x = amp*sin(omega_drive*t+phi)/omega_drive;
    double v = amp*cos(omega_drive*t+phi);
    return {x,v};
}

TEST_CASE( "is_same and is_divisable")
{
    CHECK(  dg::is_same ( 3.3, 3.3+1e-16) );
    CHECK( !dg::is_same ( 3.3, 4.0) );
    CHECK(  dg::is_same ( (float)3, (float)(3+1e-7)) );
    CHECK( !dg::is_same ( (float)3, (float)4) );
    CHECK(  dg::is_same ( 3, 3) );
    CHECK(  dg::is_divisable ( (float)12, (float)3) );
    CHECK( !dg::is_divisable ( (float)12, (float)5) );
    CHECK(  dg::is_divisable ( (double)12, (double)3) );
    CHECK( !dg::is_divisable ( (double)12, (double)3.1) );
}

TEST_CASE( "Runge Kutta")
{
    INFO( "Test correct implementation of Runge Kutta methods"
        <<" at the example of the damped driven harmonic oscillator");
    //![doxygen]
    //... in main
    //set start and end time, number of steps and timestep
    const double t_start = 0., t_end = 1.;
    const unsigned N = 20;
    const double dt = (t_end - t_start)/(double)N;
    //set physical parameters and initial condition
    const double damping = 0.2, omega_0 = 1.0, omega_drive = 0.9;
    std::array<double,2> u = solution(t_start, damping, omega_0, omega_drive);
    //construct a functor with the right interface
    //![function]
    auto rhs = [=]( double t, const std::array<double,2>& y,
            std::array<double,2>& yp)
    {
        //damped driven harmonic oscillator
        // x -> y[0] , v -> y[1]
        yp[0] = y[1];
        yp[1] = -2.*damping*omega_0*y[1] - omega_0*omega_0*y[0]
                + sin(omega_drive*t);
    };
    SECTION( "Runge-Kutta-4-4")
    {
        //![function]
        //construct Runge Kutta class
        dg::RungeKutta<std::array<double,2> >  rk( "Runge-Kutta-4-4", u);
        //integration loop
        double t=t_start;
        for( unsigned i=0; i<N; i++)
            rk.step( rhs, t, u, t, u, dt); //step inplace
        //now compute error
        dg::blas1::axpby( 1., solution(t_end, damping, omega_0, omega_drive), -1., u);
        double err = sqrt( dg::blas1::dot( u,u));
        INFO( "Norm of error is "<<err);
        CHECK( err < 1e-7);
    }
    //![doxygen]
}

// The damped driven harmonic oscillator in precision real_type
template<class real_type>
struct Oscillator
{
    real_type damping = 0.2, omega_0 = 1.0, omega_drive = 0.9;
    void operator()( real_type t, const std::array<real_type,2>& y, std::array<real_type,2>& yp) const
    {
        yp[0] = y[1];
        yp[1] = -2*damping*omega_0*y[1] - omega_0*omega_0*y[0]
                + sin(omega_drive*t);
    }
    // y - alpha RHS( t, y) = rho can be solved analytically
    void operator()( real_type alpha, real_type t, std::array<real_type,2>& y,
            const std::array<real_type,2>& yp) const
    {
        y[1] = ( yp[1] + alpha*sin(omega_drive*t) - alpha*omega_0*omega_0*yp[0])/
               (1+2*alpha*damping*omega_0+alpha*alpha*omega_0*omega_0);
        y[0] = yp[0] + alpha*y[1];
    }
};

// Integrate the oscillator from t=0 to t=1 with N steps in precision real_type and
// return the result in double
enum class Integrator { explicit_rk, shu_osher, implicit_rk};
template<class real_type>
static std::array<double,2> integrate( Integrator method, std::string name,
    unsigned N)
{
    using Vec = std::array<real_type,2>;
    Oscillator<real_type> ode;
    const real_type t_start = 0, t_end = 1;
    std::array<double,2> start = solution( t_start, ode.damping, ode.omega_0,
            ode.omega_drive);
    Vec u = { (real_type)start[0], (real_type)start[1]}, u1(u);
    const real_type dt = (t_end-t_start)/(real_type)N;
    if( method == Integrator::explicit_rk)
        dg::SinglestepTimeloop<Vec>( dg::RungeKutta<Vec>( name, u), ode
            ).integrate_steps( t_start, u, t_end, u1, N);
    else if( method == Integrator::shu_osher)
    {
        dg::IdentityFilter id;
        dg::SinglestepTimeloop<Vec>( dg::ShuOsher<Vec>( name, u),
            std::tie(ode,id), dt).integrate( t_start, u, t_end, u1);
    }
    else
    {
        dg::SinglestepTimeloop<Vec> odeint( dg::ImplicitRungeKutta<Vec>( name, u),
            std::tie(ode,ode), dt);
        // Test integrate at least
        unsigned maxout = 3;
        real_type deltaT = (t_end-t_start)/(real_type)maxout;
        real_type time = t_start;
        for( unsigned i=1; i<=maxout; i++)
            odeint.integrate( time, u1, t_start + i*deltaT, u1,
                i<maxout ? dg::to::at_least :  dg::to::exact);
    }
    return { u1[0], u1[1]};
}

// In double check the convergence order of the method, in float check that
// the result differs from the double result only by round-off
template<class real_type>
static void check_method( Integrator method, std::string name,
    std::vector<unsigned> NTs, unsigned expected, bool larger_ok, double eps)
{
    if constexpr( std::is_same_v<real_type,double>)
    {
        Oscillator<double> ode;
        std::array<double,2> sol = solution( 1., ode.damping, ode.omega_0,
                ode.omega_drive);
        std::vector<double> err(NTs.size());
        for( unsigned k = 0; k<NTs.size(); k++)
        {
            std::array<double,2> u1 = integrate<double>( method, name, NTs[k]);
            dg::blas1::axpby( 1., sol , -1., u1);
            err[k] = sqrt(dg::blas1::dot( u1, u1));
        }
        double order = log( err[0]/err[1])/log( (double)NTs[1]/(double)NTs[0]);
        INFO("Norm of error in "<<std::setw(24) <<name<<"\t"<<err[1]<<" order "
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
        dg::blas1::axpby( 1., ud , -1., uf);
        double diff = sqrt(dg::blas1::dot( uf, uf));
        INFO("Difference to double in "<<std::setw(24) <<name<<"\t"<<diff);
        // The large, cancelling coefficients of Verner-9-5-6 (b_6 = -176,
        // b_7 = 172) amplify the round-off error
        CHECK( diff < (name == "Verner-9-5-6" ? 1e-3 : 3e-5));
    }
}

TEMPLATE_TEST_CASE( "Runge Kutta methods", "", double, float)
{
    INFO( "Test Runge Kutta methods at the example of the damped driven"
        <<" harmonic oscillator");
    using real_type = TestType;
    using Vec = std::array<real_type,2>;
    SECTION( "Explicit Methods ")
    {
        auto name = GENERATE( as<std::string>{},
            // in order to test embedded method temporarily return bt in ButcherTableau
            "Euler",
            "Midpoint-2-2",
            "Kutta-3-3",
            "Runge-Kutta-4-4",
            "SSPRK-2-2",
            "SSPRK-3-2",
            "SSPRK-3-3",
            "SSPRK-5-3",
            "SSPRK-5-4",
            "Heun-Euler-2-1-2",
            "Cavaglieri-3-1-2 (explicit)",
            "Fehlberg-3-2-3",
            "Bogacki-Shampine-4-2-3",
            "Cavaglieri-4-2-3 (explicit)",
            "ARK-4-2-3 (explicit)",
            "Zonneveld-5-3-4",
            "ARK-6-3-4 (explicit)",
            "Sayfy-Aburub-6-3-4",
            "Cash-Karp-6-4-5",
            "Fehlberg-6-4-5",
            "Dormand-Prince-7-4-5",
            "Tsitouras09-7-4-5",
            "Tsitouras11-7-4-5",
            "ARK-8-4-5 (explicit)",
            "Verner-9-5-6",
            "Verner-10-6-7",
            "Fehlberg-13-7-8",
            "Dormand-Prince-13-7-8",
            "Feagin-17-8-10"
        );
        auto b = dg::create::tableau<real_type>(name);
        std::vector<unsigned> NTs = {4,8};
        if( b.order() == 1)
            NTs = {40, 80};
        if( b.order() > 5)
            NTs = {2,4};
        INFO( (b.isFsal()?" (fsal)" : ""));
        // The order is allowed to be larger than expected...
        // So that Feagin-17-8-10, Verner-9-5-6 and Tsitouras11-7-4-5 pass ...
        check_method<real_type>( Integrator::explicit_rk, name, NTs, b.order(),
            true, 0.014);
        dg::ERKStep<Vec> erk( name, Vec{});
        CHECK( erk.order() == b.order());
        CHECK( erk.embedded_order() == b.embedded_order());
    }
    SECTION( "Shu-Osher Methods")
    {
        auto name = GENERATE( as<std::string>{},
            "SSPRK-2-2",
            "SSPRK-3-2",
            "SSPRK-3-3",
            "SSPRK-5-3",
            "SSPRK-5-4"
        );
        auto b = dg::create::tableau<real_type>(name);
        check_method<real_type>( Integrator::shu_osher, name, {4,8}, b.order(),
            false, 0.012);
    }
    SECTION("Implicit Methods")
    {
    ///-------------------------------Implicit Methods----------------------//
        auto name = GENERATE( as<std::string>{},
            "Euler (implicit)",
            "Midpoint (implicit)",
            "Trapezoidal-2-2",
            "SDIRK-2-1-2",
            "Cavaglieri-3-1-2 (implicit)",
            "Sanchez-3-3",
            "Kvaerno-4-2-3",
            "SDIRK-4-2-3",
            "Cavaglieri-4-2-3 (implicit)",
            "ARK-4-2-3 (implicit)",
            "Sanchez-3-4",
            "Cash-5-2-4",
            "Cash-5-3-4",
            "SDIRK-5-3-4",
            "ARK-6-3-4 (implicit)",
            "Sanchez-6-5",
            "Kvaerno-7-4-5",
            "ARK-8-4-5 (implicit)",
            "Sanchez-7-6"
        );
        auto b = dg::create::tableau<real_type>(name);
        std::vector<unsigned> NTs = {15,20};
        if( b.order() == 1)
            NTs = {40, 80};
        if( b.order() > 5)
            NTs = {4,5};
        check_method<real_type>( Integrator::implicit_rk, name, NTs, b.order(),
            false, 0.012);
        dg::DIRKStep<Vec> dirk( name, Vec{});
        CHECK( dirk.order() == b.order());
        CHECK( dirk.embedded_order() == b.embedded_order());
    }
}

// Residuals of the 8 order conditions up to order 4 for the weights w:
// sum w = 1, sum w c = 1/2, sum w c^2 = 1/3, sum w A c = 1/6,
// sum w c^3 = 1/4, sum w c A c = 1/8, sum w A c^2 = 1/12, sum w A A c = 1/24
static std::vector<double> order_conditions( const dg::ButcherTableau<double>& t,
        bool embedded)
{
    unsigned s = t.num_stages();
    std::vector<double> w(s), c(s), ac(s,0), ac2(s,0), aac(s,0);
    for( unsigned i=0; i<s; i++)
    {
        w[i] = embedded ? t.bt(i) : t.b(i);
        c[i] = t.c(i);
    }
    for( unsigned i=0; i<s; i++)
        for( unsigned j=0; j<s; j++)
        {
            ac[i] += t.a(i,j)*c[j];
            ac2[i] += t.a(i,j)*c[j]*c[j];
        }
    for( unsigned i=0; i<s; i++)
        for( unsigned j=0; j<s; j++)
            aac[i] += t.a(i,j)*ac[j];
    std::vector<double> r = {-1., -1./2., -1./3., -1./6., -1./4., -1./8.,
        -1./12., -1./24.};
    for( unsigned i=0; i<s; i++)
    {
        r[0] += w[i];
        r[1] += w[i]*c[i];
        r[2] += w[i]*c[i]*c[i];
        r[3] += w[i]*ac[i];
        r[4] += w[i]*c[i]*c[i]*c[i];
        r[5] += w[i]*c[i]*ac[i];
        r[6] += w[i]*ac2[i];
        r[7] += w[i]*aac[i];
    }
    return r;
}

TEST_CASE( "Butcher tableaus")
{
    // Check the order conditions up to order 4 of the method and its
    // embedding as well as c_i = sum_j a_ij for all tableaus
    for( const auto& pair : dg::create::str2id)
    {
        dg::ButcherTableau<double> t;
        if( pair.first.find( "SSPRK") == 0)
            t = dg::create::shuosher_tableau<double>( pair.second);
        else
            t = dg::create::tableau<double>( pair.second);
        // Some published coefficients are given with fewer digits
        const std::map<std::string, double> precision = {
            {"Verner-9-5-6", 1e-12},
            {"Cash-5-2-4", 1e-10}, {"Cash-5-3-4", 1e-10}, // 12 digits
            {"SSPRK-5-3", 1e-9}, {"SSPRK-5-4", 1e-9} // 10 significant digits
        };
        double eps = precision.count( pair.first) ? precision.at( pair.first) : 1e-13;
        INFO( "Tableau "<<pair.first);
        unsigned s = t.num_stages();
        for( unsigned i=0; i<s; i++)
        {
            double sum = 0;
            for( unsigned j=0; j<s; j++)
                sum += t.a(i,j);
            CHECK( fabs( sum - t.c(i)) < eps);
        }
        // number of conditions for order 1, 2, 3, 4
        std::array<unsigned, 5> num = {0, 1, 2, 4, 8};
        for( bool embedded : {false, true})
        {
            unsigned order = embedded ? t.embedded_order() : t.order();
            std::vector<double> r = order_conditions( t, embedded);
            INFO( (embedded ? "Embedded " : "")<<"order "<<order);
            for( unsigned k=0; k<num[std::min( order, 4u)]; k++)
            {
                INFO( "Condition "<<k);
                CHECK( fabs( r[k]) < eps);
            }
        }
    }
}

TEST_CASE( "Butcher tableaus in float precision")
{
    // Every tableau exists in float and agrees with the double one
    for( const auto& pair : dg::create::str2id)
    {
        INFO( "Tableau "<<pair.first);
        dg::ButcherTableau<double> td;
        dg::ButcherTableau<float> tf;
        if( pair.first.find( "SSPRK") == 0)
        {
            td = dg::create::shuosher_tableau<double>( pair.second);
            tf = dg::create::shuosher_tableau<float>( pair.second);
        }
        else
        {
            td = dg::create::tableau<double>( pair.second);
            tf = dg::create::tableau<float>( pair.second);
        }
        unsigned s = td.num_stages();
        REQUIRE( tf.num_stages() == s);
        CHECK( tf.order() == td.order());
        CHECK( tf.embedded_order() == td.embedded_order());
        for( unsigned i=0; i<s; i++)
        {
            CHECK( fabs( tf.b(i) - td.b(i)) < 1e-6*(1+fabs(td.b(i))));
            CHECK( fabs( tf.d(i) - td.d(i)) < 1e-6*(1+fabs(td.d(i))));
            CHECK( fabs( tf.c(i) - td.c(i)) < 1e-6*(1+fabs(td.c(i))));
            for( unsigned j=0; j<s; j++)
                CHECK( fabs( tf.a(i,j) - td.a(i,j)) < 1e-6*(1+fabs(td.a(i,j))));
        }
    }
}

TEST_CASE( "SinglestepTimeloop")
{
    // integrate ends exactly at t1 (no accumulated round-off)
    double u0 = 1., u1 = 0., t = 0.;
    std::function<void(double, const double&, double&, double&, double)> step =
        []( double t0, const double& y0, double& t1, double& y1, double dt){
            t1 = t0 + dt; y1 = y0;};
    double dt = GENERATE( 0.1, 0.3); // divisable and not
    dg::SinglestepTimeloop<double> loop( step, dt);
    INFO( "dt "<<dt);
    loop.integrate( t, u0, 1., u1, dg::to::exact);
    CHECK( t == 1.);
    CHECK( u1 == u0);
}


TEST_CASE( "SinglestepTimeloop reset starts a new initial value problem")
{
    // Problem B starts at the end time of problem A, where the stepper would
    // re-use the last stage of A without reset (dt = 0.25 so that the steps
    // land exactly on the end time of A)
    using Vec = std::array<double,2>;
    auto rhs = []( double t, const Vec& y, Vec& yp){
        yp[0] = y[1];
        yp[1] = -y[0] + sin(t);
    };
    const Vec uA{ 1., 0.}, uB{ 0.3, 0.7};
    const double tA = 0., tB = 1., tB_end = 2., dt = 0.25;
    Vec end, endB, fresh;
    SECTION( "Runge-Kutta steppers")
    {
        // FSAL and non-FSAL tableau
        std::string name = GENERATE( as<std::string>{}, "Dormand-Prince-7-4-5",
                "Runge-Kutta-4-4");
        INFO( "Tableau "<<name);
        dg::SinglestepTimeloop<Vec> loop( dg::RungeKutta<Vec>( name, uA), rhs, dt);
        loop.integrate( tA, uA, tB, end);
        loop.reset();
        loop.integrate( tB, uB, tB_end, endB);
        dg::SinglestepTimeloop<Vec>( dg::RungeKutta<Vec>( name, uA), rhs,
            dt).integrate( tB, uB, tB_end, fresh);
        CHECK( endB == fresh);
    }
    SECTION( "Shu-Osher stepper")
    {
        // coefficients 1/2 so that the steps land exactly on the end time
        dg::IdentityFilter id;
        dg::SinglestepTimeloop<Vec> loop( dg::ShuOsher<Vec>( "SSPRK-2-2", uA),
            std::tie( rhs, id), dt);
        loop.integrate( tA, uA, tB, end);
        loop.reset();
        loop.integrate( tB, uB, tB_end, endB);
        dg::SinglestepTimeloop<Vec>( dg::ShuOsher<Vec>( "SSPRK-2-2", uA),
            std::tie( rhs, id), dt).integrate( tB, uB, tB_end, fresh);
        CHECK( endB == fresh);
    }
    SECTION( "Step function with reset function")
    {
        unsigned resets = 0;
        dg::SinglestepTimeloop<double> loop( []( double t0, const double& y0,
            double& t1, double& y1, double dtt){ t1 = t0 + dtt; y1 = y0;}, dt,
            [&resets](){ resets++;});
        double y = 0.;
        loop.reset();
        loop.reset(); // a second reset before integrate resets once
        CHECK( resets == 0); // reset is applied in the next integrate
        loop.integrate( tA, 1., tB, y);
        CHECK( resets == 1);
        loop.integrate( tB, y, tB_end, y);
        CHECK( resets == 1);
    }
}
