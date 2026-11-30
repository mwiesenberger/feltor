#include <iostream>
#include <iomanip>
#include <functional>
#include <array>

#include "backend/typedefs.h"
#include "topology/evaluation.h"
#include "topology/grid.h"
#include "arakawa.h"
#include "runge_kutta.h"
#include "adaptive.h"

#include "catch2/catch_all.hpp"

//![function]
template<class real_type>
struct RHS
{
    RHS( real_type damping, real_type omega_0, real_type omega_drive) :
        m_d( damping), m_w0( omega_0), m_wd( omega_drive){}
    void operator()( real_type t, const std::array<real_type,2>& y,
            std::array<real_type,2>& yp)
    {
        //damped driven harmonic oscillator
        // x -> y[0] , v -> y[1]
        yp[0] = y[1];
        yp[1] = -2*m_d*m_w0*y[1] - m_w0*m_w0*y[0] + sin(m_wd*t);
    }
    void operator()( real_type alpha, real_type t, std::array<real_type,2>& y,
            const std::array<real_type,2>& yp)
    {
        // y - alpha RHS( t, y) = rho
        // can be solved analytically
        y[1] = ( yp[1] + alpha*sin(m_wd*t) - alpha* m_w0*m_w0*yp[0])/
               (1+2*alpha*m_d*m_w0+alpha*alpha*m_w0*m_w0);
        y[0] = yp[0] + alpha*y[1];
    }
    private:
    real_type m_d, m_w0, m_wd;
};
//![function]

inline std::array<double, 2> solution( double t, double damping, double omega_0,
        double omega_drive)
{
    double tmp1 = (2.*omega_0*damping);
    double tmp2 = (omega_0*omega_0 - omega_drive*omega_drive)/omega_drive;
    double amp = 1./sqrt( tmp1*tmp1 + tmp2*tmp2);
    double phi = atan( 2.*omega_drive*omega_0*damping/
            (omega_drive*omega_drive-omega_0*omega_0));

    double x = amp*sin(omega_drive*t+phi)/omega_drive;
    double v = amp*cos(omega_drive*t+phi);
    return {x,v};
}

TEST_CASE( "Adaptive")
{
    INFO("Test correct implementation of adaptive methods "
        <<"at the example of the damped driven harmonic oscillator");
    //![doxygen]
    //... in main
    //set start and end time
    double t_start = 0., t_end = 1.;
    //set physical parameters and initial condition
    const double damping = 0.2, omega_0 = 1.0, omega_drive = 0.9;
    std::array<double,2> u_start = solution(t_start, damping, omega_0,
            omega_drive), u_end(u_start);
    //construct a rhs with the right interface
    RHS<double> rhs( damping, omega_0, omega_drive);
    //integration
    using Vec = std::array<double,2>;
    SECTION( "Dormand-Prince-7-4-5")
    {
        dg::Adaptive<dg::ERKStep<Vec>> adapt( "Dormand-Prince-7-4-5", u_start);
        dg::AdaptiveTimeloop<Vec>( adapt, rhs, dg::pid_control, dg::fast_l2norm,
                1e-6, 1e-10).integrate( t_start, u_start, t_end, u_end);
        //now compute error
        dg::blas1::axpby( 1., solution(t_end, damping, omega_0, omega_drive), -1.,
                u_end);
        double err = dg::fast_l2norm(u_end);
        INFO("With "<<adapt.nsteps()<<"\t Dormand Prince steps norm of error is "
                  << err);
        CHECK( err < 1e-6);
    }
    //![doxygen]
}

// Precision dependent tolerances: return d for double and f for float
template<class real_type>
static real_type tol( double d, double f)
{
    return std::is_same_v<real_type,double> ? d : f;
}

TEMPLATE_TEST_CASE( "Adaptive methods", "", double, float)
{
    INFO("Test adaptive methods at the example of the damped driven harmonic"
        <<" oscillator");
    using real_type = TestType;
    using Vec = std::array<real_type,2>;
    const real_type t_start = 0, t_end = 1;
    const real_type damping = 0.2, omega_0 = 1.0, omega_drive = 0.9;
    RHS<real_type> rhs( damping, omega_0, omega_drive);
    // the initial condition rounded to real_type
    const std::array<double,2> start = solution( t_start, damping, omega_0,
        omega_drive);
    Vec u_start = { (real_type)start[0], (real_type)start[1]}, u_end(u_start);
    // the error of u_end at t_end computed in double
    auto error = [=]( const Vec& u1){
        std::array<double,2> diff = { u1[0], u1[1]};
        dg::blas1::axpby( 1., solution( t_end, damping, omega_0, omega_drive),
                -1., diff);
        return dg::fast_l2norm( diff);
    };
    const real_type rtol = tol<real_type>( 1e-6, 1e-5);
    const real_type atol = tol<real_type>( 1e-10, 1e-7);
    SECTION("Explicit Methods")
    {
        auto name = GENERATE( as<std::string>{},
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
        SECTION( "Integrate")
        {
            dg::Adaptive<dg::ERKStep<Vec>> adapt( name, u_start);
            dg::AdaptiveTimeloop<Vec>( adapt, rhs, dg::pid_control, dg::fast_l2norm,
                    rtol, atol).integrate( t_start, u_start, t_end, u_end);
            double err = error( u_end);

            INFO( "With "<<std::setw(6)<<adapt.nsteps()
                      <<" steps norm of error in "
                      <<std::setw(24)<<name<<"\t"<<err);
            CHECK( err < tol<real_type>( 1e-5, 2e-4));
        }
        SECTION( "Domain restriction")
        {
            real_type dt = 0;
            real_type t_start = 0;
            real_type t_end = 10;
            real_type u_start = 1.0, u_end;
            auto rhs = [](real_type, real_type y, real_type& yp){
                    yp = y;
            };
            dg::Adaptive<dg::ERKStep<real_type>> adapt( name,u_start);
            dg::AdaptiveTimeloop<real_type> odeint( adapt,
                    rhs, dg::pid_control, dg::fast_l2norm, rtol, atol);
            odeint.integrate_in_domain( t_start, u_start, t_end, u_end, dt,
                    dg::RealGrid1d<real_type>( 0., 100., 1,1), rtol);
            double analytic = log( 100.);
            double err = fabs( t_end - analytic);
            INFO( "With "<<std::setw(6)<<adapt.nsteps()
                      <<" steps norm of error in "
                      <<std::setw(24)<<name<<"\t"<<err);
            CHECK( err < tol<real_type>( 1e-4, 1e-3));
        }
    }
    ///-------------------------------Implicit Methods----------------------//
    SECTION( "Implicit Methods")
    {
        auto name = GENERATE( as<std::string>{},
            "SDIRK-2-1-2",
            "Cavaglieri-3-1-2 (implicit)",
            "SDIRK-4-2-3",
            "Kvaerno-4-2-3",
            "Cavaglieri-4-2-3 (implicit)",
            "ARK-4-2-3 (implicit)",
            "Cash-5-2-4",
            "Cash-5-3-4",
            "SDIRK-5-3-4",
            "ARK-6-3-4 (implicit)",
            "Kvaerno-7-4-5",
            "ARK-8-4-5 (implicit)"
        );
        dg::Adaptive< dg::DIRKStep< Vec > > adapt( name, u_start);

        dg::AdaptiveTimeloop<Vec> odeint(
                    adapt, std::tie(rhs,rhs), dg::pid_control, dg::fast_l2norm,
                    rtol, atol);
        // Test integrate at least
        dg::blas1::copy( u_start, u_end);
        unsigned maxout = 10; //force it to make smaller steps than it wants
        real_type deltaT = (t_end-t_start)/(real_type)maxout;
        real_type time = t_start;
        for( unsigned u=1; u<=maxout; u++)
        {
            odeint.integrate( time, u_end, t_start + u*deltaT, u_end,
                u<maxout ? dg::to::at_least :  dg::to::exact);
        }
        //odeint.integrate( t_start, u_start, t_end, u_end);

        double err = error( u_end);
        INFO( "With "<<std::setw(6)<<adapt.nsteps()
                  <<" steps norm of error in "
                  <<std::setw(24)<<name<<"\t"<<err);
        CHECK( err < tol<real_type>( 1e-5, 2e-4));
    }
    SECTION( "Controllers")
    {
        // pid_control falls back to pi_control and i_control in the first
        // steps, imex_control uses ex_control and im_control
        dg::Adaptive<dg::ERKStep<Vec>> adapt( "Bogacki-Shampine-4-2-3", u_start);
        SECTION( "pid_control")
        {
            dg::AdaptiveTimeloop<Vec>( adapt, rhs, dg::pid_control,
                dg::fast_l2norm, rtol, atol).integrate( t_start, u_start, t_end,
                u_end);
        }
        SECTION( "imex_control")
        {
            dg::AdaptiveTimeloop<Vec>( adapt, rhs, dg::imex_control, dg::fast_l2norm,
                rtol, atol).integrate( t_start, u_start, t_end, u_end);
        }
        double err = error( u_end);
        INFO( "With "<<adapt.nsteps()<<" steps norm of error is "<<err);
        CHECK( adapt.nsteps() > 1);
        CHECK( err < tol<real_type>( 1e-5, 2e-4));
    }
}

TEST_CASE( "AdaptiveTimeloop")
{
    double u0 = 1., u1 = 0., t = 0.;
    SECTION( "Tiny last step")
    {
        // A step function that keeps dt: the first step lands just before t1
        dg::AdaptiveTimeloop<double> loop( []( double t0, const double& y0,
            double& t1, double& y1, double&dt){ t1 = t0 + dt; y1 = y0;});
        loop.set_dt( 1.-1e-12);
        CHECK_NOTHROW( loop.integrate( t, u0, 1., u1, dg::to::exact));
        CHECK( t == 1.);
        CHECK( u1 == u0);
    }
    SECTION( "Failure to converge")
    {
        // A step function that rejects every step and reduces dt
        dg::AdaptiveTimeloop<double> loop( []( double t0, const double& y0,
            double& t1, double& y1, double&dt){ t1 = t0; y1 = y0; dt *= 1e-3;});
        loop.set_dt( 0.1);
        CHECK_THROWS_AS( loop.integrate( t, u0, 1., u1, dg::to::exact), dg::Error);
    }
}

TEST_CASE( "AdaptiveTimeloop reset starts a new initial value problem")
{
    // Without reset the step size controller of problem B remembers the steps
    // of problem A (and the stepper its last stage if B starts where A ends)
    using Vec = std::array<double,2>;
    RHS rhs( 0.2, 1.0, 0.9);
    const Vec uA{ 1., 0.}, uB{ 0.3, 0.7};
    double tB = GENERATE( 0., 1.);
    INFO( "Problem B starts at "<<tB);
    Vec end, endB, fresh;
    dg::AdaptiveTimeloop<Vec> loop( dg::Adaptive<dg::ERKStep<Vec>>(
        "Dormand-Prince-7-4-5", uA), rhs, dg::pid_control, dg::fast_l2norm,
        1e-6, 1e-10);
    const dg::AdaptiveTimeloop<Vec> loop0( loop); // copy of the fresh loop
    loop.integrate( 0., uA, 1., end);
    SECTION( "integrate")
    {
        loop.reset();
        loop.integrate( tB, uB, tB+1., endB);
        dg::AdaptiveTimeloop<Vec>( loop0).integrate( tB, uB, tB+1., fresh);
        CHECK( endB == fresh);
    }
    SECTION( "integrate_in_domain")
    {
        struct Everywhere{ bool contains( const Vec&) const { return true;}};
        double tB_end = tB+1., tB_end_fresh = tB+1.;
        loop.reset();
        loop.integrate_in_domain( tB, uB, tB_end, endB, 0., Everywhere(), 1e-6);
        dg::AdaptiveTimeloop<Vec> fresh_loop( loop0);
        fresh_loop.integrate_in_domain( tB, uB, tB_end_fresh, fresh, 0.,
            Everywhere(), 1e-6);
        CHECK( endB == fresh);
    }
}
