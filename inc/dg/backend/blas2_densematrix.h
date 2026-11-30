#pragma once

#include "densematrix.h"

namespace dg{
namespace blas2{
namespace detail{

// s.a. the detail::gemm algorithm in runge_kutta.h
template< class Matrix, class Vector1, class Vector2>
inline void doSymv(
              get_value_type<Vector1> alpha,
              Matrix&& m,
              const Vector1& x,
              get_value_type<Vector1> beta,
              Vector2& y,
              DenseMatrixTag)
{
    static_assert( std::is_same<get_execution_policy<Matrix>,
                                get_execution_policy<Vector2>>::value,
                "Dense Matrix and output Vector type must have same execution policy");
    static_assert( std::is_same<get_tensor_category<
                            typename std::decay_t<Matrix>::container_type>,
                        get_tensor_category<Vector2>>::value,
                "Dense Matrix and output Vector type must have same data layout");
    const unsigned size = x.size();
    if( size != m.num_cols()) {
        throw Error( Message(_ping_)<<"x has the wrong size "<<x.size()<<" Number of columns is "<<m.num_cols());
    }
    if( size == 0)
    {
        dg::blas1::scal( y, beta);
        return;
    }

    // Make sure Axpby uses the correct value type
    get_value_type<Vector1> one = 1;
    // Sum 8 columns per pass, then the remaining columns in one pass
    // (every pass reads and writes y)
    unsigned i=0;
    for( ; i+8 <= size; i+=8)
        dg::blas1::evaluate( y, dg::Axpby( alpha, i == 0 ? beta : one), dg::PairSum(),
                x[i+0], *m.get()[i+0],
                x[i+1], *m.get()[i+1],
                x[i+2], *m.get()[i+2],
                x[i+3], *m.get()[i+3],
                x[i+4], *m.get()[i+4],
                x[i+5], *m.get()[i+5],
                x[i+6], *m.get()[i+6],
                x[i+7], *m.get()[i+7]);
    switch( size - i)
    {
        case 1:
        dg::blas1::evaluate( y, dg::Axpby( alpha, i == 0 ? beta : one), dg::PairSum(),
                x[i+0], *m.get()[i+0]
                ); break;
        case 2:
        dg::blas1::evaluate( y, dg::Axpby( alpha, i == 0 ? beta : one), dg::PairSum(),
                x[i+0], *m.get()[i+0],
                x[i+1], *m.get()[i+1]
                ); break;
        case 3:
        dg::blas1::evaluate( y, dg::Axpby( alpha, i == 0 ? beta : one), dg::PairSum(),
                x[i+0], *m.get()[i+0],
                x[i+1], *m.get()[i+1],
                x[i+2], *m.get()[i+2]
                ); break;
        case 4:
        dg::blas1::evaluate( y, dg::Axpby( alpha, i == 0 ? beta : one), dg::PairSum(),
                x[i+0], *m.get()[i+0],
                x[i+1], *m.get()[i+1],
                x[i+2], *m.get()[i+2],
                x[i+3], *m.get()[i+3]
                ); break;
        case 5:
        dg::blas1::evaluate( y, dg::Axpby( alpha, i == 0 ? beta : one), dg::PairSum(),
                x[i+0], *m.get()[i+0],
                x[i+1], *m.get()[i+1],
                x[i+2], *m.get()[i+2],
                x[i+3], *m.get()[i+3],
                x[i+4], *m.get()[i+4]
                ); break;
        case 6:
        dg::blas1::evaluate( y, dg::Axpby( alpha, i == 0 ? beta : one), dg::PairSum(),
                x[i+0], *m.get()[i+0],
                x[i+1], *m.get()[i+1],
                x[i+2], *m.get()[i+2],
                x[i+3], *m.get()[i+3],
                x[i+4], *m.get()[i+4],
                x[i+5], *m.get()[i+5]
                ); break;
        case 7:
        dg::blas1::evaluate( y, dg::Axpby( alpha, i == 0 ? beta : one), dg::PairSum(),
                x[i+0], *m.get()[i+0],
                x[i+1], *m.get()[i+1],
                x[i+2], *m.get()[i+2],
                x[i+3], *m.get()[i+3],
                x[i+4], *m.get()[i+4],
                x[i+5], *m.get()[i+5],
                x[i+6], *m.get()[i+6]
                ); break;
        default: break;
    }
}

template< class Matrix, class Vector1, class Vector2>
inline void doSymv(
              Matrix&& m,
              const Vector1& x,
              Vector2& y,
              DenseMatrixTag)
{
    doSymv( 1., std::forward<Matrix>(m), x, 0., y, DenseMatrixTag());
}

} //namespace detail
} //namespace blas2
} //namespace dg
