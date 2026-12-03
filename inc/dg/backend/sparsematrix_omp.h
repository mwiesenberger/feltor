#pragma once
namespace dg
{
namespace detail
{
// !!! Do not edit by hand:
// 1. copy spmv_cpu_short_rows, spmv_cpu_long_rows and spmv_cpu_kernel from sparsematrix_cpu.h
// 2. uncomment the pragma omp for
// 3. Rename cpu to omp

// rows [r0,r1) are short: one FMA chain per row in storage order
template<class I, class V, class value_type, class C1, class C2>
void spmv_omp_short_rows( int r0, int r1,
    const I* RESTRICT A_pos , const I* RESTRICT A_idx, const V* RESTRICT  A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr
)
{
    if( beta == value_type(1))
    {
    #pragma omp for nowait
        for(int i = r0; i < r1; i++)
            for (int jj = A_pos[i]; jj < A_pos[i+1]; jj++)
            {
                int j = A_idx[jj];
                y_ptr[i] = DG_FMA( alpha*A_val[jj], x_ptr[j], y_ptr[i]);
            }
    }
    else
    {
    #pragma omp for nowait
        for(int i = r0; i < r1; i++)
        {
            value_type temp = 0;
            for (int jj = A_pos[i]; jj < A_pos[i+1]; jj++)
            {
                int j = A_idx[jj];
                temp = DG_FMA( alpha*A_val[jj], x_ptr[j], temp);
            }
            // y is not read for beta == 0, so NaN or Inf in y are removed
            y_ptr[i] = beta == value_type(0) ? temp : DG_FMA( beta, y_ptr[i], temp);
        }
    }
}

// rows [r0,r1) are long: partial sums, see spmv_long_row
template<class I, class V, class value_type, class C1, class C2>
void spmv_omp_long_rows( int r0, int r1,
    const I* RESTRICT A_pos , const I* RESTRICT A_idx, const V* RESTRICT  A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr
)
{
    #pragma omp for nowait
    for(int i = r0; i < r1; i++)
    {
        value_type temp = spmv_long_row( A_pos[i], A_pos[i+1], A_idx, A_val,
            alpha, x_ptr);
        y_ptr[i] = beta == value_type(0) ? temp : DG_FMA( beta, y_ptr[i], temp);
    }
}

//y = alpha A*x + beta y; cache must be up to date (without limits)
template<template<class> class Vector, class I, class V, class value_type, class C1, class C2>
void spmv_omp_kernel(
    const CSRCache<Vector>& cache,
    size_t /*A_num_rows*/, size_t /*A_num_cols*/, size_t /*A_nnz*/,
    const I* RESTRICT A_pos , const I* RESTRICT A_idx, const V* RESTRICT  A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr
)
{
    const int* blocks = cache.blocks();
    const int* tiles = cache.tiles();
    for( unsigned b = 0; b < cache.num_blocks(); b++)
        spmv_omp_short_rows( blocks[2*b], blocks[2*b+1], A_pos, A_idx, A_val,
            alpha, beta, x_ptr, y_ptr);
    for( unsigned t = 0; t < cache.num_tiles(); t++)
        spmv_omp_long_rows( tiles[2*t], tiles[2*t+1], A_pos, A_idx, A_val,
            alpha, beta, x_ptr, y_ptr);
}

}//namespace detail
}//namespace dg
