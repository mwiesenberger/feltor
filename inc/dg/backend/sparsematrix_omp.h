#pragma once
namespace dg
{
namespace detail
{
// !!! Do not edit by hand:
// 1. copy spmv_cpu_rows_short, spmv_cpu_rows_long, spmv_cpu_rows and
//    spmv_cpu_kernel from sparsematrix_cpu.h
// 2. uncomment the pragma omp for
// 3. Rename cpu to omp

// The short tiles of the cache: one FMA chain per row in storage
// order
template<class Map, template<class> class Vector, class I, class V, class value_type, class C1, class C2>
void spmv_omp_rows_short( const CSRCache<Vector>& cache, Map row_map,
    const I* RESTRICT A_pos , const I* RESTRICT A_idx, const V* RESTRICT  A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr
)
{
    const int* short_tiles = cache.short_tiles();
    for( unsigned t = 0; t < cache.num_short_tiles(); t++)
    {
        const int c0 = short_tiles[2*t], c1 = short_tiles[2*t+1];
        if( beta == value_type(1))
        {
        #pragma omp for nowait
            for(int c = c0; c < c1; c++)
            {
                const int i = row_map(c);
                for (int jj = A_pos[i]; jj < A_pos[i+1]; jj++)
                {
                    int j = A_idx[jj];
                    y_ptr[i] = DG_FMA( alpha*A_val[jj], x_ptr[j], y_ptr[i]);
                }
            }
        }
        else
        {
        #pragma omp for nowait
            for(int c = c0; c < c1; c++)
            {
                const int i = row_map(c);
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
}

// The long tiles of the cache: partial sums, see CSR_LONG_ROW
template<class Map, template<class> class Vector, class I, class V, class value_type, class C1, class C2>
void spmv_omp_rows_long( const CSRCache<Vector>& cache, Map row_map,
    const I* RESTRICT A_pos , const I* RESTRICT A_idx, const V* RESTRICT  A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr
)
{
    const int* long_tiles = cache.long_tiles();
    for( unsigned t = 0; t < cache.num_long_tiles(); t++)
    {
    #pragma omp for nowait
        for(int c = long_tiles[2*t]; c < long_tiles[2*t+1]; c++)
        {
            const int i = row_map(c);
            constexpr int W = CSR_PARTIAL_SUMS;
            value_type v[W];
            for( int q = 0; q < W; q++)
                v[q] = value_type(0);
            const I e = A_pos[i+1];
            I k = A_pos[i];
            for( ; k + W <= e; k += W)
                for( int q = 0; q < W; q++)
                    v[q] = DG_FMA( alpha*A_val[k+q], x_ptr[A_idx[k+q]], v[q]);
            for( int q = 0; k + q < e; q++)
                v[q] = DG_FMA( alpha*A_val[k+q], x_ptr[A_idx[k+q]], v[q]);
            for( int off = W/2; off > 0; off /= 2)
                for( int l = 0; l < off; l++)
                    v[l] = v[l] + v[l+off];
            y_ptr[i] = beta == value_type(0) ? v[0] : DG_FMA( beta, y_ptr[i], v[0]);
        }
    }
}

// y = alpha A*x + beta y on the rows of the cache
template<class Map, template<class> class Vector, class I, class V, class value_type, class C1, class C2>
void spmv_omp_rows( const CSRCache<Vector>& cache, Map row_map,
    const I* RESTRICT A_pos , const I* RESTRICT A_idx, const V* RESTRICT  A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr
)
{
    spmv_omp_rows_short( cache, row_map, A_pos, A_idx, A_val, alpha, beta, x_ptr,
        y_ptr);
    spmv_omp_rows_long( cache, row_map, A_pos, A_idx, A_val, alpha, beta, x_ptr,
        y_ptr);
}

//y = alpha A*x + beta y on the rows of the cache; cache must be up to date
//(without limits). If cache.compact() the empty rows are left unchanged
template<template<class> class Vector, class I, class V, class value_type, class C1, class C2>
void spmv_omp_kernel(
    const CSRCache<Vector>& cache,
    size_t /*A_num_rows*/, size_t /*A_num_cols*/, size_t /*A_nnz*/,
    const I* RESTRICT A_pos , const I* RESTRICT A_idx, const V* RESTRICT  A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr
)
{
    if( cache.compact())
        spmv_omp_rows( cache, ScatterMap{cache.row_map()}, A_pos, A_idx, A_val,
            alpha, beta, x_ptr, y_ptr);
    else
        spmv_omp_rows( cache, IdentityMap{}, A_pos, A_idx, A_val, alpha,
            beta, x_ptr, y_ptr);
}

}//namespace detail
}//namespace dg
