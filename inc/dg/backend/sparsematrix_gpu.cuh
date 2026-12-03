#pragma once

#include <vector>
#include <thrust/device_vector.h>
#include <thrust/host_vector.h>
#include "config.h"
#include "sparsematrix_cpu.h"

namespace dg
{
namespace detail
{
// The GPU matrix-vector product sums each row in exactly the order of
// spmv_cpu_kernel, so the result is bitwise equal to the CPU and OpenMP
// versions.
//
// Rows with at most CSR_LONG_ROW entries are a sequential chain of FMAs that
// cannot be split across threads. A thread block therefore first loads
// alpha*A_ij and x_j of a short tile of consecutive rows coalesced into
// shared memory, then one thread per row runs the chain. As on the CPU y is
// not read for beta == 0. The row blocks and the coalesced loads are
// CSR-stream from J. L. Greathouse and M. Daga, "Efficient Sparse
// Matrix-Vector Multiplication on GPUs using the CSR Storage Format", SC14
// (2014), doi:10.1109/SC.2014.68. Unlike there, the rows are not reduced in
// parallel, because that would change the order of summation.
//
// Longer rows have CSR_PARTIAL_SUMS partial sums (see CSR_LONG_ROW). A long
// tile of CSR_GPU_TILE_ROWS consecutive long rows is one thread block, with one
// thread per row and partial sum. Each step loads the next CSR_PARTIAL_SUMS entries of
// every row of the tile coalesced into shared memory, and the threads of a
// warp then read x for neighbouring rows, which is coalesced for averages
// along an outer dimension.
//
// The constants were measured on a TITAN Xp only (FCI interpolation,
// projection, prolongation and average matrices, float and double): the load
// loop of spmv_gpu_rows_short must have a fixed trip count
// CSR_GPU_NNZ_PER_BLOCK / CSR_GPU_BLOCK_SIZE so that all loads of a thread are
// in flight at once
static constexpr int CSR_GPU_BLOCK_SIZE = 128;
static constexpr int CSR_GPU_NNZ_PER_BLOCK = 1024;
static constexpr int CSR_GPU_TILE_ROWS = 16;
// A short tile (one thread block) has at most CSR_GPU_NNZ_PER_BLOCK
// entries, which it keeps in shared memory, and at most as many rows, so that
// a long run of empty rows does not become one tile (that made a matrix with
// 99% empty rows up to 4.8 times slower)
static_assert( CSR_GPU_NNZ_PER_BLOCK >= CSR_LONG_ROW);

// The short tiles of the cache, one thread block per tile
template<class Map, class I, class V, class value_type, class C1, class C2>
__global__ void spmv_gpu_rows_short( const int* RESTRICT short_tiles, Map row_map,
    const I* RESTRICT A_pos, const I* RESTRICT A_idx, const V* RESTRICT A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr)
{
    constexpr int NB = CSR_GPU_NNZ_PER_BLOCK, BS = CSR_GPU_BLOCK_SIZE;
    __shared__ value_type s_ax[NB]; // alpha*A_ij
    __shared__ value_type s_x[NB];  // x_j
    const int c0 = short_tiles[2*blockIdx.x], c1 = short_tiles[2*blockIdx.x+1];
    // the entries of the rows of a tile are contiguous
    const I base = A_pos[row_map(c0)], end = A_pos[row_map(c1-1)+1];
    const int len = end - base;
#pragma unroll
    for( int u = 0; u < NB/BS; u++)
    {
        const int k = threadIdx.x + u*BS;
        if( k < len)
        {
            s_ax[k] = alpha*A_val[base+k];
            s_x[k] = x_ptr[A_idx[base+k]];
        }
    }
    __syncthreads();
    for( int c = c0 + threadIdx.x; c < c1; c += BS)
    {
        const int i = row_map(c);
        const int b = A_pos[i] - base, e = A_pos[i+1] - base;
        if( beta == value_type(1))
        {
            value_type yi = y_ptr[i];
            for( int k = b; k < e; k++)
                yi = DG_FMA( s_ax[k], s_x[k], yi);
            y_ptr[i] = yi;
        }
        else
        {
            value_type temp = 0;
            for( int k = b; k < e; k++)
                temp = DG_FMA( s_ax[k], s_x[k], temp);
            y_ptr[i] = beta == value_type(0) ? temp : DG_FMA( beta, y_ptr[i], temp);
        }
    }
}

// The long tiles of the cache, one thread block per tile.
// blockDim = (CSR_GPU_TILE_ROWS, CSR_PARTIAL_SUMS): threadIdx.x is the row in the
// tile, threadIdx.y the partial sum
template<class Map, class I, class V, class value_type, class C1, class C2>
__global__ void spmv_gpu_rows_long( const int* RESTRICT long_tiles, Map row_map,
    const I* RESTRICT A_pos, const I* RESTRICT A_idx, const V* RESTRICT A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr)
{
    constexpr int R = CSR_GPU_TILE_ROWS, W = CSR_PARTIAL_SUMS;
    __shared__ value_type s_ax[W][R+1]; // alpha*A_ij, then the partial sums
    __shared__ I s_idx[W][R+1];
    // compact rows r0 to r1; row_map(r0+r) is the row of thread row r
    const int r0 = long_tiles[2*blockIdx.x], r1 = long_tiles[2*blockIdx.x+1];
    const int r = threadIdx.x, p = threadIdx.y;
    // thread t loads entry t % W of row t / W
    const int t = p*R + r, lr = t / W, lk = t % W;
    const I lb = r0 + lr < r1 ? A_pos[row_map(r0+lr)] : 0;
    const I llen = r0 + lr < r1 ? A_pos[row_map(r0+lr)+1] - lb : 0;
    const int i = r0 + r < r1 ? row_map(r0+r) : 0;
    const I len = r0 + r < r1 ? A_pos[i+1] - A_pos[i] : 0;
    // the longest row of the tile
    I maxlen = 0;
    for( int q = r0; q < r1; q++)
        maxlen = max( maxlen, A_pos[row_map(q)+1] - A_pos[row_map(q)]);
    value_type v = 0;
    for( I k0 = 0; k0 < maxlen; k0 += W)
    {
        if( k0 + lk < llen)
        {
            s_ax[lk][lr] = alpha*A_val[lb+k0+lk];
            s_idx[lk][lr] = A_idx[lb+k0+lk];
        }
        __syncthreads();
        if( k0 + p < len)
            v = DG_FMA( s_ax[p][r], x_ptr[s_idx[p][r]], v);
        __syncthreads();
    }
    s_ax[p][r] = v;
    __syncthreads();
    for( int off = W/2; off > 0; off /= 2)
    {
        if( p < off)
            v = v + s_ax[p+off][r];
        __syncthreads();
        if( p < off)
            s_ax[p][r] = v;
        __syncthreads();
    }
    if( p == 0 && r0 + r < r1)
        y_ptr[i] = beta == value_type(0) ? v : DG_FMA( beta, y_ptr[i], v);
}

// y = alpha A*x + beta y on the rows of the cache
template<class Map, class I, class V, class value_type, class C1, class C2>
void spmv_gpu_rows( const CSRCache<thrust::device_vector>& cache,
    Map row_map, const I* A_pos , const I* A_idx, const V* A_val,
    value_type alpha, value_type beta, const C1* x_ptr, C2* y_ptr)
{
    if( cache.num_short_tiles() > 0)
        spmv_gpu_rows_short<<<cache.num_short_tiles(), CSR_GPU_BLOCK_SIZE>>>(
            cache.short_tiles(), row_map, A_pos, A_idx, A_val, alpha, beta, x_ptr, y_ptr);
    if( cache.num_long_tiles() > 0)
        spmv_gpu_rows_long<<<cache.num_long_tiles(), dim3( CSR_GPU_TILE_ROWS,
            CSR_PARTIAL_SUMS)>>>( cache.long_tiles(), row_map, A_pos, A_idx, A_val,
            alpha, beta, x_ptr, y_ptr);
}

//y = alpha A*x + beta y on the rows of the cache; cache must be up to date.
//If cache.compact() the empty rows are left unchanged
template<class I, class V, class value_type, class C1, class C2>
void spmv_gpu_kernel(
    const CSRCache<thrust::device_vector>& cache,
    size_t /*A_num_rows*/, size_t /*A_num_cols*/, size_t /*A_nnz*/,
    const I* A_pos , const I* A_idx, const V* A_val,
    value_type alpha, value_type beta, const C1* x_ptr, C2* y_ptr
)
{
    if( cache.compact())
        spmv_gpu_rows( cache, ScatterMap{cache.row_map()}, A_pos, A_idx, A_val,
            alpha, beta, x_ptr, y_ptr);
    else
        spmv_gpu_rows( cache, IdentityMap{}, A_pos, A_idx, A_val, alpha,
            beta, x_ptr, y_ptr);
}

} // namespace detail
} // namespace dg
