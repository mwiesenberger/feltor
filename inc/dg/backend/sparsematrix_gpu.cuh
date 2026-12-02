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
// alpha*A_ij and x_j of a group of consecutive short rows coalesced into
// shared memory, then one thread per row runs the chain. As on the CPU y is
// not read for beta == 0. The row blocks and the coalesced loads are
// CSR-stream from J. L. Greathouse and M. Daga, "Efficient Sparse
// Matrix-Vector Multiplication on GPUs using the CSR Storage Format", SC14
// (2014), doi:10.1109/SC.2014.68. Unlike there, the rows are not reduced in
// parallel, because that would change the order of summation.
//
// Longer rows have CSR_PARTIAL_SUMS partial sums (see spmv_long_row). A tile
// of CSR_GPU_TILE_ROWS consecutive long rows is one thread block, with one
// thread per row and partial sum. Each step loads the next CSR_PARTIAL_SUMS entries of
// every row of the tile coalesced into shared memory, and the threads of a
// warp then read x for neighbouring rows, which is coalesced for averages
// along an outer dimension.
//
// The constants were measured on a TITAN Xp only (FCI interpolation,
// projection, prolongation and average matrices, float and double): the load
// loop of the stream kernel must have a fixed trip count
// CSR_GPU_NNZ_PER_BLOCK / CSR_GPU_BLOCK_SIZE so that all loads of a thread are
// in flight at once
static constexpr int CSR_GPU_BLOCK_SIZE = 128;
static constexpr int CSR_GPU_NNZ_PER_BLOCK = 1024;
static constexpr int CSR_GPU_TILE_ROWS = 16;

// Partition of the rows into thread blocks: stream block b computes the short
// rows blocks[2b] to blocks[2b+1], tile t the long rows tiles[2t] to
// tiles[2t+1]. It depends only on the row offsets, i.e. the sparsity pattern
struct CSRCache_gpu
{
    void forget()
    {
        m_active = false;
        m_blocks.clear();
        m_tiles.clear();
    }
    bool isUpToDate() const { return m_active;}
    // pos is the device pointer to the num_rows + 1 row offsets
    template<class I>
    void update( size_t num_rows, const I* pos)
    {
        thrust::host_vector<I> h_pos( thrust::device_pointer_cast( pos),
            thrust::device_pointer_cast( pos) + num_rows + 1);
        auto is_long = [&]( int r){ return h_pos[r+1] - h_pos[r] > CSR_LONG_ROW;};
        std::vector<int> blocks, tiles;
        int r = 0;
        while( r < (int)num_rows)
        {
            const int r0 = r;
            if( is_long( r0))
            {
                while( r < (int)num_rows && is_long( r) && r - r0 < CSR_GPU_TILE_ROWS)
                    r++;
                tiles.push_back( r0);
                tiles.push_back( r);
            }
            else
            {
                while( r < (int)num_rows && !is_long( r)
                    && h_pos[r+1] - h_pos[r0] <= CSR_GPU_NNZ_PER_BLOCK)
                    r++;
                blocks.push_back( r0);
                blocks.push_back( r);
            }
        }
        m_blocks.assign( blocks.begin(), blocks.end());
        m_tiles.assign( tiles.begin(), tiles.end());
        m_active = true;
    }
    const int* blocks() const { return thrust::raw_pointer_cast( m_blocks.data());}
    size_t num_blocks() const { return m_blocks.size()/2;}
    const int* tiles() const { return thrust::raw_pointer_cast( m_tiles.data());}
    size_t num_tiles() const { return m_tiles.size()/2;}

    private:
    bool m_active = false;
    thrust::device_vector<int> m_blocks, m_tiles;
};

template<class I, class V, class value_type, class C1, class C2>
__global__ void spmv_csr_stream_kernel( const int* RESTRICT blocks,
    const I* RESTRICT A_pos, const I* RESTRICT A_idx, const V* RESTRICT A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr)
{
    constexpr int NB = CSR_GPU_NNZ_PER_BLOCK, BS = CSR_GPU_BLOCK_SIZE;
    __shared__ value_type s_ax[NB]; // alpha*A_ij
    __shared__ value_type s_x[NB];  // x_j
    const int r0 = blocks[2*blockIdx.x], r1 = blocks[2*blockIdx.x+1];
    const I base = A_pos[r0], end = A_pos[r1];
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
    for( int i = r0 + threadIdx.x; i < r1; i += BS)
    {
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

// blockDim = (CSR_GPU_TILE_ROWS, CSR_PARTIAL_SUMS): threadIdx.x is the row in the
// tile, threadIdx.y the partial sum
template<class I, class V, class value_type, class C1, class C2>
__global__ void spmv_csr_tile_kernel( const int* RESTRICT tiles,
    const I* RESTRICT A_pos, const I* RESTRICT A_idx, const V* RESTRICT A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr)
{
    constexpr int R = CSR_GPU_TILE_ROWS, W = CSR_PARTIAL_SUMS;
    __shared__ value_type s_ax[W][R+1]; // alpha*A_ij, then the partial sums
    __shared__ I s_idx[W][R+1];
    const int r0 = tiles[2*blockIdx.x], r1 = tiles[2*blockIdx.x+1];
    const int r = threadIdx.x, p = threadIdx.y;
    // thread t loads entry t % W of row t / W
    const int t = p*R + r, lr = t / W, lk = t % W;
    const I lb = r0 + lr < r1 ? A_pos[r0+lr] : 0;
    const I llen = r0 + lr < r1 ? A_pos[r0+lr+1] - lb : 0;
    const I len = r0 + r < r1 ? A_pos[r0+r+1] - A_pos[r0+r] : 0;
    // the longest row of the tile
    I maxlen = 0;
    for( int i = r0; i < r1; i++)
        maxlen = max( maxlen, A_pos[i+1] - A_pos[i]);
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
        y_ptr[r0+r] = beta == value_type(0) ? v : DG_FMA( beta, y_ptr[r0+r], v);
}

//y = alpha A*x + beta y
template<class I, class V, class value_type, class C1, class C2>
void spmv_gpu_kernel(
    CSRCache_gpu& cache,
    size_t A_num_rows, size_t /*A_num_cols*/, size_t /*A_nnz*/,
    const I* A_pos , const I* A_idx, const V* A_val,
    value_type alpha, value_type beta, const C1* x_ptr, C2* y_ptr
)
{
    if( A_num_rows == 0)
        return;
    if( not cache.isUpToDate())
        cache.update( A_num_rows, A_pos);
    if( cache.num_blocks() > 0)
        spmv_csr_stream_kernel<<<cache.num_blocks(), CSR_GPU_BLOCK_SIZE>>>(
            cache.blocks(), A_pos, A_idx, A_val, alpha, beta, x_ptr, y_ptr);
    if( cache.num_tiles() > 0)
        spmv_csr_tile_kernel<<<cache.num_tiles(), dim3( CSR_GPU_TILE_ROWS,
            CSR_PARTIAL_SUMS)>>>( cache.tiles(), A_pos, A_idx, A_val, alpha, beta,
            x_ptr, y_ptr);
}

} // namespace detail
} // namespace dg
