/*
 * %%%%%%%%%%%%%%%%%%%%%%%Original development%%%%%%%%%%%%%%%%%%%%%%%%%
 *  Copyright (c) 2016 Inria and University Pierre and Marie Curie
 *  All rights reserved.
 * %%%%%%%%%%%%%%%%%%%%%%%Modifications and further additions%%%%%%%%%%
 *  Matthias Wiesenberger, 2017, within FELTOR and EXBLAS licenses
 */
/**
 *  @file exdot_cuda.cuh
 *  @brief CUDA version of exdot
 *
 *  @authors
 *    Developers : \n
 *        Roman Iakymchuk  -- roman.iakymchuk@lip6.fr \n
 *        Sylvain Collange -- sylvain.collange@inria.fr \n
 *        Matthias Wiesenberger -- mattwi@fysik.dtu.dk
 */
#pragma once
#include <algorithm>
#include <vector>
#include "thrust/device_vector.h"
#include "../exceptions.h"
#include "accumulate.cuh"

namespace dg
{
namespace exblas{
///@cond
namespace gpu{

////////////////////////////////////////////////////////////////////////////////
// Main Kernels
////////////////////////////////////////////////////////////////////////////////
//In the first kernel each block produces exactly one superacc (because threads within a block can be synchronized and shared memory lives for a block )
//the second kernel reduces all superaccs from the first kernel (because we need a global synchronization, which is induced by separate kernel launches)

// Exact sum of f( x_0[i], x_1[i], ...): each block writes one superacc per
// component k of the values of f, at d_PartialSuperaccs[ (k*gridDim.x+blockIdx.x)*BIN_COUNT]
template<unsigned NBFPE, unsigned WARP_COUNT, class Functor, class ...PointerOrValues>
__global__ void ExDOT(
    int64_t *d_PartialSuperaccs,
    const unsigned NbElements,
    volatile bool* error,
    Functor f,
    PointerOrValues ...xs
) {
    using value_type = get_result_type<Functor, PointerOrValues...>;
    constexpr unsigned K = ValueTraits<value_type>::K;
    __shared__ int64_t l_sa[K * WARP_COUNT * BIN_COUNT]; //shared variables live for a thread block (39 rows, 16 columns per component!)
    int64_t *l_workingBase = l_sa + (threadIdx.x & (WARP_COUNT - 1)); //the bitwise & with 15 is a modulo operation: threadIdx.x % 16
    //Initialize superaccs, all threads of the block share the work
    for (unsigned i = threadIdx.x; i < K*WARP_COUNT*BIN_COUNT; i += blockDim.x)
        l_sa[i] = 0;
    __syncthreads(); //syncs all threads in a block (but not across blocks)

    //Read data from global memory and scatter it to sub-superaccs
    double a[K][NBFPE] = {{0.0}};
    for(unsigned pos = blockIdx.x*blockDim.x+threadIdx.x; pos < NbElements; pos += gridDim.x*blockDim.x) {
        value_type v = f( get_element(xs,pos)...);
        #pragma unroll
        for( unsigned k=0; k<K; k++)
        {
            int64_t* base = l_workingBase + k*WARP_COUNT*BIN_COUNT;
            double x = get_result( v, k);

            //Check if the input is sane
            if( !isfinite(x) ) *error = true;

            #pragma unroll
            for(unsigned i = 0; i != NBFPE; ++i) {
                double s;
                a[k][i] = KnuthTwoSum(a[k][i], x, &s);
                x = s;
            }
            if (x != 0.0) {
                Accumulate(base, x, WARP_COUNT);
                // Flush FPEs to superaccs
                #pragma unroll
                for(unsigned i = 0; i != NBFPE; ++i) {
                    Accumulate(base, a[k][i], WARP_COUNT);
                    a[k][i] = 0.0;
                }
            }
        }
    }
	//Flush FPEs to superaccs
    #pragma unroll
    for( unsigned k=0; k<K; k++)
    #pragma unroll
    for(unsigned i = 0; i != NBFPE; ++i)
        Accumulate(l_workingBase + k*WARP_COUNT*BIN_COUNT, a[k][i], WARP_COUNT);
    __syncthreads();

    //Merge sub-superaccs into work-group partial-accumulator ( ATTENTION: PartialSuperacc is transposed!)
    //The K components are merged by separate threads (needs blockDim.x >= K*BIN_COUNT)
    unsigned pos = threadIdx.x;
    if(pos < K*WARP_COUNT) {
        int imin = IMIN, imax = IMAX;
        Normalize( l_sa + (pos/WARP_COUNT)*WARP_COUNT*BIN_COUNT + (pos & (WARP_COUNT-1)), imin, imax, WARP_COUNT);
    }
    __syncthreads();

    if (pos < K*BIN_COUNT) {
        unsigned k = pos / BIN_COUNT, bin = pos % BIN_COUNT;
        int64_t sum = 0;

        for(unsigned i = 0; i < WARP_COUNT; i++)
            sum += l_sa[pos * WARP_COUNT + i]; // pos = k*BIN_COUNT + bin

        d_PartialSuperaccs[(k*gridDim.x + blockIdx.x) * BIN_COUNT + bin] = sum;
    }

    __syncthreads();
    if (pos < K) {
        int imin = IMIN, imax = IMAX;
        Normalize(&d_PartialSuperaccs[(pos*gridDim.x + blockIdx.x) * BIN_COUNT], imin, imax);
    }
}

////////////////////////////////////////////////////////////////////////////////
// Merging
////////////////////////////////////////////////////////////////////////////////
////////////// parameters for Kernel execution            //////////////////////
// ATTENTION The following values were only measured on a TITAN Xp and should
// be reevaluated on an A100. Only the cap on the number of blocks adapts to
// the device at runtime
static constexpr unsigned WARP_COUNT            = 16;  //# of sub superaccs per block in ExDOT
static constexpr unsigned EXDOT_BLOCK_THREADS   = 128; //# threads per block in ExDOT
static constexpr unsigned MIN_ITEMS_PER_THREAD  = 16;  //# of elements per thread before we add blocks beyond MERGE_SIZE
static constexpr unsigned MERGE_SIZE            = 64;  //# of superaccs a block sums; <= 128 since normalized words are < 2^56
static constexpr unsigned MERGE_BLOCK_THREADS   = 64;  //we need minimum 39 of those
static constexpr unsigned MAX_PARTIAL_SUPERACCS = MERGE_SIZE*MERGE_SIZE; //what the two merge kernels can handle

// The partial superaccs of component blockIdx.y start at d_PartialSuperaccs + blockIdx.y*stride
template<unsigned MERGE>
__global__
void ExDOTComplete(
     int64_t *d_PartialSuperaccs,
     const unsigned count,
     const unsigned stride
) {
    unsigned lid = threadIdx.x;
    unsigned gid = blockIdx.x;
    d_PartialSuperaccs += blockIdx.y*stride;

    if (lid < BIN_COUNT) { //every block sums its assigned superaccs
        int64_t sum = 0;

        for(unsigned i = 0; i < MERGE && gid * MERGE + i < count; i++)
            sum += d_PartialSuperaccs[(gid * MERGE + i) * BIN_COUNT + lid];

        d_PartialSuperaccs[gid * BIN_COUNT * MERGE + lid] = sum;
    }

    __syncthreads(); //syncs all threads in a block (but not across blocks)
    if (lid == 0) { //every block normalize its summed superacc
        int imin = IMIN, imax = IMAX;
        Normalize(&d_PartialSuperaccs[gid * BIN_COUNT * MERGE], imin, imax);
    }
}
//MW: global synchronization here through separate Kernels
//one block of threads with at least 39 threads
//The result is not normalized: every user of a superaccumulator has to do that
template<unsigned STRIDE>
__global__
void ExDOTCompleteFinal(
     int64_t *d_PartialSuperaccs,
     int64_t *d_superacc,
     const unsigned count, // at most MERGE_SIZE
     const unsigned stride
) {
    unsigned lid = threadIdx.x;
    d_PartialSuperaccs += blockIdx.y*stride;
    d_superacc += blockIdx.y*BIN_COUNT;
    if (lid < BIN_COUNT) {
        int64_t sum = 0;

        for(unsigned i = 0; i < count; i++)
            sum += d_PartialSuperaccs[i * BIN_COUNT * STRIDE + lid];

        d_superacc[lid] = sum;
    }
}

// Every block has a fixed cost and more than MERGE_SIZE blocks need an extra
// merge kernel. So use one block per EXDOT_BLOCK_THREADS elements up to
// MERGE_SIZE blocks, then stay there until every thread has MIN_ITEMS_PER_THREAD
// elements. More blocks than the device can run at the same time only wait
inline unsigned num_exdot_blocks( unsigned size, unsigned max_blocks)
{
    auto ceil_div = []( unsigned a, unsigned b){ return a/b + (a%b != 0);};
    unsigned blocks = ceil_div( size, EXDOT_BLOCK_THREADS);
    if( blocks > MERGE_SIZE)
        blocks = std::max( MERGE_SIZE, ceil_div( size,
            EXDOT_BLOCK_THREADS*MIN_ITEMS_PER_THREAD));
    return std::min( std::max( blocks, 1u), max_blocks);
}

inline int64_t* partial_superaccs( unsigned count)
{
    static thrust::device_vector<int64_t> partial;
    if( partial.size() < count*BIN_COUNT)
        partial.resize( count*BIN_COUNT);
    return thrust::raw_pointer_cast( partial.data());
}

// With at most MERGE_SIZE blocks one kernel is enough, which saves a kernel
// launch. With num_exdot_blocks that is the case up to
// MERGE_SIZE*EXDOT_BLOCK_THREADS*MIN_ITEMS_PER_THREAD = 131072 elements
// all num_components components are merged in the same kernels (blockIdx.y)
inline void merge_partial_superaccs( int64_t* d_partial, unsigned blocks, int64_t* superacc, unsigned num_components)
{
    const unsigned stride = blocks*BIN_COUNT;
    if( blocks <= MERGE_SIZE)
    {
        ExDOTCompleteFinal<1><<<dim3(1,num_components), MERGE_BLOCK_THREADS>>>( d_partial, superacc, blocks, stride);
        return;
    }
    unsigned groups = blocks/MERGE_SIZE + (blocks%MERGE_SIZE != 0);
    ExDOTComplete<MERGE_SIZE><<<dim3(groups,num_components), MERGE_BLOCK_THREADS>>>( d_partial, blocks, stride);
    ExDOTCompleteFinal<MERGE_SIZE><<<dim3(1,num_components), MERGE_BLOCK_THREADS>>>( d_partial, superacc, groups, stride);
}

// The result of a dot product. It lives in pinned host memory, so that the
// last kernel writes it directly to the host and no cudaMemcpy is needed.
// A single write to pinned memory is slower than to device memory, but the
// result is only BIN_COUNT words, while a cudaMemcpy has a fixed cost however
// little it moves. On a TITAN Xp the last kernel plus cudaMemcpy took 13.2us
// and the last kernel writing here plus cudaDeviceSynchronize 4.7us, which
// matters since a dot product at small sizes is dominated by such fixed costs.
// Only do this for small data that kernels write and never read: reading
// pinned memory from a kernel or writing large vectors to it is slow.
struct HostResult
{
    int64_t superacc[2*BIN_COUNT]; // room for the two components of complex numbers
    volatile bool error; // only written by the kernels for NaN or Inf
};

inline HostResult* host_result()
{
    static HostResult* result = []()
    {
        void* ptr = nullptr;
        cudaError_t code = cudaHostAlloc( &ptr, sizeof(HostResult), cudaHostAllocDefault);
        if( code != cudaSuccess)
            throw dg::Error(dg::Message(_ping_)<<cudaGetErrorString(code));
        return static_cast<HostResult*>(ptr);
    }();
    return result;
}

// Wait for the launched kernels and copy their result
inline void finish_exdot( const HostResult* result, int64_t* h_superacc, unsigned num_components, int* status)
{
    wait_for_kernels();
    std::copy_n( result->superacc, num_components*BIN_COUNT, h_superacc);
    *status = result->error ? 1 : 0;
}

}//namespace gpu
///@endcond

///@brief GPU version of exact sum
///@copydoc hide_exsum
///@copydoc hide_status
///@copydoc hide_return_superacc
///@copydoc hide_gpu_static_buffer
template<size_t NBFPE=3, class Functor, class ...PointerOrValues>
__host__
std::vector<int64_t> exsum_gpu(unsigned size, int* status, Functor f, PointerOrValues ...xs)
{
    static const unsigned max_blocks = gpu::max_active_blocks( static_cast<void(*)(int64_t*, unsigned, volatile bool*, Functor, PointerOrValues...)>(
        gpu::ExDOT<NBFPE, gpu::WARP_COUNT, Functor, PointerOrValues...>),
        gpu::EXDOT_BLOCK_THREADS, 0, gpu::MAX_PARTIAL_SUPERACCS);
    constexpr unsigned K = ValueTraits<get_result_type<Functor, PointerOrValues...>>::K;
    static_assert( K > 0, "The values of f must be float, double or complex numbers of these");
    static_assert( K <= 2, "HostResult has room for two superaccumulators");
    static_assert( K*BIN_COUNT <= gpu::EXDOT_BLOCK_THREADS && K*gpu::WARP_COUNT <= gpu::EXDOT_BLOCK_THREADS,
        "ExDOT merges every component with its own threads");
    int64_t *d_PartialSuperaccs = gpu::partial_superaccs( K*max_blocks);
    const unsigned blocks = gpu::num_exdot_blocks( size, max_blocks);
    gpu::HostResult *result = gpu::host_result();
    result->error = false;
    gpu::ExDOT<NBFPE, gpu::WARP_COUNT><<<blocks, gpu::EXDOT_BLOCK_THREADS>>>( d_PartialSuperaccs, size, &result->error, f, xs...);
    gpu::merge_partial_superaccs( d_PartialSuperaccs, blocks, result->superacc, K);
    std::vector<int64_t> h_superacc( K*BIN_COUNT);
    gpu::finish_exdot( result, h_superacc.data(), K, status);
    return h_superacc;
}

/*!@brief GPU version of exact sum
 * @deprecated Use the version that returns the superaccumulator
 * @copydoc hide_exsum
 * @copydoc hide_hostacc
 * @copydoc hide_status
 * @copydoc hide_gpu_static_buffer
 */
template<size_t NBFPE=3, class Functor, class ...PointerOrValues>
[[deprecated("Use the exsum_gpu that returns the superaccumulator")]]
__host__
void exsum_gpu(unsigned size, int64_t* h_superacc, int* status, Functor f, PointerOrValues ...xs)
{
    std::vector<int64_t> acc = exsum_gpu<NBFPE>( size, status, f, xs...);
    std::copy( acc.begin(), acc.end(), h_superacc);
}

}//namespace exblas
} //namespace dg
