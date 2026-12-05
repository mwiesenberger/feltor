#pragma once

#include <vector>
#include <algorithm>
#include <numeric>
#include <limits>
#include <thrust/host_vector.h>
#include "config.h"

namespace dg
{
namespace detail
{


// MW if ever needed the code for assembly of sparsity structure of A and the computation of A can be separated

// A = B*C
// We do not catch explicit zeros in A
// Entries in A are sorted (even if B and/or C are not)
template<class I, class V>
void spgemm_cpu_kernel(
    size_t B_num_rows, size_t /*B_num_cols*/, size_t C_num_cols,
    const I& B_pos , const I& B_idx, const V& B_val,
    const I& C_pos , const I& C_idx, const V& C_val,
          I& A_pos ,       I& A_idx,       V& A_val
)
{
    // We follow
    // https://commit.csail.mit.edu/papers/2018/kjolstad-18-workspaces.pdf
    // Sparse data structures do not support fast random inserts ...
    // That is why a dense workspace is inserted
    // ... a dense workspace turns sparse-sparse into sparse-dense iterations (fewer conditional checks)
    // Workspace have easier merge at the cost of managing the workspace and reduced temporal locality
    //
    // 1. Figure 10: assemble sparsity structure of A
    // (Theoretically this could be cached if we did the same multiplication multiple times)
    A_pos.resize( B_num_rows+1);
    A_pos[0] = 0;
    std::vector<bool> w( C_num_cols, false); // A dense work array
    // A_ij  = B_ik C_kj
    I wlist; // one row of A
    for( int i = 0; i<(int)B_num_rows; i++)
    {
        for( int pB = B_pos[i]; pB < B_pos[i+1]; pB++)
        {
            int k = B_idx[pB];
            for( int pC = C_pos[k]; pC < C_pos[k+1]; pC++)
            {
                int j = C_idx[pC];
                if( not w[j])
                {
                    wlist.push_back( j);
                    w[j] = true;
                }
            }
        }
        // Sort entries of A in each row
        std::sort( wlist.begin(), wlist.end());

        // Append wlist to A_idx
        A_idx.resize( A_pos[i] + wlist.size());
        A_pos[i+1] = A_pos[i] + wlist.size();
        for( int pwlist = 0; pwlist < (int)wlist.size(); pwlist ++)
        {
            int j = wlist[pwlist];
            A_idx[ A_pos[i] + pwlist ] = j;
            w[j] = false;
        }
        wlist.resize( 0);
    }
    A_val.resize( A_pos[B_num_rows]);
    // 2. Figure 1d) Do the actual multiplication

    // A dense workspace array
    V workspace( C_num_cols, 0);
    for (int i = 0; i < (int)B_num_rows; i++)
    {
        // Dense Workspace array
        for (int pB = B_pos[i]; pB < B_pos[i+1]; pB++)
        {
            int k = B_idx[pB];
            for (int pC = C_pos[k]; pC < C_pos[k+1]; pC++)
            {
                int j = C_idx[pC];
                workspace[j] += B_val[pB] * C_val[pC];
            }
        }
        // We have to know sparse structure of A...
        for (int pA = A_pos[i]; pA < A_pos[i+1]; pA++)
        {
            int j = A_idx[pA];
            A_val[pA] = workspace[j];
            workspace[j] = 0;
        }
    }
}

//A = B + C
// We do not catch explicit zeros in A
// Entries in A are sorted and unique (duplicates in B and C are summed)
template<class I, class V>
void spadd_cpu_kernel(
    size_t B_num_rows, size_t B_num_cols,
    const I& B_pos , const I& B_idx, const V& B_val,
    const I& C_pos , const I& C_idx, const V& C_val,
          I& A_pos ,       I& A_idx,       V& A_val // restrict !
)
{
    // We follow
    // https://commit.csail.mit.edu/papers/2018/kjolstad-18-workspaces.pdf
    //
    // 1. (No Figure) assemble sparsity structure of A
    // (Theoretically this could be cached if we did the same addition multiple times)
    A_pos.resize( B_num_rows+1);
    A_pos[0] = 0;
    std::vector<bool> w( B_num_cols, false); // A dense work array
    // A_ij  = B_ik C_kj
    I wlist; // one row of A
    for( int i = 0; i<(int)B_num_rows; i++)
    {
        // Dense Workspace array
        for (int pB = B_pos[i]; pB < B_pos[i+1]; pB++)
        {
            int ib = B_idx[pB];
            if( not w[ib])
            {
                wlist.push_back(ib);
                w[ib] = true;
            }
        }
        for (int pC = C_pos[i]; pC < C_pos[i+1]; pC++)
        {
            int ic = C_idx[pC];
            if( not w[ic])
            {
                wlist.push_back(ic);
                w[ic] = true;
            }
        }
        // Sort entries of A in each row
        std::sort( wlist.begin(), wlist.end());
        // Append wlist to A_idx
        A_idx.resize( A_pos[i] + wlist.size());
        A_pos[i+1] = A_pos[i] + wlist.size();
        for( int pwlist = 0; pwlist < (int)wlist.size(); pwlist ++)
        {
            int j = wlist[pwlist];
            A_idx[ A_pos[i] + pwlist ] = j;
            w[j] = false;
        }
        wlist.resize( 0);
    }
    A_val.resize( A_pos[B_num_rows]);
    //
    // 2. Figure 6) Sparse vector addition

    // A dense workspace array
    V workspace( B_num_cols, 0);
    for (int i = 0; i < (int)B_num_rows; i++)
    {
        // Dense Workspace array
        for (int pB = B_pos[i]; pB < B_pos[i+1]; pB++)
        {
            int ib = B_idx[pB];
            workspace[ib] += B_val[pB];
        }
        for (int pC = C_pos[i]; pC < C_pos[i+1]; pC++)
        {
            int ic = C_idx[pC];
            workspace[ic] += C_val[pC];
        }
        // We have to know sparse structure of A...
        for (int pA = A_pos[i]; pA < A_pos[i+1]; pA++)
        {
            int ia = A_idx[pA];
            A_val[pA] = workspace[ia];
            workspace[ia] = 0;
        }
    }
}

// A row with more than CSR_LONG_ROW entries is summed in CSR_PARTIAL_SUMS
// partial sums: entry k of the row (counted from 0) goes to partial sum k %
// CSR_PARTIAL_SUMS, each partial sum is an FMA chain in storage order, and the
// partial sums are added pairwise, v[l] = v[l] + v[l+off] for off =
// CSR_PARTIAL_SUMS/2, ..., 1. All backends use this order, so the results
// stay bitwise equal. The partial sums let the GPU sum a long row in parallel.
// Shorter rows are one FMA chain in storage order. Changing either constant
// changes the results.
//
// The long rows are those of averages (dg::Average). On a TITAN Xp the chain
// was as fast or faster in float than partial sums on multigrid projections
// up to 100 entries per row, while partial sums were twice as fast on average
// rows from 192 entries on
static constexpr int CSR_LONG_ROW = 256;
static constexpr int CSR_PARTIAL_SUMS = 32;

// The partition of the rows of a csr matrix into short tiles of consecutive
// short rows (at most CSR_LONG_ROW entries each) and long tiles of consecutive
// long rows. The tiles are ranges of rows: short tile t holds the rows
// short_tiles()[2t] to short_tiles()[2t+1], long tile t the rows
// long_tiles()[2t] to long_tiles()[2t+1]. The partition depends only on the
// row offsets and does not change the order of summation within a row, so all
// backends give the same bits.
//
// If more than half of the rows are empty (an MPI outer matrix), the cache
// compacts the matrix to its non-empty rows (compact() is true): row_map() is
// the scatter map from a row of the compact matrix to its row in the full
// matrix, short and long tiles contain the rows of the compact matrix and
// compact row c has the entries A_pos[row_map()[c]] to A_pos[row_map()[c]+1]
// of the full matrix (only empty rows are left out, so the end of compact row
// c is the start of compact row c+1). symv then skips the empty rows for
// beta == 1 (for beta != 1 SparseMatrix::symv writes them first with
// CSREmptyRows) and scatters the result back to the full rows in one merged
// kernel. With fewer empty rows the index read per row costs more than
// skipping saves, and the compact rows are the rows.
// This is the way PETSc and Hypre handle the MPI outer matrix as well but SpMV
// kernel libraries like cusparse, Ginkgo or Magma-sparse do not. If we ever
// want to use those again, the way back is to split the compact spmv kernel
// from the scatter operation again (like our MPI matrix did before), but now
// handled by the Sparsematrix class instead of in MPIDistMat. The main
// advantage of our own implementation is of course the reproducibility
// guarantee across all backends that none of the aforementioned libraries
// have.
//
// The GPU uses limited tiles as thread blocks (see sparsematrix_gpu.cuh).
// The CPU passes no limits: a tile is then a maximal run of short or of long
// rows, so a matrix with only short or only long rows is one loop over its
// rows, as fast as a plain csr loop. Limited tiles made the serial loop 5-8%
// slower on small matrices, and OpenMP splits the rows of each run.
template<template<class> class Vector>
struct CSRCache
{
    void forget()
    {
        m_active = false;
        m_compact = false;
        m_short_tiles.clear();
        m_long_tiles.clear();
        m_row_map.clear();
    }
    bool isUpToDate() const { return m_active;}
    // row_offsets has num_rows + 1 entries. A short tile has at most
    // nnz_per_block entries (or one row) and at most nnz_per_block rows, a
    // long tile at most tile_rows rows
    template<class IVector>
    void update( size_t num_rows, const IVector& row_offsets,
        int nnz_per_block = std::numeric_limits<int>::max(),
        int tile_rows = std::numeric_limits<int>::max())
    {
        forget();
        m_active = true;
        if( num_rows == 0) // row_offsets may be empty
            return;
        thrust::host_vector<int> h_pos( row_offsets.begin(),
            row_offsets.begin() + num_rows + 1);
        std::vector<int> row_map;
        for( int r = 0; r < (int)num_rows; r++)
            if( h_pos[r+1] != h_pos[r])
                row_map.push_back( r);
        const bool compact = 2*row_map.size() < num_rows;
        if( !compact)
        {
            row_map.resize( num_rows);
            std::iota( row_map.begin(), row_map.end(), 0);
        }
        // Only empty rows are left out, so the entries of the rows of a
        // tile stay contiguous
        auto is_long = [&]( int c){ return h_pos[row_map[c]+1] - h_pos[row_map[c]] > CSR_LONG_ROW;};
        std::vector<int> short_tiles, long_tiles;
        const int num_compact_rows = row_map.size();
        int c = 0;
        while( c < num_compact_rows)
        {
            const int c0 = c;
            if( is_long( c0))
            {
                while( c < num_compact_rows && is_long( c) && c - c0 < tile_rows)
                    c++;
                long_tiles.push_back( c0);
                long_tiles.push_back( c);
            }
            else
            {
                // at least one row, even if it has more entries, and at most
                // nnz_per_block rows, so that empty rows end a tile too
                while( c < num_compact_rows && !is_long( c) && ( c == c0 ||
                    ( h_pos[row_map[c]+1] - h_pos[row_map[c0]] <= nnz_per_block
                    && c - c0 < nnz_per_block)))
                    c++;
                short_tiles.push_back( c0);
                short_tiles.push_back( c);
            }
        }
        m_short_tiles.assign( short_tiles.begin(), short_tiles.end());
        m_long_tiles.assign( long_tiles.begin(), long_tiles.end());
        if( compact)
            m_row_map.assign( row_map.begin(), row_map.end());
        m_compact = compact;
    }
    const int* short_tiles() const { return thrust::raw_pointer_cast( m_short_tiles.data());}
    size_t num_short_tiles() const { return m_short_tiles.size()/2;}
    const int* long_tiles() const { return thrust::raw_pointer_cast( m_long_tiles.data());}
    size_t num_long_tiles() const { return m_long_tiles.size()/2;}
    // true if the matrix is compact (only its non-empty rows)
    bool compact() const { return m_compact;}
    // the row of each compact row if compact()
    const int* row_map() const { return thrust::raw_pointer_cast( m_row_map.data());}
    private:
    bool m_active = false, m_compact = false;
    Vector<int> m_short_tiles, m_long_tiles, m_row_map;
};

// For blas2::parallel_for: y_i = beta y_i in an empty row i, as the kernels
// write it (y is not read for beta == 0, so NaN or Inf in y are removed)
template<class value_type>
struct CSREmptyRows
{
    value_type beta;
    template<class I, class C2>
    DG_DEVICE void operator()( unsigned i, const I* A_pos, C2* y_ptr) const
    {
        if( A_pos[i] == A_pos[i+1])
            y_ptr[i] = beta == value_type(0) ? value_type(0) :
                DG_FMA( beta, y_ptr[i], value_type(0));
    }
};

// The row of compact row c, without and with compaction
struct IdentityMap
{
    DG_DEVICE int operator()( int c) const { return c;}
};
struct ScatterMap
{
    const int* row_map;
    DG_DEVICE int operator()( int c) const { return row_map[c];}
};

// The short tiles of the cache: one FMA chain per row in storage
// order
template<class Map, template<class> class Vector, class I, class V, class value_type, class C1, class C2>
void spmv_cpu_rows_short( const CSRCache<Vector>& cache, Map row_map,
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
//        #pragma omp for nowait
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
//        #pragma omp for nowait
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
void spmv_cpu_rows_long( const CSRCache<Vector>& cache, Map row_map,
    const I* RESTRICT A_pos , const I* RESTRICT A_idx, const V* RESTRICT  A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr
)
{
    const int* long_tiles = cache.long_tiles();
    for( unsigned t = 0; t < cache.num_long_tiles(); t++)
    {
//    #pragma omp for nowait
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
void spmv_cpu_rows( const CSRCache<Vector>& cache, Map row_map,
    const I* RESTRICT A_pos , const I* RESTRICT A_idx, const V* RESTRICT  A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr
)
{
    spmv_cpu_rows_short( cache, row_map, A_pos, A_idx, A_val, alpha, beta, x_ptr,
        y_ptr);
    spmv_cpu_rows_long( cache, row_map, A_pos, A_idx, A_val, alpha, beta, x_ptr,
        y_ptr);
}

//y = alpha A*x + beta y on the rows of the cache; cache must be up to date
//(without limits). If cache.compact() the empty rows are left unchanged
template<template<class> class Vector, class I, class V, class value_type, class C1, class C2>
void spmv_cpu_kernel(
    const CSRCache<Vector>& cache,
    size_t /*A_num_rows*/, size_t /*A_num_cols*/, size_t /*A_nnz*/,
    const I* RESTRICT A_pos , const I* RESTRICT A_idx, const V* RESTRICT  A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr
)
{
    if( cache.compact())
        spmv_cpu_rows( cache, ScatterMap{cache.row_map()}, A_pos, A_idx, A_val,
            alpha, beta, x_ptr, y_ptr);
    else
        spmv_cpu_rows( cache, IdentityMap{}, A_pos, A_idx, A_val, alpha,
            beta, x_ptr, y_ptr);
}



}// namespace detail

} // namespace dg
