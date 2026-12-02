#pragma once

#include <vector>
#include <algorithm>
#include <numeric>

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

// alpha times the sum of row [b,e) of A times x in the order above (e - b > CSR_LONG_ROW)
template<class I, class V, class value_type, class C1>
value_type spmv_long_row( I b, I e, const I* RESTRICT A_idx,
    const V* RESTRICT A_val, value_type alpha, const C1* RESTRICT x_ptr)
{
    constexpr int W = CSR_PARTIAL_SUMS;
    value_type v[W];
    for( int p = 0; p < W; p++)
        v[p] = value_type(0);
    I k = b;
    for( ; k + W <= e; k += W)
        for( int p = 0; p < W; p++)
            v[p] = DG_FMA( alpha*A_val[k+p], x_ptr[A_idx[k+p]], v[p]);
    for( int p = 0; k + p < e; p++)
        v[p] = DG_FMA( alpha*A_val[k+p], x_ptr[A_idx[k+p]], v[p]);
    for( int off = W/2; off > 0; off /= 2)
        for( int l = 0; l < off; l++)
            v[l] = v[l] + v[l+off];
    return v[0];
}

// Remembers whether the matrix has a row with more than CSR_LONG_ROW entries.
// Without one the kernel runs the plain chain loop: the check per row made
// it up to 1.5 times slower for matrices with one entry per row
struct CSRCache_cpu
{
    void forget(){ m_active = false;}
    bool isUpToDate() const { return m_active;}
    template<class I>
    void update( size_t num_rows, const I* pos)
    {
        m_long_rows = false;
        for( size_t i = 0; i < num_rows; i++)
            if( pos[i+1] - pos[i] > CSR_LONG_ROW)
            {
                m_long_rows = true;
                break;
            }
        m_active = true;
    }
    bool has_long_rows() const { return m_long_rows;}
    private:
    bool m_active = false, m_long_rows = false;
};

template<bool long_rows, class I, class V, class value_type, class C1, class C2>
void spmv_cpu_rows(
    size_t A_num_rows,
    const I* RESTRICT A_pos , const I* RESTRICT A_idx, const V* RESTRICT  A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr
)
{
    if( beta == value_type(1))
    {
//    #pragma omp for nowait
        for(int i = 0; i < (int)A_num_rows; i++)
        {
            if constexpr( long_rows)
            {
                if( A_pos[i+1] - A_pos[i] > CSR_LONG_ROW)
                {
                    value_type temp = spmv_long_row( A_pos[i], A_pos[i+1],
                        A_idx, A_val, alpha, x_ptr);
                    y_ptr[i] = DG_FMA( beta, y_ptr[i], temp);
                    continue;
                }
            }
            for (int jj = A_pos[i]; jj < A_pos[i+1]; jj++)
            {
                int j = A_idx[jj];
                y_ptr[i] = DG_FMA( alpha*A_val[jj], x_ptr[j], y_ptr[i]);
            }
        }
    }
    else
    {
//    #pragma omp for nowait
        for(int i = 0; i < (int)A_num_rows; i++)
        {
            value_type temp = 0;
            bool is_long = false;
            if constexpr( long_rows)
            {
                if( A_pos[i+1] - A_pos[i] > CSR_LONG_ROW)
                {
                    temp = spmv_long_row( A_pos[i], A_pos[i+1], A_idx, A_val,
                        alpha, x_ptr);
                    is_long = true;
                }
            }
            if( !is_long)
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

//y = alpha A*x + beta y; cache must be up to date
template<class I, class V, class value_type, class C1, class C2>
void spmv_cpu_kernel(
    const CSRCache_cpu& cache,
    size_t A_num_rows, size_t /*A_num_cols*/, size_t /*A_nnz*/,
    const I* RESTRICT A_pos , const I* RESTRICT A_idx, const V* RESTRICT  A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr
)
{
    if( cache.has_long_rows())
        spmv_cpu_rows<true>( A_num_rows, A_pos, A_idx, A_val, alpha, beta,
            x_ptr, y_ptr);
    else
        spmv_cpu_rows<false>( A_num_rows, A_pos, A_idx, A_val, alpha, beta,
            x_ptr, y_ptr);
}



}// namespace detail

} // namespace dg
