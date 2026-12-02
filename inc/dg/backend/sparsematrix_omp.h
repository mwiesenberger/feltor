#pragma once
namespace dg
{
namespace detail
{
// !!! Do not edit by hand:
// 1. copy CSRCache_cpu, spmv_cpu_rows and spmv_cpu_kernel from sparsematrix_cpu.h
// 2. uncomment the pragma omp parallel
// 3. Rename cpu to omp

struct CSRCache_omp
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
void spmv_omp_rows(
    size_t A_num_rows,
    const I* RESTRICT A_pos , const I* RESTRICT A_idx, const V* RESTRICT  A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr
)
{
    if( beta == value_type(1))
    {
    #pragma omp for nowait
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
    #pragma omp for nowait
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
void spmv_omp_kernel(
    const CSRCache_omp& cache,
    size_t A_num_rows, size_t /*A_num_cols*/, size_t /*A_nnz*/,
    const I* RESTRICT A_pos , const I* RESTRICT A_idx, const V* RESTRICT  A_val,
    value_type alpha, value_type beta, const C1* RESTRICT x_ptr, C2* RESTRICT y_ptr
)
{
    if( cache.has_long_rows())
        spmv_omp_rows<true>( A_num_rows, A_pos, A_idx, A_val, alpha, beta,
            x_ptr, y_ptr);
    else
        spmv_omp_rows<false>( A_num_rows, A_pos, A_idx, A_val, alpha, beta,
            x_ptr, y_ptr);
}

}//namespace detail
}//namespace dg
