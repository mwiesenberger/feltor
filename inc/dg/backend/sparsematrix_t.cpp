
#include <iostream>
#include <cmath>
#include <random>
#include <thrust/host_vector.h>
#include <thrust/device_vector.h>
#include "tensor_traits_std.h"
#include "tensor_traits_thrust.h"
#include "sparsematrix.h"
#include "sparseblockmat.h"
#include "view.h"
#include "../blas1.h"
#include "../blas2.h"
#include "catch2/catch_all.hpp"

// MW Possible update: With the newest thrust version std::vector can be replaced by thrust::host_vector everywhere
TEST_CASE("Format conversion")
{
    std::vector<int> coo_row = { 0 , 0, 1,1,1, 3, 4,4};
    std::vector<int> csr_row = dg::detail::coo2csr( 5, coo_row);
    CHECK( csr_row == std::vector{ 0, 2, 5, 5, 6, 8});
    auto coo = dg::detail::csr2coo( csr_row );
    CHECK( coo == coo_row);


}
TEST_CASE( "Default constructed matrices are empty")
{
    SECTION( "SparseMatrix")
    {
        dg::SparseMatrix<int,double,thrust::host_vector> mat;
        CHECK( mat.num_rows() == 0);
        CHECK( mat.num_cols() == 0);
        CHECK( mat.num_nnz() == 0);
    }
    SECTION( "EllSparseBlockMat")
    {
        dg::EllSparseBlockMat<double,thrust::host_vector> mat;
        CHECK( mat.num_rows == 0);
        CHECK( mat.num_cols == 0);
        CHECK( mat.left_size == 1);
        CHECK( mat.right_size == 1);
        CHECK( mat.total_num_rows() == 0);
        CHECK( mat.total_num_cols() == 0);
    }
    SECTION( "CooSparseBlockMat")
    {
        dg::CooSparseBlockMat<double,thrust::host_vector> mat;
        CHECK( mat.num_entries == 0);
        CHECK( mat.left_size == 1);
        CHECK( mat.right_size == 1);
        CHECK( mat.total_num_rows() == 0);
        CHECK( mat.total_num_cols() == 0);
    }
}

TEST_CASE( "Construct sparse matrix")
{
    size_t num_rows = 3, num_cols = 5, num_nnz = 6;
    thrust::device_vector<int> rows(num_rows+1), cols(num_nnz);
    thrust::device_vector<double> vals(num_nnz);
    SECTION( "Construct")
    {
        dg::SparseMatrix<int,double,thrust::device_vector> mat ( num_rows, num_cols, rows, cols, vals);
        static_assert( std::is_same_v< dg::get_tensor_category< dg::SparseMatrix<
            int,double,thrust::device_vector>>, dg::SparseMatrixTag>);
        CHECK( mat.num_rows() == num_rows);
        CHECK( mat.num_cols() == num_cols);
        CHECK( mat.num_vals() == vals.size());
    }
    SECTION( "Set")
    {
        dg::SparseMatrix mat;
        mat.set( num_rows, num_cols, rows, cols, vals);
        CHECK( mat.num_rows() == num_rows);
        CHECK( mat.num_cols() == num_cols);
        CHECK( mat.num_vals() == vals.size());
        mat.num_rows() = 7;
        CHECK( mat.num_rows() == 7);
        mat.num_cols() = 12;
        CHECK( mat.num_cols() == 12);
        mat.row_offsets().resize( 8);
        mat.column_indices().resize( 9);
        mat.values().resize( 9);
        CHECK( mat.num_nnz() == 9);
    }
    SECTION( "Constructing sorts columns")
    {
        // 1 0 0 2 3
        // 2 0 5 0 0
        // 0 4 0 0 1
        unsigned num_rows = 3, num_cols = 5;
        std::vector<int> rows = {0,3,5,7}, cols = {4,3,0,2,0,4,1};
        std::vector<double> vals = {3,2,1,5,2,1,4};
        dg::SparseMatrix<int,double,std::vector> A ( num_rows, num_cols, rows, cols, vals);
        A.sort_indices();
        CHECK( A.row_offsets() == std::vector{0,3,5,7});
        CHECK( A.column_indices() == std::vector{0,3,4,0,2,1,4});
        CHECK( A.values() == std::vector<double>{1,2,3,2,5,4,1});
    }
    SECTION( "setFromCoo")
    {
        //![setFromCoo]
        // 1 0 0 2 3
        // 2 0 5 0 0
        // 0 4 0 0 1
        unsigned num_rows = 3, num_cols = 5;
        std::vector<int> rows = {2,2,0,0,0,1,1}, cols = {4,1,4,3,0,2,0};
        std::vector<double> vals = {1,4, 3,2,1,5,2};
        dg::SparseMatrix<int,double,std::vector> A;
        A.setFromCoo( num_rows, num_cols, rows, cols, vals, true);
        CHECK( A.row_offsets() == std::vector{0,3,5,7});
        CHECK( A.column_indices() == std::vector{0,3,4,0,2,1,4});
        CHECK( A.values() == std::vector<double>{1,2,3,2,5,4,1});
        //![setFromCoo]
    }

}
TEST_CASE( "Linear algebra")
{
    //![csr_ctor]
    // 1 0 0 2 3
    // 2 0 5 0 0
    // 0 4 0 0 1
    unsigned num_rows = 3, num_cols = 5;
    std::vector<int> rows = {0,3,5,7}, cols = {0,3,4,0,2,1,4};
    std::vector<double> vals = {1,2,3,2,5,4,1};
    dg::SparseMatrix<int,double,std::vector> A ( num_rows, num_cols, rows, cols, vals);
    //
    CHECK( A.num_rows() == num_rows);
    CHECK( A.num_cols() == num_cols);
    CHECK( A.num_vals() == vals.size());
    CHECK( A.row_offsets()    == rows);
    CHECK( A.column_indices() == cols);
    CHECK( A.values()         == vals);
    //![csr_ctor]

    // 2 0 0 0
    // 0 3 3 5
    // 0 0 4 0
    // 0 0 0 5
    // 1 0 0 2
    num_rows = 5, num_cols = 4;
    rows = {0,1,4,5,6,8};
    cols = {0,1,2,3,2,3,0,3};
    vals = {2,3,3,5,4,5,1,2};
    dg::SparseMatrix<int,double,std::vector> B ( num_rows, num_cols, rows, cols, vals);
    static_assert( std::is_same_v <typename dg::SparseMatrix<int,double,std::vector>::policy, dg::SerialTag>);

    SECTION( "gemv")
    {
        std::vector<double> v(5,2), w(3,0);
        for( unsigned i=0; i<v.size(); i++)
            v[i] = double(i+1);

        w = A*v;
        CHECK( w[0] == 24);
        CHECK( w[1] == 17);
        CHECK( w[2] == 13);
    }
    SECTION( "gemm")
    {
        // 5 0 0 16
        // 4 0 20 0
        // 1 12 12 22
        auto C = A*B;
        CHECK( C.num_rows() == 3);
        CHECK( C.num_cols() == 4);
        CHECK( C.row_offsets() == std::vector<int>{ 0,2,4,8});
        CHECK( C.column_indices() == std::vector<int>{ 0,3,0,2, 0,1,2,3});
        CHECK( C.values() == std::vector<double>{ 5,16,4,20,1,12,12,22});
    }
    SECTION( "A * 1")
    {
        unsigned size = 5;
        std::vector<int> urows = {0,1,2,3,4,5}, ucols = {0,1,2,3,4};
        std::vector<double> uvals = {1., 1., 1., 1., 1.};
        dg::SparseMatrix<int,double,std::vector> unit5( size, size, urows, ucols, uvals);
        auto C = A*unit5;
        CHECK( C.num_rows() == 3);
        CHECK( C.num_cols() == 5);
        CHECK( C.row_offsets() == std::vector<int>{ 0,3,5,7});
        CHECK( C.column_indices() == std::vector<int>{ 0,3,4,0, 2,1,4});
        CHECK( C.values() == std::vector<double>{ 1,2,3,2,5,4,1});

    }
    SECTION( "1 * A")
    {
        unsigned size = 3;
        std::vector<int> urows = {0,1,2,3}, ucols = {0,1,2};
        std::vector<double> uvals = {1., 1., 1.};
        dg::SparseMatrix<int,double,std::vector> unit3( size, size, urows, ucols, uvals);
        auto C = unit3*A;
        CHECK( C.num_rows() == 3);
        CHECK( C.num_cols() == 5);
        CHECK( C.row_offsets() == std::vector<int>{ 0,3,5,7});
        CHECK( C.column_indices() == std::vector<int>{ 0,3,4,0, 2,1,4});
        CHECK( C.values() == std::vector<double>{ 1,2,3,2,5,4,1});

    }
    SECTION( "Addition")
    {
        //![set]
        // 0 2 0 0 4
        // 0 1 2 0 0
        // 0 0 0 0 0
        num_rows = 3, num_cols = 5;
        rows = {0,2,4,4}, cols = {1,4,1,2};
        vals = {2,4,1,2};
        dg::SparseMatrix<int,double,std::vector> C;
        C.set( num_rows, num_cols, rows, cols, vals);
        //![set]

        // 1 2 0 2 7
        // 2 1 7 0 0
        // 0 4 0 0 1
        C += A; // The way this is implemented this will also test C + A
        CHECK( C.num_rows() == 3);
        CHECK( C.num_cols() == 5);
        CHECK( C.row_offsets() == std::vector<int>{ 0,4,7,9});
        CHECK( C.column_indices() == std::vector<int>{ 0,1,3,4,0,1,2,1,4});
        CHECK( C.values() == std::vector<double>{ 1,2,2,7,2,1,7,4,1});
        C -= A;
        CHECK( C.num_rows() == 3);
        CHECK( C.num_cols() == 5);
        CHECK( C.row_offsets() == std::vector<int>{ 0,4,7,9});
        CHECK( C.column_indices() == std::vector<int>{ 0,1,3,4,0,1,2,1,4});
        CHECK( C.values() == std::vector<double>{ 0,2,0,4,0,1,2,0,0});

    }
    SECTION( "Duplicates act as their sum")
    {
        // A with entries split into duplicates (unsorted)
        rows = {0,5,8,10}, cols = {0,3,0,4,4,0,2,2,1,4};
        vals = {0.5,2,0.5,1,2,2,4,1,4,1};
        dg::SparseMatrix<int,double,std::vector> D( 3, 5, rows, cols, vals);
        std::vector<double> v = {1,2,3,4,5};
        CHECK( D*v == A*v);
        for( auto S : { D + A, A + D, D + D})
        {
            auto R = A + A;
            CHECK( S.row_offsets() == R.row_offsets());
            CHECK( S.column_indices() == R.column_indices());
            CHECK( S.values() == R.values());
        }
        auto S = D*B, R = A*B;
        CHECK( S.row_offsets() == R.row_offsets());
        CHECK( S.column_indices() == R.column_indices());
        CHECK( S.values() == R.values());
    }
    SECTION( "Scal")
    {

        // 0.5 0 0 1 1.5
        // 1 0 2.5 0 0
        // 0 2 0 0 0.5
        auto C = -A;
        C = 0.5*C;
        CHECK( C.num_rows() == 3);
        CHECK( C.num_cols() == 5);
        CHECK( C.row_offsets() == std::vector<int>{ 0,3,5,7});
        CHECK( C.column_indices() == std::vector<int>{ 0,3,4,0,2,1,4});
        CHECK( C.values() == std::vector<double>{ -0.5,-1,-1.5,-1,-2.5,-2,-0.5});
    }
}
TEST_CASE( "SpMV on device")
{
    //![host2device]
    // 1 0 0 2 3
    // 2 0 5 0 0
    // 0 4 0 0 1
    unsigned num_rows = 3, num_cols = 5;
    // unsorted!!
    std::vector<int> rows = {0,3,5,7}, cols = {0,4,3,0,2,1,4};
    std::vector<double> vals = {1,3,2,2,5,4,1};
    dg::SparseMatrix<int,double,thrust::host_vector> A ( num_rows, num_cols, rows, cols, vals);
    dg::SparseMatrix<int,double, thrust::device_vector> dA( A);
    //![host2device]
    SECTION( "transpose")
    {
        // 1 2 0
        // 0 0 4
        // 0 5 0
        // 2 0 0
        // 3 0 1
        auto B = A.transpose();
        CHECK( B.num_rows() == 5);
        CHECK( B.num_cols() == 3);
        CHECK( B.row_offsets() == std::vector<int>{ 0,2,3,4,5,7});
        CHECK( B.column_indices() == std::vector<int>{ 0,1,2,1,0,0,2});
        CHECK( B.values() == std::vector<double>{ 1,2,4,5,2,3,1});
    }
    SECTION( "gemv")
    {
        thrust::host_vector<double> v(5,2), w(3,0);
        for( unsigned i=0; i<v.size(); i++)
            v[i] = double(i+1);
        thrust::device_vector<double> dv( v), dw( w);
        dw = dA*dv;
        // bring to host
        w = dw;
        CHECK( w[0] == 24);
        CHECK( w[1] == 17);
        CHECK( w[2] == 13);
    }
    SECTION( "gemv on views at any offset")
    {
        // Views into a larger vector need not be aligned like the vector
        unsigned x_off = GENERATE( 0, 1), y_off = GENERATE( 0, 1, 2, 3);
        thrust::host_vector<double> v( 16, 0.);
        for( unsigned i=0; i<5; i++)
            v[x_off + i] = double(i+1);
        for( unsigned i=0; i<3; i++)
            v[8 + y_off + i] = 1.;
        thrust::device_vector<double> dv( v);
        dg::View<const thrust::device_vector<double>> x(
            thrust::raw_pointer_cast( dv.data()) + x_off, 5);
        dg::View<thrust::device_vector<double>> y(
            thrust::raw_pointer_cast( dv.data()) + 8 + y_off, 3);
        dg::blas2::symv( 2., dA, x, 3., y);
        v = dv;
        CHECK( v[8 + y_off + 0] == 51);
        CHECK( v[8 + y_off + 1] == 37);
        CHECK( v[8 + y_off + 2] == 29);
    }
}

TEMPLATE_TEST_CASE( "SpMV is exact on long and short rows", "", float, double)
{
    // Integer values make every sum exact in any order of summation: rows
    // with more than 256 entries are summed in partial sums, shorter rows in
    // one chain. With 3 empty rows after each row the matrix is compact
    using T = TestType;
    int layout = GENERATE( 0, 1);
    unsigned empty_after = GENERATE( 0, 3);
    std::vector<int> lengths = layout == 0 ? std::vector<int>{ 300, 1000} :
        std::vector<int>{ 3, 300, 0, 5, 1000, 257, 256};
    INFO( "layout "<<layout<<" empty rows after each row "<<empty_after);
    unsigned num_cols = 1000;
    std::vector<int> rows = {0}, cols;
    std::vector<T> vals;
    std::vector<T> result;
    for( int length : lengths)
    {
        long sum = 0;
        for( int k=0; k<length; k++)
        {
            cols.push_back( k);
            vals.push_back( T(10));
            sum += 10*(k%7+1);
        }
        rows.push_back( cols.size());
        result.push_back( T(2*sum + 3));
        for( unsigned e=0; e<empty_after; e++)
        {
            rows.push_back( cols.size());
            result.push_back( T(3));
        }
    }
    unsigned num_rows = rows.size()-1;
    dg::SparseMatrix<int,T,thrust::host_vector> A( num_rows, num_cols, rows, cols, vals);
    dg::SparseMatrix<int,T,thrust::device_vector> dA( A);
    thrust::host_vector<T> x( num_cols), y( num_rows, 1);
    for( unsigned j=0; j<num_cols; j++)
        x[j] = T(j%7+1);
    thrust::device_vector<T> dx( x), dy( y);
    dg::blas2::symv( T(2), A, x, T(3), y);
    CHECK( std::vector<T>( y.begin(), y.end()) == result);
    dg::blas2::symv( T(2), dA, dx, T(3), dy);
    CHECK( std::vector<T>( dy.begin(), dy.end()) == result);
}

TEMPLATE_TEST_CASE( "SpMV on device is bitwise equal to host", "", float, double)
{
    // The device sums every row in the same order as the host. Rows of very
    // different lengths: empty, short and up to 3072 entries, and rows on
    // either side of the 256 entries at which partial sums start. With 90%
    // empty rows (an MPI outer matrix) symv with beta 1 skips the empty rows
    using T = TestType;
    int empty_percent = GENERATE( 0, 90);
    std::mt19937 gen( 42);
    std::uniform_int_distribution<int> short_row( 0, 30), long_row( 0, 3072);
    std::uniform_real_distribution<T> value( -1, 1);
    unsigned num_rows = 600, num_cols = 5000;
    std::uniform_int_distribution<int> column( 0, num_cols-1);
    std::vector<int> rows = {0}, cols;
    std::vector<T> vals;
    for( unsigned i=0; i<num_rows; i++)
    {
        int length = i%7 == 0 ? long_row( gen) : short_row( gen);
        if( i == 1) length = 256;
        if( i == 2) length = 257;
        if( i == 3) length = 0;
        if( i > 3 && (int)(i*37 % 100) < empty_percent) length = 0;
        for( int k=0; k<length; k++)
        {
            cols.push_back( column( gen));
            vals.push_back( value( gen));
        }
        rows.push_back( cols.size());
    }
    dg::SparseMatrix<int,T,thrust::host_vector> A( num_rows, num_cols, rows, cols, vals);
    dg::SparseMatrix<int,T,thrust::device_vector> dA( A);
    thrust::host_vector<T> x( num_cols), y( num_rows);
    for( auto& e : x) e = value( gen);
    for( auto& e : y) e = value( gen);
    thrust::device_vector<T> dx( x), dy( y);
    T alpha = GENERATE( 1, 1.5), beta = GENERATE( 0, 1, -0.5);
    INFO( "empty rows "<<empty_percent<<"% alpha "<<alpha<<" beta "<<beta);
    thrust::device_vector<T> dy_team( dy);
    thrust::host_vector<T> y0( y);
    dg::blas2::symv( alpha, A, x, beta, y);
    // an empty row is beta*y (exact, since beta is a power of 2 or 0 or 1)
    for( unsigned i=0; i<num_rows; i++)
        if( rows[i+1] == rows[i])
            CHECK( y[i] == beta*y0[i]);
    dg::blas2::symv( alpha, dA, dx, beta, dy);
    std::vector<T> y_host( y.begin(), y.end()), y_device( dy.begin(), dy.end());
    CHECK( y_device == y_host);
    // With OpenMP every thread of a team may call symv; a new matrix has an
    // empty cache
    dg::SparseMatrix<int,T,thrust::device_vector> dB( A);
#ifdef _OPENMP
    #pragma omp parallel
#endif
    {
        dg::blas2::symv( alpha, dB, dx, beta, dy_team);
    }
    std::vector<T> y_team( dy_team.begin(), dy_team.end());
    CHECK( y_team == y_host);
}

TEST_CASE( "SpMV with beta 0 removes NaN and Inf in y")
{
    // Row 0 is short, row 1 long (2000 entries), the others empty; with 2
    // more empty rows than row 2 more than half of the rows are empty, which
    // symv treats differently
    unsigned more_empty = GENERATE( 0, 2);
    INFO( "empty rows "<<1+more_empty);
    unsigned num_rows = 3 + more_empty, num_cols = 2000;
    std::vector<int> rows = {0,2,2002,2002}, cols = {0,1};
    for( unsigned i=0; i<more_empty; i++)
        rows.push_back( 2002);
    for( unsigned k=0; k<num_cols; k++)
        cols.push_back( k);
    std::vector<double> vals( cols.size(), 1.);
    dg::SparseMatrix<int,double,thrust::host_vector> A( num_rows, num_cols, rows, cols, vals);
    dg::SparseMatrix<int,double,thrust::device_vector> dA( A);
    thrust::host_vector<double> x( num_cols, 1.), y( num_rows, std::nan(""));
    y[1] = INFINITY, y[2] = -INFINITY;
    thrust::device_vector<double> dx( x), dy( y), dy2( y);
    std::vector<double> result( num_rows, 0.);
    result[0] = 4, result[1] = 4000;
    dg::blas2::symv( 2., A, x, 0., y);
    CHECK( std::vector<double>( y.begin(), y.end()) == result);
    dg::blas2::symv( 2., dA, dx, 0., dy);
    y = dy;
    CHECK( std::vector<double>( y.begin(), y.end()) == result);
    result[0] = 2, result[1] = 2000;
    dg::blas2::symv( dA, dx, dy2);
    y = dy2;
    CHECK( std::vector<double>( y.begin(), y.end()) == result);
    // with beta 1 a NaN is kept
    dy[0] = std::nan("");
    dg::blas2::symv( 1., dA, dx, 1., dy);
    y = dy;
    CHECK( std::isnan( y[0]));
}

TEST_CASE( "SpMV with a matrix without columns scales y")
{
    // In MPI a process may have no columns of a matrix: then y = beta*y,
    // and as always beta 0 removes NaN and Inf in y
    std::vector<int> rows = {0,0,0,0}, cols;
    std::vector<double> vals;
    dg::SparseMatrix<int,double,thrust::host_vector> A( 3, 0, rows, cols, vals);
    dg::SparseMatrix<int,double,thrust::device_vector> dA( A);
    thrust::host_vector<double> x, y = std::vector<double>{ 2, -4, std::nan("")};
    thrust::device_vector<double> dx, dy( y), dy0( y);
    dg::blas2::symv( 3., A, x, 0.5, y);
    CHECK( y[0] == 1);
    CHECK( y[1] == -2);
    CHECK( std::isnan( y[2]));
    dg::blas2::symv( 3., dA, dx, 0.5, dy);
    y = dy;
    CHECK( y[0] == 1);
    CHECK( y[1] == -2);
    CHECK( std::isnan( y[2]));
    dg::blas2::symv( 3., dA, dx, 0., dy0);
    y = dy0;
    CHECK( std::vector<double>( y.begin(), y.end()) == std::vector<double>{ 0, 0, 0});
}

TEST_CASE("Documentation")
{
    // redirect std::cout to string stream
    std::stringstream ss;
    auto cout_buf = std::cout.rdbuf( ss.rdbuf());
    //![summary]
    // 1 0 0 2
    // 2 0 5 0
    // 0 4 0 0
    // 0 1 1 0
    unsigned num_rows = 4, num_cols = 4;
    std::vector<int> rows = {0,2,4,5,7}, cols = {0,3,0,2,1,1,2};
    std::vector<double> vals = {1,2,2,5,4,1,1};
    dg::SparseMatrix<int,double,std::vector> A ( num_rows, num_cols, rows, cols, vals);
    dg::print( A);
    //
    // 2 0 0 0
    // 0 3 3 5
    // 0 0 4 0
    // 0 0 0 5
    // 1 0 0 2
    num_rows = 5, num_cols = 4;
    rows = {0,1,4,5,6,8};
    cols = {0,1,2,3,2,3,0,3};
    vals = {2,3,3,5,4,5,1,2};
    dg::SparseMatrix<int,double,std::vector> B ( num_rows, num_cols, rows, cols, vals);
    dg::print( B);
    //
    // 3 4 0 0
    // 10 16.5 13.5 8.5
    // 0 20 2 4
    // 10 0 0 2.5
    // 5.5 2 0 1
    auto C = B*A.transpose()+0.5*B;
    dg::print( C);
    //
    CHECK( C.num_rows() == 5);
    CHECK( C.num_cols() == 4);
    CHECK( C.row_offsets() == std::vector<int>{ 0,2,6,9,11,14});
    CHECK( C.column_indices() == std::vector<int>{ 0,1,0,1,2,3,1,2,3,0,3,0,1,3});
    CHECK( C.values() == std::vector<double>{ 3, 4, 10, 16.5, 13.5, 8.5, 20, 2, 4, 10, 2.5, 5.5, 2, 1});
    //
    // Matrix-vector multiplication can be done on device
    dg::SparseMatrix<int,double,thrust::device_vector> dC = C;
    std::vector<double>  v = { 2,4,6,8}, w = {1,2,3,4,5};
    thrust::device_vector<double> dv( v.begin(), v.end()), dw( w.begin(), w.end());
    // dw = dC * dv + 0.5 dw
    dg::blas2::gemv( 1., dC, dv, 0.5, dw);
    //
    thrust::copy( dw.begin(), dw.end(), w.begin());
    CHECK( w == std::vector{22.5,236.,125.5,42.,29.5});
    //![summary]
    // reset buffer
    std::cout.rdbuf( cout_buf);
}
