/****************************************************************************\
Copyright (c) 2015, Enrico Bertolazzi
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.
2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

The views and conclusions contained in the software and documentation are those
of the authors and should not be interpreted as representing official policies,
either expressed or implied, of the FreeBSD Project.
\****************************************************************************/

#include "Splines.hh"
#include "Utils_mex.hh"

#define ASSERT( COND, MSG )                        \
  if ( !( COND ) )                                 \
  {                                                \
    std::ostringstream ost;                        \
    ost << "SplineSetMexWrapper: " << MSG << '\n'; \
    mexErrMsgTxt( ost.str().c_str() );             \
  }

#ifdef __clang__
#pragma clang diagnostic ignored "-Wexit-time-destructors"
#pragma clang diagnostic ignored "-Wsign-conversion"
#endif

#include <unordered_map>

namespace Splines
{

  using namespace std;

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  static void do_new( int nlhs, mxArray * plhs[], int nrhs, mxArray const *[] )
  {
#define MEX_ERROR_MESSAGE_1 "SplineSetMexWrapper( 'new' )"
#define CMD MEX_ERROR_MESSAGE_1

    Utils::mex_assert( nrhs == 1, CMD ": expected 1 inputs, nrhs = {}\n", nrhs );
    Utils::mex_assert( nlhs == 1, CMD ": expected 1 output, nlhs = {}\n", nlhs );

    arg_out_0 = Utils::mex_convert_ptr_to_mx<SplineSet>( new SplineSet() );

#undef CMD
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  static void do_delete( int nlhs, mxArray *[], int nrhs, mxArray const * prhs[] )
  {
#define MEX_ERROR_MESSAGE_2 "SplineSetMexWrapper( 'delete', OBJ )"
#define CMD MEX_ERROR_MESSAGE_2

    Utils::mex_assert( nrhs == 2, CMD ": expected 2 inputs, nrhs = {}\n", nrhs );
    Utils::mex_assert( nlhs == 0, CMD ": expected 0 output, nlhs = {}\n", nlhs );

    // Destroy the C++ object
    Utils::mex_destroy_object<SplineSet>( arg_in_1 );

#undef CMD
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  static void do_build( int nlhs, mxArray *[], int nrhs, mxArray const * prhs[] )
  {
#define MEX_ERROR_MESSAGE_3 "SplineSetMexWrapper( 'build', OBJ, kinds, X, Y )"
#define CMD MEX_ERROR_MESSAGE_3

    Utils::mex_assert( nlhs == 0, CMD ": expected NO output, nlhs = {}\n", nlhs );
    Utils::mex_assert( nrhs == 5, CMD ": expected 5 input, nrhs = {}\n", nrhs );

    SplineSet * ptr = Utils::mex_convert_mx_to_ptr<SplineSet>( arg_in_1 );

    mwSize            n, nn, nspl;
    real_type const * x = Utils::mex_vector_pointer( arg_in_3, n, CMD ": error in reading 'x'" );
    real_type const * y = Utils::mex_matrix_pointer( arg_in_4, nn, nspl, CMD ": error in reading 'y'" );

    Utils::mex_assert( n == nn, CMD ": lenght of 'x' must be the number of rows of 'y'" );

    std::vector<Splines::SplineType1D> types;
    types.reserve( nspl );

    if ( mxIsChar( arg_in_2 ) )
    {
      string                tname = mxArrayToString( arg_in_2 );
      Splines::SplineType1D st;
      if ( tname == "constant" )
        st = SplineType1D::CONSTANT;
      else if ( tname == "linear" )
        st = SplineType1D::LINEAR;
      else if ( tname == "cubic" )
        st = SplineType1D::CUBIC;
      else if ( tname == "akima" )
        st = SplineType1D::AKIMA;
      else if ( tname == "vanleer" )
        st = SplineType1D::VANLEER;
      else if ( tname == "pchip" )
        st = SplineType1D::PCHIP;
      else if ( tname == "quintic_cubic" )
        st = SplineType1D::QUINTIC_CUBIC;
      else if ( tname == "quintic_akima" )
        st = SplineType1D::QUINTIC_AKIMA;
      else if ( tname == "quintic_vanleer" )
        st = SplineType1D::QUINTIC_VANLEER;
      else if ( tname == "quintic" || tname == "quintic_pchip" )  // same default as C++
        st = SplineType1D::QUINTIC_PCHIP;
      else
      {
        Utils::mex_assert(
          false,
          CMD
          ": cell array of strings must contains the strings:\n"
          "'constant', 'linear', 'cubic', 'akima', 'vanleer', 'pchip', 'quintic' (= 'quintic_pchip'), 'quintic_cubic', 'quintic_akima', 'quintic_vanleer', 'quintic_pchip'" );
      }
      for ( mwSize i{ 0 }; i < nspl; ++i ) types.push_back( st );
    }
    else if ( mxIsCell( arg_in_2 ) )
    {
      mwSize const * dims{ mxGetDimensions( arg_in_2 ) };
      Utils::mex_assert(
        dims[0] == nspl && dims[1] == 1,
        CMD ": third argument expected to be cell array {} x 1, found {} x {}\n",
        nspl,
        dims[0],
        dims[1] );

      for ( mwSize i{ 0 }; i < nspl; ++i )
      {
        mxArray const * cell = mxGetCell( arg_in_2, i );
        Utils::mex_assert( mxIsChar( cell ), CMD ": third argument expected to be cell array of strings" );
        string                tname = mxArrayToString( cell );
        Splines::SplineType1D st;
        if ( tname == "constant" )
          st = SplineType1D::CONSTANT;
        else if ( tname == "linear" )
          st = SplineType1D::LINEAR;
        else if ( tname == "cubic" )
          st = SplineType1D::CUBIC;
        else if ( tname == "akima" )
          st = SplineType1D::AKIMA;
        else if ( tname == "vanleer" )
          st = SplineType1D::VANLEER;
        else if ( tname == "pchip" )
          st = SplineType1D::PCHIP;
        else if ( tname == "quintic_cubic" )
          st = SplineType1D::QUINTIC_CUBIC;
        else if ( tname == "quintic_akima" )
          st = SplineType1D::QUINTIC_AKIMA;
        else if ( tname == "quintic_vanleer" )
          st = SplineType1D::QUINTIC_VANLEER;
        else if ( tname == "quintic" || tname == "quintic_pchip" )  // same default as C++
          st = SplineType1D::QUINTIC_PCHIP;
        else
        {
          Utils::mex_assert(
            false,
            CMD
            ": cell array of strings must contains the strings:\n"
            "'constant', 'linear', 'cubic', 'akima', 'vanleer', 'pchip', 'quintic' (= 'quintic_pchip'), 'quintic_cubic', 'quintic_akima', 'quintic_vanleer', 'quintic_pchip'" );
        }
        types.push_back( st );
      }
    }
    else
    {
      Utils::mex_assert(
        false,
        CMD
        ": third argument expected to be a string\n"
        "of a cell array of strings, found ``{}''\n",
        mxGetClassName( arg_in_2 ) );
    }

    std::vector<char const *>      headers;
    std::vector<real_type const *> pY;
    headers.reserve( nspl );
    pY.reserve( nspl );
    for ( mwSize i{ 0 }; i < nspl; ++i )
    {
      headers.push_back( "noname" );
      pY.push_back( y + i * nn );
    }
    ptr->build(
      static_cast<integer>( nspl ),
      static_cast<integer>( n ),
      &headers.front(),
      &types.front(),
      x,
      &pY.front(),
      nullptr );

#undef CMD
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

#define EVALUATE_LOOP( CMD, OP )                                                                  \
  Utils::mex_assert( nlhs == 1, CMD ": expected 1 output, nlhs = {}\n", nlhs );                    \
  Utils::mex_assert( nrhs == 3, CMD ": expected 3 input, nrhs = {}\n", nrhs );                     \
                                                                                                  \
  SplineSet * ptr{ Utils::mex_convert_mx_to_ptr<SplineSet>( arg_in_1 ) };                         \
                                                                                                  \
  mwSize            nx;                                                                           \
  real_type const * x{ Utils::mex_vector_pointer( arg_in_2, nx, CMD ": error in reading `x`" ) }; \
                                                                                                  \
  integer     dim{ ptr->num_splines() };                                                          \
  real_type * Y{ Utils::mex_create_matrix_value( arg_out_0, static_cast<mwSize>( dim ), nx ) };   \
                                                                                                  \
  for ( integer nsp{ 0 }; nsp < dim; ++nsp )                                                      \
  {                                                                                               \
    Spline const * S{ ptr->get_spline( nsp ) };                                                   \
    real_type *    y = Y + nsp;                                                                   \
    for ( mwSize i{ 0 }; i < nx; ++i ) y[i * dim] = S->OP( x[i] );                                \
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  static void do_eval( int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] )
  {
#define MEX_ERROR_MESSAGE_4 "y(x) = SplineSetMexWrapper( 'eval', OBJ, x )"
    EVALUATE_LOOP( MEX_ERROR_MESSAGE_4, eval );
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  static void do_eval_D( int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] )
  {
#define MEX_ERROR_MESSAGE_5 "y'(x) = SplineSetMexWrapper( 'eval_D', OBJ, x )"
    EVALUATE_LOOP( MEX_ERROR_MESSAGE_5, eval_D );
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  static void do_eval_DD( int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] )
  {
#define MEX_ERROR_MESSAGE_6 "y''(x) = SplineSetMexWrapper( 'eval_DD', OBJ, x )"
    EVALUATE_LOOP( MEX_ERROR_MESSAGE_6, eval_DD );
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  static void do_eval_DDD( int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] )
  {
#define MEX_ERROR_MESSAGE_7 "y'''(x) = SplineSetMexWrapper( 'eval_DDD', OBJ, x )"
    EVALUATE_LOOP( MEX_ERROR_MESSAGE_7, eval_DDD );
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  static void do_tmin( int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] )
  {
#define MEX_ERROR_MESSAGE_8 "tmin = SplineSetMexWrapper( 'tmin', OBJ )"
#define CMD MEX_ERROR_MESSAGE_8

    Utils::mex_assert( nlhs == 1, CMD ": expected 1 output, nlhs = {}\n", nlhs );
    Utils::mex_assert( nrhs == 2, CMD ": expected 2 input, nrhs = {}\n", nrhs );

    SplineSet * ptr{ Utils::mex_convert_mx_to_ptr<SplineSet>( arg_in_1 ) };

    Utils::mex_set_scalar_value( arg_out_0, ptr->x_min() );

#undef CMD
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  static void do_tmax( int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] )
  {
#define MEX_ERROR_MESSAGE_9 "tmax = SplineSetMexWrapper('tmax',OBJ)"
#define CMD MEX_ERROR_MESSAGE_9

    Utils::mex_assert( nlhs == 1, CMD ": expected 1 output, nlhs = {}\n", nlhs );
    Utils::mex_assert( nrhs == 2, CMD ": expected 2 input, nrhs = {}\n", nrhs );

    SplineSet * ptr{ Utils::mex_convert_mx_to_ptr<SplineSet>( arg_in_1 ) };

    Utils::mex_set_scalar_value( arg_out_0, ptr->x_max() );

#undef CMD
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  typedef void ( *DO_CMD )( int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] );

  static unordered_map<string, DO_CMD> cmd_to_fun = { { "new", do_new },           { "delete", do_delete },
                                                      { "build", do_build },       { "eval", do_eval },
                                                      { "eval_D", do_eval_D },     { "eval_DD", do_eval_DD },
                                                      { "eval_DDD", do_eval_DDD }, { "tmin", do_tmin },
                                                      { "tmax", do_tmax } };

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

#define MEX_ERROR_MESSAGE                                                                             \
  "%======================================================================%\n"                        \
  "SplineSetMexWrapper:  Compute spline curve\n"                                                      \
  "\n"                                                                                                \
  "USAGE:\n"                                                                                          \
  "\n" MEX_ERROR_MESSAGE_1 "\n" MEX_ERROR_MESSAGE_2 "\n" MEX_ERROR_MESSAGE_3 "\n" MEX_ERROR_MESSAGE_4 \
  "\n" MEX_ERROR_MESSAGE_5 "\n" MEX_ERROR_MESSAGE_6 "\n" MEX_ERROR_MESSAGE_7 "\n" MEX_ERROR_MESSAGE_9 \
  "\n"                                                                                                \
  "\n"                                                                                                \
  "%======================================================================%\n"                        \
  "%                                                                      %\n"                        \
  "%  Autor: Enrico Bertolazzi                                            %\n"                        \
  "%         Department of Industrial Engineering                         %\n"                        \
  "%         University of Trento                                         %\n"                        \
  "%         enrico.bertolazzi@unitn.it                                   %\n"                        \
  "%                                                                      %\n"                        \
  "%======================================================================%\n"

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  extern "C" void mexFunction( int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] )
  {
    char cmd[256];

    // the first argument must be a string
    if ( nrhs == 0 )
    {
      mexErrMsgTxt( MEX_ERROR_MESSAGE );
      return;
    }

    try
    {
      Utils::mex_assert( mxIsChar( arg_in_0 ), "First argument must be a string" );
      mxGetString( arg_in_0, cmd, 256 );
      cmd_to_fun.at( cmd )( nlhs, plhs, nrhs, prhs );
    }
    catch ( exception const & e )
    {
      mexErrMsgTxt( std::format( "SplineSetMexWrapper Error: {}", e.what() ).c_str() );
    }
    catch ( ... )
    {
      mexErrMsgTxt( "SplineSetMexWrapper failed\n" );
    }
  }

}  // namespace Splines
