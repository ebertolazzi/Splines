/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  Copyright (C) 2016                                                      |
 |                                                                          |
 |         , __                 , __                                        |
 |        /|/  \               /|/  \                                       |
 |         | __/ _   ,_         | __/ _   ,_                                |
 |         |   \|/  /  |  |   | |   \|/  /  |  |   |                        |
 |         |(__/|__/   |_/ \_/|/|(__/|__/   |_/ \_/|/                       |
 |                           /|                   /|                        |
 |                           \|                   \|                        |
 |                                                                          |
 |      Enrico Bertolazzi                                                   |
 |      Dipartimento di Ingegneria Industriale                              |
 |      Università degli Studi di Trento                                    |
 |      email: enrico.bertolazzi@unitn.it                                   |
 |                                                                          |
 |      Versione Ottimizzata con Eigen - 2026                               |
 |                                                                          |
\*--------------------------------------------------------------------------*/

#include "Splines.hh"

namespace Splines
{

  void CubicSpline_build(
    real_type const      X[],
    real_type const      Y[],
    real_type            Yp[],
    real_type            Ypp[],
    integer const        npts,
    CubicSpline_BC const bc0,
    CubicSpline_BC const bcn )
  {
    SPLINE_assert( npts >= 2, "CubicSpline_build, npts={} must be >= 2\n", npts );

    integer const n = npts - 1;  ///< Numero di segmenti
    integer const m = npts;      ///< Numero di punti

    // Mappiamo gli array C-style come vettori Eigen (zero-copy)
    MapVectorC X_vec( X, npts );
    MapVectorC Y_vec( Y, npts );

    // Due punti: l'unica cubica sensata e' la retta (Z = 0 per qualunque BC;
    // NOT_A_KNOT non e' definita perche' manca X[2]).
    if ( npts == 2 )
    {
      Yp[0] = Yp[1] = ( Y[1] - Y[0] ) / ( X[1] - X[0] );
      if ( Ypp != nullptr ) Ypp[0] = Ypp[1] = 0;
      return;
    }

    // --- 1. Allocazione vettori per il sistema tridiagonale ---
    EigenVector sub( n );    ///< Diagonale inferiore (coefficienti a_i)
    EigenVector diag( m );   ///< Diagonale principale (coefficienti b_i)
    EigenVector super( n );  ///< Diagonale superiore (coefficienti c_i)
    EigenVector rhs( m );    ///< Termine noto (derivate seconde Z)

    // Pre-calcolo delle differenze (vectorizzato con Eigen)
    EigenVector DX = X_vec.tail( n ) - X_vec.head( n );  ///< h_i = X[i+1] - X[i]
    EigenVector DY = Y_vec.tail( n ) - Y_vec.head( n );  ///< ΔY_i = Y[i+1] - Y[i]

    // --- 2. Costruzione del corpo centrale del sistema (i = 1 ... n-1) ---
    for ( integer i = 1; i < n; ++i )
    {
      real_type const HL = DX( i - 1 );  // h_{i-1}
      real_type const HR = DX( i );      // h_i
      real_type const HH = HL + HR;      // h_{i-1} + h_i

      sub( i - 1 ) = HL / HH;  // Coefficiente L_i
      super( i )   = HR / HH;  // Coefficiente U_i
      diag( i )    = 2;        // Diagonale principale

      // Termine noto: derivata seconda approssimata
      // rhs(i) = 6 * [f[x_i, x_{i+1}] - f[x_{i-1}, x_i]] / (h_{i-1} + h_i)
      real_type const slope_L = DY( i - 1 ) / HL;
      real_type const slope_R = DY( i ) / HR;
      rhs( i )                = 6 * ( slope_R - slope_L ) / HH;
    }

    // Con NOT_A_KNOT la prima (ultima) riga del sistema e' una condizione con tre
    // incognite Z0, Z1, Z2 (Z_n, Z_{n-1}, Z_{n-2}): invece di inserirla in forma
    // tridiagonale la si usa per eliminare Z0 (Z_n) dalla riga 1 (n-1), ottenendo
    // un sistema tridiagonale ridotto ESATTO.  Z0 (Z_n) si recupera poi a posteriori.
    bool const nak0 = bc0 == CubicSpline_BC::NOT_A_KNOT;
    bool const nakn = bcn == CubicSpline_BC::NOT_A_KNOT;
    real_type  r0   = 0;  // h_0 / h_1
    real_type  rn   = 0;  // h_{n-1} / h_{n-2}

    // --- 3. Applicazione condizioni al contorno iniziali (x = X[0]) ---
    switch ( bc0 )
    {
      case CubicSpline_BC::EXTRAPOLATE:
        /**
         * Estrapolazione: calcola Z[0] usando differenze finite di ordine superiore
         * basate sul numero di punti disponibili (2-5 punti)
         */
        diag( 0 )  = 1;
        super( 0 ) = 0;

        switch ( npts )
        {
          case 2: rhs( 0 ) = 0; break;
          case 3:
          case 4: rhs( 0 ) = Utils::second_derivative_3p( X[0], Y[0], X[1], Y[1], X[2], Y[2] ); break;
          case 5:
          case 6: rhs( 0 ) = Utils::second_derivative_4p( X[0], Y[0], X[1], Y[1], X[2], Y[2], X[3], Y[3] ); break;
          default:
            rhs( 0 ) = Utils::second_derivative_5p( X[0], Y[0], X[1], Y[1], X[2], Y[2], X[3], Y[3], X[4], Y[4] );
            break;
        }
        break;

      case CubicSpline_BC::NATURAL:
        /**
         * Natural spline: Z[0] = 0 (derivata seconda nulla)
         * Minimizza la curvatura totale della spline
         */
        diag( 0 )  = 1;
        super( 0 ) = 0;
        rhs( 0 )   = 0;
        break;

      case CubicSpline_BC::PARABOLIC_RUNOUT:
        /**
         * Parabolic runout: Z[0] = Z[1]
         * Implica che la derivata terza è nulla al bordo
         */
        diag( 0 )  = 1;
        super( 0 ) = -1;
        rhs( 0 )   = 0;
        break;

      case CubicSpline_BC::NOT_A_KNOT:
        /**
         * Not-a-knot: la derivata terza e' continua in X[1], cioe'
         *   h_1 Z0 - (h_0+h_1) Z1 + h_0 Z2 = 0  <=>  Z0 = (1+r) Z1 - r Z2,  r = h_0/h_1.
         * Sostituendo Z0 nella riga 1 (mu_1 Z0 + 2 Z1 + lambda_1 Z2 = rhs_1):
         *   (2 + r) Z1 + (1 - r) Z2 = rhs_1      (riga strettamente dominante)
         */
        r0         = DX( 0 ) / DX( 1 );
        diag( 1 )  = 2 + r0;
        super( 1 ) = 1 - r0;
        break;
    }

    // --- 4. Applicazione condizioni al contorno finali (x = X[n]) ---
    switch ( bcn )
    {
      case CubicSpline_BC::EXTRAPOLATE:
        /**
         * Estrapolazione all'estremo finale usando punti precedenti
         */
        diag( n )    = 1.0;
        sub( n - 1 ) = 0.0;

        switch ( npts )
        {
          case 2: rhs( n ) = 0; break;
          case 3:
          case 4: rhs( n ) = Utils::second_derivative_3p( X[n], Y[n], X[n - 1], Y[n - 1], X[n - 2], Y[n - 2] ); break;
          case 5:
          case 6:
            rhs( n ) =
              Utils::second_derivative_4p( X[n], Y[n], X[n - 1], Y[n - 1], X[n - 2], Y[n - 2], X[n - 3], Y[n - 3] );
            break;
          default:
            rhs( n ) = Utils::second_derivative_5p(
              X[n],
              Y[n],
              X[n - 1],
              Y[n - 1],
              X[n - 2],
              Y[n - 2],
              X[n - 3],
              Y[n - 3],
              X[n - 4],
              Y[n - 4] );
            break;
        }
        break;

      case CubicSpline_BC::NATURAL:
        diag( n )    = 1;
        sub( n - 1 ) = 0;
        rhs( n )     = 0;
        break;

      case CubicSpline_BC::PARABOLIC_RUNOUT:
        diag( n )    = 1;
        sub( n - 1 ) = -1;
        rhs( n )     = 0;
        break;

      case CubicSpline_BC::NOT_A_KNOT:
        /**
         * Not-a-knot all'estremo finale: derivata terza continua in X[n-1], cioe'
         *   h_{n-2} Zn - (h_{n-2}+h_{n-1}) Z_{n-1} + h_{n-1} Z_{n-2} = 0
         *   <=>  Zn = (1+rho) Z_{n-1} - rho Z_{n-2},  rho = h_{n-1}/h_{n-2}.
         * Sostituendo Zn nella riga n-1:
         *   (1 - rho) Z_{n-2} + (2 + rho) Z_{n-1} = rhs_{n-1}
         */
        rn            = DX( n - 1 ) / DX( n - 2 );
        diag( n - 1 ) = 2 + rn;
        sub( n - 2 )  = 1 - rn;
        break;
    }

    // --- 5. Risoluzione del sistema tridiagonale (ridotto se NOT_A_KNOT) ---
    EigenVector Z( m );  ///< Vettore delle derivate seconde

    if ( npts == 3 && nak0 && nakn )
    {
      // Entrambe le condizioni not-a-knot coincidono (h_0 Z0 - (h_0+h_1) Z1 + h_1 Z2 = 0):
      // il problema e' sottodeterminato, si sceglie (come MATLAB) la parabola interpolante,
      // cioe' Z0 = Z1 = Z2 = 2 f[x0,x1,x2] = rhs_1 / 3.
      Z.setConstant( rhs( 1 ) / 3 );
    }
    else
    {
      integer const k0 = nak0 ? 1 : 0;      // prima incognita del sistema ridotto
      integer const kn = nakn ? n - 1 : n;  // ultima incognita del sistema ridotto
      integer const nu = kn - k0 + 1;       // numero di incognite

      Utils::TridiagonalSolver<real_type> solver;
      solver.resize( nu );

      auto const sub_r   = sub.segment( k0, nu - 1 );
      auto const diag_r  = diag.segment( k0, nu );
      auto const super_r = super.segment( k0, nu - 1 );
      auto const rhs_r   = rhs.segment( k0, nu );

      solver.factorize( sub_r, diag_r, super_r );

      EigenVector W( nu );
      solver.solve( sub_r, diag_r, rhs_r, W );
      Z.segment( k0, nu ) = W;

      // Recupero degli estremi eliminati
      if ( nak0 ) Z( 0 ) = ( 1 + r0 ) * Z( 1 ) - r0 * Z( 2 );
      if ( nakn ) Z( n ) = ( 1 + rn ) * Z( n - 1 ) - rn * Z( n - 2 );
    }

    // --- 7. Calcolo derivate prime usando operazioni vettoriali Eigen ---
    /**
     * La derivata prima è calcolata dalla formula:
     * Yp[i] = (Y[i+1] - Y[i])/h_i - h_i/6 * (2*Z[i] + Z[i+1])
     *
     * Questa assicura che la spline cubica interpolante abbia le derivate
     * prime corrette in ogni nodo.
     */

    // Calcolo per i = 0 ... n-1 (vectorizzato)
    EigenVector slopes = DY.array() / DX.array();  // (Y[i+1] - Y[i]) / h_i

    for ( integer i = 0; i < n; ++i ) { Yp[i] = slopes( i ) - DX( i ) * ( 2.0 * Z( i ) + Z( i + 1 ) ) / 6.0; }

    // Calcolo per l'ultimo punto usando continuità della derivata prima
    /**
     * Formula: Yp[n] = Yp[n-1] + h_{n-1}/2 * (Z[n-1] + Z[n])
     * Derivata dall'integrazione della derivata seconda
     */
    Yp[n] = Yp[n - 1] + DX( n - 1 ) * ( Z( n - 1 ) + Z( n ) ) * 0.5;
    if ( Ypp != nullptr && npts > 0 ) std::memcpy( Ypp, Z.data(), npts * sizeof( real_type ) );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void CubicSpline::build()
  {
    string msg = std::format( "CubicSpline[{}]::build():", m_name );

    // Validazione input
    SPLINE_assert( m_npts > 1, "{} npts={} not enough points\n", msg, m_npts );

    Utils::check_NaN( m_X, msg + " X", m_npts, __LINE__, __FILE__ );
    Utils::check_NaN( m_Y, msg + " Y", m_npts, __LINE__, __FILE__ );
    check_X_nondecreasing( m_X, m_npts, msg );

    // Costruzione per segmenti monotoni
    integer ibegin = 0;
    integer iend   = 0;

    do
    {
      // Cerca il prossimo intervallo monotono strettamente crescente
      for ( ++iend; iend < m_npts && m_X[iend - 1] < m_X[iend]; ++iend ) {}

      // Determina le boundary conditions per questo segmento
      auto seg_bc0 = CubicSpline_BC::NOT_A_KNOT;
      auto seg_bcn = CubicSpline_BC::NOT_A_KNOT;

      if ( ibegin == 0 ) seg_bc0 = m_bc0;     // Primo segmento: usa BC iniziale
      if ( iend == m_npts ) seg_bcn = m_bcn;  // Ultimo segmento: usa BC finale

      // Segmento di un solo punto (nodo isolato tra due nodi doppi): nessun intervallo
      // di lunghezza positiva, la derivata non viene mai usata, si pone a zero.
      if ( iend - ibegin == 1 )
      {
        m_Yp[ibegin] = 0;
        ibegin       = iend;
        continue;
      }

      // Costruisci la spline per questo segmento
      CubicSpline_build(
        m_X + ibegin,   // Puntatore ai dati X del segmento
        m_Y + ibegin,   // Puntatore ai dati Y del segmento
        m_Yp + ibegin,  // Puntatore alle derivate del segmento
        nullptr,        // non serve farsi dare le derivate seconde
        iend - ibegin,  // Numero di punti nel segmento
        seg_bc0,        // BC iniziale del segmento
        seg_bcn         // BC finale del segmento
      );

      ibegin = iend;  // Passa al prossimo segmento

    } while ( iend < m_npts );

    // Validazione output
    Utils::check_NaN( m_Yp, msg + " Yp", m_npts, __LINE__, __FILE__ );

    // Reset della ricerca binaria per nuova spline
    m_search.must_reset();
  }


  void CubicSpline::setup( GenericContainer const & gc )
  {
    string const where = std::format( "CubicSpline[{}]::setup( gc ):", m_name );

    // Raccoglie tutte le chiavi presenti per identificare campi non usati
    std::set<std::string> keywords;
    for ( auto const & pair : gc.get_map( where ) ) { keywords.insert( pair.first ); }
    keywords.erase( "spline_type" );  // Campo standard, non è un warning

    // Estrazione dati X e Y (obbligatori)
    GenericContainer const & gc_x = gc( "xdata", where );
    keywords.erase( "xdata" );

    GenericContainer const & gc_y = gc( "ydata", where );
    keywords.erase( "ydata" );

    vec_real_type x, y;
    {
      string const ff = std::format( "{}, field `xdata'", where );
      gc_x.copyto_vec_real( x, ff );
    }
    {
      string const ff = std::format( "{}, field `ydata'", where );
      gc_y.copyto_vec_real( y, ff );
    }

    // Parsing boundary condition iniziale (opzionale)
    if ( gc.exists( "bc_begin" ) )
    {
      keywords.erase( "bc_begin" );
      string_view bc = gc.get_map_string( "bc_begin", where );

      if ( bc == "extrapolate" )
        m_bc0 = CubicSpline_BC::EXTRAPOLATE;
      else if ( bc == "natural" )
        m_bc0 = CubicSpline_BC::NATURAL;
      else if ( bc == "parabolic" )
        m_bc0 = CubicSpline_BC::PARABOLIC_RUNOUT;
      else if ( bc == "not_a_knot" )
        m_bc0 = CubicSpline_BC::NOT_A_KNOT;
      else
      {
        SPLINE_error( "{} unknown initial bc: {}\n", where, bc );
      }
    }
    else
    {
      SPLINE_warning( false, "{}, missing field `bc_begin` using `extrapolate` as default value\n", where );
    }

    // Parsing boundary condition finale (opzionale)
    if ( gc.exists( "bc_end" ) )
    {
      keywords.erase( "bc_end" );
      string_view bc = gc.get_map_string( "bc_end", where );

      if ( bc == "extrapolate" )
        m_bcn = CubicSpline_BC::EXTRAPOLATE;
      else if ( bc == "natural" )
        m_bcn = CubicSpline_BC::NATURAL;
      else if ( bc == "parabolic" )
        m_bcn = CubicSpline_BC::PARABOLIC_RUNOUT;
      else if ( bc == "not_a_knot" )
        m_bcn = CubicSpline_BC::NOT_A_KNOT;
      else
      {
        SPLINE_error( "{} unknown final bc: {}\n", where, bc );
      }
    }
    else
    {
      SPLINE_warning( false, "{}, missing field `bc_end` using `extrapolate` as default value\n", where );
    }

    // Warning per campi non riconosciuti
    SPLINE_warning(
      keywords.empty(),
      "{}: unused keys\n{}\n",
      where,
      [&keywords]() -> string
      {
        string res;
        for ( auto const & it : keywords )
        {
          res += it;
          res += ' ';
        }
        return res;
      }() );

    // Costruzione finale della spline
    this->build( x, y );
  }

}  // namespace Splines

//
// EOF: SplineCubic.cc
//
