/**
 * \brief Evaluate a specific spline using another spline as independent variable (index version)
 *
 * \param[in] zeta Target value of independent spline
 * \param[in] indep Index of independent spline
 * \param[out] x Computed x-value
 * \param[in] spl Index of spline to evaluate
 * \return Value of spline `spl` at computed x
 */
real_type eval2( real_type const zeta, integer const indep, real_type & x, integer const spl ) const
{
  intersect( indep, zeta, x );
  return m_splines[spl]->eval( x );
}

/**
 * \brief Evaluate first derivative using another spline as independent variable (index version)
 *
 * \param[in] zeta Target value of independent spline
 * \param[in] indep Index of independent spline
 * \param[out] x Computed x-value
 * \param[in] spl Index of spline to evaluate
 * \return First derivative with respect to independent spline value
 */
real_type eval2_D( real_type const zeta, integer const indep, real_type & x, integer const spl ) const
{
  auto const chain = eval2_chain( indep, zeta, x, 1 );
  return chain.D( m_splines[spl].get(), x );
}

/**
 * \brief Evaluate second derivative using another spline as independent variable (index version)
 *
 * \param[in] zeta Target value of independent spline
 * \param[in] indep Index of independent spline
 * \param[out] x Computed x-value
 * \param[in] spl Index of spline to evaluate
 * \return Second derivative with respect to independent spline value
 */
real_type eval2_DD( real_type const zeta, integer const indep, real_type & x, integer const spl ) const
{
  auto const chain = eval2_chain( indep, zeta, x, 2 );
  return chain.DD( m_splines[spl].get(), x );
}

/**
 * \brief Evaluate third derivative using another spline as independent variable (index version)
 *
 * \param[in] zeta Target value of independent spline
 * \param[in] indep Index of independent spline
 * \param[out] x Computed x-value
 * \param[in] spl Index of spline to evaluate
 * \return Third derivative with respect to independent spline value
 */
real_type eval2_DDD( real_type const zeta, integer const indep, real_type & x, integer const spl ) const
{
  auto const chain = eval2_chain( indep, zeta, x, 3 );
  return chain.DDD( m_splines[spl].get(), x );
}

/**
 * \brief Evaluate a specific spline using another spline as independent variable (index version)
 *
 * \param[in] zeta Target value of independent spline
 * \param[in] indep Index of independent spline
 * \param[in] spl Index of spline to evaluate
 * \return Value of spline `spl` at computed x
 */
real_type eval2( real_type const zeta, integer const indep, integer const spl ) const
{
  real_type x;
  return eval2( zeta, indep, x, spl );
}

/**
 * \brief Evaluate first derivative using another spline as independent variable (index version)
 *
 * \param[in] zeta Target value of independent spline
 * \param[in] indep Index of independent spline
 * \param[in] spl Index of spline to evaluate
 * \return First derivative with respect to independent spline value
 */
real_type eval2_D( real_type const zeta, integer const indep, integer const spl ) const
{
  real_type x;
  return eval2_D( zeta, indep, x, spl );
}

/**
 * \brief Evaluate second derivative using another spline as independent variable (index version)
 *
 * \param[in] zeta Target value of independent spline
 * \param[in] indep Index of independent spline
 * \param[in] spl Index of spline to evaluate
 * \return Second derivative with respect to independent spline value
 */
real_type eval2_DD( real_type const zeta, integer const indep, integer const spl ) const
{
  real_type x;
  return eval2_DD( zeta, indep, x, spl );
}

/**
 * \brief Evaluate third derivative using another spline as independent variable (index version)
 *
 * \param[in] zeta Target value of independent spline
 * \param[in] indep Index of independent spline
 * \param[in] spl Index of spline to evaluate
 * \return Third derivative with respect to independent spline value
 */
real_type eval2_DDD( real_type const zeta, integer const indep, integer const spl ) const
{
  real_type x;
  return eval2_DDD( zeta, indep, x, spl );
}

#ifdef AUTODIFF_SUPPORT

/**
 * \brief Evaluate with first-order automatic differentiation (index version)
 *
 * \param[in] zeta Dual number target value
 * \param[in] indep Index of independent spline
 * \param[out] x Computed x-value (real type)
 * \param[in] spl Index of spline to evaluate
 * \return Dual number containing value and derivative
 */
autodiff::dual1st eval2( autodiff::dual1st const & zeta, integer const indep, real_type & x, integer const spl ) const
{
  // y(zeta) = Y( x(zeta) ) with S(x(zeta)) = zeta: dy/dzeta = Y'(x) / S'(x)
  auto const        chain = eval2_chain( indep, zeta.val, x, 1 );
  Spline const *    Y     = m_splines[spl].get();
  return chain_dual( zeta, Y->eval( x ), chain.D( Y, x ) );
}

/**
 * \brief Evaluate with first-order automatic differentiation (index version)
 *
 * \param[in] zeta Dual number target value
 * \param[in] indep Index of independent spline
 * \param[in] spl Index of spline to evaluate
 * \return Dual number containing value and derivative
 */
autodiff::dual1st eval2( autodiff::dual1st const & zeta, integer const indep, integer const spl ) const
{
  real_type x;
  return eval2( zeta, indep, x, spl );
}

/**
 * \brief Evaluate with second-order automatic differentiation (index version)
 *
 * \param[in] zeta Dual number target value
 * \param[in] indep Index of independent spline
 * \param[out] x Computed x-value (real type)
 * \param[in] spl Index of spline to evaluate
 * \return Dual number containing value, first and second derivatives
 */
autodiff::dual2nd eval2( autodiff::dual2nd const & zeta, integer const indep, real_type & x, integer const spl ) const
{
  // y(zeta) = Y( x(zeta) ) with S(x(zeta)) = zeta:
  //   dy/dzeta = Y'/S',  d2y/dzeta2 = ( Y'' S' - Y' S'' ) / S'^3
  auto const     chain = eval2_chain( indep, zeta.val.val, x, 2 );
  Spline const * Y     = m_splines[spl].get();
  return chain_dual( zeta, Y->eval( x ), chain.D( Y, x ), chain.DD( Y, x ) );
}

/**
 * \brief Evaluate with second-order automatic differentiation (index version)
 *
 * \param[in] zeta Dual number target value
 * \param[in] indep Index of independent spline
 * \param[in] spl Index of spline to evaluate
 * \return Dual number containing value, first and second derivatives
 */
autodiff::dual2nd eval2( autodiff::dual2nd const & zeta, integer const indep, integer const spl ) const
{
  real_type x;
  return eval2( zeta, indep, x, spl );
}

/**
 * \brief Generic template for automatic differentiation (index version)
 *
 * \tparam T Input type
 * \param[in] zeta Target value of independent spline
 * \param[in] indep Index of independent spline
 * \param[out] x Computed x-value (real type)
 * \param[in] spl Index of spline to evaluate
 * \return Result matching input type
 */
template <typename T> auto eval2( T const & zeta, integer const indep, real_type & x, integer const spl ) const
{
  if constexpr ( std::is_arithmetic<T>::value )
  {
    // Se T è un tipo numerico (int, float, double, etc.), promuovi a real_type
    return eval2( static_cast<real_type>( zeta ), indep, x, spl );
  }
  else
  {
    // Altrimenti deduce automaticamente il tipo duale appropriato
    return eval2( autodiff::detail::to_dual( zeta ), indep, x, spl );
  }
}

/**
 * \brief Generic template for automatic differentiation (index version)
 *
 * \tparam T Input type
 * \param[in] zeta Target value of independent spline
 * \param[in] indep Index of independent spline
 * \param[in] spl Index of spline to evaluate
 * \return Result matching input type
 */
template <typename T> auto eval2( T const & zeta, integer const indep, integer const spl ) const
{
  real_type x;
  return eval2( zeta, indep, x, spl );
}

#endif
