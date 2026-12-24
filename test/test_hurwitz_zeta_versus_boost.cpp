///////////////////////////////////////////////////////////////////////////////
//  Copyright Christopher Kormanyos 2026.
//  Distributed under the Boost Software License,
//  Version 1.0. (See accompanying file LICENSE_1_0.txt
//  or copy at http://www.boost.org/LICENSE_1_0.txt)
//

#define WIDE_INTEGER_NAMESPACE ckormanyos

#include <mathematica_mathlink/mathematica_mathlink.h>

#include <boost/math/special_functions/hurwitz_zeta.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_complex.hpp>

#include <chrono>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <utility>

namespace local
{
  using random_engine_type = std::mt19937_64;

  template<typename FloatingPointType>
  auto is_close_fraction(const FloatingPointType& a,
                         const FloatingPointType& b,
                         const FloatingPointType& tol) -> bool
  {
    using std::fabs;
    using std::fpclassify;

    using floating_point_type = FloatingPointType;

    const floating_point_type delta { (fpclassify(b) == FP_ZERO) ? fabs(a - b) : fabs(1 - (a / b)) };

    const bool result_is_ok { (delta < tol) };

    return result_is_ok;
  }

  template<typename EntropyValueType>
  auto get_entropy() -> EntropyValueType
  {
    std::random_device rd;

    // Combine two (assumed to be) 32-bit hardware random values into one 64-bit seed.
    return
      static_cast<EntropyValueType>
      (
        (static_cast<std::uint64_t>(rd()) << 32U) | rd()
      );
  }

  random_engine_type eng_arg { };

  // Ensure that |s|, when selected, stays below 40 in absolute value.
  auto dist_arg =
    std::uniform_int_distribution<std::int64_t>
    {
      static_cast<unsigned>(INT64_C(   100'000'000'000'001)),
      static_cast<unsigned>(INT64_C(11'999'999'999'999'999))
    };

  random_engine_type eng_sgn { };

  auto dist_sgn =
    std::uniform_int_distribution<unsigned> { 0U, 1U };

  class rational_arg_maker_complex final
  {
  public:
    constexpr rational_arg_maker_complex() = delete;

    constexpr rational_arg_maker_complex(std::int64_t rt, std::int64_t rb, std::int64_t it, std::int64_t ib)
      : re_top { rt }, re_bot { rb },
        im_top { it }, im_bot { ib } { }

    auto arg_as_symbol() const -> std::string
    {
      std::string str_real { "(" + std::to_string(re_top) + "/" + std::to_string(re_bot) + ")" };
      std::string str_imag { "(" + std::to_string(im_top) + "/" + std::to_string(im_bot) + ") I" };

      return str_real + " + " + str_imag;
    }

    template<typename RealType,
             typename ComplexType>
    auto arg_as_value() const -> ComplexType
    {
      return ComplexType(RealType(re_top) / RealType(re_bot), RealType(im_top) / RealType(im_bot));
    }

  private:
    const std::int64_t re_top { };
    const std::int64_t re_bot { };
    const std::int64_t im_top { };
    const std::int64_t im_bot { };
  };

  template<typename RealType,
           typename ComplexType>
  auto get_random_rationalized_arg(const bool re_is_signed, const bool im_is_signed) -> rational_arg_maker_complex
  {
    static auto seed_prescaler = static_cast<unsigned>(UINT8_C(0));

    auto str_result = std::string { };

    if(static_cast<unsigned>(seed_prescaler % static_cast<unsigned>(UINT16_C(2048))) == static_cast<unsigned>(UINT8_C(0)))
    {
      const std::uint64_t ent_arg { get_entropy<std::uint64_t>() };
      const std::uint64_t ent_sgn { get_entropy<std::uint64_t>() };

      eng_arg.seed(static_cast<typename random_engine_type::result_type>(ent_arg));
      eng_sgn.seed(static_cast<typename random_engine_type::result_type>(ent_sgn));
    }

    ++seed_prescaler;

    return
      {
        ((re_is_signed && (dist_sgn(eng_sgn) == 1U)) ? -dist_arg(eng_arg) : dist_arg(eng_arg)),
        dist_arg(eng_arg),
        ((im_is_signed && (dist_sgn(eng_sgn) == 1U)) ? -dist_arg(eng_arg) : dist_arg(eng_arg)),
        dist_arg(eng_arg)
      };
  }

  // Use the default mathlink 14.0 kernel location on Win*.
  constexpr char independent_test_system_mathlink_location[]
  {
    "\"C:\\Program Files\\Wolfram Research\\Mathematica\\14.0\\MathKernel.exe\""
  };

  using mathematica_mathlink_type = mathematica::mathematica_mathlink<independent_test_system_mathlink_location>;

  using mp_float_backend   = boost::multiprecision::cpp_bin_float<101>;
  using mp_complex_backend = boost::multiprecision::complex_adaptor<mp_float_backend>;
  using mp_complex         = boost::multiprecision::number<mp_complex_backend, boost::multiprecision::et_off>;
  using mp_real            = typename mp_complex::value_type;
}

auto main() -> int
{
  local::mathematica_mathlink_type mlnk { };

  constexpr auto max_index = static_cast<std::uint32_t>(UINT32_C(1000));

  auto result_total_is_ok { true };

  auto run_index = static_cast<std::uint32_t>(UINT32_C(0));
  auto high_delta_warning_cnt = static_cast<std::uint32_t>(UINT32_C(0));

  for( ; ((run_index < max_index) && result_total_is_ok); ++run_index)
  {
    using local::mp_complex;
    using local::mp_real;

    const auto s_cpx { local::get_random_rationalized_arg<mp_real, mp_complex>(true,  true) };
    const auto a_cpx { local::get_random_rationalized_arg<mp_real, mp_complex>(false, true) };

    const std::string
      str_ctrl
      {
          "N[HurwitzZeta[" + s_cpx.arg_as_symbol() + ", " + a_cpx.arg_as_symbol() + "],"
        + std::to_string(std::numeric_limits<local::mp_real>::digits10) + "]"
      };

    // Make the commands for the individual real and imaginary parts.
    // TODO: Adapt the send_command function for multiple packets.
    //       When that works, there's no need for two redundant commands.

    std::string str_rsp_re { };
    std::string str_rsp_im { };

    // Send the commands to computer algebra.
    mlnk.send_command("Re[" + str_ctrl + "]",  &str_rsp_re);
    mlnk.send_command("Im[" + str_ctrl + "]",  &str_rsp_im);

    // Parse the returned results from computer algebra in the next passage.
    std::string str_rsp_orig_re { str_rsp_re };
    std::string str_rsp_orig_im { str_rsp_im };

    auto pos_end_prec_re { str_rsp_re.rfind('`') };
    auto pos_end_prec_im { str_rsp_im.rfind('`') };

    if(pos_end_prec_re != std::string::npos) { str_rsp_re = str_rsp_re.substr(0U, pos_end_prec_re); }
    if(pos_end_prec_im != std::string::npos) { str_rsp_im = str_rsp_im.substr(0U, pos_end_prec_im); }

    auto pos_end_exp10_re { str_rsp_orig_re.rfind('^') };
    auto pos_end_exp10_im { str_rsp_orig_im.rfind('^') };

    if(pos_end_exp10_re != std::string::npos) { str_rsp_re += "E" + str_rsp_orig_re.substr(pos_end_exp10_re + 1); }
    if(pos_end_exp10_im != std::string::npos) { str_rsp_im += "E" + str_rsp_orig_im.substr(pos_end_exp10_im + 1); }

    const mp_complex hz_ctrl { mp_real { str_rsp_re }, mp_real { str_rsp_im } };

    // Create the complex-valued arguments, s and a.
    const mp_complex s { s_cpx.arg_as_value<mp_real, mp_complex>() };
    const mp_complex a { a_cpx.arg_as_value<mp_real, mp_complex>() };

    // Compute the Hurwitz-zeta function with Boost.
    const mp_complex hz { boost::math::hurwitz_zeta(s, a) };

    // Pre-check for tolerance (high-delta) warning.
    const bool result_precheck_re_is_ok { local::is_close_fraction(hz.real(), hz_ctrl.real(), std::numeric_limits<mp_real>::epsilon() * 1.0E12) };
    const bool result_precheck_im_is_ok { local::is_close_fraction(hz.imag(), hz_ctrl.imag(), std::numeric_limits<mp_real>::epsilon() * 1.0E12) };

    const bool high_delta_warning { ((!result_precheck_re_is_ok) || (!result_precheck_im_is_ok)) };

    // Check the tolerance.
    const bool result_re_is_ok { local::is_close_fraction(hz.real(), hz_ctrl.real(), std::numeric_limits<mp_real>::epsilon() * 1.0E30) };
    const bool result_im_is_ok { local::is_close_fraction(hz.imag(), hz_ctrl.imag(), std::numeric_limits<mp_real>::epsilon() * 1.0E30) };

    result_total_is_ok = (result_re_is_ok && result_im_is_ok && result_total_is_ok);

    if(high_delta_warning)
    {
      std::stringstream strm { };

      strm << "\nhigh_delta_warning; high_delta_warning_cnt: " << ++high_delta_warning_cnt
           << "\ns: " << std::scientific << std::setprecision(std::numeric_limits<mp_real>::digits10) << s
           << "\na: " << std::scientific << std::setprecision(std::numeric_limits<mp_real>::digits10) << a
           << "\nstr_ctrl          : " << str_ctrl
           << "\nhz                : " << std::scientific << std::setprecision(std::numeric_limits<mp_real>::digits10) << hz
           << "\nhz_ctrl           : " << std::scientific << std::setprecision(std::numeric_limits<mp_real>::digits10) << hz_ctrl
           << "\nresult_total_is_ok: " << std::boolalpha << result_total_is_ok;

      std::cout << '\n' + strm.str() << std::endl;
    }
  }

  result_total_is_ok = ((run_index == max_index) && result_total_is_ok);

  // Report the run statistics.
  {
    std::stringstream strm { };

    strm << '\n';
    strm << "Summary                            : " << run_index              << " trials"           << '\n';
    strm << "result_total_is_ok                 : " << std::boolalpha         << result_total_is_ok  << '\n';
    strm << "high_delta_warning_cnt             : " << high_delta_warning_cnt << '\n';

    std::cout << strm.str() << std::endl;
  }

  return (result_total_is_ok ? 0 : -1);
}
