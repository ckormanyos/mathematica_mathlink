///////////////////////////////////////////////////////////////////////////////
//  Copyright Christopher Kormanyos 2022 - 2025.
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

namespace local
{
  using random_engine0_type = std::minstd_rand0;
  using random_engine1_type = std::minstd_rand;
  using random_engine2_type = std::mt19937_64;
  using random_engine3_type = std::minstd_rand;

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

  template<typename EntropyValueType,
           typename ClockType = std::chrono::high_resolution_clock>
  auto entropy64() -> EntropyValueType
  {
    using entropy_value_type = EntropyValueType;
    using clock_type         = ClockType;

    std::random_device dev;

    static std::mt19937_64 gen;

    const auto rnd32_lo = static_cast<std::uint32_t>(dev());
    const auto rnd32_hi = static_cast<std::uint32_t>(dev());

    const auto rnd64 =
      static_cast<std::uint64_t>
      (
          static_cast<std::uint64_t>(static_cast<std::uint64_t>(rnd32_hi) << static_cast<unsigned>(UINT8_C(32)))
        | static_cast<std::uint64_t>(rnd32_lo)
      );

    gen.seed(static_cast<typename std::mt19937_64::result_type>(rnd64));

    const auto rd = gen();

    const auto tp =
      static_cast<std::uint64_t>
      (
        std::chrono::duration_cast<std::chrono::nanoseconds>
        (
          clock_type::now().time_since_epoch()
        ).count()
      );

    return
      static_cast<entropy_value_type>
      (
        static_cast<std::uint64_t>(rd + tp)
      );
  }

  random_engine1_type eng0 { };
  random_engine1_type eng1 { };
  random_engine2_type eng2 { };
  random_engine3_type eng3 { };

  auto dist0 = std::uniform_int_distribution<unsigned>
  {
    static_cast<unsigned>(UINT8_C(0)),
    static_cast<unsigned>(UINT8_C(1))
  };

  auto dist1 = std::uniform_int_distribution<unsigned>
  {
    static_cast<unsigned>(UINT8_C(1)),
    static_cast<unsigned>(UINT8_C(9))
  };

  auto dist2 = std::uniform_int_distribution<unsigned>
  {
    static_cast<unsigned>(UINT8_C(0)),
    static_cast<unsigned>(UINT8_C(9))
  };

  auto dist3 = std::uniform_int_distribution<int>
  {
    static_cast<int>(INT8_C(-1)),
    static_cast<int>(INT8_C(1))
  };

  template<typename FloatingPointType>
  auto get_random_scientific_float_string(const FloatingPointType&) -> std::string
  {
    static auto seed_prescaler = static_cast<unsigned>(UINT8_C(0));

    auto str_result = std::string { };

    if(static_cast<unsigned>(seed_prescaler % static_cast<unsigned>(UINT16_C(2048))) == static_cast<unsigned>(UINT8_C(0)))
    {
      const auto ent0 = entropy64<std::uint64_t>();
      const auto ent1 = entropy64<std::uint64_t>();
      const auto ent2 = entropy64<std::uint64_t>();
      const auto ent3 = entropy64<std::uint64_t>();

      eng0.seed(static_cast<typename random_engine0_type::result_type>(ent0));
      eng1.seed(static_cast<typename random_engine1_type::result_type>(ent1));
      eng2.seed(static_cast<typename random_engine2_type::result_type>(ent2));
      eng3.seed(static_cast<typename random_engine3_type::result_type>(ent3));
    }

    ++seed_prescaler;

    const auto is_neg = (dist0(eng0) == static_cast<unsigned>(UINT8_C(1)));

    if(is_neg) { str_result = "-0."; }
    else       {str_result = "0."; }

    const auto first_digit_as_char =
      static_cast<char>
      (
        static_cast<unsigned>
        (
          dist1(eng1) + static_cast<unsigned>(UINT8_C(0x30))
        )
      );

    str_result.push_back(first_digit_as_char);

    auto len = static_cast<unsigned>(static_cast<int>(std::numeric_limits<FloatingPointType>::digits10 + static_cast<int>(INT8_C(2))));

    len = static_cast<unsigned>(len * 1.3F);

    for(auto i = static_cast<unsigned>(UINT8_C(1)); i < len; ++i)
    {
      const auto next_digit_as_char =
        static_cast<char>
        (
          static_cast<unsigned>
          (
            dist2(eng2) + static_cast<unsigned>(UINT8_C(0x30))
          )
        );

      str_result.push_back(next_digit_as_char);
    }

    str_result += "`" + std::to_string(len - 1U);
    str_result += "*10^" + std::to_string(dist3(eng3));

    return str_result;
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

volatile unsigned debug { };

auto main() -> int
{
  local::mathematica_mathlink_type mlnk;

  auto result_total_is_ok = true;

  constexpr auto max_index = static_cast<std::uint32_t>(UINT32_C(4000000));
            auto run_index = static_cast<std::uint32_t>(UINT32_C(0));

  for( ; ((run_index < max_index) && result_total_is_ok); ++run_index)
  {
    using local::mp_complex;
    using local::mp_real;

    const auto str_sr = local::get_random_scientific_float_string(mp_real { });
    const auto str_si = local::get_random_scientific_float_string(mp_real { });
          auto str_ar = local::get_random_scientific_float_string(mp_real { });
    const auto str_ai = local::get_random_scientific_float_string(mp_real { });

    if(str_ar.front() == '-') { str_ar.erase(0U, 1U); }

    // Make the commands for the individual real and imaginary parts.
    // TODO: Adapt the send_command function for multiple packets.
    //       When that works, there's no need for two redundant commands.

    const auto str_cmd_zeta_re   = "Re[N[HurwitzZeta[" + str_sr + "+" + str_si + " I," + str_ar + + "+" + str_ai + " I" "]," + std::to_string(std::numeric_limits<local::mp_real>::digits10) + "]]";
    const auto str_cmd_zeta_im   = "Im[N[HurwitzZeta[" + str_sr + "+" + str_si + " I," + str_ar + + "+" + str_ai + " I" "]," + std::to_string(std::numeric_limits<local::mp_real>::digits10) + "]]";

    std::string str_rsp_re { };
    std::string str_rsp_im { };

    mlnk.send_command(str_cmd_zeta_re,  &str_rsp_re);
    mlnk.send_command(str_cmd_zeta_im,  &str_rsp_im);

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

    const std::string str_mp_sr { str_sr.substr(0U, str_sr.rfind('`')) + "E" + str_sr.substr(str_sr.rfind('^') + 1) };
    const std::string str_mp_si { str_si.substr(0U, str_si.rfind('`')) + "E" + str_si.substr(str_si.rfind('^') + 1) };
    const std::string str_mp_ar { str_ar.substr(0U, str_ar.rfind('`')) + "E" + str_ar.substr(str_ar.rfind('^') + 1) };
    const std::string str_mp_ai { str_ai.substr(0U, str_ai.rfind('`')) + "E" + str_ai.substr(str_ai.rfind('^') + 1) };

    const mp_complex s { mp_real { str_mp_sr }, mp_real { str_mp_si } };
    const mp_complex a { mp_real { str_mp_ar }, mp_real { str_mp_ai } };

    const mp_complex hz { boost::math::hurwitz_zeta(s, a) };

    const bool result_precheck_re_is_ok { local::is_close_fraction(hz.real(), hz_ctrl.real(), std::numeric_limits<mp_real>::epsilon() * 1.0E10) };
    const bool result_precheck_im_is_ok { local::is_close_fraction(hz.imag(), hz_ctrl.imag(), std::numeric_limits<mp_real>::epsilon() * 1.0E10) };

    const bool high_tolerance_error { ((!result_precheck_re_is_ok) || (!result_precheck_im_is_ok)) };

    if(high_tolerance_error)
    {
      std::stringstream strm { };

      strm <<   "s: " << std::scientific << std::setprecision(std::numeric_limits<mp_real>::digits10) << s
           << "\na: " << std::scientific << std::setprecision(std::numeric_limits<mp_real>::digits10) << a
           << "\nhigh tolerance error";

      std::cout << '\n' + strm.str() << std::endl;
    }

    const bool result_re_is_ok { local::is_close_fraction(hz.real(), hz_ctrl.real(), std::numeric_limits<mp_real>::epsilon() * 1.0E30) };
    const bool result_im_is_ok { local::is_close_fraction(hz.imag(), hz_ctrl.imag(), std::numeric_limits<mp_real>::epsilon() * 1.0E30) };

    result_total_is_ok = (result_re_is_ok && result_im_is_ok && result_total_is_ok);

    if(!result_total_is_ok)
    {
      ++debug;
    }

    if(high_tolerance_error)
    {
      std::stringstream strm { };

      strm <<   "hz                : " << std::scientific << std::setprecision(std::numeric_limits<mp_real>::digits10) << hz
           << "\nhz_ctrl           : " << std::scientific << std::setprecision(std::numeric_limits<mp_real>::digits10) << hz_ctrl
           << "\nresult_total_is_ok: " << std::boolalpha << result_total_is_ok;

      std::cout << '\n' + strm.str() << std::endl;
    }
  }

  result_total_is_ok = ((run_index == max_index) && result_total_is_ok);

  {
    std::stringstream strm;

    strm << '\n';
    strm << "Summary                            : " << run_index      << " trials"           << '\n';
    strm << "result_total_is_ok                 : " << std::boolalpha << result_total_is_ok  << '\n';

    std::cout << strm.str() << std::endl;
  }

  return (result_total_is_ok ? 0 : -1);
}
