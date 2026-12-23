///////////////////////////////////////////////////////////////////////////////
//  Copyright Christopher Kormanyos 2022 - 2025.
//  Distributed under the Boost Software License,
//  Version 1.0. (See accompanying file LICENSE_1_0.txt
//  or copy at http://www.boost.org/LICENSE_1_0.txt)
//

#if (defined(__GNUC__) && defined(__clang__))
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-parameter"
#endif

#include <mathematica_mathlink/mathematica_mathlink.h>

#include <boost/math/special_functions/bessel.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>

#include <iomanip>
#include <iostream>

namespace local
{
  // Use the default mathlink 14.0 kernel location on Win*.
  constexpr char independent_test_system_mathlink_location[]
  {
    "\"C:\\Program Files\\Wolfram Research\\Mathematica\\14.0\\MathKernel.exe\""
  };
}

auto main() -> int
{
  using local_mathematica_mathlink_type = mathematica::mathematica_mathlink<local::independent_test_system_mathlink_location>;

  local_mathematica_mathlink_type mlnk;

  // N[BesselJ[((i + 128) / 97), (34/10)], 101]
  // for i = 0...31

  for(auto   ui_add = static_cast<unsigned>(UINT8_C(0));
             ui_add < static_cast<unsigned>(UINT8_C(32));
           ++ui_add)
  {
    const auto ui_val = static_cast<unsigned>(static_cast<unsigned>(UINT8_C(128)) + ui_add);

    const auto str_cmd = "N[BesselJ[(" + std::to_string(ui_val) + " / 97), (34/10)], 101]";

    std::string str_rsp;

    mlnk.send_command(str_cmd, &str_rsp);

    std::cout << str_rsp << std::endl;

    using multiprecision_type = boost::multiprecision::number<boost::multiprecision::cpp_dec_float<101>, boost::multiprecision::et_off>;

    const auto jv =
      boost::math::cyl_bessel_j
      (
        static_cast<multiprecision_type>(static_cast<multiprecision_type>(ui_val) / 97U),
        static_cast<multiprecision_type>(static_cast<multiprecision_type>(34U) / 10U)
      );

    std::cout << std::setprecision(static_cast<std::streamsize>(std::numeric_limits<multiprecision_type>::digits10))
              << jv
              << std::endl;
  }
}

#if (defined(__GNUC__) && defined(__clang__))
#pragma GCC diagnostic pop
#endif
