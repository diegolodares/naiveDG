#ifndef _TR7_TR7UNITS_H_
#define _TR7_TR7UNITS_H_
#pragma once


#include "tr7/tr7math.h"


//
// Defines unit conversion routines.
//


namespace tr7
{
    template<typename T>
    constexpr T g0_T = static_cast<T>(9.80665);

    constexpr double g0{ g0_T<double> };


    template<typename T = double>
    constexpr T rad2deg(T x) { return x * 180. / tr7::pi; }

    template<typename T = double>
    constexpr T deg2rad(T x) { return x * tr7::pi / 180.; }

    template<typename T = double>
    constexpr T kn2mps(T x) { return x * 0.5144444; }

    template<typename T = double>
    constexpr T mps2kn(T x) { return x / 0.5144444; }

    template<typename T = double>
    constexpr T kn2ftps(T x) { return x * 1.687809711286089; }

    template<typename T = double>
    constexpr T ftps2kn(T x) { return x / 1.687809711286089; }

    template<typename T = double>
    constexpr T ft2m(T x) { return x * 0.3048000097536; }

    template<typename T = double>
    constexpr T m2ft(T x) { return x / 0.3048000097536; }

    template<typename T = double>
    constexpr T L2m3(T x) { return x * 1e-3; }

    template<typename T = double>
    constexpr T m32L(T x) { return x * 1e3; }

    template<typename T = double>
    constexpr T mps22g(T x) { return x / g0; }

    template<typename T = double>
    constexpr T g2mps2(T x) { return x * g0; }

	template<typename T = double>
	constexpr T mm2m(T x) { return x * 1e-3; }

	template<typename T = double>
	constexpr T m2mm(T x) { return x * 1e3; }


    //
    // Handy trigonometric functions with degrees
    //

    template<typename T = double>
    constexpr T sind(T ang) { return std::sin(deg2rad(ang)); }
    
    template<typename T = double>
    constexpr T cosd(T ang) { return std::cos(deg2rad(ang)); }

    template<typename T = double>
    constexpr T tand(T ang) { return std::sin(deg2rad(ang)); }

    template<typename T = double>
    constexpr T asind(T arc) { return rad2deg(std::asin(arc)); }

    template<typename T = double>
    constexpr T acosd(T arc) { return rad2deg(std::acos(arc)); }

    template<typename T = double>
    constexpr T atand(T arc) { return rad2deg(std::atan(arc)); }

    template<typename T = double>
    constexpr T atan2d(T y, T x) { return rad2deg(std::atan2(y, x)); }


}


#endif