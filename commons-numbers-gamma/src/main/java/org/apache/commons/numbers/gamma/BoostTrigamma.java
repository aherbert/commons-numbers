/*
 * Licensed to the Apache Software Foundation (ASF) under one or more
 * contributor license agreements.  See the NOTICE file distributed with
 * this work for additional information regarding copyright ownership.
 * The ASF licenses this file to You under the Apache License, Version 2.0
 * (the "License"); you may not use this file except in compliance with
 * the License.  You may obtain a copy of the License at
 *
 *      http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

//  Copyright John Maddock 2006.
//  Copyright Matt Borland 2024.
//  Use, modification and distribution are subject to the
//  Boost Software License, Version 1.0. (See accompanying file
//  LICENSE_1_0.txt or copy at http://www.boost.org/LICENSE_1_0.txt)

package org.apache.commons.numbers.gamma;

import org.apache.commons.numbers.core.DD;

/**
 * Implementation of the
 * <a href="https://en.wikipedia.org/wiki/Trigamma_function">Trigamma function</a>.
 *
 * <p>This code has been adapted from the <a href="https://www.boost.org/">Boost</a>
 * {@code c++} implementation {@code <boost/math/special_functions/trigamma.hpp>}.
 * All work is copyright to the original authors and subject to the Boost Software License.
 *
 * <p>Modifications: negative arguments are evaluated by a decomposition of the series with the
 * two terms closest to zero in extended precision, in place of the reflection formula; positive
 * arguments evaluate the final steps of the rational approximations in extended precision.
 *
 * @see
 * <a href="https://www.boost.org/doc/libs/1_92_0/libs/math/doc/html/math_toolkit/sf_gamma/trigamma.html">
 * Boost Trigamma Function</a>
 * @since 1.4
 */
final class BoostTrigamma {
    /** Threshold for the pole term {@code t^-2} to dominate the result: 2^-30.
     * If {@code |t| < 2^-30} then {@code t^-2 > 2^60}; all other parts of the result sum
     * to less than 4 (below 2^-58 relative) and are ignored. */
    private static final double POLE = 0x1.0p-30;
    /** Threshold for the pole term {@code t^-2} to overflow: 2^-512. */
    private static final double POLE_OVERFLOW = 0x1.0p-512;
    /** Scale for the pole term: 2^64. */
    private static final double POLE_SCALE = 0x1.0p64;
    /** Inverse scale for the pole term squared: 2^128. */
    private static final double POLE_SCALE2 = 0x1.0p128;

    /** No instances. */
    private BoostTrigamma() {}

    /**
     * Returns the trigamma function.
     *
     * @param x Argument.
     * @return trigamma(x)
     */
    static double trigamma(double x) {
        if (!Double.isFinite(x)) {
            // Function oscillates between infinite poles at integer values for
            // negative x; the -infinity limit is undefined
            return x == Double.POSITIVE_INFINITY ? 0 : Double.NaN;
        }
        return trigammaImp(x);
    }

    /**
     * Implementation for the trigamma function.
     * Adapted from {@code boost::math::detail::trigamma_imp}.
     *
     * <p>Modifications:
     * <ul>
     * <li>{@code x <= 0} does not use the reflection identity
     * tri(1-x) + tri(x) = pi^2 / sin^2(pi x). The trigonometric term has a relative error of
     * several ulp (pi is inexact, and the product, sine, square and division are rounded),
     * measured up to 4.3 ulp in the result. The series is decomposed into parts with the two
     * terms closest to the pole in extended precision.
     * <li>The poles are dominated by a single term u^-2 as u approaches zero. If
     * |u| < 2^-30 only this term is computed (the other parts are below 0.013 ulp).
     * <li>{@code x > 0} uses the Boost rational approximations p / q. These are accurate to
     * below double precision (approximation error < 0.2 ulp of the result, measured). The
     * rounding error of p / q evaluated in double precision is reduced by its share of the
     * result. The main source of error was the final steps combining p / q with the constant
     * and dividing by x or x^2 (up to 2.3 ulp). These are evaluated in double-double precision
     * with a single final rounding.
     * <li>{@code x < 1} evaluates x^-2 in extended precision for the shift to the region [1, 2]
     * for the rational function. As x approaches 0 this term contains most of the error.
     * The rounding of 1 + x is not corrected (max 1.3 ulp).
     * </ul>
     *
     * <p>The extended precision adds a few nanoseconds to the runtime; double-double
     * products benefit from hardware FMA.
     *
     * @param x Argument.
     * @return trigamma(x)
     */
    private static double trigammaImp(double x) {
        //
        // Check for negative arguments and use a decomposition of the series:
        //
        if (x <= 0) {
            final double cx = Math.ceil(x);
            if (cx == x) {
                // policies::raise_pole_error
                // Note that approach to the pole from above or below integer x
                // tend to infinity.
                return Double.POSITIVE_INFINITY;
            }
            return trigammaNegative(x, cx);
        }
        if (x < 1) {
            if (x < POLE) {
                return poleTerm(x);
            }
            // trigamma(x) = x^-2 + trigamma(1 + x).
            // Leading term x^-2 in double-double precision.
            final double x2 = x * x;
            final double l = 1 / x2;
            final double c = inverseSquareCorrection(x, x2, l);
            return c + trigammaPrec53(1 + x) + l;
        }
        return trigammaPrec53(x);
    }

    /**
     * Implementation for the trigamma function with {@code 1 <= x}.
     * Adapted from {@code boost::math::detail::trigamma_prec} for
     * 53-bit precision.
     *
     * <p>Modification:
     * <ul>
     * <li>The Boost rational approximations p / q are accurate to below double precision.
     * The final steps combining p / q with the constant and dividing by x or x^2 were the main
     * source of error. These are evaluated in double-double precision with a single final
     * rounding. The original double precision evaluation is shown in a comment.
     * </ul>
     *
     * @param x Argument (x >= 1).
     * @return trigamma(x)
     */
    private static double trigammaPrec53(double x) {
        if (x <= 2) {
            // Max error in interpolated form: 3.736e-017
            double p;
            p = 0.64468386819102836;
            p =  1.6638069578676164 + p * x;
            p = 0.28080574467981213 + p * x;
            p = -3.3703848401898283 + p * x;
            p = -3.8310674472619321 + p * x;
            p = -1.1093280605946045 + p * x;
            double q;
            q = -0.20314516859987728e-6;
            q =     0.64468798399785611 + q * x;
            q =      2.7012734178351534 + q * x;
            q =      4.5208926987851437 + q * x;
            q =      3.4535389668541151 + q * x;
            q =                     1.0 + q * x;
            // (2.1093254089355469 + p / q) / (x * x)
            return c1PlusRDivX2(p / q, x);
        }
        final double y = 1 / x;
        if (x <= 4) {
            // Max error in interpolated form: 1.159e-017
            double p;
            p =     0.74566981111565923;
            p =      2.0534873203680393 + p * y;
            p =      2.5645435828098254 + p * y;
            p =      1.6077979838469348 + p * y;
            p =     0.50000049158540261 + p * y;
            p = -0.13803835004508849e-7 + p * y;
            double q;
            q = -0.00057069112416246805;
            q =     0.74967671848044792 + q * y;
            q =      2.7853527819234466 + q * y;
            q =      4.1681660554090917 + q * y;
            q =      2.8822787662376169 + q * y;
            q =                     1.0 + q * y;
            // (1 + p / q) / x
            return onePlusRDivX(p / q, x, y);
        }
        // Maximum Deviation Found:                     6.896e-018
        // Expected Error Term :                       -6.895e-018
        // Maximum Relative Change in Control Points :  8.497e-004
        double p;
        p =     0.40154388356961734;
        p =      1.5897035272532764 + p * y;
        p =      2.1921221359427595 + p * y;
        p =       2.498208511343429 + p * y;
        p =      1.0177274392923795 + p * y;
        p =     0.49999999999998975 + p * y;
        p = 0.68947581948701249e-17 + p * y;
        double q;
        q = 0.022892987908906897;
        q =  0.28360399799075752 + q * y;
        q =   2.3013614809773616 + q * y;
        q =   2.9745631894384922 + q * y;
        q =   4.4290431747556469 + q * y;
        q =   1.7021215452463932 + q * y;
        q =                  1.0 + q * y;
        // (1 + p / q) / x
        return onePlusRDivX(p / q, x, y);
    }

    /**
     * Compute {@code (C1 + r) / x^2} with {@code C1 = 2.1093254089355469}.
     *
     * <p>The sum {@code C1 + r} and the reciprocal {@code 1 / x^2} are represented in
     * double-double precision and multiplied; the result is rounded once.
     *
     * @param r Value (|r| < C1).
     * @param x Argument in [1, 2].
     * @return (C1 + r) / x^2
     */
    private static double c1PlusRDivX2(double r, double x) {
        final double c1 = 2.1093254089355469;
        // s + e = C1 + r (fast two-sum: |r| < C1)
        final double s = c1 + r;
        final double e = (c1 - s) + r;
        // q + c = 1 / x^2
        final double x2 = x * x;
        final double q = 1 / x2;
        final double c = inverseSquareCorrection(x, x2, q);
        // (s + e) * (q + c)
        final DD sq = DD.ofProduct(s, q);
        return sq.hi() + (sq.lo() + (s * c + e * q));
    }

    /**
     * Compute {@code (1 + r) / x} using the reciprocal {@code y = 1 / x} (rounded).
     *
     * <p>The sum {@code 1 + r} and the reciprocal are represented in double-double precision
     * and multiplied; the result is rounded once. With the exact residual
     * {@code d = 1 - x y}, {@code 1 / x = y / (1 - d) ~ y (1 + d)} (the omitted
     * {@code d^2} is below 2^-105).
     *
     * @param r Value (|r| < 1).
     * @param x Argument.
     * @param y Reciprocal of x (rounded).
     * @return (1 + r) / x
     */
    private static double onePlusRDivX(double r, double x, double y) {
        // s + e = 1 + r (fast two-sum: |r| < 1)
        final double s = 1 + r;
        final double e = (1 - s) + r;
        // y + yl = 1 / x. The residual 1 - x y is exact: 1 - xy.hi is exact (Sterbenz)
        // and the result is representable.
        final DD xy = DD.ofProduct(x, y);
        final double yl = y * ((1 - xy.hi()) - xy.lo());
        // (s + e) * (y + yl)
        final DD sy = DD.ofProduct(s, y);
        return sy.hi() + (sy.lo() + (s * yl + e * y));
    }

    /**
     * Implementation for the trigamma function with {@code x < 0} (not an integer).
     *
     * <p>With {@code u = x - ceil(x)} in {@code (-1, 0)} the series is split into the
     * {@code n = -ceil(x)} terms below {@code u}, the two terms closest to zero
     * {@code u^-2} and {@code (1+u)^-2}, and the terms above {@code 1+u}:
     *
     * <pre>
     * trigamma(x) = [trigamma(1-u) - trigamma(1-x)] + trigamma(u+2) + 1/(1+u)^2 + 1/u^2
     * </pre>
     *
     * <p>All parts are positive. The result is at least {@code pi^2 - trigamma(3/2) ~ 8.93} and
     * is dominated by the two terms closest to zero. These are evaluated in extended precision
     * and the parts summed in ascending order of magnitude.
     *
     * @param x Argument (negative, not an integer)
     * @param cx Ceiling x.
     * @return trigamma(x)
     */
    private static double trigammaNegative(double x, double cx) {
        // u in (-1, 0): exact
        final double u = x - cx;
        // Pole at u = 0 or 1 + u = 0 (1 + u is exact when small)
        if (u > -POLE) {
            return poleTerm(u);
        }
        final double y = 1 + u;
        if (y < POLE) {
            return poleTerm(y);
        }
        // Remaining terms (each at most trigamma(1) = pi^2/6 ~ 1.645)
        double rest = trigammaPrec53(u + 2);
        if (cx != 0) {
            // Terms below u: sum_{j<n} (1-u+j)^-2.
            // |x| >= 1: u is a multiple of 2^-52 and 1-u is exact.
            rest += trigammaPrec53(1 - u) - trigammaPrec53(1 - x);
        }
        // Leading terms u^-2 and (1+u)^-2.
        // 1 + u is exact if |x| >= 1; otherwise the round-off e = (1 + u) - y is applied as
        // (y + e)^-2 ~ y^-2 (1 - 2e/y).
        // |u| and |1 + u| >= 2^-30: the squares and their round-off are normal.
        final double e = (1 - y) + u;
        final double y2 = y * y;
        final double l2 = 1 / y2;
        final double u2 = u * u;
        final double l1 = 1 / u2;
        final double c = inverseSquareCorrection(y, y2, l2) - 2 * e * l2 / y +
            inverseSquareCorrection(u, u2, l1);
        // Ascending order of magnitude
        return u > -0.5 ?
            rest + c + l2 + l1 :
            rest + c + l1 + l2;
    }

    /**
     * Compute the pole term {@code t^-2} to double-double precision, rounded to a double.
     * This is used when the term dominates the result: {@code |t| < 2^-30}.
     *
     * @param t Value (|t| < 2^-30).
     * @return t^-2
     */
    private static double poleTerm(double t) {
        if (Math.abs(t) <= POLE_OVERFLOW) {
            return Double.POSITIVE_INFINITY;
        }
        // Scale (exact) so the square and its round-off are normal: |ts| in (2^-448, 2^34)
        final double ts = t * POLE_SCALE;
        final double t2 = ts * ts;
        final double q = 1 / t2;
        // Exact scaling unless the result overflows
        return (q + inverseSquareCorrection(ts, t2, q)) * POLE_SCALE2;
    }

    /**
     * Compute the correction {@code c} such that {@code q + c} approximates {@code 1 / t^2}
     * to double-double precision, where {@code q = 1 / t2} and {@code t2 = t * t} are rounded.
     *
     * <p>With the exact square {@code t^2 = t2 + lo}:
     * {@code 1 / (t2 + lo) = q (1 + r)} with {@code r = 1 - q t2 - q lo} to first order;
     * {@code 1 - q t2} is computed exactly.
     *
     * @param t Value (|t| in [2^-448, 2^34]).
     * @param t2 Square of t (rounded).
     * @param q Reciprocal of t2 (rounded).
     * @return the correction
     */
    private static double inverseSquareCorrection(double t, double t2, double q) {
        final double lo = DD.ofSquare(t).lo();
        final DD p = DD.ofProduct(q, t2);
        return q * ((1 - p.hi() - p.lo()) - q * lo);
    }
}
