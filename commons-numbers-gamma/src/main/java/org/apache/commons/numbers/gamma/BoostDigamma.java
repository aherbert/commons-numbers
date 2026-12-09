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
 * <a href="https://en.wikipedia.org/wiki/Digamma_function">Digamma function</a>.
 *
 * <p>This code has been adapted from the <a href="https://www.boost.org/">Boost</a>
 * {@code c++} implementation {@code <boost/math/special_functions/digamma.hpp>}.
 * All work is copyright to the original authors and subject to the Boost Software License.
 *
 * <p>Modifications: the reflection for negative arguments is computed from the exact argument;
 * the region {@code (-1, 0)} combines the two shift terms; the shifts of the argument to
 * {@code [1, 2]} sum the terms in extended precision with a single final rounding, using the
 * exact residual of the reciprocal {@code 1/x} for {@code (0, 1)} and a correction for the
 * round-off of the shifted argument; the final step of the rational approximation on
 * {@code [1, 2]} uses extended precision.
 *
 * @see
 * <a href="https://www.boost.org/doc/libs/1_92_0/libs/math/doc/html/math_toolkit/sf_gamma/digamma.html">
 * Boost Digamma Function</a>
 * @since 1.4
 */
final class BoostDigamma {
    /** 1/2. */
    private static final double HALF = 0.5;
    /** 1/4. */
    private static final double QUARTER = 0.25;
    /** Limit for asymptotic expansion. */
    private static final double DIGAMMA_LARGE_LIMIT = 10;
    /** Limit for {@code 0 < x < 1} below which 1/x is used without its residual. The residual
     * is then negligible and the extended precision product {@code x * (1/x)} could overflow. */
    private static final double SMALL_LIMIT = 0x1.0p-500;
    /** Constant for the digamma rational function. */
    private static final double Y = 0.99558162689208984;
    /** Constant for the digamma rational function. Value = 1.4616321446374059.
     * This is close to the root of the digamma function. 1.461632144968362341262660 (25 digits).
     * Note: ROOT1 + ROOT2 + ROOT3 ~ root of digamma in extended precision:
     * 1.46163214496836234126265954232572132846820517356040000000000 (added as BigDecimal). */
    private static final double ROOT1 = 1569415565.0 / 1073741824;
    /** Constant for the digamma rational function. Value = 3.309564688275257e-10. */
    private static final double ROOT2 = (381566830.0 / 1073741824) / 1073741824;
    /** Constant for the digamma rational function. */
    private static final double ROOT3 = 0.9016312093258695918615325266959189453125e-19;

    /** No instances. */
    private BoostDigamma() {}

    /**
     * Returns the digamma function.
     *
     * @param x Argument.
     * @return digamma(x)
     */
    static double digamma(double x) {
        if (!Double.isFinite(x)) {
            // Function oscillates between infinite poles at integer values for
            // negative x; the -infinity limit is undefined
            return x == Double.POSITIVE_INFINITY ? x : Double.NaN;
        }
        return digammaImp(x);
    }

    /**
     * Implementation for the digamma function.
     * Adapted from {@code boost::math::detail::digamma_imp}.
     *
     * <p>Modifications:
     * <ul>
     * <li>{@code x <= -1} uses the reflection identity computed from the exact argument
     * (see {@link #digammaNegative(double)}).
     * <li>{@code -1 < x < 0} combines the two shift terms to avoid their cancellation close to
     * {@code x = -1/2}, and corrects the round-off of the shifted argument {@code x + 2}.
     * <li>{@code 0 < x < 1} sums the shift term and the value at {@code 1 + x} in extended
     * precision (see {@link #digammaSmall(double)}).
     * <li>{@code 2 < x < 10} sums the shift terms with error-free addition
     * (see {@link #digammaShift(double, double)}).
     * <li>The final step of the rational approximation on {@code [1, 2]} uses extended precision
     * (see {@link #digammaImp1to2(double)}).
     * </ul>
     *
     * @param x Argument.
     * @return digamma(x)
     */
    private static double digammaImp(double x) {
        if (x <= -1) {
            return digammaNegative(x);
        }
        if (x == 0) {
            // Undefined at the pole:
            // As -x -> 0: digamma(x) -> +infty
            // As x -> 0: digamma(x) -> -infty
            return Double.NaN;
        }
        //
        // If we're above the lower-limit for the
        // asymptotic expansion then use it:
        //
        if (x >= DIGAMMA_LARGE_LIMIT) {
            // x - 1 is exact
            return digammaImpLarge(x - 1);
        }
        if (x < 0) {
            // x in (-1, 0):
            // digamma(x) = -1/x - 1/(1+x) + digamma(x+2) = -(1+2x) / (x (1+x)) + digamma(x+2).
            // The combined form avoids cancellation of the two terms close to x = -1/2
            // (1 + 2x is exact there).
            // The round-off e = (x + 2) - z is applied as
            // digamma(z + e) ~ digamma(z) + e trigamma(z).
            final double z = x + 2;
            final double e = (2 - z) + x;
            return -(1 + 2 * x) / (x * (1 + x)) + (digammaImp1to2(z) + e * trigammaApprox(z));
        }
        //
        // If x > 2 reduce to the interval [1,2]:
        //
        if (x > 2) {
            // digamma(x) = digamma(1 + (x - 1)); x - 1 is exact
            return digammaShift(0, x - 1);
        }
        //
        // If x < 1 use recurrence to shift to > 1:
        //
        if (x < 1) {
            return digammaSmall(x);
        }
        return digammaImp1to2(x);
    }

    /**
     * Implementation for the digamma function with {@code 0 < x < 1} using
     * {@code digamma(x) = -1/x + digamma(1 + x)}.
     *
     * <p>Modification from Boost: close to {@code x = 1} the result is smaller in magnitude
     * than {@code 1/x} and the rounding of the two terms and of the argument {@code 1 + x}
     * is significant. The reciprocal is computed with its exact residual, the round-off of
     * {@code 1 + x} is corrected using the derivative, and the terms are summed with a single
     * final rounding.
     *
     * @param x Argument in {@code (0, 1)}.
     * @return digamma(x)
     */
    private static double digammaSmall(double x) {
        if (x < SMALL_LIMIT) {
            // The digamma(1 + x) term is negligible
            return -1 / x + digammaImp1to2(1 + x);
        }
        final double z = 1 + x;
        // Round-off of 1 + x (fast two-sum: 1 > x)
        final double e = x - (z - 1);
        // 1/x = q + dq.
        // x q is within 1 ulp of 1 so 1 - hi is exact.
        final double q = 1 / x;
        final DD xq = DD.ofProduct(x, q);
        final double dq = q * ((1 - xq.hi()) - xq.lo());
        // digamma(z + e) ~ digamma(z) + e trigamma(z)
        final double r = digammaImp1to2(z) + e * trigammaApprox(z);
        // -q + r: |q| > 1 > |r| (fast two-sum)
        final double s = r - q;
        return s + ((r - (s + q)) - dq);
    }

    /**
     * Implementation for the digamma function with {@code x <= -1} (not an integer).
     *
     * <p>Uses the reflection identity:
     *
     * <pre>
     * digamma(x) = digamma(1 - x) - pi / tan(pi x)
     * </pre>
     *
     * <p>Modification from Boost: the reflection term and {@code digamma(1 - x)} are computed
     * from the exact argument. The value {@code 1 - x} is rounded when it is in a higher binade
     * than {@code x}. This changes the argument of the tan function and creates a large error
     * close to the poles. The reflection term uses the exact remainder {@code r = x - floor(x)}
     * and {@code digamma(1 - x) = digamma(1 + y)} with {@code y = -x}.
     *
     * <p>The term {@code pi / tan(pi t)} with {@code t} in {@code (-1/2, 1/2]} is evaluated as
     * {@code pi tan(pi (1/2 - |t|))} (with the sign of {@code t}) when {@code |t| > 1/4}:
     * {@code 1/2 - |t|} is exact and the small argument avoids the amplification of the
     * argument rounding by the tan function close to {@code pi / 2}. A half-integer has
     * {@code t = 1/2} and the term is zero.
     *
     * @param x Argument (x <= -1)
     * @return digamma(x)
     */
    private static double digammaNegative(double x) {
        // Argument reduction for tan (exact)
        final double r = x - Math.floor(x);
        if (r == 0) {
            // Digamma is undefined at negative integers.
            // As x -> -n: digamma(x) -> +infty from one side and -infty from the other.
            return Double.NaN;
        }
        // -pi / tan(pi x) = -pi / tan(pi t) with t in (-1/2, 1/2]
        final double t = r > HALF ? r - 1 : r;
        final double at = Math.abs(t);
        final double result;
        if (at > QUARTER) {
            // 1 / tan(pi t) = sign(t) tan(pi (1/2 - |t|))
            final double c = Math.tan(Math.PI * (HALF - at));
            result = t > 0 ? -Math.PI * c : Math.PI * c;
        } else {
            result = -Math.PI / Math.tan(Math.PI * t);
        }
        // digamma(1 - x) = digamma(1 + y); y = -x >= 1 is exact
        final double y = -x;
        if (y >= DIGAMMA_LARGE_LIMIT - 1) {
            return result + digammaImpLarge(y);
        }
        return digammaShift(result, y);
    }

    /**
     * Computes {@code s + digamma(1 + z)} using the recurrence
     * {@code digamma(1 + z) = 1/z + digamma(z)} to reduce the argument to {@code [1, 2]}.
     *
     * <p>Modification from Boost: the shift terms {@code 1/z} have similar magnitude
     * and their sum can be larger than the result. The terms are summed using error-free
     * addition with the round-off collected in a separate term. The terms increase in
     * magnitude; after the first two terms the running sum has an exponent at least that of
     * the next term, so Dekker's fast two-sum is exact. The largest term is the final
     * reciprocal (argument in {@code [1, 2]}); its round-off is computed exactly and added to
     * the round-off sum. The value on {@code [1, 2]} is smaller in magnitude than the final
     * reciprocal and is added with fast two-sum. The initial sum {@code s} has any magnitude
     * and is added last with Knuth's two-sum. The result has a single final rounding.
     *
     * @param s Initial sum.
     * @param z Argument in {@code [1, 9)}.
     * @return s + digamma(1 + z)
     */
    private static double digammaShift(double s, double z) {
        double q = 1 / z;
        double t = q;
        double c = 0;
        if (z > 2) {
            z -= 1;
            q = 1 / z;
            double u = q + t;
            // The second term is larger than the first
            c = fastTwoSumLow(q, t, u);
            t = u;
            while (z > 2) {
                z -= 1;
                q = 1 / z;
                u = t + q;
                c += fastTwoSumLow(t, q, u);
                t = u;
            }
        }
        // Round-off of the largest term: 1/z = q + q (1 - z q).
        // z q is within 1 ulp of 1 so 1 - hi is exact.
        final DD zq = DD.ofProduct(z, q);
        c += q * ((1 - zq.hi()) - zq.lo());
        // |digamma(z)| < 1/z for z in (1, 2]
        final double r = digammaImp1to2(z);
        final double v = t + r;
        c += fastTwoSumLow(t, r, v);
        final double w = s + v;
        return w + (twoSumLow(s, v, w) + c);
    }

    /**
     * Compute the round-off of the sum of two numbers {@code a} and {@code b} using
     * Dekker's fast two-sum algorithm. The result is exact if the exponent of {@code a}
     * is at least the exponent of {@code b}, e.g. {@code |a| >= |b|}.
     *
     * @param a First part of sum.
     * @param b Second part of sum.
     * @param sum Sum of the parts (a + b).
     * @return the round-off from the sum
     */
    private static double fastTwoSumLow(double a, double b, double sum) {
        // bVirtual = sum - a
        return b - (sum - a);
    }

    /**
     * Compute the round-off of the sum of two numbers {@code a} and {@code b} using
     * Knuth two-sum algorithm. The values are not required to be ordered by magnitude,
     * i.e. the result is commutative {@code s = a + b == b + a}.
     *
     * @param a First part of sum.
     * @param b Second part of sum.
     * @param sum Sum of the parts (a + b).
     * @return the round-off from the sum
     */
    private static double twoSumLow(double a, double b, double sum) {
        final double bVirtual = sum - a;
        // sum - bVirtual == aVirtual.
        // a - aVirtual == a round-off
        // b - bVirtual == b round-off
        return (a - (sum - bVirtual)) + (b - bVirtual);
    }

    /**
     * Approximate trigamma function for {@code z} in {@code [1, 2]}. This is used to correct
     * for a small round-off in the argument and requires only a few digits of accuracy.
     *
     * <p>Uses a cubic polynomial in {@code z - 3/2} fitted to the relative error
     * (relative error below 1%).
     *
     * @param z Argument in [1, 2].
     * @return trigamma(z)
     */
    private static double trigammaApprox(double z) {
        final double t = z - 1.5;
        double p;
        p = -0.6298686690530712;
        p =  0.8123302825073946 + p * t;
        p = -0.8316779409409252 + p * t;
        p =  0.9322733931718743 + p * t;
        return p;
    }

    /**
     * Implementation for the digamma function using the asymptotic expansion.
     * Adapted from {@code boost::math::detail::digamma::digamma_imp_large} for
     * 53-bit precision.
     *
     * <p>Modification: the function computes {@code digamma(x + 1)}. Boost subtracts 1 from
     * the argument; this allows the reflection to pass an exact argument.
     *
     * @param x Argument {@code >= 9}
     * @return digamma(x + 1)
     */
    private static double digammaImpLarge(double x) {
        double result = Math.log(x);
        // Change from boost is to subtract the smaller terms first:
        // original: result += 1 / (2 * x)
        // boost::tools::evaluate_polynomial
        final double z = 1 / (x * x);
        double p;
        p =   -0.4432598039215686;
        p =   0.08333333333333333 + p * z;
        p = -0.021092796092796094 + p * z;
        p =  0.007575757575757576 + p * z;
        p = -0.004166666666666667 + p * z;
        p =  0.003968253968253968 + p * z;
        p = -0.008333333333333333 + p * z;
        p =   0.08333333333333333 + p * z;
        // Combine smaller terms first, then add log(x)
        // original: result -= z * p
        result += 1 / (2 * x) - z * p;
        return result;
    }

    /**
     * Implementation for the digamma function with {@code 1 <= x <= 2}.
     * Adapted from {@code boost::math::detail::digamma_imp_1_2} for
     * 53-bit precision.
     *
     * <p>Modification: the result {@code g Y + g R} with {@code g = x - root} and
     * {@code R = p / q} is evaluated as {@code g (Y + R)} in double-double precision with a
     * single final rounding. The original double precision evaluation is shown in a comment.
     *
     * @param x Argument in [1, 2]
     * @return digamma(x)
     */
    private static double digammaImp1to2(double x) {
        final double xm1 = x - 1;
        // boost::tools::evaluate_polynomial P and Q
        double p;
        p = -0.0020713321167745952;
        p =  -0.045251321448739056 + p * xm1;
        p =   -0.28919126444774784 + p * xm1;
        p =   -0.65031853770896507 + p * xm1;
        p =   -0.32555031186804491 + p * xm1;
        p =    0.25479851061131551 + p * xm1;
        double q;
        q = -0.55789841321675513e-6;
        q =   0.0021284987017821144 + q * xm1;
        q =    0.054151797245674225 + q * xm1;
        q =     0.43593529692665969 + q * xm1;
        q =      1.4606242909763515 + q * xm1;
        q =      2.0767117023730469 + q * xm1;
        q =                     1.0 + q * xm1;
        final double r = p / q;
        // Original:
        // double g = x - ROOT1 - ROOT2 - ROOT3
        // return g * Y + g * r
        // Root 1 - 3 are successively smaller. x - ROOT1 is exact.
        // gh + gl = g (gl is the round-off of a - ROOT2 and the smaller ROOT3)
        final double a = x - ROOT1;
        final double gh = a - ROOT2;
        final double gl = ((a - gh) - ROOT2) - ROOT3;
        // u + v = Y + r (fast two-sum: |r| < Y)
        final double u = Y + r;
        final double v = (Y - u) + r;
        // (gh + gl) * (u + v)
        final DD p0 = DD.ofProduct(gh, u);
        return p0.hi() + (p0.lo() + (gh * v + gl * u));
    }
}
