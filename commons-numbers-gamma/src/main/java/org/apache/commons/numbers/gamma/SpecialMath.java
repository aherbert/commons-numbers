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
package org.apache.commons.numbers.gamma;

/**
 * Special math functions.
 *
 * @since 1.1
 */
final class SpecialMath {
    /** Minimum x for log1pmx(x). */
    private static final double X_MIN = -1;
    /** Low threshold to use log1p(x) - x. */
    private static final double X_LOW = -0.79149064;
    /** High threshold to use log1p(x) - x. */
    private static final double X_HIGH = 1;
    /** 2^-6. */
    private static final double TWO_POW_M6 = 0x1.0p-6;
    /** 2^-12. */
    private static final double TWO_POW_M12 = 0x1.0p-12;
    /** 2^-20. */
    private static final double TWO_POW_M20 = 0x1.0p-20;
    /** 2^-53. */
    private static final double TWO_POW_M53 = 0x1.0p-53;
    /** 1.5 * 2^52. Adding this to {@code |y| < 2^51} rounds y to an integer held in the low bits. */
    private static final double SHIFT = 0x1.8p52;
    /** 32 / ln(2). */
    private static final double INV_LN2_32 = 0x1.71547652b82fep+5;
    /** High part of ln(2) / 32 (42 significant bits: {@code k * LN2_32_HI} is exact for {@code |k| < 2^11}). */
    private static final double LN2_32_HI = 0x1.62e42fefa3800p-6;
    /** Low part of ln(2) / 32. */
    private static final double LN2_32_LO = 0x1.ef35793c76730p-50;
    /** ln(2). */
    private static final double LN2 = 0x1.62e42fefa39efp-1;
    /** 2^(j/32) for j in [0, 31] (high part; correctly rounded). */
    private static final double[] EXP2_HI = {
        0x1.0000000000000p+0,
        0x1.059b0d3158574p+0,
        0x1.0b5586cf9890fp+0,
        0x1.11301d0125b51p+0,
        0x1.172b83c7d517bp+0,
        0x1.1d4873168b9aap+0,
        0x1.2387a6e756238p+0,
        0x1.29e9df51fdee1p+0,
        0x1.306fe0a31b715p+0,
        0x1.371a7373aa9cbp+0,
        0x1.3dea64c123422p+0,
        0x1.44e086061892dp+0,
        0x1.4bfdad5362a27p+0,
        0x1.5342b569d4f82p+0,
        0x1.5ab07dd485429p+0,
        0x1.6247eb03a5585p+0,
        0x1.6a09e667f3bcdp+0,
        0x1.71f75e8ec5f74p+0,
        0x1.7a11473eb0187p+0,
        0x1.82589994cce13p+0,
        0x1.8ace5422aa0dbp+0,
        0x1.93737b0cdc5e5p+0,
        0x1.9c49182a3f090p+0,
        0x1.a5503b23e255dp+0,
        0x1.ae89f995ad3adp+0,
        0x1.b7f76f2fb5e47p+0,
        0x1.c199bdd85529cp+0,
        0x1.cb720dcef9069p+0,
        0x1.d5818dcfba487p+0,
        0x1.dfc97337b9b5fp+0,
        0x1.ea4afa2a490dap+0,
        0x1.f50765b6e4540p+0,
    };
    /** 2^(j/32) - EXP2_HI[j] for j in [0, 31] (low part). */
    private static final double[] EXP2_LO = {
        0x0.0p+0,
        0x1.d73e2a475b465p-55,
        0x1.8a62e4adc610bp-54,
        -0x1.6c51039449b3ap-54,
        -0x1.19041b9d78a76p-55,
        0x1.e016e00a2643cp-54,
        0x1.9b07eb6c70573p-54,
        0x1.612e8afad1255p-55,
        0x1.6f46ad23182e4p-55,
        -0x1.63aeabf42eae2p-54,
        0x1.ada0911f09ebcp-55,
        0x1.89b7a04ef80d0p-59,
        0x1.d4397afec42e2p-56,
        -0x1.07abe1db13cadp-55,
        0x1.6324c054647adp-54,
        -0x1.383c17e40b497p-54,
        -0x1.bdd3413b26456p-54,
        -0x1.16e4786887a99p-55,
        -0x1.41577ee04992fp-55,
        -0x1.d4c1dd41532d8p-54,
        0x1.6e9f156864b27p-54,
        -0x1.75fc781b57ebcp-57,
        0x1.c7c46b071f2bep-56,
        -0x1.d2f6edb8d41e1p-54,
        0x1.7a1cd345dcc81p-54,
        -0x1.5584f7e54ac3bp-56,
        0x1.11065895048ddp-55,
        0x1.503cbd1e949dbp-56,
        0x1.2ed02d75b3707p-55,
        -0x1.1a5cd4f184b5cp-54,
        -0x1.e9c23179c2893p-54,
        0x1.9d3e12dd8a18bp-54,
    };

    /** Private constructor. */
    private SpecialMath() {
        // intentionally empty.
    }

    /**
     * Returns {@code log(1 + x) - x}. This function is accurate when {@code x -> 0}.
     *
     * <p>This function uses a Taylor series expansion when x is small ({@code |x| < 0.01}):
     *
     * <pre>
     * ln(1 + x) - x = -x^2/2 + x^3/3 - x^4/4 + ...
     * </pre>
     *
     * <p>or around 0 ({@code -0.791 <= x <= 1}):
     *
     * <pre>
     * ln(x + a) = ln(a) + 2 [z + z^3/3 + z^5/5 + z^7/7 + ... ]
     *
     * z = x / (2a + x)
     * </pre>
     *
     * <p>For a = 1:
     *
     * <pre>
     * ln(x + 1) - x = -x + 2 [z + z^3/3 + z^5/5 + z^7/7 + ... ]
     *               = z * (-x + 2z^2 [ 1/3 + z^2/5 + z^4/7 + ... ])
     * </pre>
     *
     * <p>The code is based on the {@code log1pmx} documentation for the <a
     * href="https://rdrr.io/rforge/DPQ/man/log1pmx.html">R DPQ package</a> with addition of the
     * direct Taylor series for tiny x.
     *
     * <p>See Abramowitz, M. and Stegun, I. A. (1972) Handbook of Mathematical Functions. New York:
     * Dover. Formulas 4.1.24 and 4.2.29, p.68. <a
     * href="https://en.wikipedia.org/wiki/Abramowitz_and_Stegun">Wikipedia: Abramowitz_and_Stegun</a>
     * provides links to the full text which is in public domain.
     *
     * @param x Value x
     * @return {@code log(1 + x) - x}
     */
    static double log1pmx(double x) {
        // -1 is the minimum supported value
        if (x <= X_MIN) {
            return x == X_MIN ? Double.NEGATIVE_INFINITY : Double.NaN;
        }
        // Use the thresholds documented in the R implementation
        if (x < X_LOW || x > X_HIGH) {
            return Math.log1p(x) - x;
        }
        final double a = Math.abs(x);

        // Addition to the R version for small x.
        // Use a direct Taylor series:
        // ln(1 + x) = x - x^2/2 + x^3/3 - x^4/4 + ...
        if (a < TWO_POW_M6) {
            return log1pmxSmall(x, a);
        }

        // The use of the following series is fast converging:
        // ln(x + 1) - x = -x + 2 [z + z^3/3 + z^5/5 + z^7/7 + ... ]
        //               = z * (-x + 2z^2 [ 1/3 + z^2/5 + z^4/7 + ... ])
        // z = x / (2 + x)
        //
        // Tests show this is more accurate when |x| > 1e-4 than the direct Taylor series.
        // The direct series can be modified to sum multiple terms together for a small
        // increase in precision to a closer match to this variation but the direct series
        // takes approximately 3x longer to converge.

        final double z = x / (2 + x);
        final double zz = z * z;

        // Series sum
        // sum(k=0,...,Inf; zz^k/(3+k*2)) = 1/3 + zz/5 + zz^2/7 + zz^3/9 + ... )

        double sum = 1.0 / 3;
        double numerator = 1;
        int denominator = 3;
        for (;;) {
            numerator *= zz;
            denominator += 2;
            final double sum2 = sum + numerator / denominator;
            // Since |x| <= 1 the additional terms will reduce in magnitude.
            // Iterate until convergence. Expected iterations:
            // x      iterations
            // -0.79  38
            // -0.5   15
            // -0.1    5
            //  0.1    5
            //  0.5   10
            //  1.0   15
            if (sum2 == sum) {
                break;
            }
            sum = sum2;
        }
        return z * (2 * zz * sum - x);
    }

    /**
     * Returns {@code log(1 + x) - x}. This function is accurate when
     * {@code x -> 0}.
     *
     * <p>This function uses a Taylor series expansion when x is small
     * ({@code |x| < 0.01}):
     *
     * <pre>
     * ln(1 + x) - x = -x^2/2 + x^3/3 - x^4/4 + ...
     * </pre>
     *
     * <p>No loop iterations are used as the series is directly expanded
     * for a set number of terms based on the absolute value of x.
     *
     * @param x Value x (assumed to be small)
     * @param a Absolute value of x
     * @return {@code log(1 + x) - x}
     */
    private static double log1pmxSmall(double x, double a) {
        // Use a direct Taylor series:
        // ln(1 + x) = x - x^2/2 + x^3/3 - x^4/4 + ...
        // Reverse the summation (small to large) for a marginal increase in precision.
        // To stop the Taylor series the next term must be less than 1 ulp from the
        // answer.
        // x^n/n < |log(1+x)-x| * eps
        // eps = machine epsilon = 2^-53
        // x^n < |log(1+x)-x| * eps
        // n < (log(|log(1+x)-x|) + log(eps)) / log(x)
        // In practice this is a conservative limit.

        final double x2 = x * x;

        if (a < TWO_POW_M53) {
            // Below machine epsilon. Addition of x^3/3 is not possible.
            // Subtract from zero to prevent creating -0.0 for x=0.
            return 0 - x2 / 2;
        }

        final double x4 = x2 * x2;

        // +/-9.5367431640625e-07: log1pmx = -4.547470617660916e-13 :
        // -4.5474764000725028e-13
        // n = 4.69
        if (a < TWO_POW_M20) {
            // n=5
            return x * x4 / 5 -
                       x4 / 4 +
                   x * x2 / 3 -
                       x2 / 2;
        }

        // +/-2.44140625E-4: log1pmx = -2.9797472637290841e-08 : -2.9807173914456693e-08
        // n = 6.49
        if (a < TWO_POW_M12) {
            // n=7
            return x * x2 * x4 / 7 -
                       x2 * x4 / 6 +
                        x * x4 / 5 -
                            x4 / 4 +
                        x * x2 / 3 -
                            x2 / 2;
        }

        // Assume |x| < 2^-6
        // +/-0.015625: log1pmx = -0.00012081346403474586 : -0.00012335696813916864
        // n = 10.9974

        // n=11
        final double x8 = x4 * x4;
        return x * x2 * x8 / 11 -
                   x2 * x8 / 10 +
                    x * x8 /  9 -
                        x8 /  8 +
               x * x2 * x4 /  7 -
                   x2 * x4 /  6 +
                    x * x4 /  5 -
                        x4 /  4 +
                    x * x2 /  3 -
                        x2 /  2;
    }

    /**
     * Checks if the value is odd.
     *
     * <p>Helper function used in Boost gamma functions and the Hurwitz zeta function.
     *
     * @param v Value (assumed to be positive finite and an integer)
     * @return true if odd
     * @since 1.4
     */
    static boolean isOdd(double v) {
        // Note:
        // Any value larger than 2^53 should be even.
        // If the input is positive then truncation of extreme doubles (>2^63)
        // to the primitive long creates an odd value: 2^63-1.
        // This is corrected by inverting the sign of v and the extreme is even: -2^63.
        // The isOdd function is correct for all positive finite v.
        return ((long) -v & 0x1) == 1;
    }

    /**
     * Return the sum of two integers restricted to the [min, max] range of an integer.
     *
     * <p>This will return the appropriate min or max value when {@link Math#addExact(int, int)}
     * would raise an {@link ArithmeticException}.
     *
     * @param a Value.
     * @param b Value.
     * @return (a + b) within the range of an integer
     * @see Integer#MIN_VALUE
     * @see Integer#MAX_VALUE
     * @see Math#addExact(int, int)
     * @since 1.4
     */
    static int addAsInt(int a, int b) {
        final int r = a + b;
        // Overflow if both arguments have the opposite sign of the result
        if (((a ^ r) & (b ^ r)) < 0) {
            // Use the sign of the overflow to choose the result
            return r < 0 ? Integer.MAX_VALUE : Integer.MIN_VALUE;
        }
        return r;
    }

    /**
     * Return the long value restricted to the [min, max] range of an integer.
     *
     * <p>Note that use of a direct cast to {@code int} is a 32-bit truncation. If all
     * lower bits are zero but the high 32-bits contain non-zero bits then a cast is
     * incorrect.
     *
     * <p>This will return the appropriate min or max value when {@link Math#toIntExact(long)}
     * would raise an {@link ArithmeticException}.
     *
     * @param a Value.
     * @return the value as the closest integer
     * @see Integer#MIN_VALUE
     * @see Integer#MAX_VALUE
     * @see Math#toIntExact(long)
     * @since 1.4
     */
    static int toInt(long a) {
        // Test if 32-bit truncation is the same number
        final int r = (int) a;
        if (r != a) {
            return a < 0 ? Integer.MIN_VALUE : Integer.MAX_VALUE;
        }
        return r;
    }

    /**
     * Returns {@code exp(x)} for {@code x} in {@code [-26, -1]}.
     *
     * <p>This is a replacement for {@link Math#exp(double)} in a limited range. Arguments are
     * reduced to {@code x = (32m + j) ln(2) / 32 + t} with {@code |t| <= ln(2) / 64} and
     * the result is computed as {@code 2^m 2^(j/32) exp(t)}; see {@link #exp2(int, double)}.
     * The reduction uses a two part {@code ln(2) / 32} (Cody and Waite) where the high part has
     * 42 significant bits; the product with the high part is exact for {@code |x| < 44}.
     *
     * <p>The result is within 1 ULP of the exact value. The maximum observed error on the
     * supported range is 0.53 ULP.
     *
     * <p><strong>Warning</strong>: No parameter validation is performed. The result is
     * not specified for {@code x} outside the supported range.
     *
     * <p>This is a specialized function to support increased performance for the Riemann zeta
     * function. An assessment of the performance of {@code java.lang.Math} was performed
     * in MATH-1700. On JDK 8 a call to {@code Math.exp} has a large overhead; JDK 17 and
     * later reduce this but will still have edge case handling for the argument that is not
     * required.
     *
     * @param x Argument in {@code [-26, -1]}.
     * @return {@code exp(x)}
     * @since 1.4
     */
    static double exp(double x) {
        // k = round(32 x / ln(2))
        double kd = x * INV_LN2_32 + SHIFT;
        final int k = (int) Double.doubleToRawLongBits(kd);
        kd -= SHIFT;
        final double t = (x - kd * LN2_32_HI) - kd * LN2_32_LO;
        return exp2(k, t);
    }

    /**
     * Returns {@code 2^x} for {@code x} in {@code [-54, -36]}.
     *
     * <p>This is a replacement for {@code Math.pow(2, x)} or {@code Math.exp(x * ln(2))} in a
     * limited range. Arguments are reduced to {@code x = (32m + j) / 32 + f} with
     * {@code |f| <= 1/64} and the result is computed as {@code 2^m 2^(j/32) exp(t)} with
     * {@code t = f ln(2)}; see {@link #exp2(int, double)}. The reduction is exact; the only
     * rounding is in {@code t}. This is more accurate than {@code Math.exp(x * ln(2))}
     * where the rounding of {@code x * ln(2)} creates a relative error up to
     * {@code |x| 2^-53}.
     *
     * <p>The result is within 1 ULP of the exact value. The maximum observed relative error on
     * the supported range is 1.2e-16.
     *
     * <p><strong>Warning</strong>: No parameter validation is performed. The result is
     * not specified for {@code x} outside the supported range.
     *
     * <p>This is a specialized function to support increased performance for the Riemann zeta
     * function. An assessment of the performance of {@code java.lang.Math} was performed
     * in MATH-1700. {@code Math.pow} is slow on all JDKs (several times slower than
     * {@code Math.exp}). On JDK 8 a call to {@code Math.exp} has a large overhead; JDK 17 and
     * later reduce this but will still have edge case handling for the argument that is not
     * required.
     *
     * @param x Argument in {@code [-54, -36]}.
     * @return {@code 2^x}
     * @since 1.4
     */
    static double pow2(double x) {
        // k = round(32 x); 32 x is exact
        double kd = x * 32 + SHIFT;
        final int k = (int) Double.doubleToRawLongBits(kd);
        kd -= SHIFT;
        // x - k/32 is exact
        final double t = (x - kd * 0x1.0p-5) * LN2;
        return exp2(k, t);
    }

    /**
     * Returns {@code 2^(k/32) exp(t)} for {@code |t| <= ln(2) / 64}.
     *
     * <p>With {@code k = 32m + j}, {@code j} in {@code [0, 31]}, the result is
     * {@code 2^m T (1 + q(t))} with {@code T = 2^(j/32)} from a table of high and low parts and
     * {@code q(t) = exp(t) - 1} from a degree 6 polynomial. It is evaluated as
     * {@code 2^m (T + (T q(t) + T_lo))}: the terms added to {@code T} are small and only the
     * final sum is rounded at the magnitude of the result. The scale {@code 2^m} is exact for a
     * normal result.
     *
     * <p>The polynomial is a minimax approximation with double coefficients for the relative
     * error of {@code exp(t)} on {@code [-ln(2)/64, ln(2)/64]} with the constant term set to 1
     * (relative error bound 9.5e-20). The approximation and the table were computed using
     * Sollya and mpmath.
     *
     * <p>This is the table-driven method of Tang:
     * <ul>
     * <li>
     *  <a href="https://doi.org/10.1145/63522.214389">Tang (1989)</a>,
     *  <em>Table-driven implementation of the exponential function in IEEE floating-point
     *  arithmetic</em>, TOMS 15(2), 144-157.
     * </li>
     * </ul>
     *
     * @param k Exponent multiple of 1/32.
     * @param t Remainder.
     * @return {@code 2^(k/32) exp(t)}
     */
    private static double exp2(int k, double t) {
        // q = exp(t) - 1
        double q = 0x1.6c15d17452fa5p-10;
        q = 0x1.11115c0ac75edp-7 + q * t;
        q = 0x1.55555555b92a7p-5 + q * t;
        q = 0x1.5555555548b95p-3 + q * t;
        q = 0x1.ffffffffffffep-2 + q * t;
        q = 1 + q * t;
        q *= t;
        final int j = k & 31;
        final double th = EXP2_HI[j];
        final double r = th + (th * q + EXP2_LO[j]);
        // 2^m, m = k >> 5 (arithmetic shift: floor(k / 32))
        return Double.longBitsToDouble((long) ((k >> 5) + 1023) << 52) * r;
    }
}
